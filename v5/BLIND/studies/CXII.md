# Study CXII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action, Dynamical Regimes, and Limit Hierarchy

We study smooth classical maps $`N : \mathcal{M} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on flat Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta)`$ with signature $`(-, +, +, +)`$ governed by the unmodified, potential-free determinantal root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

Its exact symmetric stress-energy tensor and graph-volume variation take the compact universal forms

```math
T^{\mu\nu} = \eta^{\mu\nu} - \sqrt{D}\,g^{\mu\nu}, \qquad \partial_\mu T^{\mu\nu} = 0, \qquad \int \mathcal{P}^{AB} (\nabla_A Z_B)(x, N(x))\,d^4x = 0,
```

where $`\mathcal{P}^{AB} = \sqrt{D}\,g^{\mu\nu}\partial_\mu\Phi^A \partial_\nu\Phi^B`$ is the pushforward inverse-metric density of the graph immersion $`\Phi(x) = (x, N(x)) \in \mathbb{R}^{1,3} \times S^2`$. Packages `486–493` advance four distinct, sharply separated dynamical regimes of this single unmodified action:

1. **Short-contact radial kick map on the continuous line (§§2–3, Packages `486–487`):** Continuing Paper CXI (`Packages 482–485`), we analyze $`z_{j+1} = U_h(e^{i\epsilon I_j} z_j)`$ with $`h = \pi/4`$, $`I_j(X) = \lvert z_j(-X)\rvert^2`$, $`U_h = e^{-ih\mathcal{N}}`$, and orthonormal Hermite basis $`G_n(X)`$ in measure $`dX/\sqrt{\pi}`$. As emphasized in Paper CXI, long-time tracking of the full 3+1D $`\mathcal{L}_0`$ PDE by this discrete kick map on $`M\epsilon = O(1)`$ horizons is **not** claimed and remains open.
2. **Exact 3+1D inverse-graph thin tubes around moving non-planar loops (§§4, 6, 7, Packages `488, 490, 491`):** Parametrizing the 4D graph as $`(t, X(t,s,a), a)`$ with fixed loop length $`L = 2\pi\ell`$ and vanishing tube thickness $`r \downarrow 0`$ yields exact local $`\mathcal{L}_0`$ solutions inside a causal colour disk via hyperbolic energy estimates on $`S^1 \times S^2`$, together with smooth compactly supported global Cauchy data of finite energy $`4\pi L`$ and Hopf index $`\lvert H\rvert = 1`$; uniform global lifespan of the exterior transition to the quiet vacuum pole remains explicitly open.
3. **Exact 3+1D boosted degree-one columns and conditional pure-tension thin-tube limits (§§5, 8, Packages `489, 492`):** Linearized and finite-time lifted perturbations around the exact static/boosted degree-one column $`f_0 = 2\arctan(r/R), \psi_0 = \varphi`$ (§5), and conditional measure-theoretic limits of smooth $`D > 0`$ solutions concentrating near an arbitrary timelike minimal worldsheet $`\Sigma`$ with annular isolation gap (§8).
4. **Exact 3+1D equatorial wave dynamics with strictly outgoing dipole shells (§9, Package `493`):** The exact invariant subsector $`N = (\cos u, \sin u, 0)`$ obeying $`(\partial_t^2 - \Delta)u = -u^\mu u^\nu u_{\mu\nu} / (1 + \lvert\nabla u\rvert^2 - u_t^2)`$, combining rigorous weak-amplitude finite-horizon energy lifts ($`t \le c_0 \epsilon^{-2}`$) with exact Kirchhoff retarded cubic integrals.

**Symbol-disambiguation notice:** Local symbols reused across sections ($`a, b, c, d, e, f, g, h, j, k, l, m, n, p, q, r, s, t, u, v, w, x, y, z, A, B, C, D, E, F, G, H, I, J, K, L, M, N, P, Q, R, S, T, U, V, W, X, Y, Z, \beta, \gamma, \delta, \epsilon, \eta, \theta, \kappa, \lambda, \mu, \nu, \xi, \rho, \sigma, \tau, \phi, \psi, \omega`$) follow each section's explicit local definitions (e.g., $`h`$ denotes $`\pi/4`$ or step size in §2, Hopf linking in §4, radial bump profiles in §§5, 7, and energy density $`1 + e`$ in §§8–9; $`j`$ denotes contact index in §§2–3 and transverse vorticity $`\mathrm{Im}(\bar B B_\tau)`$ in §7).

### 1.2 Sealed Provenance, Curated Archive, and Two-Tier Verification Scope

Source citations refer to the full sealed packages. For strict single-provenance lightweight Markdown-only archival and zero-leak hygiene, `PAPER_CXII_PRIMARY_INPUTS.zip` omits workflow-linked notes (`FREEZE.md`, `PLAN.md`, `PAIR-PLAN.md`, `SURFACE-PLAN.md`, `SEARCH.md`, `README.md`, `REPRO.md`, `TABLES.md`), `INPUTS.sha256`, `source table`, `2` binary figures (`486/phase.png`, `487/error.png`), `43` primary repository `science/*` scripts (`6` each in `486, 487, 489`, `4` each in `488, 490, 491, 492`, `5` in `493`), and `15` derivation/test `.md` files carrying internal repository cross-links (`486/PHASE.md`, `487/MIRROR.md`, `487/TEST.md`, `488/GRAPH.md`, `488/SPACE.md`, `488/WAVES.md`, `489/INPUT.md`, `490/DATA.md`, `490/ENERGY.md`, `490/RULE.md`, `491/WAVE.md`, `492/BLOCK.md`, `492/SHEET.md`, `493/BALANCE.md`, `493/PAIR.md`). All `169` primary `SHA256SUMS` digests remain verbatim inside the bundled `packet_486..493/SHA256SUMS` seals and the exact disjoint partition (`54 + 115 = 169`) in `manifest.json`, and all pure-PDE setups, theorems, proof sketches, diagnostic/fix records, and `26` open problems are reproduced cleanly in Sections 2–11.

This monograph is the series' sixteenth **eight-package** consolidation, uniting eight consecutive `original local review` sealed primary packages forming an unbroken parent chain from Paper CXI (`Package 485`, `1ffa99515`):

- **Package 486** (`packet_486/`, `original local review`, sealed commit `15cd87f2e417c015878d7493ee978a7d5c386927`, preregistration `4fe00345cefe5105312a1de2183c0ee2969f858d`, stages `d8eb6b741`, `576660db4`, `f68d8e03c`, `dda51d544`, `f60f898ab`, scientific parent `1ffa99515c84c7b49c401b25590f21bfef918209`),
- **Package 487** (`packet_487/`, `original local review`, sealed commit `505e4a46fcb2ac6f6c7290d0b8f5229a69c4e71b`, preregistration `122b54377ac0c1d94da41ae3ea2d90022e7d94ff`, stages `a39ddbd46`, `a4d56953c`, `74096f736`, `46b3245af`, scientific parent `15cd87f2e417c015878d7493ee978a7d5c386927`),
- **Package 488** (`packet_488/`, `original local review`, sealed commit `e5dbe77a319b7b5f47969571ad795f04060d3ccd`, preregistration `77a95150d18e471650a198678778a4be5b2fee6d`, stages `aac3e347e`, `b49b5fdf0`, scientific parent `505e4a46fcb2ac6f6c7290d0b8f5229a69c4e71b`),
- **Package 489** (`packet_489/`, `original local review`, sealed commit `c878cc2d7cdc19a8707ece2841cf2c40ac11b0f2`, preregistration `aeb7140aa2a625a61e0d70213b17e28d1b59b2f1`, stages `10f4be3bf`, `ac29282df`, `71c0fafcb`, scientific parent `e5dbe77a319b7b5f47969571ad795f04060d3ccd`),
- **Package 490** (`packet_490/`, `original local review`, sealed commit `72bf6725185f999724317e2221509316f3d1a12c`, preregistration `fbdcc7b94a976acc3fadd51b8e98c9ae0b85cdc0`, stages `9726a3db7`, `64c94b577`, scientific parent `c878cc2d7cdc19a8707ece2841cf2c40ac11b0f2`),
- **Package 491** (`packet_491/`, `original local review`, sealed commit `54ec272f36df1719e3cdf52b55b5105cca87ef26`, preregistration `3c708b3ad26018143c120769e14453d9f2bd2c30`, stages `4147db113`, `d43057787`, scientific parent `72bf6725185f999724317e2221509316f3d1a12c`),
- **Package 492** (`packet_492/`, `original local review`, sealed commit `85a71d015a398a05baf2e5bbd38fd91523d24b42`, preregistration `0419193592fa82a0a842236eec02d4c1d145bf74`, stages `27a896180`, `cbcaa3e67`, scientific parent `54ec272f36df1719e3cdf52b55b5105cca87ef26`),
- **Package 493** (`packet_493/`, `original local review`, sealed commit `eb2dcc72ff410e3ea5077b8e5f3520bb1eaac54f`, preregistration `ba7e058bd52db1d309a8a454bbb71fa58c37a31a`, stages `ae1a2df55`, `9abf56f92`, `246c4a21d`, scientific parent `85a71d015a398a05baf2e5bbd38fd91523d24b42`).

The accompanying archive `PAPER_CXII_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **54 of 169** source `SHA256SUMS` entries (`44` clean verbatim pure-PDE `.md` derivations, open ledgers, exclusion records, and test summaries — including all `8` `packet_486..493/OPEN.md`, all `8` `packet_486..493/REJECTED.md`, and `7` clean `TEST.md` files — plus all `10` clean verbatim primary JSON certificates: `packet_486..493/raw/data.json`, `packet_489/raw/pair.json`, and `packet_493/raw/surface.json`), together with all `8` clean verbatim package `SHA256SUMS` manifests and root `manifest.json` (`63` ZIP members total, fixed UTC timestamp `2026-12-20 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders). All `115` omitted entries are itemized by exact SHA-256 and concise neutral reason in `manifest.json`.

**Honest scope of independent recomputation vs. primary-archive audit (`verify_paper_cxii.py`):**

- **Recomputed independently from scratch in pure Python stdlib:**
  - *Package 486:* Complete independent block-coherence, turn-identity (`cos`, `complexS`, `raw`, `squares`, `change`, `predict`, `actual`), joint-entrance sign count, and control-series recomputation across all `5` archived runs (`N = 65536, 98304, 131072`) and all `20` control releases, auditing all `32` error groups.
  - *Package 487:* Pure-stdlib 6x6 symmetric Jacobi eigensolver and Cholesky generalized-eigenvalue recomputation of all extreme full-profile, arc-projected, two-end-shifted, single-step, `3`-step `B`, `6`-step `cert`, phase-best/worst bounds, and alternating-error trajectories across all `3` launches (`224, 231, 232`) on both `98304` and `131072` grids, auditing all `18` error groups.
  - *Package 488:* Exact `Fraction` certification of the uniform determinant margin $`1/4 - (13^2 \cdot 5/4 + 28)b > 18/100`$ and short-chord inequality $`101^2/1200 > 9/4`$, plus exact cyclic order $`\forall j \in \{1,\dots,100\}:\ 99j \not\equiv 0 \pmod{101}`$, plus independent evaluation of the non-planar wave geometry and `13` error groups.
  - *Package 489:* Independent pure-stdlib Gauss–Legendre + Bessel $`J_0`$ recomputation of the direct convolution cross-check `cross()` at $`L = 12, f \in \{0, 0.03, 1, 24\}`$ on both sides $`\eta = \pm 1`$ (verifying `direct K`, `direct first`, `direct second`, and wrong-sign `wrong > 0.7`), alongside exact asymptotic-scaling, interference-doubling, and finite-box `onlyZero` controls across all `20` error groups on both `raw/data.json` and `raw/pair.json`.
  - *Package 490:* **100%** exact integer and `Fraction` recomputation of both 16-slot sign sequences `A, B`, cyclic autocorrelations, cumulative ranges (`5` vs. `4`), critical margins $`1 - (2/9)\cdot 5 = -1/9`$ and $`1 - (2/9)\cdot 4 = +1/9`$, plateau width `1/32`, and independent `128`-node/slot quadrature recomputation of `IA` and `IB` at $`\delta = 1/256`$ alongside all `13` error groups.
  - *Package 491:* **100%** exact `Fraction` recomputation of $`h_* = 20/99`$, $`A = 101/99`$, $`A^2 - h_*^2 = 1`$, principal lengths $`11/9, 9/11`$, closed-form return coordinates $`x_*`$, $`h'(x_*)`$, angular velocities $`\omega_1, \omega_2`$, vorticity $`j`$, and Jacobian $`\det = 4ac(1+ah_*)h'^2`$, auditing all `17` error groups across all `6` `(n, c)` runs and `12` return events.
  - *Package 492:* **100%** independent exact `Fraction` recomputation of ALL `8` block identities and `6` sign inequalities across all `6` rational jets (`48` identities + `36` inequalities!), exact recomputation of the Package `488` two-curvature determinant `0.000108199013142`, and independent pure-stdlib Gauss–Legendre recomputation of the folded-cap initial slice (`n = 128`, all `12` `(beta, r)` cases), auditing all `13` error groups.
  - *Package 493:* **100%** independent exact `Fraction` recomputation of the `3+3` Lagrange moment weights $`b_i`$ at all `5` scales $`T \in \{10^2, 10^3, 10^4, 10^5, 10^7\}`$, independent pure-stdlib Gauss–Legendre recomputation of the `k = 96` dipole shell profile integrals (`JE = 0.01247486222`, `kappa = 182.6676304`), and exact analytical asymptotic limit comparison across all `15` central readings and `12` surface-flux readings, auditing all `6` error groups (`132` error groups total: `119` nonzero + `13` exact zeros).
- **Audited directly against archived `raw/*.json`:** Ultra-fine `N = 65536..131072` FFT kick-map trajectories and `6`-band tangent evolutions in Packages `486–487`; full `k = 192, 384` Fourier-grid matrices in Package `488`; radial eigenmode solves at `L = 10^2..10^17` in Package `489`; `k = 256, 512` density quadratures and `K = 8, 16, 32` orthogonalization matrices in Package `490`; `n = 256, 512, 1024` Fourier evolutions in Package `491`; `n = 256` cap quadratures in Package `492`; and `k = 192` full-sphere surface quadratures in Package `493`.

> [Line omitted in this extract.]

---

<a id="p486"></a>
## 2. Package 486: Multi-Band Phase Alignment, Origin-Pass Reversal, and Sign-Flip Destabilization

### 2.1 Tier I — Exact Identities in the Short-Contact Kick Map (Package 486 `PHASE.md`, `TURN.md`, `RESET.md`, `REJECTED.md`)

On the continuous line $`X \in \mathbb{R}`$ with measure $`dX/\sqrt{\pi}`$ and unit-norm profiles $`\|z_j\| = 1`$, consider the short-contact kick map $`z_{j+1} = U_h(e^{i\epsilon I_j} z_j)`$ with $`I_j(X) = \lvert z_j(-X)\rvert^2`$, $`h = \pi/4`$, real orthonormal Hermite basis $`G_n`$ ($`G = G_0`$, $`U_h G_n = e^{-inh} G_n`$), intra-kick path $`u(s) = e^{isI_j} z_j`$ ($`0 \le s \le \epsilon`$), modal amplitudes $`a_n = \langle G_n, u\rangle`$, $`b = a_0`$, and real coupling matrix elements $`v_n = \langle G_n, I_j G\rangle \in \mathbb{R}`$.

**Theorem 2.1 (Exact Per-Contact Transfer Decomposition, Phase-Line Measure, Tail Bounds, and Turn Identity; `PHASE.md`, `TURN.md`).**
1. *Instantaneous transfer rate and zero-alignment obstruction:* Inside any contact,
```math
b' = i v_0 b + i\sum_{n>0} v_n a_n, \qquad (\lvert b\rvert^2)' = -2\sum_{n>0} v_n\,\mathrm{Im}(\bar b a_n).
```
In particular, if all nonzero modal amplitudes lie on a single real line in $`\mathbb{C}`$, the instantaneous weight transfer is strictly zero. For any mode subset $`S`$ with $`q_S = \sum_{n\in S} \lvert a_n\rvert^2 > 0`$, the collinearity index $`R_S = \lvert\sum_{n\in S} a_n^2\rvert / q_S \in [0, 1]`$ satisfies
```math
\min_\theta \sum_{n\in S} \bigl[\mathrm{Im}(e^{-i\theta} a_n)\bigr]^2 = \frac{q_S(1 - R_S)}{2},
```
invariant under $`U_h^4 = P`$ (spatial reflection) and computable without truncation on $`S = \mathbb{N} \setminus \{0, 8\}`$ by subtracting $`n = 0, 8`$ from $`1`$ and $`\int u^2`$.
2. *Exact own-rotation-stripped per-contact increment and two-factor coherence:* Define the cumulative own-mode phase $`\Theta_{j+1} = \Theta_j + \epsilon v_{0j}`$ ($`\Theta_{208} = 0`$) and $`\beta_j = e^{-i\Theta_j} b_j`$. Because free evolution $`U_h`$ fixes $`G_0`$, exact integration yields
```math
\beta_{j+1} - \beta_j = \sum_{n>0} C_{jn}, \qquad C_{jn} = i\epsilon e^{-i\Theta_j} v_{nj}\langle G_n, f_j\rangle, \qquad f_j = z_j e^{ix_j}\mathrm{sinc}(x_j), \qquad x_j = \frac{\epsilon(I_j - v_{0j})}{2},
```
where $`\mathrm{sinc}(x) = \sin(x)/x`$. Over any contact window $`[l, r)`$ and mode collection, total coherence $`\mathcal{A} = \lvert\sum_{j,n} C_{jn}\rvert / \sum_{j,n}\lvert C_{jn}\rvert`$ factorizes, when all denominators are nonzero, into intra-contact coherence times inter-contact temporal coherence,
```math
\mathcal{A} = \left(\frac{\sum_j \lvert\sum_n C_{jn}\rvert}{\sum_{j,n}\lvert C_{jn}\rvert}\right)\left(\frac{\lvert\sum_{j,n} C_{jn}\rvert}{\sum_j \lvert\sum_n C_{jn}\rvert}\right), \qquad \Delta\lvert b\rvert^2 = \mathrm{Re}\!\left[(\bar\beta_r + \bar\beta_l)\sum_{j=l}^{r-1}\sum_{n>0} C_{jn}\right].
```
For the unresolved tail projector $`Q`$ onto $`n \ge 512`$, the summed modulus satisfies $`\lvert\sum_{n\ge 512} C_{jn}\rvert \le \sum_{n\ge 512}\lvert C_{jn}\rvert \le L_j = \epsilon\|Q(I_j G)\|\,\|Q f_j\|`$, giving exact lower (`inner`) and upper (`upper`) coherence envelopes.
3. *Exact complex-plane second-difference turn identity and conjugation control:* For any center contact $`j`$ and step $`h`$, setting $`d_- = \beta_j - \beta_{j-h}`$ and $`d_+ = \beta_{j+h} - \beta_j`$ gives identically
```math
\lvert b_{j+h}\rvert^2 - 2\lvert b_j\rvert^2 + \lvert b_{j-h}\rvert^2 = \lvert d_-\rvert^2 + \lvert d_+\rvert^2 + 2\,\mathrm{Re}\!\left[\bar\beta_j(d_+ - d_-)\right],
```
showing that a local minimum of $`\lvert b\rvert^2`$ requires NO reversal of the complex increment $`d_\pm`$ whenever $`\beta_j`$ passes near zero. Complex conjugation $`z \mapsto \bar z`$ at a slice preserves all mode weights, spatial intensity $`I_j`$, and $`R_S`$, while reversing the sign of every instantaneous transfer term in $`(\lvert b\rvert^2)'`$.

### 2.2 Tier II — Verified Numerical Certificates (Numerical Result 2.2; Tables 1–4)

*Preserved grid-refinement record (`packet_486/GRID.md`):* On the initial `N = 65536` grid, three sign-flip controls launched at `j = 232` (`flip2`, `high1`, `high2`) reached outer-20% tail weight `1.32e-7` to `3.29e-7`, exceeding the preregistered `1e-7` cutoff. Adding the intermediate grid `N = 98304` alongside `N = 131072` brought all `20` controls cleanly below `1e-7` (`edge control` $`\le 9.735 \times 10^{-8}`$, `control grids` $`\le 9.732 \times 10^{-8}`$). For $`\delta = 0`$, the late block `256 -> 264` is excluded per `GRID.md`.

**Numerical Result 2.2 (Six-Band Simultaneous Transfer, Origin-Pass Reversal, and Phase-Reset Destabilization; `TEST.md`, `RESET.md`, Tables 1–4).**
On matched grids `N = 65536, 98304, 131072` at $`\epsilon = 0.08, \delta \in \{0, 0.01\}`$:
1. Six finite dyadic bands (`low`: `1..15` excluding `8`, `n16`: `16..31`, `n32`: `32..63`, `n64`: `64..127`, `n128`: `128..255`, `n256`: `256..511`) simultaneously drain $`G`$ at all `12` entrances $`j \in [208, 231]`$ with $`j \equiv 1, 2 \pmod 4`$ and simultaneously feed $`G`$ at all `10` entrances $`j \in [236, 255]`$ with $`j \equiv 1, 2 \pmod 4`$ (at $`\delta = 0.01`$, residue classes $`1, 2 \pmod 4`$ supply `+0.03407` and `+0.04362` of the net `+0.07808374016` rebound), while the `n >= 512` tail opposes all six bands at every one of the `10` positive entrances.
2. Global phase collinearity stays small (`R_S = 0.01497374273` at `j = 232`, peak `0.388221617`), and temporal coherence is LOWER during rebound (`0.7270506458`) than during prior depletion (`0.8700217231`). At `h = 4` around `j = 232`, `cos = 0.9690197016` and `change = -0.001545218208 < 0` prove that the weight rebound is an origin-pass turning of $`\beta_j`$, while linear extrapolation `predict = 0.2729875212` overshoots actual `0.08012910206` at `h = 24`.
3. Replacing relative phases at fixed weights and exact `R_S` (`flip1/2`, `high1/2`) collapses `j = 256` weight from `8.013%` to `0.217%–0.278%` (`0` joint entrances) and `1.554%–2.181%` (`1` joint entrance), and four random-angle controls (`mix1–4`) drop coupling norm $`L = \|Q_0(IG)\|`$ from `0.392225045` to `0.03519047624–0.07617494245`, whereas intensity-preserving conjugation yields prepared surges (`24.374%` from `232`, `77.931%` from `208`). Earlier sign flips at `j = 208` likewise fail to reassemble the `10`-entrance rhythm (`count = 0, 0, 1, 1`).

**Table 1 (Package 486 — Coherence Factors, Phase-Line Index $`R_S`$, and Transfer Balance Across `j = 208 -> 264` at $`N = 131072`$ (`blocks`)).**
*Shows low collinearity $`R_S`$ at `j = 232` (`0.03051729664` for $`\delta = 0`$, `0.01497374273` for $`\delta = 0.01`$), bounded intra-contact coherence (`inner` `0.5329–0.5514`, `upper` `0.5687–0.5903`), and lower temporal coherence during rebound (`0.7424 / 0.7271`) than during depletion (`0.8673 / 0.8700`). Audit maxima (`packet_486/raw/data.json`, all `5` runs): `edge` $`\le 6.069 \times 10^{-8}`$, `basis check` $`\le 5.202 \times 10^{-7}`$, `state` $`\le 5.552 \times 10^{-16}`$, `sum C` $`\le 2.711 \times 10^{-20}`$, `sum P` $`\le 1.111 \times 10^{-16}`$, `norm` $`\le 1.771 \times 10^{-8}`$, `link` $`\le 5.552 \times 10^{-16}`$, `grid j` `0` (exact), `grid b` $`\le 2.988 \times 10^{-9}`$, `grid end` $`\le 2.992 \times 10^{-9}`$, `grid mu` $`\le 1.317 \times 10^{-9}`$, `grid q` $`\le 2.092 \times 10^{-8}`$, `grid R` $`\le 4.473 \times 10^{-8}`$, `grid cap` $`\le 9.256 \times 10^{-7}`$, `grid capP` $`\le 6.571 \times 10^{-6}`$, `grid C` $`\le 1.061 \times 10^{-7}`$, `grid P` $`\le 4.256 \times 10^{-7}`$, `grid mag` $`\le 6.840 \times 10^{-8}`$, `grid weights` $`\le 3.368 \times 10^{-7}`$, `grid Rall` $`\le 4.367 \times 10^{-8}`$, `grid p0` $`\le 2.375 \times 10^{-8}`$, `grid err` $`\le 5.200 \times 10^{-7}`$, `grid block` $`\le 4.724 \times 10^{-7}`$.*

| $`\delta`$ | $`l`$ | $`r`$ | $`R_S`$ | Peak $`R_S`$ | `inner` | `upper` | `time` | `mag` | `gain` | `projected` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `208` | `216` | `0.4536878974` | `0.6038025716` | `0.5788906405` | `0.5815774644` | `0.9316871533` | `0.1565259606` | `-0.125765169` | `-0.1149009101` |
| `0` | `216` | `224` | `0.3393837164` | `0.527338641` | `0.566600256` | `0.5726630948` | `0.9202623336` | `0.1672038849` | `-0.08969019418` | `-0.08323933826` |
| `0` | `224` | `232` | `0.1957280162` | `0.4421788833` | `0.5539125023` | `0.5660157586` | `0.9047866666` | `0.1660422268` | `-0.03456081294` | `-0.03284123614` |
| `0` | `232` | `240` | `0.03051729664` | `0.3512294713` | `0.5425538704` | `0.5643509548` | `0.8813685967` | `0.1516334742` | `0.01674827185` | `0.01546967177` |
| `0` | `240` | `248` | `0.1278899568` | `0.2570539801` | `0.5359152929` | `0.5723992461` | `0.8451189614` | `0.1264219387` | `0.03988058681` | `0.03843179142` |
| `0` | `248` | `256` | `0.2272834992` | `0.2381091248` | `0.5166057064` | `0.5703266544` | `0.7988305603` | `0.09847994654` | `0.0279029256` | `0.02854341351` |
| `0` | `208` | `232` | `0.4536878974` | `0.6038025716` | `0.5659244976` | `0.5731144323` | `0.8673366569` | `0.462472216` | `-0.2500161761` | `-0.2284501871` |
| `0` | `232` | `256` | `0.03051729664` | `0.3512294713` | `0.532917376` | `0.5686904907` | `0.7424138196` | `0.3303103367` | `0.08453178426` | `0.08336902564` |
| `0.01` | `208` | `216` | `0.4500374175` | `0.6105377831` | `0.5766314874` | `0.5793160581` | `0.9346523742` | `0.1565869694` | `-0.1255901866` | `-0.1147215608` |
| `0.01` | `216` | `224` | `0.3282871132` | `0.5404043693` | `0.5653310859` | `0.5714284511` | `0.9231452081` | `0.1671362474` | `-0.08963972152` | `-0.08317428078` |
| `0.01` | `224` | `232` | `0.1745341491` | `0.4650946852` | `0.5551245541` | `0.5674641788` | `0.9061083358` | `0.1655314467` | `-0.03484982701` | `-0.03311799877` |
| `0.01` | `232` | `240` | `0.01497374273` | `0.388221617` | `0.5492255515` | `0.5720192029` | `0.8777403197` | `0.1501260813` | `0.01569472797` | `0.01439876799` |
| `0.01` | `240` | `248` | `0.1684464772` | `0.3118810012` | `0.5541922837` | `0.5940610233` | `0.8299816081` | `0.1232974412` | `0.0376220242` | `0.03609174147` |
| `0.01` | `248` | `256` | `0.26442306` | `0.2689032543` | `0.5512311386` | `0.6128195034` | `0.7613273881` | `0.09341898089` | `0.02476698799` | `0.0252172085` |
| `0.01` | `256` | `264` | `0.2417952032` | `0.2417952032` | `0.4833839271` | `0.5477168179` | `0.716239211` | `0.07465162189` | `-0.006510356653` | `-0.003562180515` |
| `0.01` | `208` | `232` | `0.4500374175` | `0.6105377831` | `0.5652506472` | `0.5725112868` | `0.8700217231` | `0.4622162702` | `-0.2500797352` | `-0.2284915276` |
| `0.01` | `232` | `256` | `0.01497374273` | `0.388221617` | `0.5514420698` | `0.5902780347` | `0.7270506458` | `0.3215722005` | `0.07808374016` | `0.07670565935` |

**Table 2 (Package 486 — Complex-Amplitude Origin-Pass Turn Diagnostics at `j = 232` Across $`h \in \{4, 8, 16, 24\}`$ (`N = 131072`)).**
*At `h = 4`, increments before and after the minimum align nearly collinearly (`cos = 0.9686838989 / 0.9690197016`, `complexS = 0.9689788268 / 0.96921221`) and curvature `change < 0` slightly opposes the positive `squares` second difference (`turn identity` $`\le 1.527 \times 10^{-16}`$). At `h = 24`, linear continuation `predict` (`0.27256 / 0.27299`) overshoots actual `0.08631 / 0.08013` by more than threefold.*

| $`\delta`$ | Step $`h`$ | `cos` | `complexS` | `raw` | `squares` | `change` | `predict` | `actual` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `4` | `0.9686838989` | `0.9689788268` | `0.9218310975` | `0.01473363571` | `-0.00148026194` | `0.007407321622` | `0.005059712153` |
| `0` | `8` | `0.877740711` | `0.8789492728` | `0.698572584` | `0.05703239433` | `-0.005723309537` | `0.03105759174` | `0.01852853889` |
| `0` | `16` | `0.5545170213` | `0.55975013` | `-0.03332289974` | `0.200927822` | `-0.02004795618` | `0.128844859` | `0.0584091257` |
| `0` | `24` | `0.1320520099` | `0.1448874813` | `-0.7523494452` | `0.3710389629` | `-0.03649100254` | `0.2725604345` | `0.0863120513` |
| `0.01` | `4` | `0.9690197016` | `0.96921221` | `0.9226653194` | `0.0146092679` | `-0.001545218208` | `0.007376344467` | `0.004927382193` |
| `0.01` | `8` | `0.8790889664` | `0.8798896694` | `0.7017927012` | `0.05651402542` | `-0.005969470439` | `0.03079837689` | `0.01774008986` |
| `0.01` | `16` | `0.5600629302` | `0.563692965` | `-0.02256149421` | `0.1986501545` | `-0.02084385383` | `0.1285966865` | `0.05536211406` |
| `0.01` | `24` | `0.1456166079` | `0.1549378106` | `-0.737871579` | `0.3659323483` | `-0.03776887293` | `0.2729875212` | `0.08012910206` |

**Table 3 (Package 486 — Phase-Permutation, Sign-Flip, and Conjugation Counterfactual Releases at `j = 208, 232, 240` ($`\delta = 0.01, N = 131072`$)).**
*Preserving mode weights (`initial weights` $`\le 3.340 \times 10^{-11}`$) and exact collinearity `R_S` (`same R` $`\le 1.689 \times 10^{-10}`$), sign flips collapse the 6-band joint transfer count from `10` to `0` (`flip1/2`) or `1` (`high1/2`), whereas intensity-preserving conjugation (`intensity` `0` (exact), `conjugate` `0` (exact)) flips initial $`P`$ and produces a prepared surge (`0.2437402331` from `232`, `0.7793149659` from `208`). Audit maxima: `edge control` $`\le 9.735 \times 10^{-8}`$, `replay` $`\le 4.997 \times 10^{-16}`$, `control grids` $`\le 9.732 \times 10^{-8}`$, `control series` $`\le 9.732 \times 10^{-8}`$.*

| Launch $`j`$ | Control `key` | Coupling $`L`$ | Use $`\eta`$ | $`R_S`$ | Init. $`P`$ | `minimum` | End $`G`$ | Joint `count` | `edge` |
|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `208` | `conj` | `0.5696573597` | `0.3565850431` | `0.4500374175` | `0.08203554584` | `0.2521250971` | `0.7793149659` | `-1` | `3.324033487e-27` |
| `208` | `flip1` | `0.1521572999` | `0.2895365546` | `0.4500374175` | `-0.0179682466` | `0.1842420387` | `0.1842420387` | `0` | `4.396757404e-18` |
| `208` | `flip2` | `0.1073712523` | `0.2559184208` | `0.4500374175` | `-0.01364951782` | `0.176589085` | `0.176589085` | `0` | `1.054111205e-17` |
| `208` | `high1` | `0.4215931401` | `0.3066782645` | `0.4500374175` | `-0.03049292813` | `0.01228237075` | `0.01968355937` | `1` | `5.409134085e-13` |
| `208` | `high2` | `0.3943681653` | `0.29970555` | `0.4500374175` | `-0.02536353301` | `0.01925546085` | `0.01925546085` | `1` | `1.898372377e-13` |
| `208` | `base` | `0.5696573597` | `0.3565850431` | `0.4500374175` | `-0.08203554584` | `0.002045361892` | `0.08012910206` | `10` | `2.82120995e-13` |
| `232` | `conj` | `0.392225045` | `0.3076469396` | `0.01497374273` | `-0.007294797844` | `0.002045361892` | `0.2437402331` | `-1` | `4.63939058e-20` |
| `232` | `sign0` | `0.3512857669` | `0.2945529666` | `0.01497374273` | `-0.006582176375` | `0.002045361892` | `0.1103701457` | `-1` | `3.558153978e-13` |
| `232` | `sign8` | `0.3068255639` | `0.2174308825` | `0.01497374273` | `0.005074107207` | `0.002045361892` | `0.05210387021` | `-1` | `9.933590492e-13` |
| `232` | `mix1` | `0.03519047624` | `0.08554388741` | `0.07481080547` | `0.0002697589461` | `0.001621082582` | `0.001621082582` | `-1` | `6.16763773e-12` |
| `232` | `mix2` | `0.07617494245` | `0.1168469859` | `0.09791362261` | `-0.0002129971385` | `0.0007628819308` | `0.0007628819308` | `-1` | `1.524605774e-11` |
| `232` | `mix3` | `0.0473621372` | `0.08484000605` | `0.04249169581` | `0.0001684857879` | `0.002045361892` | `0.002778436276` | `-1` | `3.821587872e-11` |
| `232` | `mix4` | `0.0547841671` | `0.09904944466` | `0.04601711648` | `-0.0004850129996` | `0.002045361892` | `0.008541891494` | `-1` | `5.091936662e-12` |
| `232` | `flip1` | `0.05306787386` | `0.1750494269` | `0.01497374273` | `-4.48680872e-05` | `0.002045361892` | `0.002778579769` | `0` | `1.761357388e-11` |
| `232` | `flip2` | `0.0494429078` | `0.08229712067` | `0.01497374273` | `6.191355655e-05` | `0.002045361892` | `0.002169333131` | `0` | `5.599026198e-11` |
| `232` | `high1` | `0.1767039297` | `0.2193721942` | `0.01497374273` | `0.00335797395` | `0.002045361892` | `0.02180516027` | `1` | `2.561180289e-10` |
| `232` | `high2` | `0.1703933657` | `0.2100772363` | `0.01497374273` | `0.003131840482` | `0.002045361892` | `0.01554127771` | `1` | `1.896683347e-10` |
| `232` | `base` | `0.392225045` | `0.3076469396` | `0.01497374273` | `0.007294797844` | `0.002045361892` | `0.08012910206` | `10` | `2.82120995e-13` |
| `240` | `conj` | `0.3194385301` | `0.2845502514` | `0.1684464772` | `-0.01043661545` | `0.002208163863` | `0.0351342205` | `-1` | `2.214825449e-17` |
| `240` | `base` | `0.3194385301` | `0.2845502514` | `0.1684464772` | `0.01043661545` | `0.01774008986` | `0.08012910206` | `8` | `2.82120995e-13` |

**Table 4 (Package 486 — Multi-Band Instantaneous Transfer Slices $`P`$ at $`\delta = 0.01, N = 131072`$ (Depletion, Transition, and All `10` Simultaneous Positive Entrances)).**
*Illustrates all `6` finite bands (`low` through `n256`) transferring negatively at `j = 209, 210` and positively at all `10` entrances `237, 238, 241, 242, 245, 246, 249, 250, 253, 254` while `tail` (`n >= 512`) remains negative on every one of those `10` entrances (`sum P` $`\le 1.111 \times 10^{-16}`$, `total` = exact $`(\lvert b\rvert^2)'`$). Notably, `eight` itself turns negative at `j = 253, 254` (`-0.001082531767`, `-0.002969936402`) even as the six bands drive positive net transfer.*

| $`j`$ | `eight` | `low` | `n16` | `n32` | `n64` | `n128` | `n256` | `tail` | `total` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `209` | `-0.025756943` | `-0.04394470426` | `-0.04679321217` | `-0.05775899544` | `-0.07712448037` | `-0.06261735094` | `-0.02070174996` | `-0.001195103125` | `-0.3358925393` |
| `210` | `-0.02776385929` | `-0.05288876333` | `-0.05664291905` | `-0.06904127424` | `-0.08534751169` | `-0.06211763865` | `-0.01769638627` | `-0.0007655820072` | `-0.3722639345` |
| `232` | `0.0003180661863` | `0.001692320807` | `0.001230544284` | `0.001773341877` | `0.001909606443` | `0.001058208905` | `-0.0001474511216` | `-0.0005398395371` | `0.007294797844` |
| `237` | `0.003671818683` | `0.005487200985` | `0.00698054083` | `0.00762761546` | `0.01031474409` | `0.01014172205` | `0.00389935505` | `-0.002612616036` | `0.04551038111` |
| `238` | `0.005508676282` | `0.01635396648` | `0.01427950977` | `0.01536447657` | `0.01945158988` | `0.01713657903` | `0.004622304656` | `-0.002835507233` | `0.08988159543` |
| `241` | `0.004452285338` | `0.01132057009` | `0.01147262349` | `0.01231838369` | `0.01711018092` | `0.02020065091` | `0.01271795244` | `-0.002011395963` | `0.08758125093` |
| `242` | `0.005922501262` | `0.02526817918` | `0.0205670736` | `0.02197377316` | `0.02884390776` | `0.0294620852` | `0.0119105493` | `-0.004166347626` | `0.1397817218` |
| `245` | `0.003647784056` | `0.01515036774` | `0.01343111376` | `0.01431181619` | `0.0200437482` | `0.02606806111` | `0.01951609175` | `-0.001792826213` | `0.1103761566` |
| `246` | `0.004299588495` | `0.02909623629` | `0.02202555852` | `0.02311412487` | `0.03116114775` | `0.0354226695` | `0.01657938716` | `-0.006634352425` | `0.1550643602` |
| `249` | `0.001627756129` | `0.01700890717` | `0.01310238502` | `0.0139692326` | `0.0196283144` | `0.02781576529` | `0.02346017342` | `-0.002298253136` | `0.1143142809` |
| `250` | `0.001101233735` | `0.02755029134` | `0.01880729889` | `0.01906741014` | `0.0266376836` | `0.03444513159` | `0.01773607501` | `-0.01044262151` | `0.1349025028` |
| `253` | `-0.001082531767` | `0.01721363934` | `0.01101900727` | `0.01191344845` | `0.01675486951` | `0.02617987958` | `0.02439659088` | `-0.003689560652` | `0.1027053426` |
| `254` | `-0.002969936402` | `0.02131029739` | `0.01187814965` | `0.01101114067` | `0.01671137586` | `0.02732093153` | `0.01530941351` | `-0.01547848804` | `0.08509288415` |

---

<a id="p487"></a>
## 3. Package 487: Absence of Autonomous Phase Reversal, Linearized Six-Band Error Growth, and Three-Contact Monotonicity Obstruction

### 3.1 Tier I — Exact Reversal Criteria, Symplectic Conservation, and Far-Tail Counterexample (Package 487 `MIRROR.md`, `SHIFT.md`, `THREE.md`, `REJECTED.md`)

In the Package `486` short-contact map $`z_{j+1} = U K z_j`$ ($`K z = e^{i\epsilon I} z`$, $`I = P\lvert z\rvert^2`$, $`U = U_{\pi/4}`$), define the global-phase- and exchange-invariant distance $`d(v, w) = \sqrt{2 - 2\max_{S \in \{1, P\}} \lvert\int v\, S w\rvert} \in [0, \sqrt{2}]`$ (no complex conjugate in the integral, testing alignment with $`S C w`$).

**Theorem 3.1 (Exact Reversal Centers, Continuous-Arc Lower Bounds, Symplectic Conservation, and Oscillatory Far-Tail Obstruction; `MIRROR.md`, `SHIFT.md`, `THREE.md`).**
1. *Exact reversal centers and continuous-arc / intra-kick lower bounds:* Since $`C K C = K^{-1}`$ and $`C U C = U^{-1}`$, exact reversal of the conjugate history holds at a contact iff $`K z_j = e^{i\beta} S C z_j`$ ($`d(K z_j, z_j) = 0`$) and at a free-arc midpoint iff $`z_{j+1} = e^{i\beta} S C K z_j`$ ($`d(z_{j+1}, K z_j) = 0`$). For arbitrary intermediate free rotation $`\theta`$ and any truncation $`M`$ with uniform grid size $`L`$,
```math
\left\lvert\int (U_\theta z)\,S(U_\theta z)\right\rvert \le 1 - \sum_{n\le M} \lvert a_n\rvert^2 + \max_{0\le k < L} \left\lvert\sum_{n\le M} a_n^2 e^{-2\pi i n k / L}\right\rvert + \frac{\pi^2}{2 L^2}\sum_{n\le M} n^2 \lvert a_n\rvert^2,
```
and across the idealized intra-kick path $`u(s) = e^{isI} z`$ ($`0 \le s \le \epsilon`$), $`d(u(s), u(s)) \ge d(u(\epsilon/2), u(\epsilon/2)) - \epsilon\|I z\|`$.
2. *First-contact invariance of spatial phases, symplectic area conservation, and far-tail non-contraction:* Any finite spatial phase perturbation $`z' = e^{i\lambda f(X)} z`$ ($`f`$ real) leaves $`I`$ unchanged, so $`K z' = e^{i\lambda f} K z`$ and the phase-minimized full distance is **strictly invariant** over the first contact. The real tangent differential
```math
D(UK)_z d = U e^{i\epsilon I}\bigl[d + 2i\epsilon z\,P\,\mathrm{Re}(\bar z d)\bigr]
```
preserves the symplectic form $`\mathrm{Im}\langle d_1, d_2\rangle`$ identically, forcing $`\|d_{\mathrm{out}}\|_\perp \|(id)_{\mathrm{out}}\|_\perp \ge 1`$ for unit orthogonal pairs ($`\langle z, d\rangle = 0`$) and ruling out uniform neighborhood contraction or conjugation. Moreover, for any fixed finite contact count $`J`$ and rapidly decaying smooth profile $`z`$ with unbounded support, multiplying a smooth far-tail spatial phase $`i z f_R`$ supported outside $`[-R, R]`$ by $`\cos(q_R X)`$ with sufficiently large $`q_R`$ shifts its free image away from $`[-R, R]`$ at every $`k \notin 4\mathbb{Z}`$, driving output-to-input horizontal norm ratios to `1` simultaneously at all slices $`1 \le k \le J`$ — proving that NO uniform strict spatial-phase contraction exists without support and frequency restrictions.
3. *Six-band modal-phase quadratic forms and convex monotonicity witness:* For initial modal-phase perturbations $`d = i\sum_{k=1}^6 x_k B_k z`$ across the six finite bands ($`p_k = \|B_k z\|^2`$, initial horizontal Gram matrix $`H = \mathrm{diag}(p) - p p^\top > 0`$ for $`p_k > 0`$ and $`\sum_k p_k < 1`$), orthogonalizing $`d`$ against $`z`$ yields full-profile Gram matrix $`F`$, tangent free-arc shift subtraction against horizontal $`-i\mathcal{N} z`$ yields $`F_{\mathrm{arc}}`$, and modal decomposition $`u_n + i v_n = \bar a_n d_n / \lvert a_n\rvert`$ on resolved nonzero modes with $`n \le 511`$ yields exact lower-bound amplitude matrix $`A_{\mathrm{amp}}`$ and phase matrix $`A_j`$ (with upper phase bound $`F - A_{\mathrm{amp}}`$). If a convex combination $`B = \sum_t c_t (A_{t+1} - A_t)`$ ($`c_t \ge 0, \sum c_t = 1`$) is strictly positive definite, then NO fixed nonzero 6-band perturbation can decrease its 512-mode phase error at every contact.

### 3.2 Tier II — Verified Numerical Certificates (Numerical Result 3.2; Tables 5–7)

**Numerical Result 3.2 (No Autonomous Reversal, Universal Six-Band Full-Profile Growth, and Three-Contact Phase-Monotonicity Obstruction; `TEST.md`, `THREE.md`, Tables 5–7).**
On matched grids `N = 98304, 131072` for $`\epsilon = 0.08, \delta = 0.01`$ (`j = 208..256`, global minimum at `j = 231` with weight `0.001951786906` vs. 8-step minimum `j = 232` with `0.002045361892`):
1. Across all `48` contacts `j = 208..255`, the two discretizations bound the reversal distances away from zero (`kick >= 1.033087085`, `free >= 0.9940884961`, `mid >= 1.033087084`, continuous intra-kick lower bound `floorK >= 0.8949542545`, continuous free-arc lower bound `floorU >= 0.4811476524`), whereas the prepared control $`z = G e^{-i\epsilon G^2/2}`$ satisfies exact reversal (`oracle` $`\le 1.491 \times 10^{-8}`$).
2. For ALL nonzero combinations of the six modal phase angles launched at `j = 224, 231, 232`, the linearized full-profile norm ratio at `j = 256` exceeds `1` (unsquared norm ratios `lo = 1.008654335`, `1.001002731`, `1.001004643`; `hi = 2.242336813`, `2.360244855`, `2.356924237`), remains strictly above `1` after subtracting free-arc time shift on output (`arcmin = 1.008631778`, `1.000985311`, `1.000990698`) or both ends (`shiftBoth = 1.008803579`, `1.000990956`, `1.000997863`), and grows strictly on the single step `241 -> 242` (minimum generalized eigenvalues of squared-norm increment relative to $`x^\top H x`$: `step >= 0.0003055054007`, `arcstep >= 0.0002027851814`).
3. For the 512-mode phase error (threshold-independent across `1e-5` and `1e-6`, `threshold = 0` exact), the `3`-contact witness $`B = [21(A_{244}-A_{243}) + (A_{252}-A_{251}) + 3(A_{256}-A_{255})]/25`$ is strictly positive definite for `j = 231, 232` (minimum squared-norm generalized eigenvalues `phase3 = 0.000238415813`, `0.0002464620532`; 6-step `cert = 0.0005802657129` for `j = 224`), proving that no 6-band angle error contracts monotonically at every contact. Simultaneously, modal phase error CAN shrink strongly over 24 contacts (unsquared norm ratios `phaseBest = 0.372784186` — conservative upper bound via $`F - A_{\mathrm{amp}}`$ — and `phaseWorst = 1.084278124` — conservative lower bound via $`A_{256}`$ — at `j = 232`): in the alternating `(+,-,+,-,+,-)` test, phase error falls from `0.9996527161` to `0.4980826703` (`upper = 0.557510148`) while amplitude error grows to `0.8930908649` and full error rises to `1.05281948` (`finite distance` $`\le 2.294 \times 10^{-7}`$, finite-kick $`G`$ weights `0.08011303712` and `0.08014502064` at `±0.001 rad`). By contrast, the spatial perturbation $`i z \sin X`$ contracts slightly in full norm (unsquared norm ratio `0.9869228345`, squared `0.9740166812`; conjugate `id` unsquared norm ratio `1.014346046`, squared `1.0288979003`), confirming that modal-band growth does not extend to arbitrary spatial perturbations.

**Table 5 (Package 487 — Linearized Six-Band Full-Profile Extremes, Single-Step Growth, and Monotonicity Witnesses at `j = 256` (`N = 131072`)).**
*Every nonzero 6-band phase tangent vector from `j = 224, 231, 232` amplifies in full distance (unsquared norm ratios `lo > 1.001`, `arcmin > 1.00098`, `shiftBoth > 1.00099`; `phaseBest` / `phaseWorst` are unsquared conservative upper/lower norm bounds via $`F - A_{\mathrm{amp}}`$ and $`A_{256}`$), grows strictly at `241 -> 242` (squared-norm increment eigenvalues `step`, `arcstep > 0`), and fails per-contact phase monotonicity (squared-norm increment eigenvalues `cert > 2.38e-4`, `phase3 > 0` for `231, 232`). Audit maxima (`packet_487/raw/data.json`, `N = 98304, 131072`): `edge` $`\le 2.580 \times 10^{-11}`$, `oracle` $`\le 1.491 \times 10^{-8}`$, `tangent edges` $`\le 2.102 \times 10^{-8}`$, `metric` $`\le 2.687 \times 10^{-13}`$, `local` $`\le 4.275 \times 10^{-14}`$, `symplectic` $`\le 3.129 \times 10^{-13}`$, `threshold` `0` (exact), `directions` $`\le 2.221 \times 10^{-16}`$, `grid weights` $`\le 1.628 \times 10^{-13}`$, `grid matrices` $`\le 8.704 \times 10^{-8}`$, `grid ratios` $`\le 2.869 \times 10^{-8}`$, `grid certificate` $`\le 7.224 \times 10^{-9}`$, `grid shift norm` $`\le 4.372 \times 10^{-8}`$.*

| Start $`j`$ | `lo` | `hi` | `arcmin` | `arcmax` | `shiftBoth` | `step` | `arcstep` | `phase3` | `cert` | `phaseBest` | `phaseWorst` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `224` | `1.008654335` | `2.242336813` | `1.008631778` | `1.672802035` | `1.008803579` | `0.0007913980468` | `0.0007390307533` | `-0.0003961193176` | `0.0005802657129` | `0.4209589023` | `1.147628907` |
| `231` | `1.001002731` | `2.360244855` | `1.000985311` | `1.67161454` | `1.000990956` | `0.0003089583892` | `0.0002027851814` | `0.000238415813` | `0.000238415813` | `0.3720300089` | `1.085567477` |
| `232` | `1.001004643` | `2.356924237` | `1.000990698` | `1.668299028` | `1.000997863` | `0.0003055054008` | `0.0002037569467` | `0.0002464620532` | `0.0002464620532` | `0.372784186` | `1.084278124` |

**Table 6 (Package 487 — Alternating-Sign Six-Band Error Evolution from `j = 232` to `j = 256` (`N = 131072`, Representative & Witness Contacts)).**
*Demonstrates conversion of phase error (`0.99965 -> 0.49808`, `upper <= 0.55751`) into modal amplitude error (`0 -> 0.89309`) while full profile distance grows to `1.05282` (`arc = 1.02736`), with visible single-step phase increases at `243 -> 244`, `247 -> 248`, and `251 -> 252`. Finite releases at `±0.001 rad` (`plus`, `minus`) match the tangent prediction (`perturbed edges` $`\le 2.602 \times 10^{-11}`$, `finite distance` $`\le 2.294 \times 10^{-7}`$, `finite weight` $`\le 4.189 \times 10^{-8}`$, `grid release` $`\le 1.996 \times 10^{-12}`$). Note that `weightDiff` at `j = 256` (`-0.0178138047`) leaves $`G`$ weight within `±0.0016%` of `8.0129%` at `0.001 rad`.*

| $`j`$ | `full` | `arc` | `phase` | `upper` | `amp` | `angleShift` | `weightDiff` | `plus` | `minus` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `232` | `1` | `0.9939186424` | `0.9996527161` | `1` | `3.451903202e-15` | `0.9388266563` | `-4.100079094e-18` | `0.999999958` | `0.999999958` |
| `233` | `0.999755089` | `0.9935675381` | `0.9988826039` | `0.9992537431` | `0.03165746094` | `0.9379365067` | `0.0004717245422` | `0.9997557577` | `0.9997543351` |
| `236` | `1.001563776` | `0.9930770082` | `0.9775416178` | `0.9790733844` | `0.2110575857` | `0.9144637499` | `-0.0001949632009` | `1.00156137` | `1.00156609` |
| `240` | `1.006406325` | `0.9950125705` | `0.9117671052` | `0.917981048` | `0.4125099841` | `0.8463680233` | `0.0007351467817` | `1.006388333` | `1.006424261` |
| `241` | `1.005850128` | `0.9943751094` | `0.9060106879` | `0.9125600563` | `0.4230468337` | `0.8402672749` | `0.00128861114` | `1.005833398` | `1.005866798` |
| `242` | `1.007486889` | `0.9955727299` | `0.8726009648` | `0.8809177582` | `0.4888903102` | `0.8059590116` | `0.001912684486` | `1.007465443` | `1.007508301` |
| `243` | `1.013499101` | `0.9987903844` | `0.8096528746` | `0.8238436698` | `0.5903067294` | `0.7416757879` | `0.001309277455` | `1.013451154` | `1.013547075` |
| `244` | `1.014192319` | `0.9994767013` | `0.810090656` | `0.8242963704` | `0.590865089` | `0.7422092353` | `0.0008478395315` | `1.014145012` | `1.014239651` |
| `247` | `1.023910457` | `1.005619165` | `0.7109537887` | `0.7360021094` | `0.7118240783` | `0.6427280858` | `-0.0009779931125` | `1.023819872` | `1.024001195` |
| `248` | `1.024636145` | `1.006331277` | `0.7119275481` | `0.7369745842` | `0.7118621302` | `0.643749318` | `-0.001723573504` | `1.02454604` | `1.024726401` |
| `251` | `1.036867531` | `1.01493323` | `0.639913165` | `0.6773441596` | `0.7850472376` | `0.5751175447` | `-0.006989317182` | `1.036721955` | `1.037013423` |
| `252` | `1.037551976` | `1.015589134` | `0.6408269126` | `0.6782546622` | `0.7851654068` | `0.5759200516` | `-0.008029651465` | `1.037406597` | `1.037697668` |
| `255` | `1.052215403` | `1.026806836` | `0.4982995112` | `0.5576152822` | `0.8923129784` | `0.4252263068` | `-0.01656763217` | `1.052003929` | `1.052427388` |
| `256` | `1.05281948` | `1.027355112` | `0.4980826703` | `0.557510148` | `0.8930908649` | `0.4244790088` | `-0.0178138047` | `1.052607957` | `1.053031511` |

**Table 7 (Package 487 — Time-Reversal Obstruction Bounds Across `j = 208..255` (`N = 131072`, Representative & Global-Minimum Slices)).**
*Rounded grid minima over all `48` contacts `208..255`: `kick = 1.033087085` (`j = 209`), `free = 0.9940884962` (`j = 208`), `mid = 1.033087085` (`j = 209`), intra-kick `floorK = 0.8949542546` (`j = 209`), continuous free-arc `floorU = 0.4811476525` (`j = 255`), ruling out exact or near-exact autonomous phase reversal across the entire rebound window (`grid mirrors` $`\le 2.052 \times 10^{-9}`$, `oracle` $`\le 1.491 \times 10^{-8}`$, `covered` = weight inside $`n \le 511`$).*

| $`j`$ | `kick` | `free` | `mid` | `floorK` | `floorU` | `cost` | `covered` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `208` | `1.036248818` | `0.9940884962` | `1.036248818` | `0.9643447605` | `0.5961662823` | `6.416188417e-05` | `0.9857114365` |
| `209` | `1.033087085` | `1.099983817` | `1.033087085` | `0.8949542546` | `0.669115228` | `7.093739168e-05` | `0.9817568524` |
| `216` | `1.143091914` | `1.062010077` | `1.143091914` | `1.079489102` | `0.6232428392` | `0.0001007528666` | `0.9626445867` |
| `224` | `1.255401704` | `1.116247743` | `1.255401704` | `1.202344865` | `0.5993204073` | `0.0001418899909` | `0.916159326` |
| `231` | `1.108543326` | `1.16410496` | `1.108543326` | `1.10250094` | `0.5879002381` | `0.0001746930801` | `0.8408458269` |
| `232` | `1.391444516` | `1.176030261` | `1.391444516` | `1.349695239` | `0.5683601849` | `0.0001761271846` | `0.8380559492` |
| `234` | `1.410400454` | `1.193249656` | `1.410400454` | `1.203472714` | `0.5798208649` | `0.000185238241` | `0.7896449591` |
| `236` | `1.363563038` | `1.208474184` | `1.363563038` | `1.32713611` | `0.565264003` | `0.0001863727495` | `0.7869023426` |
| `240` | `1.289783813` | `1.239797287` | `1.289783813` | `1.258043139` | `0.570175617` | `0.000190212159` | `0.7293002578` |
| `244` | `1.225293862` | `1.267361632` | `1.225293862` | `1.197249148` | `0.5774878837` | `0.0001870536135` | `0.667622309` |
| `248` | `1.181555834` | `1.289331645` | `1.181555831` | `1.155906688` | `0.563284829` | `0.000177145091` | `0.6048953487` |
| `252` | `1.167732898` | `1.305159882` | `1.167732895` | `1.143040411` | `0.514957358` | `0.0001615827921` | `0.5443838523` |
| `254` | `1.176900214` | `1.310368516` | `1.176900214` | `0.9453795058` | `0.4832044447` | `0.0001416419739` | `0.4903349167` |
| `255` | `1.333707476` | `1.221065014` | `1.333707476` | `1.326995445` | `0.4811476525` | `0.0001416593337` | `0.4902895585` |

---

<a id="p488"></a>
## 4. Package 488: Inverse-Graph Thin-Tube Asymptotics and Distinct Colour-Fibre Return Orders

### 4.1 Tier I — Inverse-Graph Variational Lifting and Colour-Fibre Return Theorems (Package 488 `GRAPH.md`, `WAVES.md`, `BOUND.md`, `SPACE.md`, `REJECTED.md`)

To examine genuine 3+1D thin concentrations of $`\mathcal{L}_0 = 1 - \sqrt{D}`$ without freezing an axis or prescribing an external frame, parametrize the 4D graph of $`N`$ inside $`\mathbb{R}^{1,3} \times S^2`$ (product metric $`\eta \oplus \sigma`$) over a closed spatial loop $`s \bmod L`$ and target colour $`a \in S^2`$ as $`(t, s, a) \mapsto (t, X(t, s, a), a)`$, fixing $`L = 2\pi\ell`$ and a finite time horizon BEFORE sending tube thickness $`r \downarrow 0`$.

**Theorem 4.1 (Inverse-Graph Variational Equation and Local Finite-Thickness Exact Lifting; `GRAPH.md`).**
1. *Free string limit and first-order colour-fibre PDE:* The volume action of the 4D graph vanishes in first variation iff its mean curvature vector vanishes in both normal directions. At $`r = 0`$ ($`X = Y(t,s)`$ independent of $`a`$), the induced metric splits as $`\gamma \oplus \sigma`$, so $`Y`$ is a free timelike minimal worldsheet ($`Y_{tt} = Y_{ss}`$, $`Y_s \cdot Y_t = 0`$, $`\lvert Y_s\rvert^2 + \lvert Y_t\rvert^2 = 1`$, $`\gamma = \lvert Y_s\rvert^2(-dt^2 + ds^2)`$). Any first-order normal variation $`Z(t, s, a)`$ along $`Y`$ obeys
```math
(\mathcal{J}_\gamma + \Delta_\sigma) Z = 0,
```
where $`\mathcal{J}_\gamma`$ is the linearized string mean-curvature operator and $`\Delta_\sigma`$ is the unit-sphere Laplacian. In stereographic coordinates $`y = (y^1, y^2)`$ on a colour disk (where $`\Delta_\sigma y^i = 0`$), any pair of linearized string variations $`W_1, W_2`$ satisfying the string constraints generates exact solutions $`(0, W_i) y^i`$ represented transversely by $`M_i = \Pi W_i`$ ($`\Pi = I - Y_s Y_s^\top / \lvert Y_s\rvert^2`$).
2. *Local exact $`\mathcal{L}_0`$ solution at $`r > 0`$:* If $`Y`$ is smooth, uniformly embedded on spatial slices with $`\lvert Y_s\rvert \ge c > 0`$, and satisfies uniform transversality
```math
\det(Y_s, W_1, W_2) \neq 0
```
throughout a fixed finite horizon $`[0, T_0]`$, then smooth extension of $`y`$ on $`S^2`$ and high-order hyperbolic energy estimates on compact $`S^1 \times S^2`$ yield exact graph-immersion solutions $`X_r = Y + r M(t,s) y + O_{C^2}(r^2)`$ for all sufficiently small $`r > 0`$. Since causal graph speed along $`S^2`$ is $`\le 1`$, inside every colour disk separated from the cutoff boundary by more than $`T_0`$ in spherical distance, $`X_r(t, \cdot, \cdot)`$ is a diffeomorphism onto an open spatial tube whose inverse is an **exact local smooth solution** of unmodified $`\mathcal{L}_0`$ with $`D > 0`$.

**Theorem 4.2 (Non-Planar Periodic String with Distinct Colour-Fibre Return Orders at Equal Absolute Linking; `WAVES.md`, `BOUND.md`, `SPACE.md`).**
For $`0 < 2d < 2c < b`$, $`b + c < 1`$, set $`L = 2\pi\ell`$, $`e(\varphi,z) = (\sqrt{1-z^2}\cos\varphi,\sqrt{1-z^2}\sin\varphi,z)`$ and define zero-mean unit-sphere tangent curves $`p(u) = e(\varphi, c + b\cos 3\varphi)`$ ($`u = \varphi - 2c\sin(3\varphi)/(3b)`$) and $`w(x) = e(\psi, d + b\cos 3\psi)`$ ($`x = \psi - 2d\sin(3\psi)/(3b)`$), with zero-mean periodic antiderivatives $`A, B`$, and set $`Y = \frac{\ell}{2}[A(u) - B(nv)/n]`$ ($`u = (s+t)/\ell, v = (s-t)/\ell`$, $`T = \pi\ell/n`$, satisfying $`Y(t+T, s-T) = Y(t, s)`$). With $`w = w(nv)`$ in the frame $`E = (e_1, e_2)`$ ($`e_1 = (-\sin\psi, \cos\psi, 0)`$, $`e_2 = w \times e_1`$) and integer $`m \in (n/2, 3n/2)`$, take the zero-mean periodic primitive $`q`$ (the frequencies of $`w^\prime(nv)^\top E`$ are multiples of $`3n`$). With the prime on $`w`$ denoting its single-argument derivative, $`w(nv)^\top W^\prime(v)=0`$ follows from $`(w(nv)^\top E)^\prime=0`$ and the following construction:
```math
W(v) = E R(mv) + w\,q(v), \qquad q'(v) = n\,w'(nv)^\top E R(mv), \qquad W(v - 2\pi/n) = W(v) R(-2\pi m/n).
```
1. *Uniform non-degeneracy, embeddedness, and return order:* At $`b = 1/4000, c = b/4, d = b^2, n = 101, m \in \{101, 99\}`$, exact rational bounds certify $`2\det(Y_s, W_1, W_2) < -0.18 b`$ across the entire independent-argument torus and strict embeddedness ($`101^2/1200 > 9/4`$). For any fixed pass count $`K`$ with $`KT`$ below the spherical cutoff gap and sufficiently small $`r > 0`$,
```math
X_r(kT, s - kT, y) = X_r\bigl(0, s, R(-2\pi km/n) y\bigr) + O_{C^1}(r^2) \qquad (0 \le k \le K),
```
and leading energy/momentum densities obey $`e\,d^3x = (1 + O(r))\,ds\,d\Omega`$, $`p\,d^3x = (Y_t + O(r))\,ds\,d\Omega`$. Thus after **1** cycle $`T`$ the spatial cross-section returns up to $`O(r^2)`$ in position and the magnified profile and density up to $`O(r)`$, whereas for $`km \not\equiv 0 \pmod n`$ each fixed nonzero colour fibre $`y`$ fails to return even modulo arbitrary arc reparametrization, with Hausdorff separation $`\ge 2r\,\inf_s \sigma_{\min}(M(0,s))\,\lvert y\rvert\,\lvert\sin(\pi km/n)\rvert - O(r^2)`$, with first-order closure on this observation grid after $`n/\gcd(n,m)`$ cycles.
2. *Exact linking index and global Cauchy data:* Continuous frame homotopy gives the exact linking number
```math
h = \mathrm{lk}\bigl(X_r(0, \cdot, 0), X_r(0, \cdot, y)\bigr) = n - 1 - m.
```
At leading order within the protected interval, on the SAME limiting non-planar string ($`n = 101`$), `m = 101` gives $`h = -1`$, rotation `0`, and `1`-cycle fibre return, while `m = 99` gives $`h = +1`$, rotation $`4\pi/101`$, and `101`-cycle fibre return. Extending the linear tube radially to the opposite vacuum pole with $`N_t = -d_x N\,X_t`$ yields smooth compactly supported global Cauchy data with $`D > 0`$, Hopf index $`H = h`$, and finite total initial energy $`\to 4\pi L`$ as $`r \downarrow 0`$ (without proving uniform global exterior smoothness up to $`KT`$).

### 4.2 Tier II — Verified Numerical Certificates (Tables 8–10)

*Preserved diagnostic and bug-fix record (`packet_488/TEST.md`):* An initial spectral transfer of $`q'`$ inverted the full frequency grid including the zero denominator on the forbidden harmonic `1` at `m = n`; restricting inversion to the allowed `3n`-periodic harmonics resolved it. A subsequent independent spectral-derivative check caught a sign error on the cross-product column (`linear` residual `~2` even though the turn test still passed); correcting the code sign (analytical formula unchanged) reduced `linear` below `1.73e-11`, while preserving negative controls `removed` (`~1.0005`, omitting $`q`$) and `wrong` (`~2.001`, wrong sign).

**Table 8 (Package 488 — Non-Planar String Wave Checks, Frame Enclosures, and Uniform Determinant Margin (`b = 1/4000, n = 101`)).**
*Confirms zero-mean tangents (`mean` $`\le 1.862 \times 10^{-16}`$), unit-norm wave identities (`wave` $`\le 7.462 \times 10^{-16}`$), cross-product relation (`cross` $`\le 8.309 \times 10^{-16}`$), analytical bounds `F < 5`, `H < 7`, and uniform determinant margin `-2 det / b` exceeding `0.249` everywhere above the exact rational continuum lower bound `0.18` (`grid` $`\le 6.200 \times 10^{-4}`$, `packet_488/raw/data.json`).*

| Grid $`k`$ | $`m`$ | `mean` | `wave` | $`F`$ | $`H`$ | `margin` | `equal` | `cross` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `192` | `101` | `4.741577501e-17` | `7.461335322e-16` | `2.999999042` | `0.8751678692` | `0.2497031804` | `0.2497031804` | `8.308148362e-16` |
| `192` | `99` | `4.741577501e-17` | `7.461335322e-16` | `2.999999042` | `0.875825351` | `0.2547485939` | `0.2547485939` | `7.452772611e-16` |
| `384` | `101` | `1.861936531e-16` | `7.461335322e-16` | `2.999999042` | `0.8751678692` | `0.2491369396` | `0.2497031804` | `8.308148362e-16` |
| `384` | `99` | `1.861936531e-16` | `7.461335322e-16` | `2.999999042` | `0.875825351` | `0.2541286217` | `0.2547485939` | `7.452772611e-16` |

**Table 9 (Package 488 — Winding Numbers, Linking Index $`h = 100 - m`$, and Constraint Negative Controls).**
*Exact integer winding `yaw = 100` (`yaw` `0` (exact)), `twist = m` (`twist` $`\le 1.422 \times 10^{-14}`$), `link = -1, +1` (`link` $`\le 1.422 \times 10^{-14}`$, `offset` $`\le 4.241 \times 10^{-16}`$), linearized string constraint `linear` $`\le 1.727 \times 10^{-11}`$, contrasted with negative controls omitting $`q`$ (`removed = 1.000500219`) and reversing sign (`wrong = 2.001000438`).*

| Grid $`k`$ | $`m`$ | `yaw` | `offset` | `twist` | `link` | `maxStep` | `linear` | `removed` | `wrong` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `192` | `101` | `100` | `4.240739575e-16` | `101` | `-1` | `3.133935347` | `7.740281005e-12` | `1.000500219` | `2.001000438` |
| `192` | `99` | `100` | `4.240739575e-16` | `99` | `1` | `3.133935347` | `7.683170371e-12` | `1.000500219` | `2.001000438` |
| `384` | `101` | `100` | `2.120369788e-16` | `101` | `-1` | `3.126211464` | `1.365002623e-11` | `1.000500219` | `2.001000438` |
| `384` | `99` | `100` | `2.120369788e-16` | `99` | `1` | `3.126211464` | `1.726063707e-11` | `1.000500219` | `2.001000438` |

**Table 10 (Package 488 — Cross-Section Return, Second-Moment Return, and Individual Fibre Separation vs. `101`-Cycle Closure).**
*For `m = 101`, individual fibres return in 1 cycle (`immediate` $`\le 9.436 \times 10^{-14}`$, column `high`). For `m = 99`, cross-section rotation by $`4\pi/101`$ (`turn` $`\le 1.342 \times 10^{-13}`$, wrong-sign control `opposite = 0.2532736789`) and disk second-moment matrix (`moment` $`\le 1.194 \times 10^{-13}`$) return in 1 cycle, yet individual fibres displace by `0.004049909522` to `0.1776276088` in thickness units and close after `101` cycles (`closed` $`\le 1.393 \times 10^{-13}`$).*

| Grid $`k`$ | $`m`$ | `turn` | `moment` | `closed` | `low` | `high` | `opposite` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `192` | `101` | `9.239364916e-14` | `8.906764215e-14` | `1.256217352e-13` | `0` | `9.435349434e-14` | `9.190369819e-14` |
| `192` | `99` | `1.340316746e-13` | `9.096889908e-14` | `1.205702205e-13` | `0.004049909522` | `0.1773216431` | `0.2532736789` |
| `384` | `101` | `9.239364916e-14` | `1.169619956e-13` | `1.256217352e-13` | `0` | `9.435349434e-14` | `9.190369819e-14` |
| `384` | `99` | `1.34142697e-13` | `1.193489751e-13` | `1.392774784e-13` | `0.004049909522` | `0.1776276088` | `0.2532736789` |

---

<a id="p489"></a>
## 5. Package 489: Logarithmic Far-Field Transmission and Pointwise Zero-Momentum Directional Interference on a Moving Degree-One Column

### 5.1 Tier I — Spectral Filter Asymptotics, Energy Spreading, and Directional Two-Ring Theorems (Package 489 `INPUT.md`, `FRONT.md`, `WORK.md`, `MOVE.md`, `SIDE.md`, `REJECTED.md`)

On the exact static degree-one column $`m`$ in cylindrical coordinates $`(r, \varphi, z)`$ with $`f_0 = 2\arctan(r/R)`$, $`\psi_0 = \varphi`$, $`S = \sin f_0`$, $`d = 1 + (S/r)^2`$, $`R > 0`$ (energy $`4\pi`$ per unit length), define the equatorial readout $`a + i b = \log\bigl[\frac{R}{r} e^{-i\varphi} \frac{N_1 + i N_2}{1 + N_3}\bigr]`$ and compactly supported velocity data $`N = m`$, $`\Pi = \epsilon g(z) S(r)(h_1 e_f + h_2 e_\psi)`$ ($`g \in C_c^\infty(-Z, Z)`$, $`h_1, h_2`$ smooth on fixed annuli $`0 < r_- < r < r_+`$).

**Theorem 5.1 (Identical Radial–Azimuthal Tangent PDE, Universal Logarithmic Transmission Law, and Front Energy Spreading; `INPUT.md`, `FRONT.md`, `WORK.md`).**
1. *Exact decoupled tangent PDE:* Setting $`Y = \partial_\epsilon(a, b)\rvert_0`$, $`w(r) = r S^2 = 4R^2 r^3 / (R^2 + r^2)^2`$, $`p = w/d`$, and non-negative self-adjoint $`A = -w^{-1}\partial_r p \partial_r`$ on $`L^2(w\,dr)`$ (with zero $`L^2`$ kernel since $`V(B) = \int_0^B w\,dr = 2R^2[\log(1+B^2/R^2) + R^2/(R^2+B^2) - 1] \to \infty`$), both radial-scale variation $`a`$ and azimuthal twist $`b`$ obey the identical equation
```math
Y_{tt} - Y_{zz} + A Y = 0, \qquad Y(0) = 0, \qquad Y_t(0) = g(z) h(r),
```
ruling out finite-energy strictly one-way translation-invariant modes $`Y(t-z, r)`$ yet admitting exact spectral solution $`Y = K(A) h`$ via $`K(\lambda) = \frac{1}{2}\int_{z-t}^{z+t} g(y) J_0(\sqrt{\lambda[t^2-(z-y)^2]})\,dy`$.
2. *Universal logarithmic far-field law and $`M = 0`$ cancellation:* Let $`M = \int_0^\infty w h\,dr`$, $`F(u) = \int_{-u}^\infty g(y)\,dy`$, $`C = M/(4R^2)`$, and $`\ell = \log(L/R)`$. At $`z = L, t = L + u`$, uniformly on compact $`u`$-intervals and every bounded radius $`r \ge 0`$ (including the axis slope),
```math
\ell (Y, Y_t, Y_z) \longrightarrow C\,\bigl(F(u),\, g(-u),\, -g(-u)\bigr).
```
If $`M = 0`$, then $`h = A f`$ for compactly supported smooth $`f`$, forcing $`O(L^{-1})`$ decay on every bounded radius (and $`O(L^{-j})`$ for $`h = A^j f`$).
3. *Expanding-disk quadratic energy and conserved-charge distribution:* For $`B_\gamma = R(L/R)^{\gamma/2}`$ ($`0 \le \gamma \le 1`$), quadratic excess energy $`W_2`$, axial momentum $`P_{z,2}`$, and linear third-axis internal charge $`Q_{3,1} = 2\pi\int w\,\partial_t Y_2\,dr`$ obey
```math
\ell W_2([0, B_\gamma]),\ \ell P_{z,2}([0, B_\gamma]) \longrightarrow \gamma\,\frac{\pi \lvert M\rvert^2}{4R^2}\,g(-u)^2, \qquad Q_{3,1}([0, B_\gamma]) \longrightarrow \gamma\,\pi M_2 g(-u),
```
with exact full-section charge $`Q_{3,1} = \pi M_2 g(-u)`$ (for $`M_2 g(-u)\ne 0`$, asymptotically half of both front energy and charge lies inside $`R(L/R)^{1/4}`$, while almost all conserved total quadratic energy $`\pi\|h\|^2\int g^2`$ remains outside fixed-length front windows).

**Theorem 5.2 (Pointwise Zero-Momentum Two-Ring Directional Interference, Moving Column Boost, and Curved-Ring Obstruction; `SIDE.md`, `MOVE.md`).**
1. *Pointwise zero-momentum directional selection:* On two disjoint radial bumps $`H, J`$ with equal $`w`$-mass $`m_* > 0`$ and smooth compact $`G(z)`$, launch $`\sigma = \pm 1`$ data
```math
f = f_0, \qquad \psi = \varphi + \epsilon G(z) H(r), \qquad \Pi = \sigma\epsilon G'(z) J(r)\,(e_3 \times N).
```
Both signs share the EXACT same initial map, pointwise energy density, spatial stresses, zero total charges/momenta, and **pointwise zero initial axial momentum** ($`-\Pi \cdot N_z \equiv 0`$ on the rest-frame initial slice $`t = 0`$). Yet at $`z = \eta L, t = L + u`$ ($`\eta = \pm 1`$),
```math
\ell Y_b(R) \longrightarrow \frac{m_*}{4R^2}(1 - \eta\sigma)\,G(-\eta u), \qquad \ell W_2 \longrightarrow \frac{\pi m_*^2}{R^2}\,G'(-\eta u)^2 \quad (\eta = -\sigma), \qquad \ell(P_{z,2} - \eta W_2) \to 0,
```
while the dark side ($`\eta = \sigma`$) cancels to $`Y_b = O(L^{-1})`$ and total front energy $`W_2 = O(L^{-2})`$, with constructive doubling (`interference -> 2`) relative to the sum of the two solo rings.
2. *Nonlinear finite-$`L`$ lift, transverse boost, and curved-ring obstruction:* By high-order energy estimates on $`\mathcal{L}_0`$, for any **fixed** large $`L`$ the directional distinction persists in exact full-PDE solutions for all sufficiently small $`\epsilon > 0`$ (e.g. diagonal scaling $`\epsilon \sim \exp[-(L/R)^2]`$), and Lorentz boosts $`t = \Gamma(T - VX), x = \Gamma(X - VT)`$ transfer the construction to a transversely moving column with compact $`L`$-independent initial support (note that pointwise $`-\Pi \cdot N_z \equiv 0`$ holds on the rest-frame slice $`t = 0`$ and is not generally preserved pointwise on the boosted laboratory slice $`T = 0`$, whereas integrated conserved-current differences transfer cleanly by divergence). Whereas periodic $`z`$-identification produces a clean image sum $`C[G(u)-G(-u)]`$, embedding the column as a physical ring of radius $`K`$ introduces an immediate normal curvature acceleration $`-m_x/(K H d)`$ into $`g^{\mu\nu}\nabla_\mu m_\nu`$, obstructing naive image-sum recurrence.

### 5.2 Tier II — Verified Numerical Certificates (Tables 11–14)

**Table 11 (Package 489 — Two-Velocity Annulus Logarithmic Transmission & Opposed-Ring Cancellation Across $`L = 10^2 \dots 10^{17}`$ (`raw/data.json`)).**
*With $`R = 1, u = 1/4, M = 4`$ (matched) vs. $`M = 0`$ (opposed) at identical initial energy (`costDiff = 0` exact), `scaled` converges cleanly to `1` (`0.9979947611` at $`L = 10^{17}`$), `speed` $`P_{z,2}/W_2 \to 1`$, `shareW` approaches `0.5` (`0.5002636161`), `shareQ` approaches `0.5` (`0.5191323592`), and `opposed` drops by 15 orders of magnitude to roundoff (`3.799650153e-17`). Audit maxima (`packet_489/raw/data.json` + `raw/pair.json` + `cross()`): `grid` $`\le 2.425 \times 10^{-4}`$, `outer` $`\le 2.943 \times 10^{-14}`$, `constant` $`\le 3.513 \times 10^{-14}`$, `costDiff` `0` (exact), `moment` $`\le 1.291 \times 10^{-13}`$, `zero` $`\le 6.351 \times 10^{-14}`$, `ratio` `0` (exact), `scaling` `0` (exact), `direct K` $`\le 7.661 \times 10^{-15}`$, `direct first` $`\le 9.343 \times 10^{-13}`$, `direct second` $`\le 3.601 \times 10^{-10}`$.*

| $`L`$ | $`k`$ | `nq` | `pad` | $`n`$ | `read` | `opposed` | `scaled` | `scaledW` | `speed` | `shareW` | `shareQ` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `100` | `16` | `192` | `4` | `71` | `0.1142810148` | `-0.002675857232` | `0.6871184885` | `2.475724849` | `0.9984792654` | `0.402181416` | `0.5673913107` |
| `100` | `32` | `384` | `4` | `141` | `0.1142830838` | `-0.002676736087` | `0.6871309285` | `2.475484306` | `0.9984792599` | `0.4022122996` | `0.5673849303` |
| `100` | `32` | `384` | `7` | `159` | `0.1142830838` | `-0.002676736087` | `0.6871309285` | `2.475484306` | `0.9984792599` | `0.4022122996` | `0.5673849303` |
| `100000` | `16` | `192` | `4` | `126` | `0.06345508649` | `-3.35945336e-07` | `0.9538146646` | `1.52638979` | `0.999999386` | `0.4834471771` | `0.552515344` |
| `100000` | `32` | `384` | `4` | `251` | `0.06345571754` | `-3.224824825e-07` | `0.9538241501` | `1.526390447` | `0.9999993859` | `0.4834628461` | `0.5525244239` |
| `100000` | `32` | `384` | `7` | `269` | `0.06345571754` | `-3.224824825e-07` | `0.9538241501` | `1.526390447` | `0.9999993859` | `0.4834628461` | `0.5525244239` |
| `1000000000` | `16` | `192` | `4` | `200` | `0.03653552504` | `-8.046508728e-12` | `0.9885198916` | `1.270050672` | `1` | `0.4974704806` | `0.534247322` |
| `1000000000` | `32` | `384` | `4` | `399` | `0.03653555899` | `-8.16376521e-12` | `0.9885208101` | `1.270055004` | `1` | `0.4974791199` | `0.5342528719` |
| `1000000000` | `32` | `384` | `7` | `417` | `0.03653555899` | `-8.16375871e-12` | `0.9885208101` | `1.270055004` | `1` | `0.4974791199` | `0.5342528719` |
| `1e+13` | `16` | `192` | `4` | `273` | `0.02547474059` | `-3.987701072e-16` | `0.9955903379` | `1.180535378` | `1` | `0.4996818399` | `0.5246326088` |
| `1e+13` | `32` | `384` | `4` | `546` | `0.02547478537` | `-3.114361411e-16` | `0.9955920878` | `1.180537258` | `1` | `0.4996862068` | `0.5246353191` |
| `1e+13` | `32` | `384` | `7` | `564` | `0.02547478537` | `-3.137619656e-16` | `0.9955920878` | `1.180537258` | `1` | `0.4996862068` | `0.5246353191` |
| `1e+17` | `16` | `192` | `4` | `347` | `0.01952771084` | `-2.905000988e-17` | `0.9979937176` | `1.135438215` | `1` | `0.5002685323` | `0.5191347093` |
| `1e+17` | `32` | `384` | `4` | `693` | `0.01952773125` | `3.330061535e-17` | `0.9979947611` | `1.135439093` | `1` | `0.5002636161` | `0.5191323592` |
| `1e+17` | `32` | `384` | `7` | `711` | `0.01952773125` | `3.799650153e-17` | `0.9979947611` | `1.135439093` | `1` | `0.5002636161` | `0.5191323592` |

**Table 12 (Package 489 — Radial Boundary Padding Control and Finite-Box Constant-Mode Artifact Comparison (`raw/data.json`)).**
*Expanding the outer boundary from `pad = 4` to `pad = 7` leaves the true readout `read` invariant to `outer` $`\le 2.943 \times 10^{-14}`$, whereas retaining only the finite-box constant mode (`onlyZero`) shifts strongly (`0.1191717112 -> 0.1014273702` at `L = 100`), proving the signal is not a finite-domain zero-mode artifact (`fullQ` $`\le 6.751 \times 10^{-14}`$, `cancelQ` $`\le 6.980 \times 10^{-15}`$). Note `aperture` $`> 2`$ everywhere.*

| $`L`$ | $`k`$ | `pad` | `aperture` | `onlyZero` | `read` | `fullQ` | `cancelQ` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `100` | `16` | `4` | `2.247347251` | `0.1180249765` | `0.1142810148` | `1` | `4.512950858e-15` |
| `100` | `32` | `4` | `2.178183997` | `0.1191717112` | `0.1142830838` | `1` | `1.946817651e-15` |
| `100` | `32` | `7` | `3.823216344` | `0.1014273702` | `0.1142830838` | `1` | `2.099542302e-15` |
| `100000` | `16` | `4` | `2.614995835` | `0.05731406463` | `0.06345508649` | `1` | `5.034447136e-15` |
| `100000` | `32` | `4` | `2.534540848` | `0.05758337297` | `0.06345571754` | `1` | `-6.384631601e-15` |
| `100000` | `32` | `7` | `4.44825818` | `0.05309284656` | `0.06345571754` | `1` | `-6.9790295e-15` |
| `1000000000` | `16` | `4` | `2.683211872` | `0.03387009412` | `0.03653552504` | `1` | `4.955433123e-15` |
| `1000000000` | `32` | `4` | `2.600658122` | `0.03396396408` | `0.03653555899` | `1` | `-6.103632183e-15` |
| `1000000000` | `32` | `7` | `4.564297148` | `0.03235013034` | `0.03653555899` | `1` | `-6.746275269e-15` |
| `1e+13` | `16` | `4` | `2.571279793` | `0.02413231173` | `0.02547474059` | `1` | `5.184405163e-15` |
| `1e+13` | `32` | `4` | `2.571279793` | `0.02413231173` | `0.02547478537` | `1` | `-6.251355499e-15` |
| `1e+13` | `32` | `7` | `4.512736576` | `0.02330620736` | `0.02547478537` | `1` | `-5.9091497e-15` |
| `1e+17` | `16` | `4` | `2.622778251` | `0.01868632655` | `0.01952771084` | `1` | `5.178154663e-15` |
| `1e+17` | `32` | `4` | `2.542083847` | `0.01871486316` | `0.01952773125` | `1` | `-5.939498189e-15` |
| `1e+17` | `32` | `7` | `4.461496095` | `0.01821418261` | `0.01952773125` | `1` | `-6.834112919e-15` |

**Table 13 (Package 489 — Pointwise Zero-Momentum Position–Velocity Two-Ring Directional Interference (`raw/pair.json`)).**
*Disjoint position and velocity rings (`overlap = 0` exact) with identical pointwise energy and zero pointwise axial momentum select the bright side (`angle -> 0.9979947611`, `cost -> 1.135439093`, `speed -> 1`) while dark-to-bright energy ratio `lost` plunges from `0.03216385114` (`L = 100`) to `3.103438897e-30` (`L = 10^{17}`). Audit maxima: `overlap` `0` (exact), `symmetry` $`\le 2.665 \times 10^{-15}`$, `opposedMom` $`\le 1.139 \times 10^{-15}`$.*

| $`L`$ | $`k`$ | `pad` | `bright` | `dim` | `angle` | `speed` | `cost` | `lost` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `100` | `16` | `4` | `0.1140847682` | `-0.002872103836` | `0.6859385491` | `0.9984731676` | `2.480885977` | `0.03222995421` |
| `100` | `32` | `4` | `0.1140868242` | `-0.002872995662` | `0.6859509111` | `0.9984731611` | `2.480643554` | `0.03216385114` |
| `100` | `32` | `7` | `0.1140868242` | `-0.002872995662` | `0.6859509111` | `0.9984731611` | `2.480643554` | `0.03216385114` |
| `100000` | `16` | `4` | `0.06345505727` | `-3.65168746e-07` | `0.9538142253` | `0.999999386` | `1.5263911` | `9.046317378e-09` |
| `100000` | `32` | `4` | `0.06345568832` | `-3.517035602e-07` | `0.9538237109` | `0.9999993859` | `1.526391757` | `8.700487517e-09` |
| `100000` | `32` | `7` | `0.06345568832` | `-3.517035602e-07` | `0.9538237109` | `0.9999993859` | `1.526391757` | `8.700487517e-09` |
| `1000000000` | `16` | `4` | `0.03653552504` | `-8.87435459e-12` | `0.9885198915` | `1` | `1.270050672` | `3.287084051e-17` |
| `1000000000` | `32` | `4` | `0.03653555899` | `-8.991623548e-12` | `0.9885208101` | `1` | `1.270055004` | `3.376911882e-17` |
| `1000000000` | `32` | `7` | `0.03653555899` | `-8.991619273e-12` | `0.9885208101` | `1` | `1.270055004` | `3.376911887e-17` |
| `1e+13` | `16` | `4` | `0.02547474059` | `-4.361412468e-16` | `0.9955903379` | `1` | `1.180535378` | `2.088130676e-25` |
| `1e+13` | `32` | `4` | `0.02547478537` | `-3.527933562e-16` | `0.9955920878` | `1` | `1.180537258` | `2.083710094e-25` |
| `1e+13` | `32` | `7` | `0.02547478537` | `-3.568603234e-16` | `0.9955920878` | `1` | `1.180537258` | `2.083729059e-25` |
| `1e+17` | `16` | `4` | `0.01952771084` | `-2.728838092e-17` | `0.9979937176` | `1` | `1.135438215` | `1.935257786e-30` |
| `1e+17` | `32` | `4` | `0.01952773125` | `3.510829769e-17` | `0.9979947611` | `1` | `1.135439093` | `3.019156186e-30` |
| `1e+17` | `32` | `7` | `0.01952773125` | `3.408087011e-17` | `0.9979947611` | `1` | `1.135439093` | `3.103438897e-30` |

**Table 14 (Package 489 — Single-Ring Controls, Constructive Doubling `interference -> 2`, and Axial Charge Balance (`raw/pair.json`)).**
*Each solo ring (`singleH`, `singleJ`) carries only half the bright-side front energy (`interference = 1.93767685` at `L = 100`, reaching `2` to full precision by `L = 10^9`; `combine` $`\le 4.441 \times 10^{-16}`$, `contrast` $`\le 2.665 \times 10^{-15}`$, `charge` $`\le 6.717 \times 10^{-14}`$, `darkQ` $`\le 6.635 \times 10^{-15}`$), confirming genuine cross-ring interference.*

| $`L`$ | $`k`$ | `pad` | `singleH` | `singleJ` | `interference` | `charge` | `darkQ` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `100` | `16` | `4` | `0.7113050714` | `0.5691173376` | `1.937552763` | `1` | `4.78210774e-15` |
| `100` | `32` | `4` | `0.7111714928` | `0.5690438094` | `1.93767685` | `1` | `3.372818086e-15` |
| `100` | `32` | `7` | `0.7111714928` | `0.5690438094` | `1.93767685` | `1` | `3.098010004e-15` |
| `100000` | `16` | `4` | `0.3816131504` | `0.3815824064` | `1.999999982` | `1` | `5.165570643e-15` |
| `100000` | `32` | `4` | `0.3816132922` | `0.3815825929` | `1.999999983` | `1` | `-4.007846305e-15` |
| `100000` | `32` | `7` | `0.3816132922` | `0.3815825929` | `1.999999983` | `1` | `-4.174536129e-15` |
| `1000000000` | `16` | `4` | `0.3175126687` | `0.3175126674` | `2` | `1` | `5.226478108e-15` |
| `1000000000` | `32` | `4` | `0.3175137516` | `0.3175137503` | `2` | `1` | `-4.100839788e-15` |
| `1000000000` | `32` | `7` | `0.3175137516` | `0.3175137503` | `2` | `1` | `-4.583872529e-15` |
| `1e+13` | `16` | `4` | `0.2951338444` | `0.2951338444` | `2` | `1` | `4.422723996e-15` |
| `1e+13` | `32` | `4` | `0.2951343145` | `0.2951343145` | `2` | `1` | `-6.634085994e-15` |
| `1e+13` | `32` | `7` | `0.2951343145` | `0.2951343145` | `2` | `1` | `-6.075573322e-15` |
| `1e+17` | `16` | `4` | `0.2838595538` | `0.2838595538` | `2` | `1` | `4.77475332e-15` |
| `1e+17` | `32` | `4` | `0.2838597733` | `0.2838597733` | `2` | `1` | `-6.026667328e-15` |
| `1e+17` | `32` | `7` | `0.2838597733` | `0.2838597733` | `2` | `1` | `-6.10893781e-15` |

---

<a id="p490"></a>
## 6. Package 490: Two-Characteristic Transverse Compression, Sign-Order Rank Obstruction, and Iso-Budget Concentration

### 6.1 Tier I — Counter-Propagating Tube Compression, Rank Obstruction, and Exact Iso-Budget Preparation (Package 490 `RULE.md`, `PAIR.md`, `DATA.md`, `ENERGY.md`, `REJECTED.md`)

On the Package `488` embedded non-planar loop (`n = m = 101`, `b = 1/4000`, period $`2\pi\ell`$), launch counter-propagating fast transverse variations along the unit normal direction $`D_0(x) \parallel p(x) \times w(nx)`$ orthogonal to both characteristic tangents ($`P = D_0 D_0^\top`$, $`B(x) = P(x) W(x)`$): take $`W_* = W(v) + [U(u) - U(v)]/2`$ with $`U' = K q'(Kx) B(x) - P(x) C_K`$ ($`q`$ smooth $`2\pi`$-periodic zero-mean, $`C_K = O_N(K^{-N})`$ enforcing zero integral).

**Theorem 6.1 (Two-Characteristic Compression Law, Equal-Spectrum Sign-Order Bifurcation, and Global Smoothness Obstruction; `RULE.md`, `PAIR.md`).**
1. *Leading compression law and range threshold:* On compact fast-time intervals $`\tau = Kt/\ell`$, first sending $`r \downarrow 0`$ at fixed $`K`$ and then $`K \to \infty`$, with $`x=s/\ell`$ and $`X=Kx`$, the transverse matrix satisfies $`\det M_*/\det M(0,s)=\lambda+O(K^{-1})`$ by the rank-one determinant formula, since
```math
M_* = \bigl(I + P(x)(\lambda - 1)\bigr) M(0, s) + O(K^{-1}), \qquad \lambda(X, \tau) = 1 + \frac{q(X + \tau) - q(X - \tau)}{2}.
```
When $`\max q - \min q < 2`$, $`\lambda`$ stays strictly positive and the cross-section restores at $`\tau = \pi`$ (and velocity at $`\tau = 2\pi`$) to $`O(K^{-1})`$; when $`\max q - \min q > 2`$, $`\lambda`$ turns strictly negative before $`\tau = \pi`$.
2. *Equal-spectrum, equal-square sign pair `A` vs. `B`:* With $`\Delta = 2\pi/16`$, identical non-overlapping unit-integral middle-half bumps $`\zeta_j(X) = \zeta(X - j\Delta)`$, and $`f_i(X) = q_i'(X) = -a\sum_{j=0}^{15} \sigma_{ij}\zeta_j(X)`$ ($`a > 0`$) using the two 16-slot sign sequences
```text
A: + + + + + - - - + - - + - + - -
B: + + + + - + - - + + - - - - + -
```
both sequences have zero sum, identical cyclic autocorrelations `[16, 0, 0, 0, -4, 0, -4, 0, 0]` (hence identical Fourier power spectra for both $`f_i`$ and $`q_i`$), and identical pointwise squares $`f_A^2 \equiv f_B^2`$, yet antiderivative ranges `5a` vs. `4a`.
3. *Finite-time spatial-graph rank obstruction:* For every $`2/5 < a < 1/2`$, sequence `B` keeps $`\lambda \ge 1 - 2a > 0`$ (`>= 1/9` at `a = 4/9`), yielding an exact local smooth $`\mathcal{L}_0`$ tube solution for all sufficiently large $`K`$ and small $`r`$. By contrast, sequence `A` reaches $`\lambda = 1 - 5a/2 < 0`$ (`-1/9` at `a = 4/9`) on the full `1/32` phase plateau $`\lvert Kx - \tau_*\rvert < \Delta/4 \pmod{2\pi}`$ at $`\tau_* = 5\pi/16`$. By causal speed $`\le 1`$ along $`S^2`$ and local hyperbolic uniqueness of the inverse graph, **NO global smooth $`D > 0`$ solution** of $`\mathcal{L}_0`$ from these internal data can survive past $`t_* = 5\pi\ell/(16K)`$, regardless of exterior continuation.

**Theorem 6.2 (Exact Finite-Thickness Iso-Budget Preparation and Squared-Density Concentration Separation; `DATA.md`, `ENERGY.md`).**
1. *Exact matching of initial map, pointwise energy, and all Noether integrals:* Write $`A=d_x N`$ in orthonormal target tangent coordinates, $`V=Y_t+r M_t y`$ at launch, $`G = I + A A^\top`$, $`B_g = A^\top G^{-1} A`$, $`b = 1 - V^\top B_g V`$. With a smooth cutoff $`\chi(y)`$ equal to one on the protected disk and supported inside the linear tube, take $`d_* = D_0 - V (V^\top B_g D_0)/(V^\top B_g V)`$, $`R_*=(r/\ell)\chi(y)[D_0^\top M(0,s)y]d_*`$ and $`(\Pi_0,\Pi_*)=-\sqrt{\det G/b}\,G^{-1}A(V,R_*)`$. Then $`\Pi_0^\top G \Pi_* \equiv 0`$. Form $`H_{ij}=f_i(Kx)b_j^*`$ using an orthonormal basis $`b_j^*`$ of the span of the entries of $`PW`$ and the section integrals of $`-A^\top\Pi_*,X\times(-A^\top\Pi_*),N\times\Pi_*`$ with the spatial Jacobian. The paired initial momenta $`\Pi_i = \Pi_0 + K f_i(Kx) a_K(x, r) \Pi_*`$ with common envelope modulation $`a_K = 1 - \mathrm{proj}_{\mathrm{span}\,H} 1`$ ($`1 - a_K = O_N(K^{-N})`$) produce **identical initial map $`N`$, identical pointwise energy density $`e`$ and determinant $`D > 0`$, and identical total linear momentum, angular momentum, and all three $`SO(3)`$ internal charges** at every sufficiently large $`K`$ and small $`r > 0`$, while preserving the leading compression law of Theorem 6.1. Spectral equality concerns the fast scalar profiles before modulation.
2. *Squared-density separation without loss of smoothness:* For the inner colour disk tube, $`e\,d^3X = (1 + O_K(r))\,ds\,d\Omega`$ while $`d^3X = r^2 J_0(s)[\lambda + O(K^{-1}) + O_K(r)]\,ds\,d^2y`$, so average volume and total tube energy are unchanged to leading order in the iterated limit of Theorem 6.1, and $`I(t) = \int_{\mathrm{tube}(t)} e^2\,d^3X`$ obeys
```math
\lim_{K\to\infty}\lim_{r\to 0} \frac{I(\ell\tau/K)}{I(0)} = \frac{1}{2\pi}\int_0^{2\pi} \frac{dX}{1 + [q(X+\tau) - q(X-\tau)]/2}.
```
At subcritical $`a = (2/5)(1 - \delta)`$ ($`0 < \delta < 1`$), both tubes remain locally smooth over the stated fast-time window for large $`K`$ and then small $`r`$. In the limit $`r\downarrow0`$ followed by $`K\to\infty`$, both restore $`I(\pi)/I(0) = 1`$, yet at $`\tau_* = 5\pi/16`$ sequence `A` compresses `1/32` of inner-tube energy into volume fraction $`\delta/32`$, forcing $`(I_*/I_0)_A \ge 1/(32\delta)`$ vs. $`(I_*/I_0)_B \le 5/(1+4\delta)`$.

### 6.2 Tier II — Verified Numerical Certificates (Tables 15–16)

*Preserved diagnostic upgrade (`packet_490/TEST.md`):* An initial local algebra check placed both characteristic vectors in a single coordinate plane where third-axis products vanished identically; tilting the slope with coordinate verified both characteristic orthogonalities non-trivially (`p` $`\le 4.441 \times 10^{-16}`$, `w` $`\le 5.552 \times 10^{-16}`$).

**Table 15 (Package 490 — Equal-Spectrum 16-Slot Pair `A` vs. `B`: Rank Margins at $`a = 4/9`$ and Concentration $`I_*/I_0`$ at $`\delta = 1/256`$ (`shape`)).**
*For the leading compression law (`a = 4/9` in the supercritical test), confirms identical pointwise squares (`square` `0` (exact)), identical spectra (`spec` $`\le 8.882 \times 10^{-16}`$), exact return at $`\tau = \pi`$ (`back` `0` (exact)), exact `A` rank loss `lowA = -1/9` (`lowA` $`\le 1.721 \times 10^{-15}`$) vs. `B` positive margin `lowB = 1/3 >= boundB = 1/9` (`boundB` $`\le 1.166 \times 10^{-15}`$), and subcritical density separation `IA = 11.18551285 >= 8` vs. `IB = 1.276737867 <= 5/(1+4/256)` (`mean` $`\le 1.111 \times 10^{-16}`$, `grid IA` $`\le 8.089 \times 10^{-4}`$, `grid IB` $`\le 4.094 \times 10^{-7}`$, `packet_490/raw/data.json`).*

| $`k`$ | `spec` | `square` | `mean` | `lowA` | `lowB` | `boundB` | `plateau` | `IA` | `IB` | `back` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `128` | `8.881784197e-16` | `0` | `0` | `-0.1111111111` | `0.3333333333` | `0.1111111111` | `0.03271484375` | `11.18955601` | `1.276739911` | `0` |
| `256` | `8.881784197e-16` | `0` | `1.110223025e-16` | `-0.1111111111` | `0.3333333333` | `0.1111111111` | `0.03198242188` | `11.18632167` | `1.276738276` | `0` |
| `512` | `8.881784197e-16` | `0` | `0` | `-0.1111111111` | `0.3333333333` | `0.1111111111` | `0.03210449219` | `11.18551285` | `1.276737867` | `0` |

**Table 16 (Package 490 — Finite-Thickness Orthogonalization and Rapidly Decaying Envelope Modulation Controls (`ctrl`)).**
*As $`K = 8 \to 16 \to 32`$, the common modulation `fix` $`=\|a_K - 1\|_\infty`$ plunges super-algebraically from `0.0280959016` to `2.864375404e-14`, enforcing all linear Noether constraints (`final` $`\le 1.643 \times 10^{-17}`$), both characteristic orthogonalities (`p` $`\le 4.441 \times 10^{-16}`$, `w` $`\le 5.552 \times 10^{-16}`$), $`G`$-orthogonality (`orth` $`\le 4.052 \times 10^{-18}`$), and exact pointwise energy equality (`energy` $`\le 2.221 \times 10^{-16}`$), whereas omitting orthogonalization causes a `~1%` energy mismatch (`removed = 0.009939022737`).*

| $`K`$ | `init` | `fix` | `final` | `norm` | `p` | `w` | `orth` | `energy` | `removed` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `8` | `0.004002987885` | `0.0280959016` | `1.642312181e-17` | `7.527047722` | `3.330669074e-16` | `5.551115123e-16` | `3.045528128e-18` | `2.220446049e-16` | `0.00991586216` |
| `16` | `2.186646051e-06` | `1.563008259e-05` | `8.407639958e-18` | `7.333621132` | `4.440892099e-16` | `3.330669074e-16` | `3.15429699e-18` | `2.220446049e-16` | `0.009959280698` |
| `32` | `4.003741783e-15` | `2.864375404e-14` | `1.626058138e-17` | `7.336549853` | `3.330669074e-16` | `3.330669074e-16` | `4.051640099e-18` | `2.220446049e-16` | `0.009939022737` |

---

<a id="p491"></a>
## 7. Package 491: Transverse-Deformation Angular Splitting and Exact Finite-Thickness Area–Orthogonality Return

### 7.1 Tier I — Transverse Wave Equation, Vorticity Conservation, and Finite-Thickness Return Persistence (Package 491 `WAVE.md`, `MEETING.md`, `RETURN.md`, `REJECTED.md`)

On the Package `488` embedded non-planar loop (`n = m = 101`, period $`2\pi\ell`$), choose a smooth periodic orthonormal normal frame $`E(t,s)`$ by orthonormalizing the initial normal matrix $`M`$ of §4 in its orientation and winding class, then solving parallel transport $`E^T E_t = 0`$ ($`E_t = -T T_t^T E`$, $`T = Y_s/\lvert Y_s\rvert`$), and launch purely spatial symmetric positive-definite initial deformations $`X(0,s,y) = Y(0,s) + r E(0,s) U_0(s) y`$, $`X_t(0,s,y) = Y_t(0,s) + r E_t(0,s) U_0(s) y`$ — so EVERY initial relative length rate and angular velocity between colour fibres in the normal plane is **identically zero** at finite $`r`$.

**Theorem 7.1 (Symmetric Cross-Section Wave Reduction, Collision-Induced Angular Splitting, and Conserved Vorticity Flux; `WAVE.md`, `MEETING.md`).**
1. *Fast-scale matrix wave limit and exact local lift:* Representing the first-$`r`$ inverse-graph displacement as $`U(t,s) y`$ in frame $`E`$ yields the linear hyperbolic system $`U_{tt} - U_{ss} = C^t U_t + C^s U_s + C^0 U`$ ($`U(0) = U_0, U_t(0) = 0`$). For $`U_0(s) = F(Ks/\ell)`$, set $`x=Ks/\ell`$. On compact fast times $`\tau = Kt/\ell`$, $`U(t,s) = \frac{1}{2}[F(x+\tau) + F(x-\tau)] + O_{C^2}(1/K)`$, lifting where the leading matrix is uniformly positive definite, for sufficiently large fixed $`K`$ and sufficiently small $`r > 0`$ to exact local $`\mathcal{L}_0`$ tube solutions $`X = Y + r E U y + O_K(r^2)`$ (and compact $`\lvert H\rvert = 1`$ global Cauchy data of limiting energy $`4\pi(2\pi\ell)`$).
2. *Vorticity conservation and zero-solo collision generation:* In the leading fast wave only, parametrizing symmetric $`2 \times 2`$ matrices via $`U y = A y + B \bar y`$ ($`A \in \mathbb{R}, B \in \mathbb{C}`$), the transverse vorticity $`j = \mathrm{Im}(\bar B B_\tau)`$ and flux $`k = \mathrm{Im}(\bar B B_x)`$ satisfy the exact conservation law
```math
\partial_\tau j = \partial_x k, \qquad \omega(U) = \frac{1}{2}\bigl[(U_\tau U^{-1})_{21} - (U_\tau U^{-1})_{12}\bigr] = -\frac{j}{A^2 - \lvert B\rvert^2}.
```
Here $`\partial_\tau j-\partial_x k=\mathrm{Im}(\bar B(B_{\tau\tau}-B_{xx}))`$ vanishes by the free wave equation. This is not a conservation law for the full finite-$`K`$ system. Every individual pulse with constant principal axes has $`j \equiv k \equiv 0`$ identically, and $`\int_0^{2\pi} j\,dx \equiv 0`$ globally. In the 3-bump collision $`B_0(x) = h(x) + (1+d-ic)h(x-T) + (1-d+ic)h(x+T)`$ ($`A \equiv 1, T = \pi/2, \mathrm{supp}\,h \subset (-w, w)`$, $`w < \pi/4`$, smooth nonnegative $`h`$, $`\|B_0\|_\infty < 1`$), at $`\tau = T`$ on $`\lvert x\rvert < w`$ the entire profile $`B(T,x) = h(x)`$ returns while $`B_\tau(T,x) = (d - ic)h'(x)`$, generating fibre angular velocities of opposite signs wherever $`c h^\prime(x)\ne0`$, namely $`\omega_1 = -ch'/(1+h)`$, $`\omega_2 = ch'/(1-h)`$, frame-invariant angle-cosine rate $`C_\tau(T,x) = -2ch'/(1-h^2)`$, and opposite-slope vorticity $`j(T,x) = -c h h' = -\frac{c}{2}(h^2)'`$ delivered through $`k`$.

**Theorem 7.2 (Exact Finite-Thickness Simultaneous Area–Orthogonality Return on an Empty Circular Receiver; `RETURN.md`).**
Eliminating the pre-placed central bump, launch two separated pulses outside an initially circular empty receiver ($`A = 1, B = 0`$ on $`\lvert x\rvert < w`$):
```math
A_0(x) = 1 + a[h(x-T) + h(x+T)], \qquad B_0(x) = (1+d-ic)h(x-T) + (1-d+ic)h(x+T),
```
with $`0 < a < 1`$, $`cd \neq 0`$, $`h_* = 2a/(1-a^2) < \max h`$, and $`(\max h)\sqrt{(1+\lvert d\rvert)^2 + c^2} < 1`$. For the observable pair $`\mathcal{A} = A^2 - \lvert B\rvert^2`$ (normalized area of $`\lvert y\rvert \le \rho`$) and $`C = 2A\,\mathrm{Im}\,B / (\lvert A+B\rvert\,\lvert A-B\rvert)`$ (cosine between fibres $`\rho, i\rho`$), every non-degenerate crossing $`h(x_*) = h_*`$ ($`h'(x_*) \neq 0`$) at $`\tau = T`$ satisfies $`\mathcal{A} = 1, C = 0`$ with non-vanishing spacetime Jacobian
```math
\det \partial_{(x,\tau)}(\mathcal{A} - 1, C) = 4 a c (1 + a h_*) h'(x_*)^2 \neq 0,
```
leading principal axis stretches $`1 + (a+1)h_* = (1+a)/(1-a)`$ and $`1 + (a-1)h_* = (1-a)/(1+a)`$ (mutually reciprocal, strictly distinct from `1`), and opposite-sign fibre angular velocities
```math
\omega_1 = -\frac{c h'(x_*)}{1 + (a+1)h_*}, \qquad \omega_2 = \frac{c h'(x_*)}{1 + (a-1)h_*}.
```
By simple-zero persistence under $`O(1/K) + O_K(r)`$ $`C^1`$-perturbations, for every sufficiently large $`K`$ and sufficiently small finite thickness $`r > 0`$, the **exact local $`\mathcal{L}_0`$ solution** possesses nearby spacetime events where BOTH $`\mathcal{A} = 1`$ AND $`C = 0`$ hold **exactly** while the two tracked colour fibres counter-rotate with preserved opposite signs.

### 7.2 Tier II — Verified Numerical Certificates (Tables 17–19)

*Preserved time-grid convergence record (`packet_491/TEST.md`):* An initial flux check using `256` fixed time steps at `n = 1024` left a `4.1e-9` boundary-flux residual; refining the time step jointly with spatial resolution reduced the flux residual relative to exact $`0.045 c`$ below `4e-15` on `n = 1024` (overall `flux` across `n = 256..1024` $`\le 6.504 \times 10^{-10}`$).

**Table 17 (Package 491 — Solo-Input Null Vorticity, Conserved Flux $`\pm 0.045 c`$, and Three-Bump Full-Arc Return (`w = 3/5, a = 1/10, d = 1/4, c = ±1`)).**
*In the leading fast wave, confirms exact zero initial vorticity (`initial` `0` (exact)), zero global vorticity integral (`total` $`\le 1.090 \times 10^{-17}`$), zero solo-pulse vorticity (`solo` $`\le 6.289 \times 10^{-15}`$), exact right-slope vorticity integral `part` converging to `flux = ±0.045` (`flux` $`\le 6.504 \times 10^{-10}`$, trapezoidal `balance` $`\le 2.505 \times 10^{-5}`$), and exact 3-bump matrix return (`returned` $`\le 1.056 \times 10^{-15}`$) with vigorous velocity `motion > 1.07` (`packet_491/raw/data.json`).*

| Grid $`n`$ | $`c`$ | `total` | `solo` | `part` | `flux` | `returned` | `motion` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `256` | `-1` | `1.089958906e-17` | `5.870966966e-16` | `-0.04497495535` | `-0.04499999975` | `1.020588391e-15` | `1.073276846` |
| `256` | `1` | `6.077798194e-18` | `5.902841595e-16` | `0.04497495535` | `0.04499999935` | `1.055369731e-15` | `1.073276846` |
| `512` | `-1` | `1.089958906e-17` | `2.430468411e-15` | `-0.04499372514` | `-0.045` | `1.014352527e-15` | `1.074872703` |
| `512` | `1` | `7.647287627e-18` | `2.340352605e-15` | `0.04499372514` | `0.045` | `1.047147639e-15` | `1.074872703` |
| `1024` | `-1` | `1.089958906e-17` | `5.267641618e-15` | `-0.04499843127` | `-0.045` | `1.04169338e-15` | `1.081705947` |
| `1024` | `1` | `1.089958906e-17` | `6.288478218e-15` | `0.04499843127` | `0.045` | `1.001210219e-15` | `1.081705947` |

**Table 18 (Package 491 — Exact Simultaneous Area–Orthogonality Return Events and Non-Degenerate Spacetime Jacobian (`events`)).**
*Exact rational benchmark: $`h_* = 20/99`$, $`A = 101/99`$, principal lengths `11/9` and `9/11` (`lengths` $`\le 3.606 \times 10^{-8}`$, column `radii`), crossing $`\lvert x_*\rvert = 0.31939347334`$, $`\tau_* = \pi/2`$, $`\det \approx 0.19881818 c`$. Audit maxima: `root` $`\le 8.882 \times 10^{-16}`$, `place` $`\le 4.022 \times 10^{-7}`$, `time` $`\le 1.690 \times 10^{-7}`$, `transverse` (`tilt`) $`\le 7.389 \times 10^{-4}`$ (`2.14e-7` at `n = 1024`), `jacobian` $`\le 4.220 \times 10^{-4}`$, `crossing` (`areaRate`) $`\le 6.247 \times 10^{-5}`$.*

| Grid $`n`$ | $`c`$ | $`x_*`$ | Time $`\tau_*`$ | `res` | `det` | `tilt` | `areaRate` | `radii` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `256` | `-1` | `-0.3193930712` | `1.570796158` | `4.440892099e-16` | `-0.1992400892` | `0.0007388133664` | `-0.07056744292` | `3.604022214e-08` |
| `256` | `-1` | `0.3193932418` | `1.570796158` | `3.114792356e-16` | `-0.1991358544` | `0.0007388121007` | `0.07056725925` | `3.60591117e-08` |
| `256` | `1` | `-0.3193932418` | `1.570796496` | `3.330669074e-16` | `0.1991358544` | `0.0007388121012` | `-0.07056725923` | `3.605911059e-08` |
| `256` | `1` | `0.3193930712` | `1.570796496` | `2.831629448e-17` | `0.1992400891` | `0.0007388133639` | `0.07056744291` | `3.604021925e-08` |
| `512` | `-1` | `-0.3193934754` | `1.570796329` | `8.881784197e-16` | `-0.1988164281` | `7.831221252e-06` | `-0.07050479733` | `3.831450712e-10` |
| `512` | `-1` | `0.3193934736` | `1.570796329` | `1.110223025e-16` | `-0.1988175319` | `7.831223259e-06` | `0.07050479933` | `3.831668316e-10` |
| `512` | `1` | `-0.3193934736` | `1.570796325` | `2.220446049e-16` | `0.1988175319` | `7.831230338e-06` | `-0.07050479934` | `3.831659434e-10` |
| `512` | `1` | `0.3193934754` | `1.570796325` | `8.881784197e-16` | `0.1988164281` | `7.831217005e-06` | `0.07050479735` | `3.831450712e-10` |
| `1024` | `-1` | `-0.3193934732` | `1.570796327` | `1.698977659e-16` | `-0.198818276` | `2.142467461e-07` | `-0.07050498911` | `1.056599253e-11` |
| `1024` | `-1` | `0.3193934733` | `1.570796327` | `4.440892099e-16` | `-0.1988182459` | `2.14246864e-07` | `0.07050498903` | `1.054267784e-11` |
| `1024` | `1` | `-0.3193934733` | `1.570796327` | `5.663258863e-17` | `0.1988182459` | `2.142430885e-07` | `-0.07050498903` | `1.054356602e-11` |
| `1024` | `1` | `0.3193934732` | `1.570796327` | `4.440892099e-16` | `0.1988182761` | `2.142436785e-07` | `0.07050498909` | `1.056621457e-11` |

**Table 19 (Package 491 — Opposite-Sign Fibre Angular Velocities $`\omega_1, \omega_2`$, Relative Angle Rate, and Vorticity $`j`$ at Return Events).**
*In the leading wave benchmark, at both slopes $`\pm x_*`$ and both signs $`c = \pm 1`$, $`\omega_1 \omega_2 < 0`$ strictly (`±0.5710904114` vs. `∓0.8531103677`), relative angle rate equals $`\omega_2 - \omega_1`$ (`relative` $`\le 1.152 \times 10^{-11}`$), and local vorticity $`j = \pm 0.1410099782`$ flips cleanly with both slope and $`c`$ (`first` $`\le 5.055 \times 10^{-4}`$, `second` $`\le 7.551 \times 10^{-4}`$, `j` $`\le 1.248 \times 10^{-4}`$, all `< 2e-7` at `n = 1024`).*

| Grid $`n`$ | $`c`$ | $`x_*`$ | $`\omega_1`$ | $`\omega_2`$ | `angleRate` | Vorticity $`j`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `256` | `-1` | `-0.3193930712` | `0.5715953022` | `-0.8538646376` | `-1.42545994` | `0.1411346677` |
| `256` | `-1` | `0.3193932418` | `-0.5715957874` | `0.8538652616` | `1.425461049` | `-0.1411347371` |
| `256` | `1` | `-0.3193932418` | `-0.5715957874` | `0.8538652616` | `1.425461049` | `-0.1411347371` |
| `256` | `1` | `0.3193930712` | `0.5715953022` | `-0.8538646376` | `-1.42545994` | `0.1411346677` |
| `512` | `-1` | `-0.3193934754` | `0.5710888687` | `-0.8531080625` | `-1.424196931` | `0.1410095969` |
| `512` | `-1` | `0.3193934736` | `-0.5710888635` | `0.8531080559` | `1.424196919` | `-0.1410095962` |
| `512` | `1` | `-0.3193934736` | `-0.5710888635` | `0.8531080559` | `1.424196919` | `-0.1410095962` |
| `512` | `1` | `0.3193934754` | `0.5710888687` | `-0.8531080625` | `-1.424196931` | `0.1410095969` |
| `1024` | `-1` | `-0.3193934732` | `0.5710904114` | `-0.8531103677` | `-1.424200779` | `0.1410099781` |
| `1024` | `-1` | `0.3193934733` | `-0.5710904116` | `0.8531103679` | `1.424200779` | `-0.1410099782` |
| `1024` | `1` | `-0.3193934733` | `-0.5710904116` | `0.8531103679` | `1.424200779` | `-0.1410099782` |
| `1024` | `1` | `0.3193934732` | `0.5710904114` | `-0.8531103677` | `-1.424200779` | `0.1410099781` |

---

<a id="p492"></a>
## 8. Package 492: Conditional Integer Energy-Density Multiplicity, Finite-Tube Quantization Bounds, and Folded-Cap Initial Response

### 8.1 Tier I — Pure-Tension Multiplicity Quantization, Finite-Tube Stability, and Necessity Controls (Package 492 `SHEET.md`, `BLOCK.md`, `COUNT.md`, `COMPACT.md`, `FINITE.md`, `RELEASE.md`, `REJECTED.md`)

Leaving behind any inverse-graph parametrization or single-orientation assumption, consider an arbitrary sequence of smooth $`D > 0`$ solutions of $`\mathcal{L}_0`$ on an open time interval whose laboratory energy $`1 + e_n`$ concentrates near a smooth connected timelike worldsheet $`\Sigma`$ of a spatially closed loop, obeying the **annular isolation gap** for radii $`\epsilon_n \downarrow 0`$:

```math
\int_{\lvert z\rvert < 2\epsilon_n} (1 + e_n)\,d^4x \le C, \qquad \frac{1}{\epsilon_n}\int_{\epsilon_n < \lvert z\rvert < 2\epsilon_n} (1 + e_n)\,d^4x \longrightarrow 0.
```

**Theorem 8.1 (Conditional Integer Energy-Density Multiplicity and Parity Selection; `SHEET.md`, `BLOCK.md`, `COUNT.md`, `COMPACT.md`).**
1. *Pure-tension stress selection:* Along any weak subsequence $`\chi_n T_n\,d^4x \to S`$ ($`\chi_n = \chi(\lvert z\rvert/\epsilon_n)`$), $`\partial_\mu T^{\mu\nu} = 0`$ and the annular isolation gap force $`S`$ to be tangential to $`\Sigma`$ with $`\mathrm{II}_{ab} S^{ab} = 0`$ and $`\mathrm{div}_\gamma S = 0`$. Whenever $`\Sigma`$ is minimal ($`\mathrm{II}_{00} = \mathrm{II}_{33}`$) and $`\mathrm{II}_{00}, \mathrm{II}_{03}`$ are linearly independent $`S`$-a.e. (verified analytically on the Package `488` loop via $`(p-w)\cdot(p'\times w') \not\equiv 0`$), or whenever pure tension is verified directly,
```math
S = -\mu\,\gamma^{-1}\,dA_\gamma, \qquad \mu \ge 0 \text{ constant}.
```
2. *Pointwise graph-tensor saturation and strong $`L^1`$ concentration:* Writing $`V = N_0`$, $`G = (N_1, N_2, N_3)`$, $`C = I_2 + G G^\top`$, $`H = I_3 + G^\top G`$, $`M = C - V V^\top`$, $`d = \sqrt{\det M}`$, $`h = 1 + e = \det C / d`$, $`\Pi = h C^{-1} V`$, $`S_{\mathrm{flux}} = -G^\top \Pi`$, and $`F_{\mu\nu} = N \cdot (N_\mu \times N_\nu)`$, exact block algebra yields $`e + T^{33} \ge h - d = (\lvert\Pi\rvert^2 + \lvert S_{\mathrm{flux}}\rvert^2)/h \ge 0`$, $`0 \le h - \lvert F_{12}\rvert \le h - d + (\Delta_1 + \Delta_2)/h`$, and the off-saturation lower bound $`h(e - T^{33} - 2\lvert F_{12}\rvert) \ge 0`$. Pure tension forces $`\chi_n(h - \lvert F_{12}\rvert) \to 0`$ in $`L^1`$, vanishing concentrated internal charge, and strong $`L^1`$ graph-tensor saturation in the shrinking tube with the same cutoff:
```math
\mathcal{P} = \lvert F_{12}\rvert\,\bigl(\gamma^{-1}_{\mathrm{tan}} \oplus \sigma^{-1}\bigr) + o_{L^1}(1).
```
3. *Calderon–Zygmund weak-$`L^1`$ compactness and integer parity quantization:* Defining weighted unsigned and signed covering counts $`m_n, q_n`$ of $`P_n(x) = (s(x), N_n(x))`$ on $`\Sigma \times S^2`$, exact differential-form integration gives, after passing to a further subsequence, $`q_n \to q \in \mathbb{Z}`$ in $`L^1_{\mathrm{loc}}`$ under the tube bound and isolation. The unsigned limit is fixed by $`S`$, but the signed count may depend on the subsequence. Substituting normal-projected vector fields $`\chi_n Z`$ into the full $`S^2`$ graph-volume variation $`\int \mathcal{P}^{AB}\nabla_A Z_B\,d^4x = 0`$ yields
```math
\partial_i m_n = \partial_j E^j_{in} + f_{in}, \qquad \|E_n\|_{\mathcal{M}} + \|f_n\|_{\mathcal{M}} \longrightarrow 0,
```
and applying the Euclidean fundamental solution $`\Gamma = -1/(4\pi^2\lvert x\rvert^2)`$ together with the weak-$`L^1`$ Calderon–Zygmund bound $`\lvert\{ \lvert (\partial_i\partial_j\Gamma) * w\rvert > \lambda\}\rvert \le C\|w\|_1/\lambda`$ proves, along the selected subsequence, convergence of $`m_n`$ **in measure** (and strongly in $`L^1_{\mathrm{loc}}`$) to a constant integer $`m`$, ruling out fractional weak averages of oscillating sheets and forcing
```math
\mu = 4\pi m, \qquad m = \lvert q\rvert + 2k, \qquad k \in \mathbb{Z}_{\ge 0}, \qquad m_\pm = \frac{m \pm q}{2} \in \mathbb{Z}_{\ge 0}.
```
In particular, at $`\lvert q\rvert = 1`$ only odd multiples $`4\pi, 12\pi, 20\pi, \dots`$ are permitted ($`8\pi`$ is forbidden by parity), and at $`q = 0`$ any nonzero pure-tension layer satisfies $`\mu \ge 8\pi`$.

**Theorem 8.2 (Single-Solution Finite-Tube Quantization Bound and Necessity Controls; `FINITE.md`, `RELEASE.md`).**
1. *Quantitative finite-tube stability:* Fix $`0<\epsilon<1`$ and a smooth test $`\psi`$ compactly supported in a connected inner patch, normalized by $`\int \psi\,dA_\gamma = 1`$. On a slightly larger measurement patch of minimal $`\Sigma`$ with uniformly independent $`\mathrm{II}_{00}, \mathrm{II}_{03}`$ (or with measured tension defect added to $`b_\epsilon`$), set $`M_0 = \int_{\lvert z\rvert < 2\epsilon} h_{\mathrm{lab}}\,d^4x`$, $`b_\epsilon = \epsilon M_0 + \epsilon^{-1}\int_{\epsilon < \lvert z\rvert < 2\epsilon} h_{\mathrm{lab}}\,d^4x`$, and $`\eta_\epsilon = b_\epsilon + \sqrt{M_0 b_\epsilon}`$. For sufficiently small $`\eta_\epsilon`$ there exist **common** integers $`(m, q)`$ obeying $`m \ge \lvert q\rvert, m - q \in 2\mathbb{Z}`$ such that
```math
\left\lvert\int \chi \psi(s) e_{\mathrm{rest}}\,d^4x - 4\pi m\right\rvert + \left\lvert\int \chi \psi(s) F_{12}\,d^4x - 4\pi q\right\rvert \le C\eta_\epsilon.
```
Here $`e_{\mathrm{rest}}`$ and $`F_{12}`$ use an adapted orthonormal frame with axes $`0,3`$ tangent to $`\Sigma`$, and $`\chi=\chi(\lvert z\rvert/\epsilon)`$. The constant depends on the fixed geometry, patch margins, cutoffs and test, independently of derivatives of $`N`$.
2. *Folded-cap initial response and exact straight-wave control:* On a closed loop of length $`L`$ at rest ($`\Pi = 0`$), folding the polar profile $`0 \to \pi \to \pi - \beta \to \pi`$ ($`0 < \beta < \pi`$) preserves $`q = 1`$ while realizing continuous initial energy $`\lim_{r\to 0} E(0)/L = 4\pi(2 - \cos\beta)`$ ($`6\pi`$ at $`\beta = \pi/3`$, forbidden even $`8\pi`$ at $`\beta = \pi/2`$), yet immediately excites the non-Killing vertical momentum $`Q_Z(t) = \int \Pi \cdot \nabla_{S^2} n_3\,d^3x`$ at rate
```math
\lim_{r\to 0} \frac{\dot Q_Z(0)}{L} = -4\pi\sin^2\beta
```
($`-4\pi`$ at $`\beta = \pi/2`$). Conversely, the exact straight helical traveling wave $`N(t, x, y, z) = m((x,y) - c r(\cos((t-z)/r), \sin((t-z)/r)))`$ obeys $`\mathcal{L}_0`$ globally with $`q = 1`$ and continuous energy $`4\pi(1 + c^2)`$ per unit length ($`T^{33} = (c^2 - 1)\lambda`$, saturating $`e - T^{33} - 2\lvert F_{12}\rvert = 0`$ at $`c = 1`$), proving pure tension cannot be dropped.

### 8.2 Tier II — Verified Numerical Certificates (Tables 20–21)

**Table 20 (Package 492 — Exact Symbolic Rational-Jet Verification of All `8` Block Identities and `6` Sign Inequalities (`tests`)).**
*Across all `6` rational jets (including Case 4, the exact straight-wave saturation point $`c = 1`$ with `mixed = 2`, `pressure = 0`, `margin = 0`), every single one of the `8` algebraic block identities and `6` pointwise sign inequalities holds identically. Independent exact evaluation of the Package `488` loop two-curvature determinant at $`(\varphi, \psi) = (0, 2\pi/3)`$ yields `0.000108199013142` (`packet_492/raw/data.json`).*

| Jet Case | `blocks` | `bounds` | `mixed` | `pressure` | `margin` |
|---:|---:|---:|---:|---:|---:|
| `1` | `8` | `6` | `0.6918086598` | `-2.52938379` | `1.253196272` |
| `2` | `8` | `6` | `1.950975732` | `-1.751739826` | `1.006959306` |
| `3` | `8` | `6` | `0` | `-12.03840481` | `0.07680962081` |
| `4` | `8` | `6` | `2` | `0` | `0` |
| `5` | `8` | `6` | `1.206045378` | `0.7989924369` | `0.9146096643` |
| `6` | `8` | `6` | `1.118033989` | `0.3333333333` | `0.1666666667` |

**Table 21 (Package 492 — Folded-Cap Initial Energy, Transverse Degree, Longitudinal Stress, and Non-Killing Vertical Response (`caps`)).**
*As tube radius shrinks $`r = 0.02 \to 0.002 \to 0.0002`$, normalized energy $`E/(4\pi L) \to 2 - \cos\beta`$, longitudinal stress $`\to -(2 - \cos\beta)`$, degree $`q = 1`$ (`degree` $`\le 1.248 \times 10^{-12}`$), and vertical response $`\dot Q_Z(0)/(4\pi L) \to -\sin^2\beta`$ (`-0.7500016523`, `-1.000000021`, `-0.7499984551` at $`\beta = \pi/3, \pi/2, 2\pi/3`$), whereas replacing unsigned area density with signed density cancels completely (`cancellation` $`\le 7.179 \times 10^{-13}`$, column `signed`). Audit maxima: `angle` `0` (exact), `E 0/1/2` $`\le 1.250 \times 10^{-3} / 5.609 \times 10^{-5} / 4.064 \times 10^{-6}`$, `response 0/1/2` $`\le 4.182 \times 10^{-4} / 2.107 \times 10^{-5} / 1.653 \times 10^{-6}`$, `stress 0/1/2` $`\le 1.047 \times 10^{-3} / 5.413 \times 10^{-5} / 4.044 \times 10^{-6}`$, `grid` $`\le 3.190 \times 10^{-10}`$.*

| Grid $`n`$ | $`\beta/\pi`$ | Radius $`r`$ | $`E/(4\pi L)`$ | Degree $`q`$ | `stress` | `response` | `signed` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `128` | `0` | `0.02` | `1.000043994` | `1` | `-1.000034703` | `-1.145768235e-05` | `7.177836484e-13` |
| `128` | `0` | `0.002` | `1.00000064` | `1` | `-1.000000547` | `-1.214353589e-07` | `7.177742791e-13` |
| `128` | `0` | `0.0002` | `1.000000009` | `1` | `-1.000000008` | `-1.256832338e-09` | `7.178396135e-13` |
| `128` | `0.3333333333` | `0.02` | `1.501086116` | `1` | `-1.500983764` | `-0.7504181709` | `7.177591854e-13` |
| `128` | `0.3333333333` | `0.002` | `1.500050207` | `1` | `-1.500049183` | `-0.7500210657` | `7.177591854e-13` |
| `128` | `0.3333333333` | `0.0002` | `1.500003621` | `1` | `-1.500003611` | `-0.7500016525` | `7.178146966e-13` |
| `128` | `0.5` | `0.02` | `2.001242166` | `1` | `-2.001046366` | `-1.000209216` | `7.177591854e-13` |
| `128` | `0.5` | `0.002` | `2.000056085` | `1` | `-2.000054127` | `-1.000002122` | `7.178702077e-13` |
| `128` | `0.5` | `0.0002` | `2.000004063` | `1` | `-2.000004044` | `-1.000000021` | `7.178702077e-13` |
| `128` | `0.6666666667` | `0.02` | `2.501249038` | `1` | `-2.500959113` | `-0.7499690113` | `7.176481631e-13` |
| `128` | `0.6666666667` | `0.002` | `2.500049861` | `1` | `-2.500046961` | `-0.7499836884` | `7.177036743e-13` |
| `128` | `0.6666666667` | `0.0002` | `2.50000348` | `1` | `-2.500003451` | `-0.7499984554` | `7.177036743e-13` |
| `256` | `0` | `0.02` | `1.000043994` | `1` | `-1.000034703` | `-1.145768385e-05` | `-1.098085097e-15` |
| `256` | `0` | `0.002` | `1.00000064` | `1` | `-1.000000547` | `-1.214357576e-07` | `-1.195086857e-15` |
| `256` | `0` | `0.0002` | `1.000000009` | `1` | `-1.000000008` | `-1.25751051e-09` | `-1.123037951e-15` |
| `256` | `0.3333333333` | `0.02` | `1.501086116` | `1` | `-1.500983764` | `-0.750418171` | `-1.110223025e-15` |
| `256` | `0.3333333333` | `0.002` | `1.500050207` | `1` | `-1.500049183` | `-0.7500210655` | `-1.221245327e-15` |
| `256` | `0.3333333333` | `0.0002` | `1.500003621` | `1` | `-1.500003611` | `-0.7500016523` | `-1.054711873e-15` |
| `256` | `0.5` | `0.02` | `2.001242166` | `1` | `-2.001046366` | `-1.000209216` | `-1.110223025e-15` |
| `256` | `0.5` | `0.002` | `2.000056085` | `1` | `-2.000054127` | `-1.000002122` | `-1.221245327e-15` |
| `256` | `0.5` | `0.0002` | `2.000004063` | `1` | `-2.000004044` | `-1.000000021` | `-1.110223025e-15` |
| `256` | `0.6666666667` | `0.02` | `2.501249038` | `1` | `-2.500959112` | `-0.7499690111` | `-1.33226763e-15` |
| `256` | `0.6666666667` | `0.002` | `2.500049861` | `1` | `-2.500046961` | `-0.7499836882` | `-1.443289932e-15` |
| `256` | `0.6666666667` | `0.0002` | `2.500003479` | `1` | `-2.50000345` | `-0.7499984551` | `-1.276756478e-15` |

---

<a id="p493"></a>
## 9. Package 493: Delayed Outgoing-Dipole Backflow, Iso-Tensor Angular-Momentum Sign Bifurcation, and Small-Spin Full Recovery

### 9.1 Tier I — Fixed-Ball Balances, Retarded Cubic Backflow, Small-Spin Recovery, and Weak-Regime Ceiling (Package 493 `BALANCE.md`, `OUT.md`, `CONE.md`, `PAIR.md`, `SHARES.md`, `WINDOW.md`, `REJECTED.md`)

In the exact reflection-invariant equatorial subsector $`N = (\cos u, \sin u, 0)`$ of $`\mathcal{L}_0`$ over $`\mathbb{R}^{1,3}`$, $`D = 1 + \lvert\nabla u\rvert^2 - u_t^2`$, $`P u = (\partial_t^2 - \Delta)u = -u^\mu u^\nu u_{\mu\nu}/D`$, $`e = (1+\lvert\nabla u\rvert^2)/\sqrt{D} - 1`$, $`S = -u_t \nabla u / \sqrt{D}`$, and fixed-ball energy and spatial $`z`$-axis angular momentum obey $`\dot E_R = \int_{\partial B_R} (u_t u_r / \sqrt{D})\,dA`$, $`\dot J_R = -\int_{\partial B_R} (u_\phi u_r / \sqrt{D})\,dA`$.

**Theorem 9.1 (Exact Fixed-Ball Stock Bounds, Outgoing-Dipole Cubic Backflow, and Iso-Tensor Angular-Momentum Sign Bifurcation; `BALANCE.md`, `OUT.md`, `CONE.md`, `PAIR.md`).**
1. *Exact $`S^2`$ stock bounds vs. unconstrained boundary shear flux:* For any admissible smooth $`S^2`$ map, $`\lvert S\rvert^2 + \lvert B\rvert^2 \le e^2`$ ($`B_i = \frac{1}{2}\varepsilon_{ijk} N \cdot (N_j \times N_k)`$) yields
```math
\lvert J_R\rvert \le R\sqrt{E_R^2 - \left(\int_{B_R} \sqrt{\lvert S_r\rvert^2 + \lvert B\rvert^2}\,d^3x\right)^2}, \qquad \lvert J_0 - J_R(t)\rvert \le (R + t)\bigl[E_0 - E_R(t)\bigr]
```
where the second inequality additionally assumes smooth evolution from data constant at rest outside $`B_R`$. By contrast, tangential stress permits instantaneous $`\dot J_R \neq 0`$ at $`\dot E_R = 0`$ (e.g., $`u_t = 0, u = f(r)\sin\theta\cos(\phi + \gamma(r))`$ with $`f' = 0, f\gamma' \neq 0`$ on $`\partial B_R`$).
2. *Strictly outgoing dipole shells and exterior-sourced cubic backflow:* For $`s = r - t, n = x/r`$ and a smooth planar vector supported in $`0<d\le s\le b<R`$, $`F(s) = (f(s), \sigma f'(s), 0)`$ ($`\sigma > 0`$, $`f' = H`$ consisting of a symmetric positive bump followed by a disjoint, sign-reversed copy of half amplitude and double width with zero integral), $`w_F(t,x) = \nabla_x \cdot [F(r-t)/r]`$ is a strictly outgoing linear wave ($`P w_F = 0`$). Use exactly $`(u,u_t)|_{t=0}=\epsilon(w,w_t)|_{t=0}`$ for this wave or a sum on disjoint shells. For one shell set $`I_j=\int(f^{(j)})^2 ds`$. Where the ball has positive energy, $`X_{\mathrm{cm}} = 0, P_R = 0`$ by spatial inversion parity and the leading ratio is $`J_0/E_0 = 2\sigma I_2 / (I_2 + \sigma^2 I_3) + O(\sigma\epsilon^2) > 0`$. Expanding $`u = \epsilon w + \epsilon^3 z + \dots`$ ($`Pz = Q = -w^\mu w^\nu w_{\mu\nu} = \sum_{p=5}^{10} \rho^{-p} Q_p(s,n)`$), for $`t > 3R + b`$ EVERY contributing point of $`Q`$ lies strictly outside $`B_R`$ after linear exit ($`\rho > R, t' > R`$), generating the retarded cubic response
```math
z_F(t, x) = t^{-5} x \cdot K_F + O_R(t^{-6}), \qquad K_F = \kappa_\sigma e_x, \qquad \kappa_\sigma = \frac{32}{15}\left[3\int H(H')^2\,ds + \sigma^2\int H(H'')^2\,ds\right] > 0.
```
3. *Iso-tensor sign bifurcation on exact full-PDE solutions:* Combining six disjoint translated shells — three along $`F`$ and three rotated by $`+\pi/2`$ with cubic-root weights $`b_i^{1/3}`$ satisfying the Vandermonde moment system $`(\sum b_i, \sum h_i b_i, \sum h_i^2 b_i) = (v_0/T^2, -v_1/(5T), v_2/15)`$ with $`(v_0,v_1,v_2)=(0, 1, -1)`$ for $`x`$ and $`\eta(1, -2, 1)`$ ($`\eta = \pm 1`$) for $`y`$ — yields two launches with **identical pointwise initial stress-energy tensor** $`T^{\mu\nu}`$ and positive shell $`J_0`$ on every shell. For $`T \to \infty`$ and $`\epsilon^2 T^{11} \to 0`$ (e.g. $`\epsilon = T^{-6}`$), exact nonlinear energy estimates certify $`u(T\tau, x) / (\epsilon^3 \kappa_\sigma T^{-7}) = x \cdot C(\tau) + O_R(T^{-1} + \epsilon^2 T^{11})`$ in $`C^2`$ on $`\lvert x\rvert \le R`$ with $`C(\tau) = \tau^{-7}(s, \eta s^2, 0)`$ ($`s = \tau - 1`$), giving on compact subintervals of $`0<\tau<\infty`$, uniformly with first $`\tau`$-derivatives ($`\mathcal{V} = 4\pi R^3/3, A_* = \epsilon^3 \kappa_\sigma T^{-7}`$):
```math
\frac{2 E_R(T\tau)}{\mathcal{V} A_*^2} = \frac{s^2(1 + s^2)}{\tau^{14}} + o(1), \qquad \frac{5 T J_R(T\tau)}{\mathcal{V} R^2 A_*^2} = \frac{\eta s^2}{\tau^{14}} + o(1).
```
On every fixed closed subinterval of $`0<s<1/6`$, for sufficiently large $`T`$ in this regime, $`E_R`$ and $`\eta J_R`$ increase strictly. The two energies agree to leading order. On the positive side the limiting absolute spin profile peaks at $`s=1/6`$, where the limiting energy profile is still increasing. On compact subintervals immediately to the right, before the first energy maximum, $`\lvert J_R\rvert`$ therefore decreases while $`E_R`$ increases.

**Theorem 9.2 (Equal-Fraction Tuning, Exact Small-Spin Full Recovery, and Unconditional Weak-Regime Ceiling; `SHARES.md`, `WINDOW.md`).**
1. *Equal recovered fractions and exact full recovery of small initial $`J_0`$:* As $`T\to\infty`$ with $`\epsilon^2 T^{11}\to0`$, at $`\tau_* = 1.1`$ ($`\eta = +1`$), $`J_R/E_R = \frac{2R^2}{5T(1+s_*^2)}[1 + o(1)]`$, so at fixed $`\sigma > 0`$ the recovered spin fraction is smaller than the $`O(\epsilon^4 T^{-14})`$ energy fraction by $`O(1/T)`$. Tuning $`\sigma = \lambda/T`$ across $`\lambda_* = R^2/[5(1+s_*^2)]`$ yields an exact intermediate full-PDE launch with $`J_R(T\tau_*)/J_0 = E_R(T\tau_*)/E_0 > 0`$; tuning $`\sigma = \lambda \epsilon^4 T^{-15}`$ (using the $`O(\sigma\epsilon^4)`$ oddness bound on $`J_0`$) yields an exact full-PDE launch achieving **100% spin recovery** $`J_R(T\tau_*) = J_0 > 0`$ while almost all energy remains outside and the net exterior spin vanishes. For the paired launch at $`\eta=-1`$ with the same initial tensor, one obtains $`J_R(T\tau_*)/J_0\to-1`$.
2. *Weak-regime ceiling after linear exit:* For a finite sum of outgoing dipole shells launched exactly as in Theorem 9.1(2), with linear energy uniformly bounded away from zero and uniformly smooth profiles on a fixed interval $`0 < d \le s \le b < R`$ (without requiring moment cancellation), writing $`v = u - \epsilon w`$ and integrating the quasilinear wave energy $`Y \asymp \|\partial v\|_2`$ via $`Y' \le C\epsilon^2 Y + C\epsilon^3(1+t)^{-2}`$ proves
```math
\sup_{R \le t \le c_0\epsilon^{-2}} \frac{E_R(t)}{E_0} \le C\epsilon^4, \qquad \sup_{R \le t \le c_0\epsilon^{-2}} \frac{\lvert J_R(t)\rvert}{E_0} \le C R \epsilon^4.
```
Thus at any fixed positive $`\lvert J_0\rvert / E_0`$, full energy recovery and full spin recovery are BOTH excluded for sufficiently small $`\epsilon`$ on $`R \le t \le c_0\epsilon^{-2}`$.

### 9.2 Tier II — Verified Numerical Certificates (Tables 22–24)

*Preserved diagnostic and bug-fix record (`packet_493/TEST.md`):* Direct summation of near-cancelling large shifts at $`T = 10^5`$ initially gave `dJ = 0.018185879` at $`\eta = +1`$; reformulating with Newton divided differences resolved cancellation to `0.0181869145` before data sealing. Subsequently, re-derivation caught a constant nonzero-$`f`$ plateau between the two humps of $`H = f'`$ carrying a pure $`\rho^{-10}`$ source term; adding the plateau segment (`plateau` $`\le 1.086 \times 10^{-15}`$) changed `k = 192` readings by `< 4.8e-12` and confirmed all signs and limits identically on both center and full-sphere surface flux runs.

**Table 22 (Package 493 — Outgoing Dipole Initial Integrals, Constant-`f` Plateau Check, and Retarded Cubic Coefficient $`\kappa_\sigma`$ (`k = 96, 192`, $`R = 7, \sigma = 0.04`$)).**
*Confirms exact polynomial degree `5..10` (`noise` $`\le 7.744 \times 10^{-16}`$), exact pure-$`\rho^{-10}`$ constant-$`f`$ plateau (`plateau` $`\le 1.086 \times 10^{-15}`$), all-positive initial shell $`J_0`$ (`initial` $`\le 5.803 \times 10^{-13}`$, `JE = 0.01247486222`), and angular-quadrature match to $`\kappa_\sigma = 182.6676304`$ (`dx` $`\le 1.237 \times 10^{-13}`$, `dy` $`\le 7.260 \times 10^{-16}`$, inverted-source control `wrong = 2`; `source and initial` $`\le 5.803 \times 10^{-13}`$, `packet_493/raw/data.json`).*

| Grid $`k`$ | `noise` | `plateau` | `initial` | $`J_0/E_0`$ | $`\kappa_\sigma`$ | `dx` | `dy` | `wrong` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `96` | `7.194778884e-16` | `9.972777902e-16` | `5.802025527e-13` | `0.01247486222` | `182.6676304` | `1.236788449e-13` | `7.259931046e-16` | `2` |
| `192` | `7.74390643e-16` | `1.085914757e-15` | `1.221245327e-15` | `0.01247486222` | `182.6676304` | `1.110223025e-15` | `2.516834878e-16` | `2` |

**Table 23 (Package 493 — Central Retarded Gradient, Normalized $`E, J`$, and Influx Rates `dE, dJ` at $`\tau = 1.1`$ Across $`T = 10^2 \dots 10^7`$ (`k = 192`)).**
*Demonstrates identical initial launch norms for $`\eta = \pm 1`$ (`norm = 0.7431246064` at $`T = 10^7`$), strict finite-$`T`$ sign transitions (`--` at $`T = 100`$, `+-` at $`T = 1000`$, `++` for $`T \ge 10^4`$ at $`\eta = +1`$), vanishing leading spin for the single-$`x`$-triple control $`\eta = 0`$ (`dJ = -9.575519301e-08`), and exact $`\eta = \pm 1`$ sign reversal of $`J`$ and `dJ` at identical leading $`E`$ and `dE` (`two grids` $`\le 2.876 \times 10^{-13}`$, `central limit` $`\le 9.649 \times 10^{-6}`$).*

| Scale $`T`$ | $`\eta`$ | $`x`$ | $`y`$ | Norm. $`E`$ | Norm. $`J`$ | `dE` | `dJ` | `norm` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `100` | `-1` | `0.07981333346` | `0.07923306779` | `0.01264804723` | `-0.05031034372` | `-0.1113489721` | `0.5613620894` | `0.6037803997` |
| `100` | `0` | `0.08174998912` | `0.0001129168372` | `0.006683073471` | `0.0005236425216` | `-0.008226768448` | `-0.007630505812` | `0.3565252178` |
| `100` | `1` | `0.08368664477` | `-0.07900723412` | `0.01324559756` | `0.05172083411` | `-0.1180730856` | `-0.5789406856` | `0.6037803997` |
| `1000` | `-1` | `0.05462186603` | `0.007290457821` | `0.003036699024` | `-0.009890532265` | `0.0152231813` | `0.07094460685` | `0.7297086622` |
| `1000` | `0` | `0.05466677343` | `-4.520960114e-05` | `0.002988458161` | `6.749261731e-05` | `0.01754104087` | `-0.0009388175877` | `0.3700750211` |
| `1000` | `1` | `0.05471168082` | `-0.007380877023` | `0.003047845364` | `0.01003673073` | `0.01514256572` | `-0.07289509605` | `0.7297086622` |
| `10000` | `-1` | `0.05165195317` | `-0.003840653201` | `0.002682674883` | `-0.003390225813` | `0.01961337356` | `-0.009737890285` | `0.7417879178` |
| `10000` | `0` | `0.05165416781` | `-5.13378895e-06` | `0.002668153078` | `6.900150177e-06` | `0.0190046003` | `-9.556906155e-05` | `0.3714143299` |
| `10000` | `1` | `0.05165638244` | `0.003830385623` | `0.002683053701` | `0.003404403585` | `0.01961445003` | `0.009547626879` | `0.7417879178` |
| `100000` | `-1` | `0.05134948247` | `-0.005001990942` | `0.002661789264` | `-0.002709323112` | `0.01984619467` | `-0.01820588047` | `0.7429921774` |
| `100000` | `0` | `0.05134968021` | `-5.195575589e-07` | `0.002636789658` | `6.915218093e-07` | `0.01913683364` | `-9.573675857e-06` | `0.3715481093` |
| `100000` | `1` | `0.05134987795` | `0.005000951827` | `0.002661819485` | `0.002710735605` | `0.01984639761` | `0.01818691449` | `0.7429921774` |
| `10000000` | `-1` | `0.05131614859` | `-0.005130284732` | `0.002659666928` | `-0.002634073001` | `0.01986930916` | `-0.01914190455` | `0.7431246064` |
| `10000000` | `0` | `0.05131615054` | `-5.20237779e-09` | `0.002633347307` | `6.916875369e-09` | `0.01915121881` | `-9.575519301e-08` | `0.3715628234` |
| `10000000` | `1` | `0.05131615249` | `0.005130274327` | `0.002659667221` | `0.00263408712` | `0.0198693113` | `0.01914171496` | `0.7431246064` |

**Table 24 (Package 493 — Direct Full-Sphere Boundary Flux Integration at Fixed $`T = 10^7`$ Across $`\tau \in \{1.1, 1.17, 1.2\}`$ (`raw/surface.json`)).**
*Tracking ONE fixed start per sign $`\eta = \pm 1`$ directly via boundary flux integrals confirms the predicted three-stage sign progression at $`\eta = +1`$: `(+, +)` at $`\tau = 1.1`$, `(+, -)` at $`\tau = 1.17`$ (between the $`s = 1/6`$ spin peak and the later energy peak), and `(-, -)` at $`\tau = 1.2`$, with exact `dJ` reversal at $`\eta = -1`$ (`surface limit` $`\le 9.649 \times 10^{-6}`$, `truncations` $`\le 3.723 \times 10^{-13}`$, `surface and center` $`\le 3.758 \times 10^{-13}`$; `order = 1, 2` match to `13` digits).*

| $`\tau`$ | $`\eta`$ | `order` | `dE` | `dJ` |
|---:|---:|---:|---:|---:|
| `1.1` | `-1` | `1` | `0.01986930916` | `-0.01914190455` |
| `1.1` | `1` | `1` | `0.0198693113` | `0.01914171496` |
| `1.1` | `-1` | `2` | `0.01986930916` | `-0.01914190455` |
| `1.1` | `1` | `2` | `0.0198693113` | `0.01914171496` |
| `1.17` | `-1` | `1` | `0.0004268345386` | `0.0006490824409` |
| `1.17` | `1` | `1` | `0.0004268344662` | `-0.0006491550987` |
| `1.17` | `-1` | `2` | `0.0004268345386` | `0.0006490824407` |
| `1.17` | `1` | `2` | `0.0004268344662` | `-0.0006491550986` |
| `1.2` | `-1` | `1` | `-0.004154057634` | `0.005195086449` |
| `1.2` | `1` | `1` | `-0.004154058213` | `-0.005195135106` |
| `1.2` | `-1` | `2` | `-0.004154057634` | `0.005195086449` |
| `1.2` | `1` | `2` | `-0.004154058213` | `-0.005195135106` |

---

## 10. Structural Synthesis Across Packages 486–493

Uniting Packages `486–493` clarifies both the **internal causal mechanisms** and the **sharp structural obstructions** of the unmodified pure-root action $`\mathcal{L}_0 = 1 - \sqrt{D}`$ across four interlocking fronts:

1. **Coherent multi-band return without autonomous error correction in the short-contact map (§§2–3, Packages `486–487`):** The Paper CXI rebound of $`G`$ from `0.205%` to `8.013%` is genuinely collective — `6` dyadic bands feed $`G`$ simultaneously at `10` of `24` contacts while the `n >= 512` tail opposes — yet its sign reversal is a geometric origin-pass of complex amplitude $`\beta_j`$ (`cos = 0.969`) rather than global phase locking (`R_S = 0.015`, lower temporal coherence than during depletion). Crucially, numerical continuous-arc/intra-kick bounds (`floorU >= 0.481`, `floorK >= 0.8949`), symplectic form conservation, the oscillatory far-tail counterexample, linearized `6`-band norm growth (`lo > 1.001`, `arcmin > 1.00098` after output time-shift subtraction), and the `3`-contact positive-definite witness $`B > 0`$ exclude autonomous reversal and monotone phase correction in the tested windows and directions: modal phase contraction (`0.498`) occurs by transferring error into modal amplitudes (`0.893`).
2. **Genuine 3+1D thin-tube kinematics, fibre holonomy, rank loss, and collision-induced angular splitting (§§4, 6, 7, Packages `488, 490, 491`):** Moving from the reduced 1D map to exact 3+1D local solutions via the inverse-graph equation $`(\mathcal{J}_\gamma + \Delta_\sigma) Z = 0`$ reveals three sharp geometric phenomena on a single embedded non-planar periodic string (`n = 101`): (i) leading axis and energy-density return at `1` cycle coexisting with `1`-cycle (`m = 101, H = -1`) vs. `101`-cycle (`m = 99, H = +1`) first-order individual colour-fibre return on the protected cycle grid (§4); (ii) exactly matched initial budgets with equal power spectra and squares of the unmodulated fast profiles separating leading `1/32`-energy concentration ($`r\downarrow0`$ then $`K\to\infty`$) from a global smoothness obstruction by $`t_* = 5\pi\ell/(16K)`$ (§6); and (iii) zero-initial-velocity collisions of non-commuting transverse deformations generating the leading-wave vorticity balance $`\partial_\tau j = \partial_x k`$ and exact finite-thickness local events where cross-section area and orthogonality return simultaneously while principal axes stretch (limiting `11/9, 9/11` for `a = 0.1`) and colour fibres counter-rotate (§7).
3. **Long-range logarithmic column transmission vs. conditional pure-tension energy quantization (§§5, 8, Packages `489, 492`):** On the exact boosted degree-one column (§5), infinite radial $`w`$-volume forbids finite-energy non-dispersive translation modes yet enforces universal $`1/\log(L/R)`$ far-field transmission and pointwise zero-momentum two-ring directional interference (`2x` bright doubling vs. $`O(L^{-2})`$ dark front energy), whereas bending the column into a physical ring immediately triggers $`-m_x/(KHd)`$ curvature acceleration. For isolated subsequential limits with bounded tube energy around a spatially closed minimal worldsheet $`\Sigma`$ with independent normal curvatures and annular isolation gap (§8), pure-tension stress balance plus the full $`S^2`$ graph-volume variation and Calderon–Zygmund weak-$`L^1`$ compactness quantize resting line energy strictly to parity-constrained integer multiples $`\mu = 4\pi(\lvert q\rvert + 2k)`$ (with single-solution $`O(\eta_\epsilon)`$ stability for normalized interior tests under uniform independence on a larger patch), while folded caps ($`\dot Q_Z(0)/L \to -4\pi\sin^2\beta`$) and exact straight helical waves ($`4\pi(1+c^2)`$) prove that dynamical history and pure tension are both essential.
4. **Nonlinear exterior-sourced backflow and the weak-regime recovery ceiling (§9, Package `493`):** Purely outgoing equatorial dipole shells with zero incoming linear waves self-generate genuine delayed joint influx of energy and spatial angular momentum from the exterior cubic source $`Q = -w^\mu w^\nu w_{\mu\nu}`$. Even identical pointwise initial $`T^{\mu\nu}`$ and all-positive shell $`J_0`$ admit opposite late angular-momentum signs (`η = ±1`), distinct leading post-zero spin and energy peaks (`s = 1/6` vs. later $`E_R`$ peak), and, under separate tuning as $`T\to\infty`$ with $`\epsilon^2 T^{11}\to0`$, exact 100% recovery of a tiny $`J_0 \propto \epsilon^6 T^{-15}`$; yet for the uniformly smooth outgoing families of Theorem 9.2(2), the bound $`E_R(t)/E_0 \le C\epsilon^4`$ across $`R \le t \le c_0\epsilon^{-2}`$ proves that strong energy recovery or order-one spin return lies strictly outside the weak perturbative regime.

---

## 11. Tier III — Unified Exclusion & `OPEN` Ledger (Packages 486–493)

All `26` open mathematical problems sealed verbatim in `packet_486..493/OPEN.md` (`3 + 3 + 3 + 3 + 4 + 3 + 4 + 3 = 26`) are preserved without overclaiming closure, alongside the explicit exclusion boundaries recorded in `packet_486..493/REJECTED.md` (no global phase synchronization, no intensity-fixed phase permutation, and no inference of center/full-profile/energy return from single-mode weight gain in §2; no universal phase contraction on $`\mathbb{R}`$, no inference of growth for all spatial perturbations from 6-band modal growth, and no interval-arithmetic continuum certification of 512-mode phase matrices in §3; no 3D map from a bare string without transversal variations, no fibre return from cross-section moment return, and no uniform global exterior smoothness up to $`KT`$ in §4; no finite-energy constant-$`r`$ mode, no spontaneous symmetry breaking from prepared two-ring data, no constant core energy stock from conserved full-section charge, and no curved-ring recurrence from straight periodic images in §5; no global exterior lifespan for `B`, no continuation across zero Jacobian, and no exact 3D-momentum spectrum identity after modulation in §6; no return of principal lengths from area-plus-angle return, no spontaneous mirror breaking, no exact Noether-charge status for $`j`$, and no global exterior lifespan up to return in §7; no single-slice quantization, no straight-wave quantization without pure tension, no removal of the annular isolation gap, and no existence proof of global isolated closed-loop sequences in §8; no bound $`\lvert\dot J_R\rvert \le R\lvert\dot E_R\rvert`$ on fluxes, no unique spin sign from pointwise initial $`T^{\mu\nu}`$, no shared energy–spin peak, and no full energy recovery from small-spin recovery in §9).

**Table 25 (Unified `26`-Item `OPEN` Ledger Across Packages `486–493`).**
*Each English summary refers to its bundled `packet_<NNN>/OPEN.md` source inside `PAPER_CXII_PRIMARY_INPUTS.zip` and carries status `OPEN`.*

| Open ID | Pkg | Unresolved Pure-PDE Problem | Archive Source | Status |
|---|---:|---|---|---|
| `OPEN-486.1` | 486 | Determine the sensitivity to small phase perturbations in the profile reached at `j = 232`: whether coherence persists after pure time-shift correction and whether error shrinks on the next rebound (initiated in Package `487`). | `packet_486/OPEN.md` | OPEN |
| `OPEN-486.2` | 486 | Explain why residue classes `1` and `2` mod `4` dominate the rebound transfer, comparing instantaneous responses on free rotations of a single slice against the contact-evolved sequence. | `packet_486/OPEN.md` | OPEN |
| `OPEN-486.3` | 486 | Determine whether a later near-full recurrence or center-swing amplitude return occurs, and establish long-time agreement between the short-contact map and the unmodified full $`S^2`$ action. | `packet_486/OPEN.md` | OPEN |
| `OPEN-487.1` | 487 | Determine whether a subsequent contact regime can return phase-to-amplitude error back into phase with opposite sign, measuring separate pure-angle and pure-radial perturbation transfer and multi-pass boundedness of observable swing. | `packet_487/OPEN.md` | OPEN |
| `OPEN-487.2` | 487 | Determine whether a genuinely closed nearby periodic profile exists whose errors alternate contraction and expansion without net per-cycle accumulation (the present pair has no established full cycle). | `packet_487/OPEN.md` | OPEN |
| `OPEN-487.3` | 487 | Resolve individual phase errors above mode `511`, alternative kick strengths, finite contact duration, and the bridge to the unmodified full $`S^2`$ PDE over this horizon. | `packet_487/OPEN.md` | OPEN |
| `OPEN-488.1` | 488 | Compute the second-order $`O(r^2)`$ discrepancy at the first full colour-fibre return, isolating the component irreducible under small period shifts, rigid axis motion, and longitudinal reparametrization. | `packet_488/OPEN.md` | OPEN |
| `OPEN-488.2` | 488 | Determine whether the exterior transition to the quiet vacuum pole extends as a smooth global solution over a horizon uniform in $`r`$ (the local inverse-graph argument does not control the rank-loss zone). | `packet_488/OPEN.md` | OPEN |
| `OPEN-488.3` | 488 | Classify all cross-section transport angles admitted by general solutions of $`(\mathcal{J}_\gamma + \Delta_\sigma) Z = 0`$ at fixed linking sign on the same limiting loop beyond the integer-$`m`$ family. | `packet_488/OPEN.md` | OPEN |
| `OPEN-489.1` | 489 | At a fixed nonzero amplitude $`\epsilon`$ for the two-ring launch, determine whether the suppressed dark direction stays small as $`L \to \infty`$, controlling smooth lifespan and nonlinear generation of a nonzero projection (comparing leading radial width shift and twist by parity). | `packet_489/OPEN.md` | OPEN |
| `OPEN-489.2` | 489 | Determine what carries the compensating axial momentum outside the two front windows at nonlinear order (beyond the leading front-layer asymptotic law). | `packet_489/OPEN.md` | OPEN |
| `OPEN-489.3` | 489 | On a closed freely bending ring, obtain a full-circuit time estimate accounting for the curvature acceleration $`-m_x/(KHd)`$ (until then, the periodic image sum remains a straight-column control). | `packet_489/OPEN.md` | OPEN |
| `OPEN-490.1` | 490 | At the critical antiderivative range `2`, determine whether frame-motion corrections or second-order thickness terms decide regularity, requiring a coupled $`(K, r)`$ limit rather than the sequential limit. | `packet_490/OPEN.md` | OPEN |
| `OPEN-490.2` | 490 | Under positive compression margin throughout a fast cycle, determine whether slow shape drift accumulates over many fast cycles (comparing $`P(u)W(u), P(v)W(v)`$ at first order and full $`O(r^2)`$ remainder next). | `packet_490/OPEN.md` | OPEN |
| `OPEN-490.3` | 490 | Determine whether the exterior transition of sequence `B` admits a uniform smooth lifespan over multiple fast cycles at matched full Noether budgets (the upper lifespan bound for `A` does not furnish a lower bound for `B`). | `packet_490/OPEN.md` | OPEN |
| `OPEN-490.4` | 490 | Determine how the rank-loss threshold changes when comparable fine-scale counter-propagating structure is placed on the loop axis tangents themselves rather than only on neighbouring colour fibres. | `packet_490/OPEN.md` | OPEN |
| `OPEN-491.1` | 491 | Compute the first correction to the vorticity balance $`\partial_\tau j = \partial_x k`$ from slow background curvature and finite thickness $`r`$, separating normal-frame rotation from colour-disk boundary flux. | `packet_491/OPEN.md` | OPEN |
| `OPEN-491.2` | 491 | Starting from purely circular sections with purely isotropic initial size velocity (where the leading law gives $`B = 0`$), determine the first asymptotic order at which axis curvature alone generates a second deformation direction. | `packet_491/OPEN.md` | OPEN |
| `OPEN-491.3` | 491 | Determine whether a uniform smooth exterior lifespan exists for the full compact global Cauchy data up to the exact simultaneous area–orthogonality return events. | `packet_491/OPEN.md` | OPEN |
| `OPEN-492.1` | 492 | Establish whether a sequence of smooth global solutions on a common positive time interval exists around a closed non-planar minimal $`\Sigma`$ controlling both all colours and the annular isolation gap (local discs of Packages `488–491` do not cover the vacuum transition). | `packet_492/OPEN.md` | OPEN |
| `OPEN-492.2` | 492 | Determine when a folded-cap profile with an incomplete double sheet loses isolation, how much energy radiates away, and whether relaxation toward an allowed parity level $`4\pi(\lvert q\rvert + 2k)`$ occurs. | `packet_492/OPEN.md` | OPEN |
| `OPEN-492.3` | 492 | Determine whether additional concentrated stress measures on degenerate curvature directions of $`\mathrm{II}`$ can be ruled out without assuming zero $`S`$-mass on those directions. | `packet_492/OPEN.md` | OPEN |
| `OPEN-492.4` | 492 | Determine whether the annular energy-gap isolation hypothesis can be weakened to a control solely on normal components of the graph flux and oriented area including all boundary contributions. | `packet_492/OPEN.md` | OPEN |
| `OPEN-493.1` | 493 | Determine the optimal joint recovery fractions of $`E`$ and $`J`$ for genuinely nonlinear launches at fixed positive $`\lvert J_0\rvert / E_0`$ (Theorem 9.2 excludes only the weak perturbative regime $`t \le c_0\epsilon^{-2}`$). | `packet_493/OPEN.md` | OPEN |
| `OPEN-493.2` | 493 | Determine whether delayed joint energy and angular-momentum backflow persists if pointwise radial energy flux $`S_r \ge 0`$ is additionally imposed everywhere on the initial slice alongside zero incoming linear waves. | `packet_493/OPEN.md` | OPEN |
| `OPEN-493.3` | 493 | Determine whether a single fixed launch without subsequent external inputs can reproduce multiple late influx intervals with an energy fraction bounded away from zero (the moment-cancelled family retunes the initial data when shifting $`T`$). | `packet_493/OPEN.md` | OPEN |

---
