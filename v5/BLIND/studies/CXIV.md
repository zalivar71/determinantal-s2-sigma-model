# Study CXIV

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action, Dynamical Regimes, and Limit Hierarchy

We study smooth classical maps $`N : \mathcal{M} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on flat Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta),\ \eta = \mathrm{diag}(-1,1,1,1)`$ governed by the unmodified, potential-free determinantal root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

Use signature $`(-,+,+,+)`$, $`V=N_t`$ and $`G=(\partial_i N)_{i=1}^3`$ with tangent vectors as columns. Both $`M`$ and $`\Lambda`$ act on the two-dimensional tangent plane. The exact symmetric stress-energy tensor $`T^{\mu\nu} = \eta^{\mu\nu} - \sqrt{D}\,g^{\mu\nu}`$ obeys exact local conservation $`\partial_\mu T^{\mu\nu} = 0`$, with canonical momentum $`\Pi = \Lambda N_t`$, $`\Lambda = d M^{-1}`$, $`M = I + G G^\top - V V^\top`$, $`d = \sqrt{\det M} = \sqrt{D}`$, energy density above vacuum $`e = T^{00} = K + d - 1`$, normal pressure $`P_n = T_{nn} = U_n + 1 - d`$, and flux-area complex pairing $`-S_n + i\omega_n = \bar{u} w`$ where $`u, w`$ encode $`\Lambda^{1/2} V`$ and $`\Lambda^{1/2}\partial_n N`$ in an oriented tangent frame. Here $`K=|u|^2`$, $`U_n=|w|^2`$, $`b=\mathrm{tr}\Lambda-2`$ and $`v_n=S_n/e`$. Set energy-weighted quotients to zero in vacuum. Packages `502–509` investigate four interlocking dynamical frontiers of this single unmodified action:

1. **Nonlinear instability, global mechanical obstructions, and exact two-tangent refocusing (§§2–4, Packages `502–504`):** Enlarged-period nonlinear escape from the helical-meridional swing with regular-slice opposite-winding phase slips and compression rebounds (§2); exact finite-energy three-width false returns, rank-resolved moving-plane energy-share balance, two-width speed ceiling optimal in the scalar relaxation $`12 - 8\sqrt{2}`$, and hidden-sign causal splitting (§3); and exact two-tangent sine-Gordon refocusing, higher-integral $`H^2 \times H^1`$ orbital stability, and non-periodic finite-strip escape (§4).
2. **Open-space counterpropagating encounters on degree $`m`$ holomorphic columns and dynamical scale reaction (§§5–6, Packages `505–506`):** Free-space counterpropagating high-frequency packets on the static holomorphic map $`N_0`$ ($`m = 7, d = 3, R^2 = 160, r_*^2 = 120, \nu = 2, h_* = -2`$), exact rational radial frequency splitting $`\Delta = -240`$ with finite-energy closed-tube compactification (§5), and the exact second-order scale-mode wave equation separating initial contraction from universal one-sided secular expansion drift (§6).
3. **High-frequency contact interactions, finite-phase-shift envelope PDEs, and reverse radial-mode currents (§§7–8, Packages `507–508`):** Sequential weak-amplitude then high-frequency limits separating signed local contact deformation from angle-blind quartic phase delay, coherent $`P_2`$ excitation, and axial work-flux moments (§7); followed by the finite-phase-shift scaling $`\epsilon = \sqrt{\gamma h}`$ ($`n\epsilon^2 = \gamma`$ fixed) yielding a conditionally lifted coupled radial-oscillator envelope PDE with exact ray-wise polarization conservation and analytic narrow-contact reverse energy current (§8).
4. **Three-lobe transverse impulse transfer and persistent-overlap spreading (§9, Package `509`):** Two-neighbor encounters separated in time by $`\Delta = \pi/4`$ inducing the exact unitary Fourier-phase map $`T = \mathcal{F}^* D_1 \mathcal{F} D_1`$, restoring signed impulse transfer, a persistent-overlap floor in the limiting map for $`0<k<\pi`$, $`d>2\sin(k/2)`$ forcing unbounded quadratic neighbor variance growth, finite-width comparisons, and full-field excess-work momentum extraction via saturated radial rulers.

**Symbol-disambiguation notice:** Local symbols reused across sections ($`a, b, c, d, e, f, g, h, j, k, l, m, n, p, q, r, s, t, u, v, w, x, y, z, A, B, C, D, E, F, G, H, I, J, K, L, M, N, P, Q, R, S, T, U, V, W, X, Y, Z, \alpha, \beta, \gamma, \delta, \epsilon, \eta, \theta, \kappa, \lambda, \mu, \nu, \rho, \sigma, \tau, \phi, \chi, \psi, \omega`$) follow each section's explicit local definitions (e.g., $`d`$ denotes Floquet half-trace in §2, $`\sqrt{D}`$ in §3, column orbit parameter $`d = -c(r_*) = 3 + \kappa/n`$ in §§5–8, and unitary step distance $`\|(T - I)a_b\|`$ in §9; $`\alpha_\pm`$ in §5 denote radial frequency shifts while the action parameter remains strictly $`\alpha = 0`$ throughout; $`D_\sigma`$ in §7 denotes dimensionless phase delay while $`D_\sigma = \partial_\tau + \sigma\partial_\phi`$ in §8 denotes directional transport; $`k`$ denotes azimuthal wavenumber $`2`$ in §§2, 4, axial Fourier variable in §5, and contact phase dose in §§8–9).

### 1.2 Sealed Provenance, Curated Archive, and Two-Tier Verification Scope

Source citations refer to the full sealed packages. For strict single-provenance lightweight Markdown-only archival and zero-leak hygiene, `PAPER_CXIV_PRIMARY_INPUTS.zip` omits workflow-linked notes (`FREEZE.md`, `PLAN.md`, `README.md`, `REPRO.md`, `TABLES.md`), `INPUTS.sha256`, `source table`, `7` rendered figures (`502/swing.svg`, `502/swing.png`, `504/swing.png`, `505/swing.png`, `506/swing.png`, `508/return.png`, `509/path.png`), `46` primary repository `science/*` scripts (`8` in `502`, `5` each in `503, 504, 506`, `6` each in `505, 508`, `4` in `507`, `7` in `509`), and `22` derivation/registration `.md` files carrying internal repository cross-links or workflow metadata (`502/ANGLES.md, ESCAPE.md`; `503/CUT.md, FALSE.md`; `504/BOUND.md, MEET.md`; `505/FREE.md, MEET.md, PATH.md`; `506/DRIFT.md, FAST.md, SCALE.md, SIGN.md, START.md`; `507/CONTACT.md, LOCAL-START.md, LOCAL.md, NEXT.md`; `508/LIMIT.md, READ.md`; `509/PATH.md, READ.md`). All `176` primary `SHA256SUMS` digests remain verbatim inside the bundled `packet_502..509/SHA256SUMS` seals and the exact disjoint partition (`45 + 131 = 176`) in `manifest.json`, and all pure-PDE setups, theorems, proof sketches, preregistration/self-correction records, and `24` open problems are reproduced cleanly in Sections 2–11.

This monograph is the series' eighteenth **eight-package** consolidation, uniting eight consecutive `original local review` sealed primary packages forming an unbroken parent chain from Paper CXIII (`Package 501`, `259e7a1f8`):

- **Package 502** (`packet_502/`, `original local review`, sealed commit `c41a7d8f1b2b1cdc337ffd121a53ca63ed3ce62b`, preregistration `28735f0f1289a0c57255aff0fa43cf4aeb16315c`, stages `8288a6bb1`, `df002e37d`, `332c5fe4e`, scientific parent `259e7a1f81bdccd3178f42c53763503e537f242e`),
- **Package 503** (`packet_503/`, `original local review`, sealed commit `8dd068ca0397a7466edfd07ef9fcfdfc8a08bcc5`, preregistration `fa0ac24f6588b66eb232aad18252c4f4f0285b0c`, stages `23c76f39e`, `0f7739f82`, scientific parent `c41a7d8f1b2b1cdc337ffd121a53ca63ed3ce62b`),
- **Package 504** (`packet_504/`, `original local review`, sealed commit `a302ac08a86c877b1ab90c5ed35f4908dd957dbf`, preregistration `3e17e189f51bedd4038af1b524e41cc49a471864`, stages `509996ee8`, `84656f2db`, scientific parent `8dd068ca0397a7466edfd07ef9fcfdfc8a08bcc5`),
- **Package 505** (`packet_505/`, `original local review`, sealed commit `6dd553f3638e179b05f6fa6b81f452ec9de56405`, preregistration `2daf35d21eff934296fde763efd2b0732995ecce`, stages `8ed14fce4`, `783a26787`, `414aae297`, scientific parent `a302ac08a86c877b1ab90c5ed35f4908dd957dbf`),
- **Package 506** (`packet_506/`, `original local review`, sealed commit `112c3c5c626f21b4605ec778672f3a9cc9a079f9`, preregistration `7ebcec8337f673b34202c05249c0da76160ec5fd`, stages `5cb398b71`, `ff3563e74`, `cbfd3ab56`, scientific parent `6dd553f3638e179b05f6fa6b81f452ec9de56405`),
- **Package 507** (`packet_507/`, `original local review`, sealed commit `020d6b4cf4a7bab0d465894487984f126ae16ef7`, preregistration `c3701550bfe04807094983ff03608be58620d0e3`, stages `f91909729`, `3686a6215`, `de4fc6fe1`, scientific parent `112c3c5c626f21b4605ec778672f3a9cc9a079f9`),
- **Package 508** (`packet_508/`, `original local review`, sealed commit `ba042633d0030ebbe560ddcd328aaf11cace3060`, preregistration `b91d0eafce4873d1975b5be433a57032a0e706f2`, stages `159295de1`, `16e70a4f8`, scientific parent `020d6b4cf4a7bab0d465894487984f126ae16ef7`),
- **Package 509** (`packet_509/`, `original local review`, sealed commit `195bbdd85aefee161a04df0fabac87f7a975ba5a`, preregistration `d4b80d088e40fccb5073385c2ac4f8077ed8fe7e`, stages `1c70c90b7`, `cb414fb03`, scientific parent `ba042633d0030ebbe560ddcd328aaf11cace3060`).

The accompanying archive `PAPER_CXIV_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **45 of 176** source `SHA256SUMS` entries (`37` clean verbatim pure-PDE `.md` files — including all `8` `OPEN.md`, all `8` `REJECTED.md`, all `8` `TEST.md`, and `13` derivation/addendum/correction `.md` files — plus all `8` clean verbatim primary JSON certificates `packet_502..509/raw/data.json`), together with all `8` verbatim `SHA256SUMS` manifests and root `manifest.json` (`54` ZIP members total, fixed UTC timestamp `2026-12-20 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders).

**Honest scope of independent recomputation vs. primary-archive audit (`verify_paper_cxiv.py`):**

- **Recomputed independently from scratch in pure Python stdlib:**
  - *Package 502:* Pure-stdlib Gauss–Legendre elliptic period $`T = 4 H K(m)/k`$, RK4 Floquet monodromy at $`q = l/2`$ reproducing $`d = -1.91580174921`$ and growth factor $`\exp(2\,\mathrm{arccosh}(-d)) = 12.6018318263`$, exact algebraic relations `work = 1/cos(theta) - 1` and `D = 1/cos(theta)^2`, and contour winding sums across all `14` runs (`113` checkpoint rows).
  - *Package 503:* Pure-stdlib bisection + Gauss–Legendre recomputation of all `3` false-return roots $`z_i`$, exact Jacobian `2 b_1 b_2 b_3 = 0.0410108396667`, all `3` rows of `limit`, exact $`\mathbb{Z}[\sqrt{2}]`$ optimality identity $`(1 - \lambda/2)^2 = 2\lambda`$ for $`\lambda = 6 - 4\sqrt{2}`$, and 2D Gauss–Legendre recomputation of `square(48, 3, 3.5)` and `square(48, 3, 5.0)` (`mass, read, law`).
  - *Package 504:* Pure-stdlib Gauss–Legendre recomputation of $`P_0 = 2 K((s/K)^2)/K`$, and for every $`\delta \in \{0, 0.15, -0.3, 0.3\}`$: exact $`B(\delta)`$, $`M(\delta)`$, $`P(\delta)`$, `peak`, `turn`, `drift`, `Qy`, plus independent-clock local periods and RK4 endpoint angles in `local`.
  - *Package 505:* Exact `Fraction` power-series recomputation of `V = [1, 0, 4, -72, 196/3]`, `h = [-2, -40, 240]`, `alpha = [-2105/4, -185/4]`, and `split = -240`, exact analytic check of the closed-form splitting formula $`\Delta(m, d)`$ at $`(m = 7, d = 3)`$, and exact algebraic verification across all `162` axial curve rows and `321` window rows.
  - *Package 506:* Pure-stdlib bisection of $`L(x)`$ gives the universal fast-time root to 15 decimal places (`1.450423261169425`). The sealed JSON estimate `zero = 1.450423261211208` differs by less than $`4.2\times10^{-11}`$. The `cross_153600` bound uses the recomputed root. Other checks include pure-stdlib 48-node and 96-node Gauss–Legendre recomputation of all `16` rows of `axis`, and exact algebraic identities across all `12` cases and `65` plateau-encounter slices.
  - *Package 507:* Pure-stdlib 32×32 trigonometric recomputation of all `4` rows of `local` (exact `space`, `time`, `quartic = 1/2`, and determinant error), exact trapezoidal quadrature recomputation of both `geometry` grids (`res = 512, 1024`: `lam, d0, avg, side, returns`), and exact algebraic verification across all `32` `phase` and `8` `flux` rows.
  - *Package 508:* Pure-stdlib 55-digit `Decimal` power-series recomputation of `m0, m2, mc` for all `16` rows of `thin`, plus pure-stdlib quadrature recomputation of `e0, j02` (with `e2, coh` checked against `m2, mc` and `net` against `de0`) on `thin` and full consistency/convergence audit across all `14` finite-width `cases` (`176` rows total).
  - *Package 509:* Exact closed-form recomputation of commutator constant $`c(b) = (8b/(5\sqrt{5}))e^{-4b^2/5}`$, first kick $`K_{1,0} = -\sqrt{2} k b e^{-b^2}`$, spectral edge $`c_* = 2\sin(k/2)`$, and pure-stdlib 2D Gauss–Legendre recomputation of the exact double integral `direct(b, k)` (`c` and `check`) across all `(b, k)` pairs, alongside exhaustive audits of all `567` rows (`exact`, `small`, `finite`).
- **Audited directly against archived `raw/data.json`:** DOP853 spectral PDE evolutions (`n = 128, 192, 256`) in Package `502`; compact-cutoff product-octant linear shots, 128-point random metric tests, and 513-slice Cauchy jets in Package `503`; full vector $`S^2`$ and scalar sine-Gordon DOP853 evolutions (`n = 40, 64`) in Package `504`; Hermite-basis radial diagonalizations (`dim = 10, 16`, `n = 9600..614400`) in Packages `505` and `506`; circular-ray retarded phase integrals and centered-difference axial work fluxes in Package `507`; Hermite-split finite-width ray-mode evolutions (`32x32 .. 160x160`) in Package `508`; and `4096 / 8192`-point FFT limiting-map iterations and `24x64 .. 56x144` three-lobe finite-width simulations in Package `509`.

> [Line omitted in this extract.]

---

<a id="p502"></a>
## 2. Package 502: Nonlinear Long-Wave Escape, Opposite-Winding Amplitude Zeros, and Compression Rebounds

### 2.1 Tier I — Energy-Coordinate Parametrization, Nonlinear Escape, Phase-Slip Winding, and Axis Rebounds (`ANGLES.md`, `ESCAPE.md`, `SLIP.md`, `BOUNCE.md`)

Consider the exact helical-meridional class $`N = (\sin f\cos kx, \sin f\sin kx, \cos f)`$ on an enlarged spatial $`y`$ period $`2\pi/q`$ with $`K = 1 + k^2\sin^2 f`$, $`A = \sqrt{K}`$, $`B = A_f/A`$, $`W = 1 + f_y^2 - f_t^2 > 0`$, $`h = A(1 + f_y^2)/\sqrt{W}`$, $`J = -A f_t f_y/\sqrt{W}`$, and constant spatial mean $`H = \langle h\rangle`$.

**Theorem 2.1 (Energy-Coordinate Angle System and Nonlinear Departure from the Homogeneous Swing; `ANGLES.md`, `ESCAPE.md`).**
1. *Exact singularity-free moving-label parametrization:* Defining the periodic energy-label coordinate $`a`$ by $`H\,da = h\,dy - J\,dt`$ and setting $`Y(t,a) = y`$, $`F(t,a) = f(t, Y)`$, $`Z = Y + iF`$, $`c = A(F)/H`$, dots denoting $`\partial_t|_a`$, the exact PDE is equivalent on $`Y_a > 0`$ to the unit-modulus characteristic decomposition $`\dot{Z} + c Z_a = e^{i(\theta+\psi)}`$, $`\dot{Z} - c Z_a = -e^{i(\theta-\psi)}`$ and first-order system
```math
\ddot{Z} = (c^2 Z_a)_a - i c c_F \lvert Z_a\rvert^2, \qquad
\begin{cases}
\dot{\theta} = c\psi_a, \qquad \dot{\psi} = c\theta_a - B\cos\theta\cos\psi,\\
\dot{F} = \cos\theta\sin\psi, \qquad \dot{Y} = -\sin\theta\sin\psi,
\end{cases}
```
which preserves the geometric constraint $`\partial_t(Z_a - e^{i\theta}\cos\psi/c) = 0`$ identically once satisfied at $`t = 0`$. While $`\cos\theta > 0`$ and $`\cos\psi > 0`$, physical fields and extremal $`x`$ amplitudes are recovered by
```math
Y_a = \frac{\cos\theta\cos\psi}{c}, \qquad f_y = \tan\theta, \qquad f_t = \frac{\sin\psi}{\cos\theta}, \qquad W = \frac{\cos^2\psi}{\cos^2\theta}, \qquad a_\pm = \cos\theta\sin\psi \pm i\frac{k\sin F\,\cos\psi}{A}.
```
Although the angle system continues smoothly as a parametrization for all finite time (since $`\lvert F_a\rvert \le H`$ bounds $`c_a`$ and $`c \ge 1/H > 0`$), physical graph continuation with $`D = KW > 0`$ requires strict positivity $`Y_a > 0`$ ($`h = H/Y_a`$) and halts at the first zero of $`\cos\theta\cos\psi`$. For any fixed spatial strip $`[b, d]`$, exact excess work obeys $`\int_b^d (h-1)\,dy = H[a(t,d) - a(t,b)] - (d-b)`$ with $`\partial_t\int_b^d (h-1)\,dy = J(t,b) - J(t,d)`$, and Fourier density components satisfy $`\mathcal{H}_n = \langle (h-1)e^{-inqy}\rangle_y = H\langle e^{-inqY}\rangle_a - \mathbf{1}_{n=0}`$.
2. *Nonlinear instability of the small neighborhood of the homogeneous swing:* Fix $`k>0`$, $`0<s<1`$, $`H=(1-s^2)^{-1/2}`$ and swing period $`T`$ with $`0 < (H^2 - 1)/k^2 < 1`$, let $`l`$ lie in a bounded-exchange Floquet band of Package `501`, and enlarge the spatial period by an integer multiple so that the allowed harmonics (fundamental $`q>0`$, $`l/q`$ a positive integer) $`n q`$ contain at least one strictly growing Floquet mode; let $`\gamma > 0`$ be the maximal growth rate (attained at some index $`n_*`$, since the per-period spectral-radius logarithm vanishes as $`n \to \infty`$). Setting initial data $`F = \theta = 0`$, $`\sin\psi = s_\epsilon + \epsilon(\cos(la) + \cos(n_* q a))`$ with smooth $`s_\epsilon = s + O(\epsilon^2)`$ preserving $`\langle Y_a\rangle = 1`$, expanding $`U = U_0 + \sum_{j=1}^M \epsilon^j U_j`$ up to $`(M+1)\gamma > C`$ yields an $`H^j`$ ($`j \ge 3`$) energy differential inequality $`X' \le C X + C_M(\epsilon e^{\gamma t})^{M+1}`$, proving that at the last whole period $`t = jT`$ with $`\epsilon e^{\gamma t} \le \eta`$ (fixed small $`\eta`$, horizon $`O(\log(1/\epsilon))`$), the $`n_* q`$ density cosine harmonic exceeds $`s H^3 \eta e^{-\gamma T}/4`$ — independent of $`\epsilon`$ and unremovable by any global time shift — while $`Y_a = 1 + O(\eta)`$ remains regular and physical amplitudes $`u_\pm = s + O(\eta)`$ stay bounded away from zero. This theorem does not claim instability of fixed finite-amplitude exchange against arbitrarily smaller perturbations or exclude larger bounded nonlinear cycles.

**Theorem 2.2 (Regular-Slice Opposite-Winding Phase Slips and Reflection-Axis Rebound Identity; `SLIP.md`, `BOUNCE.md`).**
1. *Regular amplitude zero and frame-independent winding:* On any regular region with $`\cos\theta > 0, \cos\psi > 0`$, $`a_+ = 0 \iff a_- = 0 \iff \sin\psi = \sin F = 0`$. At any zero $`F = \psi = 0`$, the field remains completely regular with positive transverse-gradient work whenever $`\sin\theta \neq 0`$:
```math
h = \sec\theta, \qquad J = 0, \qquad D = \sec^2\theta \ge 1, \qquad \det\frac{\partial(\Re a_+, \Im a_+)}{\partial(a, t)} = -k\cos\theta\sin\theta\,\theta_a.
```
Whenever this Jacobian is nonzero, $`a_+`$ acquires signed winding $`\pm 1`$ around any small positively oriented contour in $`(a, t)`$ while the frame-independent relative quantity $`C = \bar{a}_+ a_- = \bar{a}_+^2`$ winds $`\mp 2`$. Under even spatial parity $`y \mapsto -y`$, $`\theta`$ is odd and $`\psi, F`$ are even, so any such off-axis simple zero has a reflected partner of opposite winding. Their net winding is zero, but each small contour obstructs a zero-free extension through its own interior.
2. *Local reflection-axis compression dynamics:* Along the symmetry axis $`y = a = 0`$ ($`\theta = F_a = 0`$), layer width $`L = Y_a = H/h`$ obeys
```math
\dot{L} = -\sin\psi\,\theta_a, \qquad \ddot{L} = \frac{(KL)_{aa}}{H^2} = \frac{K L_{aa} + K_f \theta_a L^2}{H^2}.
```
Hence any stationary width minimum with $`\sin\psi \neq 0`$ forces $`\theta_a = 0`$, so strict spatial convexity $`L_{aa} > 0`$ guarantees an immediate local rebound $`\ddot{L} > 0`$. Conversely, if $`\sin\psi\,\theta_a \ge b > 0`$ persists until closure or for a duration $`L(t_0)/b`$ starting at $`t_0`$, $`L`$ hits zero within time $`L(t_0)/b`$; a transverse crossing of $`\cos\psi = 0`$ on the axis forces $`h = H/L \to \infty`$ and $`D = A^2\cos^2\psi \to 0`$, terminating smooth graph continuation.

### 2.2 Tier II — Preregistered Numerical Controls, Post-Exploration Phase-Slip Audit, and Tables 1–6

**Transparent preregistration disclosure (`TEST.md`, `SLIP.md`):** Preregistration (`28735f0f1`), analytic derivation (`8288a6bb1`), and numerical plan (`df002e37d`) preceded the primary runs. The pair of opposite-winding regular amplitude zeros (`SLIP.md`) was discovered *after* the initial plan runs and subsequently locked into an explicit post-exploration verification stage (`332c5fe4e`) testing the exact determinant formula and half-period boundary contours across three grids (`n = 128, 192, 256`).

Primary JSON certificate (`packet_502/raw/data.json`, `14` runs, `113` checkpoint rows, `13` mutations rejected) satisfies all eight strict outward-rounded error ceilings: `constraint_256` $`\le 4.023 \times 10^{-9}`$, `stop_time_diff` $`\le 2.440 \times 10^{-10}`$, `stop_grid_diff` $`\le 5.893 \times 10^{-9}`$, `coord_diff` $`\le 1.878 \times 10^{-8}`$, `fluxError` $`\le 1.800 \times 10^{-7}`$, `slip_J_diff` $`\le 2.366 \times 10^{-8}`$, `bounce_diff` $`\le 6.565 \times 10^{-4}`$, and `winding_err` $`\le 4.441 \times 10^{-16}`$. Note that the control runs at smaller $`\delta`$ (`2e-05` stopping at `4.23259178132`, `2e-06` at `5.18793585209`), phase-shifted $`\pi/2`$ (`3.63298383539`), and zero short-wave amplitude $`\epsilon = 0`$ (`3.68102690965`) show non-monotonic dependence of the boundary-contact time on perturbation amplitude and phase; no universal blowup theorem is claimed for every nonzero perturbation, nor is causal necessity proved between the regular phase slip and the later $`\cos\psi = 0`$ breakdown.

**Table 1 (Package 502 — All Fourteen Nonlinear Helical-Meridional Runs Across Systems, Grids, and Controls (`cases`)).**

All `14` runs share $`k = 2, s = 4/5, H = 5/3, l = 1.72650320946, q = l/2 = 0.863251604728, T = 6.03222498496`$ with linear long-wave half-period ($`T/2`$) Floquet half-trace $`d = -1.91580174921`$ and one-period growth factor $`\exp(2\,\mathrm{arccosh}(-d)) = 12.6018318263`$. `system` distinguishes the angular parameterization (`angle`) from the independent complex-coordinate graph ODE (`direct`); `stop` is in periods $`T`$; `hit` indicates boundary contact ($`\cos\psi = 0`$ or $`Y_a = 0`$).

| Grid $`n`$ | $`\epsilon`$ | $`\delta`$ | `phase` | `system` | `base` | `stop` | `hit` | `error` |
|---:|---:|---:|---:|---|---:|---:|---|---:|
| `192` | `0.02` | `0` | `0` | `angle` | `0.799209345795` | `8` | `no` | `2.88957746619e-12` |
| `128` | `0.02` | `0.0002` | `0` | `angle` | `0.799209256032` | `5.34059756483` | `yes` | `2.71956373195e-05` |
| `192` | `0.02` | `0.0002` | `0` | `angle` | `0.799209256032` | `5.34059955955` | `yes` | `2.2943044653e-07` |
| `256` | `0.02` | `0.0002` | `0` | `angle` | `0.799209256032` | `5.34059956544` | `yes` | `2.05970485112e-09` |
| `192` | `0.02` | `0.0002` | `0` | `direct` | `0.799209256032` | `5.3405995874` | `yes` | `3.77614719271e-07` |
| `256` | `0.02` | `0.0002` | `0` | `direct` | `0.799209256032` | `5.34059956569` | `yes` | `4.02278432787e-09` |
| `128` | `0.02` | `2e-05` | `0` | `angle` | `0.799209344897` | `4.23259178132` | `yes` | `7.37455574384e-09` |
| `128` | `0.02` | `2e-06` | `0` | `angle` | `0.799209345786` | `5.18793585209` | `yes` | `5.1749329627e-08` |
| `128` | `0.02` | `0.0002` | `1.57079632679` | `angle` | `0.799209275891` | `3.63298383539` | `yes` | `1.28132142438e-07` |
| `128` | `0` | `0.0002` | `0` | `angle` | `0.799999920833` | `3.68102690965` | `yes` | `1.90413548817e-07` |
| `192` | `0.02` | `2e-05` | `0` | `angle` | `0.799209344897` | `4.23259178061` | `yes` | `1.41133771336e-10` |
| `192` | `0.02` | `2e-06` | `0` | `angle` | `0.799209345786` | `5.18793585428` | `yes` | `5.208879994e-10` |
| `192` | `0.02` | `0.0002` | `1.57079632679` | `angle` | `0.799209275891` | `3.63298383327` | `yes` | `5.54830514865e-10` |
| `192` | `0` | `0.0002` | `0` | `angle` | `0.799999920833` | `3.6810269153` | `yes` | `2.72370015431e-10` |

**Table 2 (Package 502 — Primary Launch Evolution at Quarter-Period Slices (`n = 192, eps = 0.02, delta = 0.0002, phase = 0`)).**

Quarter-period diagnostic trace from $`t/T = 0`$ through `5.25` prior to boundary contact at `5.34059955955`: `center` is $`L = Y_a = H/h`$ at $`a = 0`$; `f, g` are angles at the two reflection centers; `A, B` are physical amplitude moduli; `long, main, third` are Fourier density-harmonic amplitudes $`2\lvert\mathcal{H}_1\rvert, 2\Re\mathcal{H}_2, 2\lvert\mathcal{H}_3\rvert`$; `amount` is fixed-strip excess work over the symmetric strip $`[-\pi/(4q), \pi/(4q)]`$ ($`\lvert q y\rvert < \pi/4`$; `fluxError` $`\le 1.800 \times 10^{-7}`$ vs. `1.30008093251` initial, `1.81657560255` at `4T`, and `1.05878000044` at `4.5T`).

| $`t/T`$ | `center` | `f` | `g` | `A` | `B` | `long` | `main` | `third` | `amount` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0.955348207503` | `0` | `0` | `0.819409256032` | `0.819009256032` | `0.000802141505425` | `0.07397730119` | `6.23719639712e-05` | `1.30008093251` |
| `0.25` | `0.981395616422` | `0.756380907812` | `0.755278566157` | `0.808251539971` | `0.807926473248` | `0.000661709713517` | `0.0319004349163` | `1.75737793103e-05` | `1.25112062144` |
| `0.5` | `0.967906575029` | `-0.00496690804894` | `-0.0069144366723` | `0.814086279411` | `0.813366166433` | `0.00147982640791` | `0.0523692286091` | `1.15813827114e-05` | `1.2761736558` |
| `0.75` | `0.99107887283` | `-0.742235815073` | `-0.739222151594` | `0.803986666817` | `0.803082208986` | `0.00178785317474` | `0.0132888615689` | `6.25139950461e-05` | `1.23137200541` |
| `1` | `0.997411744751` | `0.00477745820096` | `0.0120476642781` | `0.801162363142` | `0.798556435968` | `0.00481795800403` | `0.000162645932225` | `1.31860419892e-06` | `1.22116549002` |
| `1.25` | `1.00407493761` | `0.724037364689` | `0.713414514195` | `0.798160426905` | `0.794746719028` | `0.00623863579399` | `-0.0130766840158` | `8.21734167883e-05` | `1.20810792539` |
| `1.5` | `1.02171255675` | `0.00647984324491` | `-0.0193325205902` | `0.790061543486` | `0.779902936884` | `0.017496091873` | `-0.0519257691458` | `0.000717940935549` | `1.18118919318` |
| `1.75` | `1.00518734094` | `-0.722101842079` | `-0.68287595296` | `0.797656208815` | `0.784147089049` | `0.0230674659297` | `-0.0314469965071` | `0.000323170181445` | `1.21462225477` |
| `2` | `1.00486259547` | `-0.0460167406399` | `0.0478299853879` | `0.79780349656` | `0.758429378405` | `0.0652068896327` | `-0.070916675349` | `0.00298456201268` | `1.23613917987` |
| `2.25` | `0.963846877584` | `0.771992439882` | `0.62654668971` | `0.815818430023` | `0.764265331698` | `0.086266910407` | `-0.0265051333576` | `0.00319665608036` | `1.32549645665` |
| `2.5` | `0.884443273715` | `0.183375553644` | `-0.15438719234` | `0.847581048873` | `0.710415671205` | `0.2372979522` | `-0.0134253464525` | `0.00508192312758` | `1.58369942801` |
| `2.75` | `0.796415786557` | `-0.923111094699` | `-0.422870010665` | `0.878441735217` | `0.696856757384` | `0.3142591574` | `0.0643406621752` | `0.0308432716964` | `1.81756336547` |
| `3` | `0.59061045717` | `-0.592834993541` | `0.353889384707` | `0.935106701739` | `0.595673485519` | `0.699186653151` | `0.380204729872` | `0.111544791446` | `2.87355206992` |
| `3.25` | `0.0774109560231` | `0.86837567345` | `-0.140902948396` | `0.998920775537` | `0.570067633322` | `0.896931225718` | `0.810129886843` | `0.656364596681` | `3.67151790723` |
| `3.5` | `0.285893665733` | `0.958525411273` | `-0.0657593882558` | `0.985177817595` | `0.584405198249` | `0.92424650405` | `0.831820813779` | `0.569043094397` | `3.90109006511` |
| `3.75` | `0.237259650311` | `-0.533065791197` | `0.262915698384` | `0.98981555302` | `0.592897540811` | `0.760732852473` | `0.457177764037` | `0.300719387626` | `2.93679088452` |
| `4` | `0.794138542179` | `-0.888841758523` | `-0.260827777236` | `0.879183616372` | `0.533544063415` | `0.361490476367` | `0.00982842283366` | `0.0599408675507` | `1.81657560255` |
| `4.25` | `1.04950154294` | `0.148727107032` | `-0.0647207272338` | `0.776837656201` | `0.757074294386` | `0.300389097805` | `-0.404479275721` | `0.192703174026` | `1.1645741756` |
| `4.5` | `1.14065172212` | `0.534727364259` | `0.134192820723` | `0.729115157969` | `0.415139248029` | `0.198777168033` | `-0.357455282121` | `0.0671216170565` | `1.05878000044` |
| `4.75` | `1.54879559598` | `0.137607838652` | `0.0617022632766` | `0.369382718423` | `0.172077592146` | `0.379818337944` | `-0.59989913179` | `0.213988303913` | `1.20374274519` |
| `5` | `0.96207282153` | `-0.780176109184` | `-0.196059565073` | `0.8165719313` | `0.394997561014` | `0.474417660951` | `-0.263922283373` | `0.132433923698` | `1.68106566753` |
| `5.25` | `0.342224578664` | `-0.565551571848` | `0.0751080682467` | `0.978691801127` | `0.175526189668` | `0.853662363417` | `0.374602668872` | `0.321503022373` | `3.30042972492` |

**Table 3 (Package 502 — Two Local Compression Rebounds on the Reflection Axis (`n = 256, bounce`)).**

Confirmed local minima of layer width $`L = Y_a`$ at $`a = 0`$ before boundary contact: analytic curvature acceleration `acc` $`= (K L_{aa})/H^2`$ agrees with second finite difference `diff` within `6.565e-04` across all three grids (`n = 128, 192, 256`).

| $`t/T`$ | Minimum `width` | Analytic `acc` | Finite-diff `diff` |
|---:|---:|---:|---:|
| `3.24538762827` | `0.0768514589989` | `1.39782078779` | `1.39782160802` |
| `3.64221669365` | `0.109845958425` | `0.419855438496` | `0.419855529807` |

**Table 4 (Package 502 — Regular-Slice Amplitude-Zero Phase Slip Across Grids (`n = 128, 192, 256`)).**

Isolated transverse zero $`F = \psi = 0`$ ($`a_+ = a_- = 0`$) between the two compression rebounds at $`t/T = 3.40722667388`$ (`n = 256`), where `x, y` denote scaled root coordinates $`q a, q Y`$, with regular determinant $`D = \sec^2\theta = 1.24219249774 > 1`$, positive transverse-gradient work $`\sec\theta - 1 = 0.114536898331`$, and analytic Jacobian (table key `J`, distinct from the vanishing flux) $`\mathcal J = -k\cos\theta\sin\theta\,\theta_a = 1.16068977643`$ matching direct finite-difference `direct` within `2.366e-08`.

| Grid $`n`$ | $`t/T`$ | `x` | `y` | $`\theta`$ | `work` | `D` | `J` | `direct` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `128` | `3.40722667333` | `1.61702297015` | `0.912453652473` | `-0.457332268433` | `0.114536897858` | `1.24219249669` | `1.16068986013` | `1.16068988379` |
| `192` | `3.40722667388` | `1.61702296997` | `0.912453652245` | `-0.457332269294` | `0.114536898331` | `1.24219249774` | `1.1606897763` | `1.16068977612` |
| `256` | `3.40722667388` | `1.61702296997` | `0.912453652245` | `-0.457332269294` | `0.114536898331` | `1.24219249774` | `1.16068977643` | `1.16068977622` |

**Table 5 (Package 502 — Opposite-Winding Boundary Contours on the Two Half-Periods (`n = 256, [3T, 4T]`)).**

Boundary winding counts over $`[0, \pi/q] \times [3T, 4T]`$ (`left`) and $`[\pi/q, 2\pi/q] \times [3T, 4T]`$ (`right`): single-amplitude winding `total` equals `+1` and `-1` while frame-independent relative quantity $`C = \bar{a}_+^2`$ winds `-2` and `+2` (`margin > 0.47`, max angular step `< 0.6` rad, winding defect $`\le 4.441 \times 10^{-16}`$).

| `half` | `total` | `relative` | `step` | `margin` |
|---|---:|---:|---:|---:|
| `left` | `1` | `-2` | `0.277981779256` | `0.480357319734` |
| `right` | `-1` | `2` | `0.277981779258` | `0.480357319734` |

**Table 6 (Package 502 — Local Angle Maxima at the Two Reflection Centers (`n = 256, peaks`)).**

Local maxima of $`F`$ at center `1` (`a = 0`, reaching `1.45480228926` rad at $`t/T = 3.37506871559`$) and center `2` ($`a = \pi/q`$, dropping to `0.378706754178` and `0.362144115731` rad and acquiring an extra turnaround before `4T`, breaking common turn indexing).

| `center` | Peak index | $`t/T`$ | `angle` |
|---|---:|---:|---:|
| `center_1` | `1` | `0.248756420753` | `0.756402655581` |
| `center_1` | `2` | `1.24852899518` | `0.72406468217` |
| `center_1` | `3` | `2.28031356009` | `0.783106714295` |
| `center_1` | `4` | `3.37506871559` | `1.45480228926` |
| `center_1` | `5` | `4.42815518528` | `0.585880666828` |
| `center_1` | `6` | `5.0706975376` | `-0.727197521608` |
| `center_2` | `1` | `0.248530337221` | `0.755308943732` |
| `center_2` | `2` | `1.24431575984` | `0.713823898274` |
| `center_2` | `3` | `2.22298770508` | `0.635546802165` |
| `center_2` | `4` | `3.03871675627` | `0.378706754178` |
| `center_2` | `5` | `3.67560114694` | `0.362144115731` |
| `center_2` | `6` | `4.05444485103` | `-0.187017463271` |
| `center_2` | `7` | `4.38257270264` | `0.378501734153` |
| `center_2` | `8` | `4.71435904851` | `0.0740611820353` |

---

<a id="p503"></a>
## 3. Package 503: False Three-Width Returns, Rank-Resolved Share Balance, Two-Width Speed Ceiling, and Hidden-Sign Splitting

### 3.1 Tier I — Three-Width False Returns, Moving-Plane Share Balance, Two-Width Gram Bound, and Hidden-Sign Causal Splitting (`FALSE.md`, `CUT.md`, `TWO.md`, `SQUARE.md`)

**Theorem 3.1 (Finite-Energy Exact False Simultaneous Return of Three Spatial Widths; `FALSE.md`).**
On the invariant equatorial great-circle subsector $`N_1 + i N_2 = e^{i\phi}, N_3 = 0`$ ($`d = \sqrt{1 + \lvert\nabla\phi\rvert^2 - \phi_t^2} > 0`$) in open $`\mathbb{R}^3`$ with stationary center of work and second moments $`I_i = \int x_i^2 e\,dx`$ satisfying $`I_i' = 2\int x_i S_i\,dx`$ and $`I_i'' = 2\int T_{ii}\,dx`$, let $`\chi \in C_c^\infty(\mathbb{R}^3)`$ be even in each coordinate with $`\chi \equiv 1`$ on the unit ball, $`V_R = R^3\int\chi^2`$, and take mid-pass data
```math
\phi(0, x) = \epsilon\,\chi(x/R)\sum_{j=1}^3 \frac{\sqrt{2 w_j}}{\kappa_j}\cos(\kappa_j x_j), \qquad \phi_t(0, x) = 0,
```
for any $`0 < r_i < 1`$ obeying $`\sum r_j/(1 + r_j) = 1`$, $`w_j = 1/(1 + r_j)`$, $`\mathrm{sinc}(z_j) = r_j`$, $`z_j = 2\kappa_j \in (0, \pi)`$ (specifically $`r = (1/3, 1/2, 5/7)`$, $`w = (3/4, 2/3, 7/12)`$). Taking first $`\epsilon \to 0`$ at fixed $`R`$ and then $`R \to \infty`$, uniformly on $`\lvert t\rvert \le 3`$:
```math
\frac{E}{\epsilon^2 V_R} \to 1, \qquad \frac{I_i''(t)}{\epsilon^2 V_R} \to w_i - \sum_{j\neq i} w_j\cos(z_j t), \qquad \frac{I_i'(t)}{t\epsilon^2 V_R} \to w_i - \sum_{j\neq i} w_j\,\mathrm{sinc}(z_j t).
```
At $`t = 1`$, the limiting derivative system vanishes identically with strictly positive $`C^1`$ stable Jacobian $`2 b_1 b_2 b_3 > 0`$ ($`b_j = -w_j\,\mathrm{sinc}'(z_j) > 0`$). By the implicit function theorem, for every sufficiently large finite $`R`$ and subsequently sufficiently small $`\epsilon > 0`$ (preserving smooth $`D > 0`$ hyperbolic existence on $`[-3, 3]`$ with $`O_R(\epsilon^3)`$ field remainder), there exist tuned frequencies producing a smooth finite-energy solution for which $`N, e, T_{ij}`$ and all three widths, velocities (`0`), and accelerations match at $`t = -1`$ and $`t = +1`$ (with core outflow and return across a small central ball for the displayed weights), while $`\Pi`$ and $`S`$ reverse sign and each width at $`t=3`$ exceeds its value at $`t=1`$ ($`I_i(3) - I_i(1) \sim \epsilon^2 V_R B_i > 0`$, $`B_i = 4 w_i - \sum_{j\neq i} w_j(\cos z_j - \cos 3z_j)/z_j^2`$).

**Theorem 3.2 (Rank-Resolved Energy-Share Balance and Exact Two-Width Speed Ceiling; `CUT.md`, `TWO.md`).**
Let $`N : [0, T] \times \mathbb{R}^3 \to S^2`$ be any smooth finite-energy $`D > 0`$ solution with compactly supported difference from vacuum (or finite first/second moments and vanishing boundary fluxes) in the rest frame of its energy center.
1. *Moving-plane rank balance:* Work in the rest frame with origin at the energy centre, $`E=\int e\,dx>0`$, smooth $`D>0`$ and compact deviations from vacuum or sufficient decay for the following integrations. For any unit normal $`n`$, let $`\rho, j, p`$ be planar integrals of $`e, S_n, P_n`$ on $`n\cdot x = z`$, $`m(t,z) = \int_{-\infty}^z \rho\,dy`$, $`X(t,m)`$ the generalized inverse in $`z`$ at share $`m`$ (use almost-everywhere values across vacuum gaps), $`v = j/\rho`$, $`\mathcal{P}(t,m) = p - j^2/\rho`$, and $`Q = \frac{1}{2}\int_{n\cdot x = X} \lvert S_n - v e\rvert\,dA`$. For every smooth weight $`g`$ on $`[0, E]`$ (surviving vacuum gaps identically),
```math
\frac{d}{dt}\int j\,g(m)\,dz = \int_0^E g'(m)\mathcal{P}\,dm, \qquad \mathcal{P} = \int_{n\cdot x = X}\left[e(v_n - v)^2 + \frac{\omega_n^2}{e} - \frac{(d - 1)(e - U_n)}{e}\right]dA.
```
Whenever the share-velocity profile $`v(t, X(t,m))`$ returns at time $`T`$, $`\int_0^T \mathcal{P}(t,m)\,dt = 0`$ for almost every $`m`$, forcing the share-wise compensation floor
```math
\int_0^T \left[\frac{4 Q^2}{\rho} + \int_{n\cdot x = X}\frac{\omega_n^2}{e}\,dA\right]dt \le \int_0^T \int_{n\cdot x = X}\frac{[(d - 1)(e - U_n)]_+}{e}\,dA\,dt,
```
showing that only regions with $`d > 1`$ and $`U_n < e`$ can pay for internal counter-flux and area rotation, with no cross-subsidy between distinct share ranks. Full position-and-velocity return is equivalent to both the zero-integral condition and $`\int_0^T (T-t)\int_0^E g'(m)\mathcal{P}\,dm\,dt = -T\int_0^E g(m)v(0,m)\,dm`$ for all smooth $`g`$.
2. *Exact two-width decomposition and action speed bound:* Assume finite second moments along the chosen axes. Write $`[f]=(ET)^{-1}\int_0^T\int f\,dx\,dt`$, $`\langle f\rangle=[ef]`$ and let $`\bar v_i`$ denote the plane mean of $`v_i`$ weighted by $`e`$ at fixed $`x_i`$. Set $`C_F=\langle\sum_{i=1,2}(\bar v_i-\dot R_i x_i/R_i)^2\rangle`$ and $`C_X=\langle\sum_{i=1,2}(v_i-\bar v_i)^2\rangle`$. For two fixed orthogonal axes $`i = 1, 2`$ with widths $`R_i^2 = E^{-1}\int x_i^2 e`$, orthogonal decomposition $`\langle v_1^2 + v_2^2\rangle = C_R + C_F + C_X`$ (width speed $`C_R = T^{-1}\int_0^T(\dot{R}_1^2 + \dot{R}_2^2)\,dt`$, planar profile rearrangement $`C_F`$, and in-plane counter-flow $`C_X \ge (ET)^{-1}\sum_{i=1,2}\int dt\,dz\,4Q_i^2/\rho_i`$), and endpoint virial jump $`\Delta = \sum_{i=1,2}[R_i\dot{R}_i]_0^T/T = [T_{11} + T_{22}]`$,
```math
C_R + C_F + C_X + \left[\frac{\omega_1^2 + \omega_2^2}{e}\right] = \Delta + \left[\frac{(d - 1)(K + b + U_3)}{e}\right] \le (12 - 8\sqrt{2}) + (6 - 4\sqrt{2})\Delta.
```
Here $`\lambda = 6 - 4\sqrt{2}`$, $`C_0 = 2\lambda = 12 - 8\sqrt{2}`$ is optimal for the scalar Gram relaxation $`x y - \lambda(2x + y - 2) \le C_0`$ on $`x, y \ge 0, x + y \le 2`$ via the exact $`\mathbb{Z}[\sqrt{2}]`$ identity $`(1 - \lambda/2)^2 = 2\lambda`$. When both widths and their velocities return ($`\Delta = 0`$), their amplitudes $`A_i = \max R_i - \min R_i`$ obey
```math
\frac{4(A_1^2 + A_2^2)}{T^2} + C_F + C_X + \left[\frac{\omega_1^2 + \omega_2^2}{e}\right] \le 12 - 8\sqrt{2}, \qquad \sqrt{A_1^2 + A_2^2} \le (\sqrt{2} - 1)T.
```
If $`d \le 1`$ throughout and $`\Delta = 0`$, all non-trivial localized motion is strictly excluded.

**Theorem 3.3 (Hidden-Sign Causal Mechanical Splitting From Identical Pre-Contact Histories; `SQUARE.md`).**
Place four smooth compactly supported radial velocity bumps $`\pm\epsilon f(x - c)`$ ($`f \ge 0`$, nonzero, supported in $`B_b`$) at the four square corners $`c = (\pm L/2, \pm L/2, 0)`$ ($`L > 2b`$) with $`\phi(0) = 0`$, assigning the sign of $`c_1`$ in Start `1` and the sign of $`c_2`$ in Start `2`. At launch both have the same $`N`$ and $`S=0`$. For $`0\le t<(L-2b)/2`$ the causal supports are disjoint, so the local sign symmetry preserves $`d,e,S,T_{ij}`$ and the vanishing area form. The total momenta and moving-plane share histories coincide. The fields $`N`$ need not agree at positive times, and the common local flux need not vanish. Yet for every fixed $`t`$ with $`2t > \sqrt{2} L + 2b`$ (after all pairwise causal overlaps complete),
```math
(I_1 - I_2)''(t) = \begin{cases} +1 & \text{Start 1,}\\ -1 & \text{Start 2,} \end{cases} \quad \frac{6\epsilon^2}{\pi L^3}\left(\int f\,dx\right)^2 + O_t(\epsilon^4),
```
proved via the exact spherical-mean correlation $`C(t, r) = (\int f)^2/(8\pi\lvert r\rvert)`$ for $`2t > \lvert r\rvert + 2b`$ (generalizing in sign to unequal rectangles with both sides greater than $`2b`$ and $`2t>\sqrt{L_1^2+L_2^2}+2b`$ for sufficiently small $`\epsilon`$). Hence past mechanical slice histories alone cannot universally determine post-interaction evolution without relative internal-sign data.

### 3.2 Tier II — Numerical Certificates and Tables 7–11

Primary JSON certificate (`packet_503/raw/data.json`, `144` checked rows across `limit, shots, pulse, tensor, rank`, `12` mutations rejected) satisfies all nine strict outward-rounded error ceilings: `limit_rate` $`\le 1.124 \times 10^{-13}`$, `limit_gain_diff` $`\le 4.441 \times 10^{-16}`$, `shot_err` $`\le 9.027 \times 10^{-14}`$, `shot_quad_diff` $`\le 4.585 \times 10^{-10}`$, `pulse_rel_fine` $`\le 6.218 \times 10^{-15}`$, `tensor_err` $`\le 3.775 \times 10^{-14}`$, `tensor_joint` $`\le 7.550 \times 10^{-15}`$, `rank_err_513` $`\le 7.717 \times 10^{-8}`$, and `rank_res_513` $`\le 1.263 \times 10^{-6}`$. Note that during pre-registration development of `shape.py`, an erroneous plus sign in the transverse sum produced `O(1.5)` residuals and failed root convergence; this sign error was caught by the $`t = 0`$ identity check and corrected *before* sealing numbers (`TEST.md`).

**Table 7 (Package 503 — Equal-Derivative Three-Width False-Return Limit (`limit`)).**

Exact three-axis roots $`\mathrm{sinc}(z_i) = 1/w_i - 1`$ for $`w = (3/4, 2/3, 7/12)`$ with strictly positive Jacobian $`2 b_1 b_2 b_3 = 0.0410108396667`$, zero first derivative `rate` at $`t = 1`$, opposite-sign accelerations `start < 0 < end`, and strictly positive post-return width growth $`B_i = \mathrm{change}`$ matching iterated acceleration quadrature `integral` within `4.441e-16`.

| Axis $`i`$ | $`z_i`$ | `weight` | `start` | `end` | `rate` | `change` | `integral` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `2.27886266008` | `0.75` | `-0.5` | `0.84781679049` | `2.32061885498e-14` | `2.97826353527` | `2.97826353527` |
| `1` | `1.89549426703` | `0.666666666667` | `-0.666666666667` | `1.03957637504` | `8.91691306542e-14` | `2.64903723057` | `2.64903723057` |
| `2` | `1.37258984608` | `0.583333333333` | `-0.833333333333` | `1.28378961674` | `1.12368953186e-13` | `2.76280372749` | `2.76280372749` |

**Table 8 (Package 503 — Compact-Cutoff Linear Frequency Tuning Across Cutoff Radii (`shots`)).**

Compactly supported linear wave packets at $`R = 24, 48`$ with product-octant quadrature `(N, M)`: tuned frequencies converge within `4.585e-10` under quadrature refinement, Jacobians approach `0.0410108396667` (`0.0360670942253` at `R = 24`, `0.0397839419095` at `R = 48`), untuned residual `check` drops by factor `4.012` on doubling `R`, and tuned `before < -0.18 < 0 < 0.64 < after` confirms strict minima at $`t = 1`$ followed by expansion.

| $`R`$ | `N` | `M` | $`z_1`$ | $`z_2`$ | $`z_3`$ | `jac` | `energy` | `before` | `err` | `after` | `check` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `24` | `72` | `8` | `2.26647017074` | `1.85219436247` | `1.26982704761` | `0.0360670943005` | `1.03326980903` | `-0.183644177502` | `8.98170426922e-14` | `0.649431439009` | `0.0344246543935` |
| `24` | `112` | `12` | `2.2664701712` | `1.85219436255` | `1.26982704762` | `0.0360670942253` | `1.03326980903` | `-0.183644177498` | `9.0261131902e-14` | `0.649431438197` | `0.0344246543623` |
| `48` | `112` | `10` | `2.27488758059` | `1.88435659324` | `1.34798103627` | `0.0397839419145` | `1.00774424662` | `-0.180789903636` | `3.88578058619e-16` | `0.646846290296` | `0.0085798219522` |
| `48` | `160` | `14` | `2.27488758059` | `1.88435659324` | `1.34798103627` | `0.0397839419095` | `1.00774424662` | `-0.180789903636` | `3.33066907388e-16` | `0.646846290295` | `0.00857982195218` |

**Table 9 (Package 503 — Rank-Resolved Moving-Plane Share Identity Across Slice Grids (`rank`)).**

Exact Cauchy jet check of the weighted moving-plane momentum identity with normalized weight $`g(m) = m/E + (m/E)^3`$ ($`E = \mathrm{mass} \approx 10.1748`$) across `N = 129, 257, 513` slices: discrepancy `err` drops by ~`15.45x` per grid doubling down to `7.71663386523e-08`, and internal counter-flux `flow = 0.021732227556` obeys the exact variance lower bound `variance = 0.00910600576269 > lower = 0.00514378168236`.

| Slices `N` | `mass` | `read` | `law` | `err` | `flow` | `variance` | `lower` | `res` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `129` | `10.1748042651` | `-2.49908799667` | `-2.49910642783` | `1.84311601283e-05` | `0.021732227556` | `0.00910600576269` | `0.00514378168236` | `0.000263191660181` |
| `257` | `10.1748042707` | `-2.49910357389` | `-2.49910476536` | `1.19146792832e-06` | `0.021732227556` | `0.00910600576269` | `0.00514378168236` | `1.97691645502e-05` |
| `513` | `10.1748042707` | `-2.49910458098` | `-2.49910465814` | `7.71663386523e-08` | `0.021732227556` | `0.00910600576269` | `0.00514378168236` | `1.26263955791e-06` |

**Table 10 (Package 503 — Local Metric Identities and Two-Width Gram-Bound Test (`tensor`)).**

Deterministic `128`-sample pointwise audit covering both signs of $`d - 1`$ (`pos = 77` with $`d > 1`$): exact stress-area-flux identity error `err` $`\le 3.775 \times 10^{-14}`$, two-axis joint identity defect `joint` $`\le 7.550 \times 10^{-15}`$, exact reflection parity `mirror = 0`, and positive scalar-relaxation margin `slack = 0.00215937119772 > 0` for $`C_0 = 12 - 8\sqrt{2}`$.

| Samples `n` | `pos` | `err` | `joint` | `slack` | `mirror` |
|---:|---:|---:|---:|---:|---:|
| `128` | `77` | `3.77475828373e-14` | `7.54951656745e-15` | `0.00215937119772` | `0` |

**Table 11 (Package 503 — Hidden-Sign Four-Copy Outgoing Shell Intersection (`pulse`)).**

Direct spherical-kernel quadrature of $`(I_1 - I_2)''(t)`$ for four initially disjoint radial bumps on the square $`(\pm L/2, \pm L/2, 0)`$ ($`L = 3, b = 1`$) at causal overlap times $`t = 3.5, 5`$: numerical `read` matches exact asymptotic leading coefficient $`6 m^2 / (\pi L^3) = 0.013762262785`$ with relative error `<= 6.218e-15` at `n = 96, 160`.

| Nodes `n` | $`L`$ | $`t`$ | `mass` | `law` | `read` |
|---:|---:|---:|---:|---:|---:|
| `48` | `3` | `3.5` | `0.441088887274` | `0.0137622627848` | `0.0137622628303` |
| `96` | `3` | `3.5` | `0.441088887277` | `0.013762262785` | `0.013762262785` |
| `160` | `3` | `3.5` | `0.441088887277` | `0.013762262785` | `0.013762262785` |
| `48` | `3` | `5` | `0.441088887274` | `0.0137622627848` | `0.0137622628326` |
| `96` | `3` | `5` | `0.441088887277` | `0.013762262785` | `0.013762262785` |
| `160` | `3` | `5` | `0.441088887277` | `0.013762262785` | `0.013762262785` |

---

<a id="p504"></a>
## 4. Package 504: Exact Two-Tangent Sine-Gordon Refocusing, All-Time Orbital Stability, and Finite-Strip Escape

### 4.1 Tier I — Sine-Gordon Reduction, Exact Elliptic Family, Higher-Integral Orbital Stability, and Non-Periodic Escape (`MEET.md`, `FOCUS.md`, `BOUND.md`, `EXIT.md`)

Take $`k > 0`$, $`0 < s < 1`$, $`H = (1 - s^2)^{-1/2}`$, $`K = k/H > s`$, $`\sigma = H x`$, $`L = 2\pi/K`$, and spatially periodic one-cell initial data with constant speed modulus $`s`$ and arbitrary smooth orientation map $`\beta(\sigma + L) = \beta(\sigma) + 2\pi`$:

```math
N(0, x) = e_3, \qquad N_{1,t}(0, x) + i N_{2,t}(0, x) = s e^{i\beta(\sigma)}.
```

All choices of $`\beta`$ share identical initial $`N`$, zero fluxes, zero area form, and constant vacuum-above-silence work density $`H - 1`$.

**Theorem 4.1 (Exact Sine-Gordon Reduction and All-Amplitude Periodic Refocusing Family; `MEET.md`, `FOCUS.md`).**
1. *Exact $`S^2`$ wave-map reduction:* With $`D_\pm = \partial_t \pm \partial_\sigma`$ and $`A_\pm = D_\pm N`$, the harmonic wave-map PDE $`\nabla_- A_+ = \nabla_+ A_- = 0`$, i.e. $`N_{tt} - N_{\sigma\sigma} = -(\lvert N_t\rvert^2 - \lvert N_\sigma\rvert^2)N`$, preserves $`\lvert A_\pm\rvert = s`$, $`N_t\cdot N_\sigma = 0`$, $`\sqrt{D} = H(1 - \lvert N_t\rvert^2) \ge 1/H`$, zero mechanical work flux identically for all time, and constant per-period internal angular momentum $`\int_0^L N \times N_t\,d\sigma`$, solving the exact determinantal $`S^2`$ Euler–Lagrange equation globally and smoothly. The meeting angle $`e^{iq} = (A_+\cdot A_- + i N\cdot(A_+\times A_-))/s^2`$ (continuous from $`q(0) = 0`$) satisfies the exact sine-Gordon equation without singular division:
```math
q_{tt} - q_{\sigma\sigma} = -s^2\sin q, \qquad q(0, \sigma) = 0, \qquad q_t(0, \sigma) = -2\beta'(\sigma).
```
2. *Exact elliptic refocusing family and variance conservation:* For any real $`\delta`$, define $`G(b) = \sqrt{\cosh(2\delta) + \sinh(2\delta)\cos b}`$, $`B = K\int_0^{2\pi} \frac{db}{2\pi G(b)}`$, $`\beta' = B G(\beta)`$ ($`\beta(0) = 0`$), $`g = G(\beta)`$, and $`M = s^2/B^2 - \sinh^2\delta < 1`$. Solving $`u(0) = 0`$, $`\dot{u} = B\sqrt{1 - M\sin^2 u}`$ gives the exact smooth solution
```math
q(t, \sigma) = -4\arg\bigl(\cos(u/2) + i g(\sigma)\sin(u/2)\bigr), \qquad P = \int_0^\pi \frac{du}{B\sqrt{1 - M\sin^2 u}}.
```
At every $`t = n P`$, $`q = -2\pi n`$ and $`N_\sigma = 0`$ simultaneously across the entire cell, restoring all relative orientations with a half-cell shift per pass (absent after $`2P`$) and a cumulative global sphere rotation. Between antipodal extremes $`\sigma = 0, L/2`$, the signed relative half-angle $`a = (\theta_0 - \theta_{L/2})/2`$ (whose modulus is the frame-independent chord half-angle $`\lvert a\rvert = \arcsin(\lvert N(t,0) - N(t, L/2)\rvert/2)`$) satisfies $`a(t+P) = -a(t)`$ with exact preserved peak $`a_* = \max\lvert a\rvert = \arcsin(s/(B\cosh\delta))`$ (trough-to-peak swing $`2 a_*`$, strictly smaller than $`2\arcsin(s/K)`$ for $`\delta \neq 0`$). Crucially, any simultaneous full refocusing $`q = -2\pi`$ preserving single spatial winding conserves both $`\langle q_t^2\rangle`$ and $`\langle q_t\rangle = -2K`$, forbidding variance erasure of angular-speed mismatch.

**Theorem 4.2 (All-Time $`H^2 \times H^1`$ Orbital Stability and Non-Periodic Strip Separation; `BOUND.md`, `EXIT.md`).**
1. *Higher-integral orbital control for arbitrary small perturbations:* Fix $`K > s > 0`$ on one spatial period $`L = 2\pi/K`$ (excluding enlarged periods or transverse $`y, z`$ dependence) with winding one. Write $`p=q_\sigma`$, $`r=q_t`$, $`Q=(sL)^{-1}\int_0^L N\times N_t\,d\sigma`$ and $`P_0=P(0)`$. Let $`\epsilon = \|\beta' - K\|_{H^1(0,L)}`$ be sufficiently small (with no special symmetry required, permitting strictly zero internal angular momentum $`Q = 0`$). Combining the sine-Gordon energy $`\mathcal{E} = \langle(r^2 + p^2)/2 - s^2\cos q\rangle`$ with the exact higher conserved integral $`I = \tfrac{1}{2}\sum_\pm \langle (D_\pm^2 q)^2 - \tfrac{1}{4}(D_\pm q)^4 + s^2\cos q\,(D_\pm q)^2\rangle`$ yields
```math
\mathcal{F} = I + \mathcal{E}^2 - s^4 = \left\langle 4 p_\sigma^2 + 4 r_\sigma^2 - (r^2/2 - s^2\cos q - \mathcal{E})^2 + (\mathcal{E} + 5 s^2\cos q - 3 r^2/2)p^2 - p^4/4\right\rangle,
```
whose quadratic expansion around $`(q + 2\pi n, r + 2K) = (0, 0)`$ is strictly coercive on all modes of $`p`$ and all modes $`\ge 2K`$ of $`w = r + 2K`$, while the missing first harmonic of $`w`$ is controlled by the conserved vector momentum via $`\lvert\langle w e^{i K\sigma}\rangle\rvert \le 2K\lvert Q\rvert + \lvert\langle w\rangle\rvert + C d_n^2`$. Consequently, there exist successive average-crossing times $`t_n`$ ($`\langle q(t_n)\rangle = -2\pi n`$) such that for ALL $`n \ge 0`$ with uniform constants independent of $`n`$,
```math
t_{n+1} - t_n = P_0 + O(\epsilon), \qquad d_n = \|q(t_n) + 2\pi n\|_{H^2} + \|q_t(t_n) + 2K\|_{H^1} \le C\epsilon,
```
where the angle is reset by $`2\pi n`$ at each pass, keeping pass chord peaks at $`\arcsin(s/K) + O(\epsilon)`$ forever (and for $`Q = 0`$, enforcing the persistent lower floor $`d_n \ge c\epsilon`$). On any prescribed finite horizon in open $`\mathbb{R}^3`$, wide slow radial cutoffs $`0\le \chi\le 1`$ of the velocity $`\chi(\mathbf{x}/R)`$ realize the exact interior history with finite initial energy.
2. *Exact non-periodic finite-strip escape:* Removing spatial periodicity on $`\mathbb{R}`$ with a constant initial map and smooth compactly supported initial velocity $`N_t(0, x) = V(x)`$ ($`\lvert V\rvert < 1`$) supported in $`[x_1, x_2]`$, the exact Lagrangian characteristic map $`d\sigma = dx/\sqrt{1 - \lvert V\rvert^2}`$, $`X(t, \sigma) = \tfrac{1}{2}(X_0(\sigma + t) + X_0(\sigma - t))`$ obeys $`(D_\pm X)^2 + \lvert A_\pm\rvert^2 = 1`$ globally with $`X_\sigma \ge \min c > 0`$. Hence for all
```math
2t > \ell_\sigma = x_2 - x_1 + \int_{x_1}^{x_2}\left[(1 - \lvert V\rvert^2)^{-1/2} - 1\right]dx,
```
the two counterpropagating characteristics cease to overlap anywhere, proving that spatial recurrence in Theorem 4.1 relies on periodicity (or a distinct open-space return geometry such as §5) to supply repeated encounters.

### 4.2 Tier II — Numerical Certificates and Tables 12–16

Primary JSON certificate (`packet_504/raw/data.json`, `364` audited rows across `exact, history, local, variants`, `13` mutations rejected) satisfies all nine strict outward-rounded error ceilings: `exact_angle` $`\le 1.269 \times 10^{-10}`$, `exact_arc` $`\le 4.551 \times 10^{-12}`$, `exact_center` $`\le 6.642 \times 10^{-11}`$, `exact_constraint` $`\le 3.182 \times 10^{-11}`$, `pert_refine` $`\le 1.510 \times 10^{-11}`$, `pert_identity` $`\le 7.143 \times 10^{-12}`$, `pert_change` $`\le 6.868 \times 10^{-10}`$, `pert_angle` $`\le 1.328 \times 10^{-10}`$, and `pert_constraint` $`\le 9.323 \times 10^{-11}`$. Note that `EXIT.md` was added as a pure analytic negative-control check after the numerical suite (`TEST.md`), and nodal maxima `qmax, rmax` are discrete grid extrema rather than interval enclosures.

**Table 12 (Package 504 — Exact Elliptic Sine-Gordon Collision Refocusing Family (`exact`)).**

Full vector $`S^2`$ PDE integrations over `4P` compared against the exact elliptic refocusing family ($`k = 2, s = 4/5, H = 5/3, K = 6/5, P_0 = 3.01611249248`$): relative chord half-angle peak $`a_* = \arcsin(s/(B\cosh\delta))`$ drops strictly from `0.729727656227` at $`\delta = 0`$ to `0.710389592261` at $`\delta = \pm 0.3`$, net per-pass rotation `drift` (`-0.377170415941` at `0.3`) and internal angular momentum `Qy` (`-0.117816615285`) flip cleanly under $`\delta \mapsto -\delta`$, and all complex-angle/chord/center/constraint errors stay below `1.269e-10`.

| $`\delta`$ | `n` | `B` | `P` | `peak` | `drift` | `Qy` | `turn` | `angle` | `arc` | `center` | `constraint` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `40` | `1.2` | `3.01611249248` | `0.729727656227` | `0` | `-9.49240686055e-16` | `5.45603443662e-14` | `1.43972706204e-11` | `4.55085968909e-12` | `6.05783182899e-12` | `1.05883080082e-11` |
| `0.15` | `40` | `1.19328460078` | `3.01113587631` | `0.724747331373` | `-0.192747020533` | `-0.0597208836597` | `0.294451274697` | `1.26802229553e-10` | `4.22549371873e-12` | `6.64100365584e-11` | `1.90659710242e-11` |
| `-0.3` | `40` | `1.17354407786` | `2.99702357153` | `0.710389592261` | `0.377170415941` | `0.117816615284` | `0.55735555232` | `4.83718172211e-11` | `3.66784380645e-12` | `1.56495096189e-11` | `3.09974268475e-11` |
| `0.3` | `40` | `1.17354407786` | `2.99702357153` | `0.710389592261` | `-0.377170415941` | `-0.117816615285` | `0.557355552332` | `5.77372089654e-11` | `3.57994189848e-12` | `2.74873830596e-11` | `3.18169934843e-11` |
| `0.3` | `64` | `1.17354407786` | `2.99702357153` | `0.710389592261` | `-0.377170415941` | `-0.117816615285` | `0.55735555233` | `5.044379983e-11` | `3.09180459013e-12` | `2.3148428541e-11` | `2.62703192533e-11` |

**Table 13 (Package 504 — Independent-Clock Negative Control at the Extreme Points of the `delta = 0.3` Profile (`local`)).**

Disabling spatial coupling $`q_{\sigma\sigma}`$ while keeping local sine curvature $`-s^2\sin q`$ gives strongly unequal local turnaround periods (`2.1317715481` vs. `5.47316745481`) and endpoint angles ($`-8.87381285841 < -2\pi < -3.32014850457`$) at the coupled refocusing time $`P = 2.99702357153`$.

| Initial `rate` | Local period `P` | Endpoint `q` at coupled $`P`$ |
|---:|---:|---:|
| `1.58411880958` | `2.1317715481` | `-8.87381285841` |
| `0.869382835655` | `5.47316745481` | `-3.32014850457` |

**Table 14 (Package 504 — Conserved Higher Sine-Gordon Integral and Vector-Angle Agreement for Zero-Momentum Perturbations (`variants`)).**

General non-special orientation perturbations $`\beta = K\sigma + \eta(\sin 2K\sigma + \tfrac{1}{4}\cos 4K\sigma)`$ with vanishing internal angular momentum (`Q < 1e-15`): conserved higher integral `F` scales quadratically (`0.179150911488` at $`\eta = \pm 0.02`$ vs. `0.044789251968` at $`\eta = 0.01`$, ratio `4.000`), identity defect `identity` $`\le 7.143 \times 10^{-12}`$, drift `change` $`\le 6.868 \times 10^{-10}`$, and vector-vs-scalar angle mismatch `angle` $`\le 1.328 \times 10^{-10}`$.

| $`\eta`$ | `n` | `Q` | `F` | `identity` | `change` | `angle` | `constraint` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.02` | `40` | `1.20920056805e-16` | `0.179150911488` | `3.85291798466e-12` | `6.8506647577e-10` | `1.11370935741e-10` | `7.58332285855e-11` |
| `-0.02` | `40` | `6.59778990026e-17` | `0.179150911488` | `6.41220410103e-12` | `6.86793566462e-10` | `1.18629522986e-10` | `7.60167484515e-11` |
| `0.01` | `40` | `5.30269527581e-17` | `0.044789251968` | `5.03952435338e-12` | `3.46148047725e-10` | `1.32790433523e-10` | `9.32293131584e-11` |
| `0.02` | `64` | `2.05281363114e-16` | `0.179150911488` | `7.14273085123e-12` | `6.83303913451e-10` | `1.31420377148e-10` | `8.8711371582e-11` |

**Table 15 (Package 504 — Eight-Pass Orbital Stability for Opposite-Sign Zero-Momentum Perturbations (`eta = ±0.02, n = 40`)).**

Average-crossing times `t`, pass chord maxima `peak` (splitting below and above `0.729727656227`: `0.722231601285` vs. `0.737098982905` on pass `1`), crossing residual `low`, nodal extrema `qmax, rmax`, and $`H^2 \times H^1`$ residual `norm` (remaining strictly bounded and strictly bounded away from zero, `0.334919974466` at pass `8`).

| $`\eta`$ | Pass `j` | `t` | `peak` | `low` | `qmax` | `rmax` | `norm` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.02` | `0` | `0` | `0` | `0` | `0` | `0.123316344242` | `0.242578152355` |
| `0.02` | `1` | `3.01597863452` | `0.722231601285` | `0.00338581271299` | `0.0337127274386` | `0.0644219524791` | `0.323928417122` |
| `0.02` | `2` | `6.03194915798` | `0.728222383549` | `0.00404342855547` | `0.0377500646537` | `0.0568892131598` | `0.329570921003` |
| `0.02` | `3` | `9.04792391127` | `0.735236743576` | `0.00164476309026` | `0.0166390447563` | `0.109698782497` | `0.325403746719` |
| `0.02` | `4` | `12.0639046188` | `0.737902092167` | `0.0022830675668` | `0.0243863500219` | `0.0863455139577` | `0.33786154615` |
| `0.02` | `5` | `15.0798778875` | `0.734289474057` | `0.00412240615734` | `0.037081802801` | `0.0548322661668` | `0.333361781919` |
| `0.02` | `6` | `18.0958491626` | `0.727024380123` | `0.00298834223504` | `0.0301283744565` | `0.0758619679225` | `0.332429169833` |
| `0.02` | `7` | `21.1118289348` | `0.72174944302` | `0.000828410039313` | `0.0104976215157` | `0.111989871968` | `0.324480761478` |
| `0.02` | `8` | `24.1278061703` | `0.722882484093` | `0.00364780957364` | `0.0341256540284` | `0.0764861040148` | `0.334919974466` |
| `-0.02` | `0` | `0` | `0` | `0` | `0` | `0.123316344242` | `0.242578152355` |
| `-0.02` | `1` | `3.01597863452` | `0.737098982905` | `0.00341363982114` | `0.0337127274385` | `0.0644219524792` | `0.323928417122` |
| `-0.02` | `2` | `6.03194915798` | `0.731395743347` | `0.0040281968068` | `0.0377500646538` | `0.0568892131598` | `0.329570921003` |
| `-0.02` | `3` | `9.04792391127` | `0.724228332635` | `0.0016257726283` | `0.0166390447563` | `0.109698782497` | `0.325403746719` |
| `-0.02` | `4` | `12.0639046188` | `0.721357041179` | `0.00225959558892` | `0.024386350022` | `0.0863455139607` | `0.33786154615` |
| `-0.02` | `5` | `15.0798778875` | `0.725232222418` | `0.00411507310057` | `0.0370818028008` | `0.054832266169` | `0.333361781918` |
| `-0.02` | `6` | `18.0958491626` | `0.732563202136` | `0.00301613054256` | `0.0301283744566` | `0.0758619679234` | `0.332429169831` |
| `-0.02` | `7` | `21.1118289348` | `0.73754113578` | `0.000834464098781` | `0.0104976215149` | `0.111989871968` | `0.324480761475` |
| `-0.02` | `8` | `24.1278061703` | `0.736500016271` | `0.0036735186901` | `0.0341256540276` | `0.0764861040199` | `0.334919974469` |

**Table 16 (Package 504 — Eight-Pass Orbital Stability Under Halved Amplitude (`eta = 0.01, n = 40`) and Grid Refinement (`eta = 0.02, n = 64`)).**

Halving $`\eta`$ halves `norm` linearly across all eight passes (`0.167457395545` vs. `0.334919974466` at pass `8`); refining `n = 40 -> 64` at $`\eta = 0.02`$ changes `t, peak, low, norm` by at most `1.510e-11` across all nine slices.

| $`\eta`$ | `n` | Pass `j` | `t` | `peak` | `low` | `qmax` | `rmax` | `norm` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.01` | `40` | `0` | `0` | `0` | `0` | `0` | `0.0616581721211` | `0.121289076178` |
| `0.01` | `40` | `1` | `3.01607902362` | `0.725994708908` | `0.00169669418545` | `0.0168578586988` | `0.0322003363487` | `0.161964454883` |
| `0.01` | `40` | `2` | `6.03215601891` | `0.728955471821` | `0.00201965833633` | `0.0188738103452` | `0.0284419165794` | `0.164776888416` |
| `0.01` | `40` | `3` | `9.0482340738` | `0.732484114274` | `0.00081857747593` | `0.00830246176473` | `0.0548748937281` | `0.162650903627` |
| `0.01` | `40` | `4` | `12.0643136157` | `0.733839283765` | `0.00114025511848` | `0.0122056917766` | `0.0431045895626` | `0.168916096042` |
| `0.01` | `40` | `5` | `15.0803912953` | `0.731998052874` | `0.0020606287322` | `0.0185399557615` | `0.0273569118251` | `0.166679276322` |
| `0.01` | `40` | `6` | `18.096468481` | `0.728353353131` | `0.00149554585976` | `0.0150424073756` | `0.0379990662894` | `0.166269500422` |
| `0.01` | `40` | `7` | `21.1125477917` | `0.725756772902` | `0.000418189131692` | `0.00528037819358` | `0.0559361034466` | `0.162354284872` |
| `0.01` | `40` | `8` | `24.1286264614` | `0.72631733902` | `0.00182884051088` | `0.0170657100557` | `0.0382162375103` | `0.167457395545` |
| `0.02` | `64` | `0` | `0` | `0` | `0` | `0` | `0.124167300342` | `0.242578152355` |
| `0.02` | `64` | `1` | `3.01597863452` | `0.722231601285` | `0.00338581271305` | `0.034020970369` | `0.0646574339507` | `0.323928417122` |
| `0.02` | `64` | `2` | `6.03194915798` | `0.728222383549` | `0.0040434285554` | `0.0376011012332` | `0.0564176870593` | `0.329570921004` |
| `0.02` | `64` | `3` | `9.04792391127` | `0.735236743576` | `0.00164476309017` | `0.0168966445956` | `0.110620133432` | `0.32540374672` |
| `0.02` | `64` | `4` | `12.0639046188` | `0.737902092167` | `0.00228306756729` | `0.0245548787588` | `0.0861325717384` | `0.33786154615` |
| `0.02` | `64` | `5` | `15.0798778875` | `0.734289474057` | `0.00412240615967` | `0.0370818028012` | `0.0559993017737` | `0.333361781918` |
| `0.02` | `64` | `6` | `18.0958491626` | `0.727024380123` | `0.00298834223891` | `0.0305169702188` | `0.0760783452162` | `0.332429169832` |
| `0.02` | `64` | `7` | `21.1118289348` | `0.721749443021` | `0.000828410034076` | `0.0104499984614` | `0.113799132069` | `0.324480761482` |
| `0.02` | `64` | `8` | `24.1278061703` | `0.722882484093` | `0.00364780956306` | `0.0340438918733` | `0.076424242627` | `0.334919974465` |

---

<a id="p505"></a>
## 5. Package 505: Free-Column Counterpropagating Encounters, Radial Frequency-Splitting Self-Correction, and Axial Dispersion

### 5.1 Tier I — Degree $`m`$ Holomorphic Column, Radial Quasimode Splitting, Encounter Swing, and Finite-Energy Realization (`PATH.md`, `SHIFT.md`, `MEET.md`, `FREE.md`, `CORRECTION.md`)

On open $`\mathbb{R}^3`$, fix the static degree $`m`$ holomorphic column ($`m \in \mathbb{Z}_{>0}, b_0 > 0`$):

```math
N_0 = (\sin f\cos m\phi, \sin f\sin m\phi, \cos f), \qquad f = 2\arctan((r/b_0)^m), \qquad c = m\cos f, \qquad F = m^2 - c^2, \qquad M = 1 + F/r^2, \qquad b = r\sqrt{M}.
```

This static map saturates the topological lower bound $`4\pi m`$ per unit length ($`w = e - B = 0`$ with $`B = N\cdot(N_x \times N_y)`$) and has strictly positive determinant $`D = M^2 \ge 1`$. For columns admitting a non-degenerate local maximum of the optical radius (a minimum of its inverse square), take the corresponding radius $`r_*`$ parameterized by $`d = -c(r_*) \in (0, m)`$ ($`r_*^2 = d(m^2 - d^2)`$, $`R^2 = (1 + d)(m^2 - d^2)`$, $`\nu^2 = (m^2 - 3d^2 - 2d)/(1 + d) > 0`$). Setting $`\rho = \log(r/r_*)`$, $`\tau = t/R`$, $`Z = z/R`$, and $`U = r\sqrt{R}\,\xi`$ casts the linearized tangent-plane wave equation for azimuthal mode $`l`$ into the exact factorized form
```math
U_{\tau\tau} - U_{ZZ} + L_l U = 0, \qquad L_l = (\partial_\rho - l - h)^* V (\partial_\rho - l - h) = -\partial_\rho V\partial_\rho + V(l + h)^2 + (V(l + h))', \qquad h = 1 + c,
```
with $`V(\rho) = R^2/b^2 = 1 + \nu^2\rho^2 + v_3\rho^3 + v_4\rho^4 + \dots`$ ($`v_3 = -4d(1 - 3d^2 + 2m^2)/(3(1 + d))`$). Taking $`m = 7, d = 3`$ gives exact integer parameters $`R^2 = 160, r_*^2 = 120, \nu = 2, h_* = 1 - d = -2`$, so leading half-turn phase shifts match modulo full revolutions.

**Theorem 5.1 (Exact Next-Order Radial Frequency Splitting and Self-Correction of the Common Frequency; `SHIFT.md`, `CORRECTION.md`).**
For large angular index $`l = \sigma p`$ ($`p = \lvert l\rvert`$, $`\sigma = \pm 1`$) in scaled variable $`y = \sqrt{p}\,\rho`$, expanding the factorized operator $`L_l`$ (explicitly retaining the $`l V'`$ term via $`g = h + V'/(2V)`$, i.e. $`g'(0) = h'(0) + \nu^2`$ and $`g''(0) = h''(0) + 3 v_3`$) yields normalized cutoff Hermite quasimodes $`\Phi_l`$ satisfying $`\|(L_l + k^2 - \omega_{\sigma,p}(k)^2)\Phi_l\|_{L^2(d\rho)} \le C(p^{-1/2} + (1 + k^4)/p)`$ with
```math
\omega_{\sigma,p}(k) = p + b_\sigma + \frac{\alpha_\sigma + k^2/2}{p}, \qquad b_\sigma = \frac{\nu}{2} + \sigma h_*, \qquad \Delta = \frac{\alpha_+ - \alpha_-}{2} = \frac{h''}{4\nu} - \frac{3 v_3 h'}{4\nu^3} = \frac{d F}{2\nu^3(1 + d)}(3 d^2 - 2d - 3 m^2 - 2) < 0.
```
Thus the slow relative frequency split $`\Delta`$ is strictly negative for EVERY non-degenerate inner circle ($`d > 0`$) of the holomorphic family. At $`m = 7, d = 3`$, exact rational series expansion gives $`V = 1 + 4\rho^2 - 72\rho^3 + \frac{196}{3}\rho^4 + \dots`$, $`h_* = -2, h' = -40, h'' = 240`$, $`b_+ = -1, b_- = 3`$, and
```math
\alpha_+ = -\frac{2105}{4} = -526.25, \qquad \alpha_- = -\frac{185}{4} = -46.25, \qquad \Delta = -240.
```
With $`\alpha_0=(\alpha_++\alpha_-)/2`$, shifting the static column parameter to $`d_n = 3 + \kappa/n`$ replaces $`\Delta \mapsto D_1 = \Delta - \kappa`$ and $`\alpha_0 \mapsto D_0 = \alpha_0 - 3\kappa/4`$, cancelling the order $`1/n`$ relative split at the prepared compensation setting $`\kappa_* = -240`$.

**Theorem 5.2 (Open-Space Counterpropagating Encounters, Swing Decomposition, and Finite-Energy Closed-Tube Realization; `MEET.md`, `FREE.md`).**
1. *Counterpropagating encounter swing:* Starting from a single localized initial velocity bump $`U(0) = 0`$, $`U_\tau(0) = a_n(\rho) G(\phi) H(Z)\cos(n\phi)`$ ($`a_n`$ the normalized smoothly cut-off Gaussian proportional to $`n^{1/4}e^{-\nu n\rho^2/2}`$ near the ring, $`G`$ smooth real supported in $`\lvert\phi\rvert < b < \pi/10`$, $`H`$ smooth real compactly supported, unit $`L^2`$ norms), on every horizon $`0 \le \tau \le C n`$ ($`S = \tau/n`$) the two chiral components $`B_\pm = U_\tau \mp [-i\sqrt{V}(\partial_\rho + i\partial_\phi - h)U]`$ travel oppositely around the column and re-encounter at $`\tau = j\pi + \chi/n`$ ($`S = j\pi/n`$) with mutual complex correlation and maximum fast-cycle relative swing
```math
\mathcal{C} = \frac{\int\overline{B_+}B_-}{\|B_+\|\|B_-\|} = e^{2 i D_1 S}\Re\bigl\{e^{2 i(\chi + D_0 S)} I(S)\bigr\} + O_C(n^{-1/2}), \qquad A_{\mathrm{rel}}^2(S) = \max_\chi K_{\mathrm{rel}} = \frac{1}{2}\bigl(1 + \lvert\cos(2 D_1 S)\rvert\,\lvert I(S)\rvert\bigr) + O_C(n^{-1/2}),
```
where $`I(S) = \int e^{i k^2 S}\lvert\widehat{H}(k)\rvert^2\,dk`$. For untuned $`\kappa = 0`$ at $`S_* = \pi/960`$, $`\cos(2 D_1 S_*) = 0`$ drops $`A_{\mathrm{rel}}`$ to $`1/\sqrt{2} + o(1)`$ regardless of clock shift $`\chi`$, recovering near $`2 S_*`$ up to axial dispersion $`\lvert I(S)\rvert < 1`$ ($`\lvert I(S)\rvert = 1 - \tfrac{1}{2}\mathrm{Var}(k^2)S^2 + O(S^4)`$ as $`S\to0`$, whereas by the Riemann–Lebesgue lemma after the change of variable $`k\mapsto k^2`$, $`I(S)\to0`$ as $`S \to \infty`$).
2. *Nonlinear finite-horizon lift and finite-energy closed tube:* For any prescribed finite horizon $`T`$ and accuracy, fixing sufficiently large $`n`$ and then choosing $`\epsilon > 0`$ sufficiently small produces a smooth nonlinear $`D > 0`$ solution matching the linearized fields within $`O_{n,T}(\epsilon^2)`$ (leading absolute field swing $`(2R/n)\|N_t(0)\|_2 A_{\mathrm{rel}}`$). For this finite horizon, closing the static column smoothly along a large planar loop of scale $`L`$ with a straight segment exceeding the causal past of the entire measurement domain and smoothly cutting off $`\pi - f`$ to zero across $`[cL/2, cL]`$ (constant outside radius $`c L`$) yields a strictly compactly supported finite-energy initial slice in open $`\mathbb{R}^3`$ whose local encounter history is identical to the straight column throughout $`[0, T]`$ without boundary walls or end reflections.

### 5.2 Tier II — Self-Correction Disclosure, Numerical Certificates, and Tables 17–19

**Transparent self-correction disclosure (`CORRECTION.md`, stage `414aae297`):** Following initial derivation (`8ed14fce4`) and numerical plan (`783a26787`), independent evaluation revealed two errors in the initial common-frequency draft: $`v_4`$ had been written as `2303/12` instead of `196/3`, and the $`l V'`$ term had been omitted when expanding $`(\partial_\rho - l - h)^* V (\partial_\rho - l - h)`$. Restoring $`v_4 = 196/3`$ and replacing $`h', h''`$ by $`g' = h' + \nu^2, g'' = h'' + 3 v_3`$ shifted both branches identically by `+38` (from `-564.25, -84.25` to `-526.25, -46.25`), matching the independent factorized quadratic-form diagonalization (`-526.624470927, -46.2514472389` at `n = 614400`). Because the correction cancels identically in $`\Delta`$, the relative split `-240` and all encounter-swing predictions were preserved unchanged.

Primary JSON certificate (`packet_505/raw/data.json`, `503` checked rows across `cases, curves, window`, `12` mutations rejected) satisfies all seven strict outward-rounded error ceilings: `refinement` $`\le 3.862 \times 10^{-9}`$, `drop_max` $`\le 1.841 \times 10^{-4}`$, `tail_06` $`\le 6.341 \times 10^{-9}`$, `change_06` $`\le 6.314 \times 10^{-11}`$, `tail_015` $`\le 9.955 \times 10^{-5}`$, `change_015` $`\le 1.201 \times 10^{-6}`$, and `amp_id` $`\le 4.441 \times 10^{-16}`$.

**Table 17 (Package 505 — Radial Frequency Shifts and Projected Encounter Swing Across Carrier Orders (`cases`)).**

Independent quadratic-form diagonalization of the factorized radial operator for $`m = 7, d = 3 + \kappa/n`$: at $`n = 614400, \kappa = 0`$, `plus = -526.624470927`, `minus = -46.2514472389`, and half-difference `split = -240.186511844` converge to exact rational values `-526.25`, `-46.25`, and `-240` (corrected per `CORRECTION.md`). Untuned $`\kappa = 0`$ drops at first mismatch (`step = 1`, `A1 = 0.707587081067` approaching $`1/\sqrt{2}`$) and recovers at `step = 2` (`0.998415935261`), whereas tuned $`\kappa = -240`$ sustains `0.999433719244` at `step = 1` (`refinement` $`\le 3.862 \times 10^{-9}`$ from `dim = 10, scale = 1` to `dim = 16, scale = 2` at `n = 153600`).

| $`n`$ | $`\kappa`$ | `dim` | `plus` | `minus` | `split` | `drop` | `A1` | `max1` | `A2` | `max2` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `9600` | `0` | `10` | `-553.084075184` | `-46.348599464` | `-253.36773786` | `0.000184023169899` | `0.742328825344` | `0.74324762335` | `0.987400536223` | `0.988175941609` |
| `9600` | `-240` | `10` | `-525.434715644` | `-45.8739866177` | `-239.780364513` | `0.000184023457009` | `0.996903876324` | `0.997693280425` | `0.992061864156` | `0.992855145554` |
| `38400` | `0` | `10` | `-532.392237742` | `-46.2734782918` | `-243.059379725` | `0.000184022596226` | `0.715075812401` | `0.715316580522` | `0.997190474332` | `0.997386687348` |
| `38400` | `-240` | `10` | `-525.961717545` | `-46.153924313` | `-239.903896616` | `0.00018402255087` | `0.998620433307` | `0.998817674616` | `0.996764782262` | `0.996962396079` |
| `153600` | `0` | `10` | `-527.755209573` | `-46.2558022492` | `-240.749703662` | `0.000184022505708` | `0.709042848824` | `0.709103691876` | `0.998248554032` | `0.998297814675` |
| `153600` | `0` | `16` | `-527.755210247` | `-46.2558028102` | `-240.749703718` | `3.91488877182e-06` | `0.709042849621` | `0.709103832258` | `0.99824855183` | `0.998297911529` |
| `153600` | `-240` | `10` | `-526.173246316` | `-46.2258460508` | `-239.973700133` | `0.00018402246684` | `0.999262777483` | `0.999312068842` | `0.99804675014` | `0.998096102061` |
| `153600` | `-240` | `16` | `-526.173246839` | `-46.2258464761` | `-239.973700181` | `3.91489148927e-06` | `0.999262778045` | `0.999312168395` | `0.998046746279` | `0.998096197303` |
| `614400` | `0` | `10` | `-526.624470927` | `-46.2514472389` | `-240.186511844` | `0.000184020821064` | `0.707587081067` | `0.70760233142` | `0.998415935261` | `0.998428264327` |
| `614400` | `-240` | `10` | `-526.230547989` | `-46.2439739397` | `-239.993287025` | `0.000184020817132` | `0.999433719244` | `0.99944604078` | `0.998359452923` | `0.99837178775` |

**Table 18 (Package 505 — Limiting Axial Dispersion Envelope and Relative Swing for Axial Half-Width `0.6` (`curves[0]`)).**

Sampled axial dispersion factor $`\lvert I(S)\rvert`$ and limiting relative amplitudes `original` vs. `tuned` across scaled encounters $`S / S_* \in [0, 2]`$ ($`S_* = \pi/960`$; spectral tail `<= 6.341e-09`, doubling change `<= 6.314e-11`). At `step = 1`, `original = 0.707106781187` ($`1/\sqrt{2}`$) while `tuned = 0.999491604352`.

| $`S/S_*`$ | $`\lvert I(S)\rvert`$ | `original` | `tuned` |
|---:|---:|---:|---:|
| `0` | `1` | `1` | `1` |
| `0.25` | `0.999829527693` | `0.980745134231` | `0.999957381015` |
| `0.5` | `0.999387912942` | `0.923762407299` | `0.999846966526` |
| `0.75` | `0.998751363535` | `0.831325928826` | `0.999687792147` |
| `1` | `0.997966934341` | `0.707106781187` | `0.999491604352` |
| `1.25` | `0.997065857923` | `0.831131934414` | `0.999266195246` |
| `1.5` | `0.99607017544` | `0.923127286887` | `0.999017060775` |
| `1.75` | `0.994996199307` | `0.979606202376` | `0.998748266408` |
| `2` | `0.993856323926` | `0.998462899643` | `0.998462899643` |

**Table 19 (Package 505 — Limiting Axial Dispersion Envelope and Relative Swing for Short Axial Half-Width `0.15` (`curves[1]`)).**

Short axial profile (`width = 0.15`, tail `<= 9.955e-05`, doubling change `<= 1.201e-06`) separating irreversible axial dispersion from recoverable phase mismatch: even with $`\kappa = -240`$ tuning, `tuned` falls monotonically to `0.975074267684` at `step = 1` and `0.930882505717` at `step = 2`.

| $`S/S_*`$ | $`\lvert I(S)\rvert`$ | `original` | `tuned` |
|---:|---:|---:|---:|
| `0` | `1` | `1` | `1` |
| `0.25` | `0.983309148084` | `0.976846762816` | `0.995818544737` |
| `0.5` | `0.957959731732` | `0.91580014807` | `0.989434113959` |
| `0.75` | `0.934850716392` | `0.823939282016` | `0.983577835352` |
| `1` | `0.901539654997` | `0.707106781187` | `0.975074267684` |
| `1.25` | `0.858155547273` | `0.814985248435` | `0.963886805406` |
| `1.5` | `0.813323788802` | `0.88744204497` | `0.952187951195` |
| `1.75` | `0.771215966142` | `0.92534065248` | `0.941067469989` |
| `2` | `0.733084478899` | `0.930882505717` | `0.930882505717` |

---

<a id="p506"></a>
## 6. Package 506: Second-Order Scale Reaction, Fast Contraction Crossing, and One-Sided Secular Drift

### 6.1 Tier I — Exact Scale-Mode Equation, Initial Contraction, Secular Expansion, and Universal Fast-Time Zero (`SCALE.md`, `DRIFT.md`, `START.md`, `SIGN.md`, `FAST.md`)

On the static holomorphic family $`n_b`$ (here $`b=b_0`$ is the scale from §5, not the optical radius, $`m > 1`$, $`\lambda = \log b`$), the uniform scale tangent mode $`Z = \partial_\lambda n_b = -r\partial_r n_b = -\sqrt{F}\,e_f`$ has finite inertia $`\mathcal{M} = \int \lvert Z\rvert^2\,dx\,dy = 4\pi^2 b^2 / \sin(\pi/m)`$ and defines the scale-shift projection $`q = \mathcal{M}^{-1}\int Z\cdot(N - n_b)\,dx\,dy`$. Expanding $`N = \exp_{n_b}(\epsilon\xi + \epsilon^2\eta + O(\epsilon^3))`$ and setting $`Q = \int (Z, \eta)\,dx\,dy`$ (with zero initial displacement and zero azimuthal mean in $`\xi_t(0)`$ or half-sum of $`\pm\epsilon`$ launches eliminating any linear term), let $`P = \partial_r + i\partial_\phi/r - c/r`$.

**Theorem 6.1 (Exact Second-Order Scale Wave Equation and All-Amplitude Initial Contraction; `SCALE.md`, `START.md`).**
1. *Exact second-order scale wave equation (all frequencies):* Defining $`C_a = \int \frac{F}{rM}(P\xi, \xi_a)`$ ($`a = t, z`$) and $`S = \int \bigl[-\frac{c(M-1)}{M^2}\lvert P\xi\rvert^2 + \frac{F}{rM}(P\xi, \xi)\bigr]`$, the exact $`O(\epsilon^2)`$ scale projection satisfies without any high-frequency approximation or restriction to the static family:
```math
Q_{tt} - Q_{zz} = S - \partial_t C_t + \partial_z C_z.
```
2. *Exact all-amplitude initial contraction:* For any smooth compactly supported meridional initial speed supported away from the axis $`N(0) = n_b`$, $`N_t(0) = v(r, \phi, z) e_f`$ with real $`v`$ satisfying $`v^2 < M`$ (no small-amplitude assumption), both direct metric inversion and second-variation integration give identically
```math
\mathcal{M}\,q_{tt}(0, z) = \int \frac{F}{r^2 M}\left(c + \frac{c}{M} + \frac{M - 1}{M}\right)v^2\,dx\,dy.
```
At the signal ring $`r_*`$ ($`d = -c(r_*)`$), the integrand coefficient equals $`(1 - 2d)/(1 + d)`$, which is strictly negative near $`d = 3`$ ($`\to -5/4`$), forcing immediate inward contraction on a given axial slice if the speed there is nonzero and supported sufficiently near the ring even while the total transverse energy second moment accelerates outward ($`T_{xx} + T_{yy} = v^2/a - (1 - a)^2/a > 0`$, wherever $`v\ne0`$, $`a = \sqrt{1 - v^2/M}`$).

**Theorem 6.2 (One-Sided Secular Expansion Drift, Global Conformal-Violation Sign, and Universal Fast-Time Zero; `DRIFT.md`, `SIGN.md`, `FAST.md`).**
1. *One-sided secular expansion drift on both sides of compensation:* For the Package `505` launch ($`m = 7, d = 3 + \kappa/n`$, leading energy coefficient $`W = 1/(4R^2)`$, $`p = d/(1+d) = d\log R/d\log b`$) on any horizon $`0 \le t \le C n R`$ in the sequential limit $`\epsilon \to 0`$ then $`n \to \infty`$, splitting $`C_a = \partial_a J + E_a`$ ($`\sup\lvert J\rvert = O(n^{-1})`$, $`\sup(\lvert E_t\rvert + \lvert E_z\rvert) = O(n^{-1/2})`$) and integrating the rapidly oscillating cross-term by parts yields the following estimate with $`H_s=e^{-is\partial_Z^2/2}H`$. The ratio is for $`t>0`$ and its limit requires $`t\to\infty`$ with $`|z|=o(t)`$ in the stated horizon.
```math
Q(t, z) = \frac{p W}{2}\int_0^t du \int_{z-t+u}^{z+t-u} \frac{\lvert H_{u/(nR)}(y/R)\rvert^2}{R}\,dy + O_C((1+t)n^{-1/2}), \qquad \frac{Q(t, z)}{W t} = \frac{p}{2} + O_C\bigl((1 + \lvert z\rvert)/t + n^{-1/2}\bigr) \to \frac{3}{8}.
```
The same positive drift is produced independently by the sum of the two single-direction launches, leaving zero leading cross-encounter correction. Because two-sided phase compensation around $`\kappa_* = -240`$ requires opposite signs of $`\Delta b`$ for $`\kappa < \kappa_*`$ vs. $`\kappa > \kappa_*`$, uniform scale-mode drift cannot provide two-sided self-tuning. Independently, across all frequencies and both polarizations, the exact global transverse virial balance obeys $`\frac{d}{dt}[D_\perp - \int(\xi, \xi_t)\,d^3x] = \int M^{-2}\lvert P\xi\rvert^2\,d^3x \ge 0`$, while instantaneous encounter pressure $`D_\perp'/W = p + (2 - p)\Re\mathcal{C} + O_C(n^{-1/2})`$ swings between $`-1/2`$ and `+2` at $`p = 3/4`$, proving that single-instant pressure cannot substitute for full-passage integration.
2. *Universal fast-time contraction-to-expansion zero (`FAST.md`):* Inside a flat axial plateau ($`W_z = 1/(2R^2)`$, fast time $`x = n\tau`$, $`d = 3 + O(1/n)`$), retaining the next-order polarization-split contribution in $`n\widetilde{C}`$ yields uniformly on any compact $`0 < x \le X`$:
```math
\frac{Q}{W_z t^2/2} \longrightarrow L(x) = \frac{3}{4} - \frac{5}{4}\left(\frac{\sin x}{x}\right)^2 - \frac{\sin(2x)}{x},
```
with $`L(0^+) = -5/2`$ and a UNIQUE positive zero $`x_* \approx 1.45042326117 \in (1, \pi/2)`$ (monotone on $`(0, \pi/2)`$, strictly positive on $`[\pi/2, \infty)`$). Thus $`t \downarrow 0`$ and $`n \to \infty`$ do not commute for the scale acceleration, and on this plateau the second-order response of each sufficiently high-frequency launch in this family exhibits at least one contraction-to-expansion reversal. Extending $`\epsilon^2 Q/\mathcal{M}`$ to the joint scaling $`\epsilon \sim 1/n`$ where formal drift rivals the $`O(1/n)`$ tuning scale remains open (not established by the sequential limit).

### 6.2 Tier II — Post-Preliminary Fast-Time Disclosure, Numerical Certificates, and Tables 20–22

**Transparent post-preliminary disclosure (`TEST.md`, `FAST.md`):** Following initial registration (`7ebcec833`), derivation (`5cb398b71`), and plan (`ff3563e74`), the first numerical plateau trace revealed a rapid negative-to-positive scale crossing. The analytic limiting law $`L(x)`$ and its unique zero (approximately `1.45042326117`) were derived *after* that preliminary observation (`cbfd3ab56`) and then tested without parameter tuning against the three-way $`\kappa`$ grid up to `n = 153600` (`cross = 1.45044116947` at $`\kappa = -240`$).

Primary JSON certificate (`packet_506/raw/data.json`, `250` audited rows across `cases, hit, trace, axis`, `12` mutations rejected) satisfies all seven strict outward-rounded error ceilings: `start_diff` $`\le 3.598 \times 10^{-14}`$, `refinement` $`\le 1.155 \times 10^{-9}`$, `cross_153600` $`\le 5.536 \times 10^{-5}`$, `energy_err` $`\le 3.331 \times 10^{-16}`$, `matched_late` $`\le 4.506 \times 10^{-7}`$, `axis_quad_diff` $`\le 2.221 \times 10^{-16}`$, and `axis_slope_err` $`\le 1.666 \times 10^{-16}`$.

**Table 20 (Package 506 — Initial Scale Contraction, Fast Crossing Zero, and One-Sided Secular Drift (`cases`)).**

Three-way identical initial contraction coefficient `geo` (`start_diff` $`\le 3.598 \times 10^{-14}`$, approaching `-1.25`), fast-time sign-reversal crossing `cross` converging to the universal root, approximately `1.45042326117` (`cross_153600` $`\le 5.536 \times 10^{-5}`$), and positive secular drift `first, later` converging to $`p = 3/4`$ on BOTH sides of compensation ($`\kappa = -480, -240, 0`$), with energy-matched solo-subtracted residual `matched` $`\le 4.506 \times 10^{-7}`$.

| $`n`$ | $`\kappa`$ | `dim` | `geo` | `cross` | `p` | `first` | `later` | `extra` | `matched` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `9600` | `-480` | `10` | `-1.23625760826` | `1.45132883655` | `0.746835443038` | `0.748010669475` | `0.748011086605` | `-8.0523618718e-05` | `3.22397875396e-07` |
| `9600` | `-240` | `10` | `-1.24095921797` | `1.45071449368` | `0.748427672956` | `0.749661529525` | `0.749665361887` | `-7.92660201361e-05` | `3.25896030606e-07` |
| `9600` | `0` | `10` | `-1.24559801745` | `1.45011287296` | `0.75` | `0.751294644634` | `0.751309545751` | `-7.79462255933e-05` | `3.67351921327e-07` |
| `38400` | `-480` | `10` | `-1.246556056` | `1.45064566163` | `0.74921630094` | `0.749509514632` | `0.749509515613` | `-1.96836814027e-05` | `2.0286279212e-08` |
| `38400` | `-480` | `16` | `-1.246556056` | `1.4506456619` | `0.74921630094` | `0.749509515411` | `0.749509516436` | `-1.96838416706e-05` | `2.02862594501e-08` |
| `38400` | `-240` | `10` | `-1.24772851428` | `1.45049512721` | `0.749608763693` | `0.749905555914` | `0.74990559071` | `-1.96030094031e-05` | `2.03402605869e-08` |
| `38400` | `-240` | `16` | `-1.24772851428` | `1.45049512761` | `0.749608763693` | `0.749905556758` | `0.749905591613` | `-1.96031697683e-05` | `2.03402301668e-08` |
| `38400` | `0` | `10` | `-1.24889724108` | `1.45034537197` | `0.75` | `0.750300411967` | `0.750300552133` | `-1.95213451305e-05` | `2.09811643614e-08` |
| `38400` | `0` | `16` | `-1.24889724108` | `1.45034537224` | `0.75` | `0.750300412881` | `0.750300553127` | `-1.95215055956e-05` | `2.09811206187e-08` |
| `153600` | `-480` | `10` | `-1.24913839781` | `1.45047861692` | `0.749804534793` | `0.74987779202` | `0.749877792015` | `-4.89237965307e-06` | `1.2706259378e-09` |
| `153600` | `-240` | `10` | `-1.2494313981` | `1.45044116947` | `0.749902305588` | `0.749975784674` | `0.749975785146` | `-4.88730450821e-06` | `1.27147492535e-09` |
| `153600` | `0` | `10` | `-1.24972416841` | `1.45040377066` | `0.75` | `0.750073701595` | `0.750073703542` | `-4.88221378958e-06` | `1.28147148448e-09` |

**Table 21 (Package 506 — Finite-Axial-Length Limiting Scale-Shift Quadrature (`axis[1], order = 96`)).**

Exact retarded-cone quadrature of the finite-axial-length scale response measured in axial half-widths (`axis_quad_diff` $`\le 2.221 \times 10^{-16}`$ vs. `order = 48`): `Q/t` (`rate`) approaches exact asymptotic slope `3/8 = 0.375` (`0.37169496242` at `t = 32`), with consecutive slopes matching `0.375` within `1.666e-16` for $`t \ge 1`$.

| $`t`$ | `Q` | `rate` ($`Q/t`$) | `plateau` ($`Q/t^2`$) |
|---:|---:|---:|---:|
| `0.1` | `0.00380066403652` | `0.0380066403652` | `0.380066403652` |
| `0.5` | `0.0874314074983` | `0.174862814997` | `0.349725629993` |
| `1` | `0.269238797454` | `0.269238797454` | `0.269238797454` |
| `2` | `0.644238797454` | `0.322119398727` | `0.161059699364` |
| `4` | `1.39423879745` | `0.348559699364` | `0.0871399248409` |
| `8` | `2.89423879745` | `0.361779849682` | `0.0452224812102` |
| `16` | `5.89423879745` | `0.368389924841` | `0.0230243703026` |
| `32` | `11.8942387975` | `0.37169496242` | `0.0116154675756` |

**Table 22 (Package 506 — Instantaneous Pressure Swing vs. Nearly Constant Accumulated Scale Drift Across One Plateau Encounter (`hit[::8]`)).**

Sampled across fast encounter phase $`\tau \in [\pi - \pi/n, \pi + \pi/n]`$ at `n = 38400, kappa = -240`: instantaneous radial pressure `stress` swings from `-0.500483198943` to `+1.99976183146` while accumulated scale coefficient `both` stays locked between `0.749905555335` and `0.749905556707`.

| $`\tau`$ | `both` | `stress` | `kinetic` |
|---:|---:|---:|---:|
| `3.14151084128` | `0.749905555423` | `1.99975445423` | `0.999901973172` |
| `3.14153129436` | `0.749905555337` | `0.772084156354` | `0.508967927376` |
| `3.14155174744` | `0.74990555553` | `-0.500479504016` | `9.70957435306e-05` |
| `3.14157220051` | `0.74990555597` | `0.727295857019` | `0.491073143865` |
| `3.14159265359` | `0.749905555914` | `1.99975878733` | `0.999903706479` |
| `3.14161310667` | `0.749905555609` | `0.771878676394` | `0.508885782565` |
| `3.14163355974` | `0.749905556013` | `-0.500483198943` | `9.56201602999e-05` |
| `3.14165401282` | `0.749905556671` | `0.727501342157` | `0.491155293265` |
| `3.1416744659` | `0.749905556404` | `1.99976183146` | `0.999904924337` |

---

<a id="p507"></a>
## 7. Package 507: Signed Contact Deformation, Angle-Blind Quartic Delay, Coherent Radial Excitation, and Axial Work Flux

### 7.1 Tier I — Normal-Graph Collisions, Leading Quartic Delay, Mode-2 Accumulation, and Transverse Axial Work Flux (`CONTACT.md`, `NEXT.md`, `LOCAL.md`, `BANDS.md`, `SHAPE.md`)

On the straight $`m = 7, d = 3`$ holomorphic column, represent the full perturbed map in orthonormal graph normals $`Y`$ ($`\xi = \sqrt{M} Y`$ at linear order) and prepare TWO already separated counterpropagating packets around $`\phi = \mp\pi/2`$ at $`\tau_i = -\pi/2`$ with independent amplitude markers $`s_+, s_-`$ (both equal to $`\epsilon`$ in the main launch), $`h = 1/n`$, $`y = \rho/\sqrt{h}`$, $`P = e^{-y^2}`$, even smooth angular bump $`G`$ (width $`< \pi/5`$, shifted profile $`G_\sigma = G(\phi - \sigma\tau)`$), smooth compact axial profiles $`H_\sigma(Z)`$, and controlled relative orientation error $`\delta`$ at collision center $`\tau = 0`$:

```math
A_\sigma = R h\,a_\sigma g_\sigma \sin X_\sigma, \qquad X_\sigma = n(\tau - \sigma\phi) + \tau, \qquad g_\sigma = P G_\sigma H_\sigma, \qquad a_\sigma = e^{-i\sigma h_*\tau} a_\sigma^0, \qquad a_+^0 = 1, \quad a_-^0 = e^{i\delta}.
```

The displayed $`A_\sigma`$ are leading linear packets. Use the separated linear data for position and velocity at launch, with smooth spatial cutoffs. Expand $`Y = Y_1 + Y_2 + Y_3 + \dots`$ first in small amplitude at fixed $`n`$, then $`h = 1/n \to 0`$ on a fixed number of encounters.

**Theorem 7.1 (Signed Local Second-Order Deformation, Angle-Blind Quartic Phase Delay, and Coherent $`P_2`$ Accumulation; `CONTACT.md`, `NEXT.md`, `BANDS.md`, `SHAPE.md`).**
1. *Signed local standing pattern vanishing behind the fronts:* Because the static column is minimal ($`\mathrm{tr}\,K = 0`$) and $`L_3`$ carries at most two derivatives, the mixed second-order coefficient $`W = [s_+ s_-]Y_2`$ is driven at leading order by the angular component of the second fundamental form $`K_{ll}(r_*)=K=m\sin f_*(1-c_*)(1,0)/(R^2\sqrt{M_*})`$ (stars denote evaluation at the ring) and equals
```math
W = \frac{R^2 h^2}{4} g_+ g_- \Bigl[\bigl\{K(a_+\cdot a_-) - 2(K\cdot a_+)a_- - 2(K\cdot a_-)a_+\bigr\}\cos(X_+ - X_-) - K(a_+\cdot a_-)\cos(X_+ + X_-)\Bigr] + O(h^{5/2}).
```
At collision center $`\tau = 0`$, the coefficient of the difference-phase cosine inside the brackets, divided by $`\lvert K\rvert`$, equals $`(-3\cos\delta, -2\sin\delta)`$, reading the sign of $`\delta`$ linearly. Because both sum and difference fast phases are non-characteristic, $`W`$ vanishes to arbitrarily high order in $`h`$ on every separated inter-collision window; moreover, by angular frequency-band separation (`BANDS.md`), any potential $`O(\epsilon)`$ first-second cross-term in the angularly averaged correlation is smaller than every power of $`h`$.
2. *Angle-blind quartic delay and zero leading relative-angle turn:* Because the entire second variation obeys $`\|\partial Y_2\|_2 = O(h^{1/4})`$ and $`\|Y_2\|_2 = O(h^{1/2})`$ (via the $`L^1_\rho L^2_{\phi,Z} \hookrightarrow H^{-1}`$ bound on the narrow ring), its feedback $`\mathcal{E}_3'(Y_1)Y_2`$ has $`L^2`$ norm $`O(h^{-1/2})`$, strictly subleading to the $`O(h^{-3/4})`$ quartic source from $`L_4^{\mathrm{lead}} = 2\lvert p\rvert^2\lvert q\rvert^2`$ ($`u=t-R\phi,\ v=t+R\phi,\ p = \partial_u Y_1,\ q = \partial_v Y_1`$), in which the dot-product $`(p\cdot q)^2`$ cancels identically! For $`C_\sigma=[s_\sigma s_{-\sigma}^2]Y_3`$, the leading resonant approximation $`C_\sigma^{(0)} = R a_\sigma \Re(e^{in(\tau-\sigma\phi)} c_\sigma)`$ obeys
```math
(\partial_\tau + \sigma\partial_\phi - \tfrac{i}{2} L_y) c_\sigma = -e^{i\tau} P^3 G_\sigma H_\sigma G_{-\sigma}^2 H_{-\sigma}^2, \qquad \|\partial(C_\sigma - C_\sigma^{(0)})\|_2 + \|C_\sigma - C_\sigma^{(0)}\|_2 = O(h^{-1/2}),
```
with $`c_\sigma=0`$ before contact and $`L_y = -\partial_y^2 + 4y^2`$. Projecting onto $`P`$ yields a positive phase delay independent of $`\delta`$ $`D_\sigma(Z) = d_0 H_{-\sigma}^2(Z)`$ per completed crossing ($`d_0 = \frac{1}{2\sqrt{2}}\int G^2\,d\phi > 0`$). For equal profiles $`H_+ = H_- = H`$ at encounter index $`j`$ ($`\tau = j\pi + \chi/n`$, $`j \ge 1`$ fixed),
```math
\frac{1}{n}[\epsilon^2]\mathcal{C} = e^{i\delta}(2j + 1) d_0 \frac{\int H^4}{\int H^2}\sin(2\chi) + O(n^{-1/4}),
```
so for fixed $`\lvert\chi\rvert < \pi/4`$, $`[\epsilon^2]\arg\mathcal{C}/n = O(n^{-1/4})`$ vanishes in the limit (leaving both the orientation error $`\delta`$ and the fast-cycle peak swing unchanged at order $`n\epsilon^2`$).
3. *Coherent excitation of the second even radial mode:* Because $`P_2 = (4y^2 - 1)P/\sqrt{2}`$ has eigenvalue $`L_y P_2 = 10 P_2`$ (frequency difference $`4`$ above $`P`$, matching the inter-collision interval $`\pi`$ modulo $`2\pi`$) and overlap $`\langle P_2, P^3\rangle/\|P_2\|^2 = -1/4`$, on the central ray $`\phi = \sigma\tau`$ after $`j`$ completed crossings its coefficient accumulates coherently with identical sign:
```math
\langle P_2, c_\sigma\rangle / \|P_2\|^2 = j e^{5i\tau} G(0) H_\sigma H_{-\sigma}^2 \frac{1}{8}\int G^2(x)\cos(2x)\,dx,
```
remaining parallel to $`a_\sigma`$ and orthogonal to $`P`$ (carrying no linear swing recovery in $`P`$).

**Theorem 7.2 (Transverse Axial Work-Flux Moments and Opposite-Sign Width Responses; `LOCAL.md`).**
Let $`E_\sigma`$ denote the incoming coefficient of $`s_\sigma^2`$ in the energy of packet $`\sigma`$, equal to $`\tfrac12 R^3\sqrt h\,(\int P^2)(\int G^2)A_\sigma^I(1+O(\sqrt h))`$. Strictly between the first and second contact, let $`\eta_\sigma`$ isolate packet $`\sigma`$, $`g(Z)`$ be any smooth weight, $`I_\sigma = H_\sigma^2`$, $`A_\sigma^I = \int I_\sigma\,dZ`$, and define the fourth-order mixed axial excess-work flux moment $`\mathcal{P}_\sigma[g] = [s_+^2 s_-^2]\int \eta_\sigma g(Z) F_z\,d^3x`$ ($`F_z = -\Pi\cdot N_z`$). Then
```math
\frac{\mathcal{P}_\sigma[g]}{E_\sigma} = \frac{1}{A_\sigma^I}\int g(Z) I_\sigma(Z) D_\sigma'(Z)\,dZ + O(h^{1/4}), \qquad D_\sigma = d_0 I_{-\sigma},
```
yielding three distinct leading-order signed outcomes independent of $`\delta`$: (i) for sufficiently small fixed $`|b|>0`$ and two identical even bumps centered at $`\pm b/2`$, $`g = 1`$ gives equal and opposite restoring impulses proportional to $`\partial_b \int I(Z-b/2)I(Z+b/2)\,dZ = -b\int (I')^2 + O(b^3)`$; (ii) for coincident identical profiles $`I_+ = I_- = I`$ with center $`\mu`$, each wave has zero net force and contracting width moment $`\mathcal{P}_\sigma[Z - \mu]/E_\sigma = -\frac{d_0}{2}\frac{\int I^2}{\int I} + O(h^{1/4}) < 0`$; and (iii) placing a sufficiently narrow even $`I_+`$ inside a strict quadratic minimum (central dip) of $`I_-`$ yields positive (expanding) moment for wave `+` alongside negative (contracting) moment for wave `-`, while the sum of the unnormalized leading moments remains proportional to $`-\int I_+ I_- \le 0`$.

### 7.2 Tier II — Separate Local-Flux Registration, Numerical Certificates, and Tables 23–26

**Transparent preregistration note (`TEST.md`, `LOCAL-START.md`):** The axial work-flux question was registered separately (`f91909729`) after initial package registration (`c3701550b`) and prior to its analytical derivation (`3686a6215`) and control-prediction freeze (`de4fc6fe1`). Primary JSON certificate (`packet_507/raw/data.json`, `46` checked rows across `local, geometry, phase, flux`, `13` mutations rejected) satisfies all eight strict outward-rounded error ceilings: `local_det` $`\le 8.882 \times 10^{-16}`$, `phase_turn` $`\le 1.239 \times 10^{-12}`$, `phase_err_zero` $`\le 2.221 \times 10^{-12}`$, `phase_err_128` $`\le 6.779 \times 10^{-4}`$, `phase_err_512` $`\le 1.848 \times 10^{-4}`$, `phase_res_diff` $`\le 1.695 \times 10^{-7}`$, `flux_fine_err` $`\le 2.481 \times 10^{-7}`$, and `flux_slope_err` $`\le 1.049 \times 10^{-8}`$ (with `geometry` at `res = 512` and `1024` matching identically to `0` FP64 difference).

**Table 23 (Package 507 — Signed Local Second-Order Spatial Deformation and Quartic Determinant Identity (`local`)).**

At collision center $`\tau = 0`$, the mixed second-order spatial standing pattern scales with `(-3 cos delta, -2 sin delta)` (`second = ±0.591040413323` at $`\delta = \mp 0.3`$, distinguishing error sign linearly), whereas the quartic leading Lagrangian equals $`2\lvert p\rvert^2\lvert q\rvert^2`$ (`quartic = 0.5`, determinant identity residual `<= 8.882e-16`) independently of $`\delta`$.

| $`\delta`$ | `first` | `second` | `quartic` | `error` |
|---:|---:|---:|---:|---:|
| `0` | `-3` | `0` | `0.5` | `8.881784197e-16` |
| `-0.3` | `-2.86600946738` | `0.591040413323` | `0.5` | `8.881784197e-16` |
| `0.3` | `-2.86600946738` | `-0.591040413323` | `0.5` | `8.881784197e-16` |
| `1.57079632679` | `-1.92236468869e-16` | `-2` | `0.5` | `4.4408920985e-16` |

**Table 24 (Package 507 — Radial Phase-Delay Coefficient and Coherent Second-Even-Mode Accumulation (`geometry`)).**

Trapezoidal quadratures at `res = 512, 1024` matching identically to FP64 precision (`lam = 1/sqrt(2) = 0.707106781187`, `d0 = 0.104303286195`, mean one-contact delay `avg = 0.0814199370324`, and coherent $`P_2`$ amplitude `side = 0.0361198342041` accumulating linearly `once, twice, four = 0.0361198342041, 0.0722396684082, 0.144479336816`).

| `res` | `lam` | `d0` | `avg` | `side` | `once` | `twice` | `four` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `512` | `0.707106781187` | `0.104303286195` | `0.0814199370324` | `0.0361198342041` | `0.0361198342041` | `0.0722396684082` | `0.144479336816` |
| `1024` | `0.707106781187` | `0.104303286195` | `0.0814199370324` | `0.0361198342041` | `0.0361198342041` | `0.0722396684082` | `0.144479336816` |

**Table 25 (Package 507 — Next-Contact Correlation and Delay-Derivative Verification Across Grids, Frequencies, and Angles (`phase`)).**

Direct retarded circular-ray evaluation at $`\tau = \pi + \chi/n`$: relative-angle turn `turn` stays $`\le 1.239 \times 10^{-12}`$ across all `32` runs; at $`\chi = 0`$, order $`n`$ correlation shift vanishes (`err` $`\le 2.221 \times 10^{-12}`$); at $`\chi = 0.35`$, error against $`3\,\mathrm{avg}\,e^{i\delta}\sin(2\chi)`$ drops from `6.779e-04` (`n = 128`) to `1.848e-04` (`n = 512`, `phase_res_diff` $`\le 1.695 \times 10^{-7}`$).

| `res` | `n` | $`\chi`$ | $`\delta`$ | `re` | `im` | `change` | `imag` | `turn` | `err` | `base` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `512` | `128` | `0` | `0` | `1` | `0` | `-5.55111512313e-13` | `0` | `0` | `5.55111512313e-13` | `3.33066907388e-16` |
| `512` | `128` | `0` | `-0.3` | `0.955336489126` | `-0.295520206661` | `-1.11022302463e-12` | `8.32667268469e-13` | `4.67384087191e-13` | `1.38777878078e-12` | `3.33066907388e-16` |
| `512` | `128` | `0` | `0.3` | `0.955336489126` | `0.295520206661` | `-1.11022302463e-12` | `-8.32667268469e-13` | `-4.67384087191e-13` | `1.38777878078e-12` | `3.33066907388e-16` |
| `512` | `128` | `0` | `1.57079632679` | `6.12323399574e-17` | `1` | `0` | `-5.55111512313e-13` | `-3.39907768362e-29` | `5.55111512313e-13` | `3.33066907388e-16` |
| `512` | `128` | `0.35` | `0` | `0.764452065779` | `0` | `0.158034193143` | `0` | `0` | `0.000677702552756` | `0.000390121505548` |
| `512` | `128` | `0.35` | `-0.3` | `0.730308952626` | `-0.225911032462` | `0.150975831241` | `-0.0467022974175` | `2.14991305961e-13` | `0.000677702554572` | `0.000390121505548` |
| `512` | `128` | `0.35` | `0.3` | `0.730308952626` | `0.225911032462` | `0.150975831241` | `0.0467022974175` | `-2.14991305961e-13` | `0.000677702554572` | `0.000390121505548` |
| `512` | `128` | `0.35` | `1.57079632679` | `4.68091887729e-17` | `0.764452065779` | `9.67680343943e-18` | `0.158034193143` | `-2.04650644745e-29` | `0.000677702552756` | `0.000390121505548` |
| `512` | `512` | `0` | `0` | `1` | `0` | `1.11022302463e-12` | `0` | `0` | `1.11022302463e-12` | `2.22044604925e-16` |
| `512` | `512` | `0` | `-0.3` | `0.955336489126` | `-0.295520206661` | `-2.22044604925e-12` | `0` | `-6.56186675355e-13` | `2.22044604925e-12` | `2.28878339926e-16` |
| `512` | `512` | `0` | `0.3` | `0.955336489126` | `0.295520206661` | `-2.22044604925e-12` | `0` | `6.56186675355e-13` | `2.22044604925e-12` | `2.28878339926e-16` |
| `512` | `512` | `0` | `1.57079632679` | `6.12323399574e-17` | `1` | `6.16297582204e-29` | `1.11022302463e-12` | `6.35179545195e-30` | `1.11022302463e-12` | `2.22044604925e-16` |
| `512` | `512` | `0.35` | `0` | `0.76481774459` | `0` | `0.157541150795` | `0` | `0` | `0.000184660205251` | `2.44426940137e-05` |
| `512` | `512` | `0.35` | `-0.3` | `0.730658298938` | `-0.22601909794` | `0.150504809893` | `-0.04655659344` | `4.73095354769e-13` | `0.000184660204095` | `2.44426940134e-05` |
| `512` | `512` | `0.35` | `0.3` | `0.730658298938` | `0.22601909794` | `0.150504809893` | `0.04655659344` | `-4.73095354769e-13` | `0.000184660204095` | `2.44426940134e-05` |
| `512` | `512` | `0.35` | `1.57079632679` | `4.68315801422e-17` | `0.76481774459` | `9.64661330266e-18` | `0.157541150795` | `1.57649349067e-28` | `0.000184660205251` | `2.44426940137e-05` |
| `1024` | `128` | `0` | `0` | `1` | `0` | `-1.11022302463e-12` | `0` | `0` | `1.11022302463e-12` | `4.4408920985e-16` |
| `1024` | `128` | `0` | `-0.3` | `0.955336489126` | `-0.295520206661` | `1.11022302463e-12` | `-2.77555756156e-13` | `6.29341960545e-14` | `1.14439169963e-12` | `1.57009245868e-16` |
| `1024` | `128` | `0` | `0.3` | `0.955336489126` | `0.295520206661` | `1.11022302463e-12` | `2.77555756156e-13` | `-6.29341960545e-14` | `1.14439169963e-12` | `1.57009245868e-16` |
| `1024` | `128` | `0` | `1.57079632679` | `6.12323399574e-17` | `1` | `-1.84889274661e-28` | `-1.11022302463e-12` | `1.16907720989e-28` | `1.11022302463e-12` | `4.4408920985e-16` |
| `1024` | `128` | `0.35` | `0` | `0.764452065779` | `0` | `0.158034362553` | `0` | `0` | `0.000677871963353` | `0.000390121505548` |
| `1024` | `128` | `0.35` | `-0.3` | `0.730308952626` | `-0.225911032462` | `0.150975993082` | `-0.0467023474815` | `-3.99001501783e-13` | `0.000677871962725` | `0.000390121505548` |
| `1024` | `128` | `0.35` | `0.3` | `0.730308952626` | `0.225911032462` | `0.150975993082` | `0.0467023474815` | `3.99001501783e-13` | `0.000677871962725` | `0.000390121505548` |
| `1024` | `128` | `0.35` | `1.57079632679` | `4.68091887729e-17` | `0.764452065779` | `9.67681381273e-18` | `0.158034362553` | `1.13028771859e-28` | `0.000677871963353` | `0.000390121505548` |
| `1024` | `512` | `0` | `0` | `1` | `0` | `-5.55111512313e-13` | `0` | `0` | `5.55111512313e-13` | `3.33066907388e-16` |
| `1024` | `512` | `0` | `-0.3` | `0.955336489126` | `-0.295520206661` | `1.11022302463e-12` | `-5.55111512313e-13` | `-2.02224945569e-13` | `1.24126707662e-12` | `6.68442777729e-16` |
| `1024` | `512` | `0` | `0.3` | `0.955336489126` | `0.295520206661` | `1.11022302463e-12` | `5.55111512313e-13` | `2.02224945569e-13` | `1.24126707662e-12` | `6.68442777729e-16` |
| `1024` | `512` | `0` | `1.57079632679` | `6.12323399574e-17` | `1` | `6.16297582204e-29` | `-5.55111512313e-13` | `-9.56205350566e-29` | `5.55111512313e-13` | `3.33066907388e-16` |
| `1024` | `512` | `0.35` | `0` | `0.76481774459` | `0` | `0.157541193113` | `0` | `0` | `0.000184702522512` | `2.4442694014e-05` |
| `1024` | `512` | `0.35` | `-0.3` | `0.730658298938` | `-0.22601909794` | `0.15050485032` | `-0.046556605947` | `-1.23883301231e-12` | `0.000184702521638` | `2.44426940139e-05` |
| `1024` | `512` | `0.35` | `0.3` | `0.730658298938` | `0.22601909794` | `0.15050485032` | `0.046556605947` | `1.23883301231e-12` | `0.000184702521638` | `2.44426940139e-05` |
| `1024` | `512` | `0.35` | `1.57079632679` | `4.68315801422e-17` | `0.76481774459` | `9.64661589382e-18` | `0.157541193113` | `1.88173166158e-28` | `0.000184702522512` | `2.4442694014e-05` |

**Table 26 (Package 507 — Exit Transverse Axial Work-Flux Moments Across Centered, Displaced, and Dip-Profile Setups (`flux`)).**

Between first and second contact: displaced identical profiles ($`b = \pm 0.2, \mathrm{dip} = 0`$) receive opposite restoring impulses `force = ∓0.0563211605045` matching overlap slope within `1.049e-08`; centered identical profiles ($`b = 0, \mathrm{dip} = 0`$) yield equal contracting width moments `-0.0407098876921` summing to `-0.0814197753842` vs. `-avg = -0.0814199370324`; a central dip in the second wave (`dip = 1`) flips the first wave's width moment positive (`+0.00532567662111`) while the second contracts (`-0.0136343891885`, sum `-0.00830871256742` vs. `target = -0.00830846456465`, fine error `<= 2.481e-07`).

| `res` | `b` | `dip` | `force` | `other` | `slope` | `width` | `second` | `together` | `target` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `512` | `0` | `0` | `-4.16333634234e-17` | `-4.16333634234e-17` | `0` | `-0.040709645221` | `-0.040709645221` | `-0.081419290442` | `-0.0814199370324` |
| `512` | `-0.2` | `0` | `0.0563211290109` | `-0.0563211290109` | `0.0563211709916` | `-0.0377643044478` | `-0.0377643044478` | `-0.0755286088956` | `-0.0755290912359` |
| `512` | `0.2` | `0` | `-0.0563211290109` | `0.0563211290109` | `-0.0563211709916` | `-0.0377643044478` | `-0.0377643044478` | `-0.0755286088956` | `-0.0755290912359` |
| `512` | `0` | `1` | `0` | `6.93889390391e-18` | `0` | `0.0053251337881` | `-0.0136345902678` | `-0.00830945647968` | `-0.00830846456465` |
| `1024` | `0` | `0` | `-1.38777878078e-17` | `-1.38777878078e-17` | `0` | `-0.0407098876921` | `-0.0407098876921` | `-0.0814197753842` | `-0.0814199370324` |
| `1024` | `-0.2` | `0` | `0.0563211605045` | `-0.0563211605045` | `0.0563211709902` | `-0.0377644853251` | `-0.0377644853251` | `-0.0755289706503` | `-0.0755290912359` |
| `1024` | `0.2` | `0` | `-0.0563211605045` | `0.0563211605045` | `-0.0563211709909` | `-0.0377644853251` | `-0.0377644853251` | `-0.0755289706503` | `-0.0755290912359` |
| `1024` | `0` | `1` | `0` | `0` | `1.73472347598e-13` | `0.00532567662111` | `-0.0136343891885` | `-0.00830871256742` | `-0.00830846456465` |

---

<a id="p508"></a>
## 8. Package 508: Finite-Phase-Shift Envelope PDE, Conserved Ray Polarization, and Reverse Radial-Mode Current

### 8.1 Tier I — Coupled Envelope PDE, Conditional Full-Field Lift, Polarization Conservation, and Narrow-Contact Reverse Current (`LIMIT.md`, `READ.md`, `BACK.md`)

Retaining the Package `507` setup on the $`m = 7, d = 3`$ column, elevate the amplitude scaling to $`\epsilon = \sqrt{\gamma h}`$ with fixed $`\gamma > 0`$ so that the accumulated phase shift $`n\epsilon^2 = \gamma`$ is FINITE and assume that the full perturbation gradients remain $`O(\sqrt{h})`$. Writing $`Y^a = R h\epsilon \sum_\sigma e^{-\sigma h_*\tau J}\Im\{e^{in(\tau-\sigma\phi)} u_\sigma(\tau, \phi, y, Z)\} + Y^{\mathrm{nr}}`$ with $`L = -\partial_y^2 + 4y^2`$ and $`D_\sigma = \partial_\tau + \sigma\partial_\phi`$, where $`J(a_1,a_2)=(-a_2,a_1)`$ and $`Y^{\mathrm{nr}}=O(h^{5/2})`$ removes the nonresonant mixed harmonics by division by the principal symbol on the fixed annular cutoff, the resonant normal-graph equations close without truncating radial modes into the coupled radial-oscillator envelope PDE:

```math
D_\sigma u_\sigma = \frac{i}{2} L u_\sigma - i\gamma \lvert u_{-\sigma}\rvert^2 u_\sigma,
```

with initial data $`u_\sigma(-\pi/2) = e^{-i\pi/2} a_\sigma^0 P(y) G(\phi + \sigma\pi/2) H(Z)`$, $`a_+^0 = (1, 0)`$, $`a_-^0 = (\cos\delta, \sin\delta)`$.

**Theorem 8.1 (Conditional Full-Field Lift and Exact Ray-Wise Polarization Conservation; `LIMIT.md`, `READ.md`).**
1. *Conditional full-field error bound:* Write $`e_Y=Y-Y^a`$ and let $`E_i`$ denote the initial error energy norm equivalent to $`\|\partial e_{Y,i}\|_2+\|e_{Y,i}\|_2`$. Suppose on a fixed finite horizon $`[\tau_i, \tau_f]`$ the envelope solution $`u_\sigma`$ is smooth and Schwartz in $`y`$, and the full $`S^2`$ equation admits a smooth solution $`Y`$ matching initial data within $`E_i = O(h)`$, $`\|e_{Y,i}\|_2 + \|\partial_t e_{Y,i}\|_{H^{-1}} = O(h^{3/2})`$ and satisfying the uniform first-derivative hypothesis
```math
\sup \lvert\partial Y\rvert \le C_T\sqrt{h}
```
(crucially requiring NO bound on second derivatives of $`Y`$, no ansatz on wave shape, and no polarization assumption). Because the full-equation residual obeys $`\|f\|_2 = O(h^{5/4})`$ and $`\|f\|_{H^{-1}} = O(h^{3/2})`$, combining the Hamiltonian relative-energy functional $`\mathcal{H}(V) - \mathcal{H}(V^a) - \mathcal{H}'(V^a)e + C_0\lvert e_Y\rvert^2`$ (which has no pure cubic gradient term) with the $`H^{-1} \to L^2`$ linear wave estimate proves
```math
\|\partial(Y - Y^a)\|_2 + h^{-1/2}\|Y - Y^a\|_2 \le C'_T h,
```
establishing $`O(h^{1/4})`$ relative accuracy against the $`O(h^{3/4})`$ leading derivative norm. Establishing the gradient hypothesis itself uniformly in $`n`$ remains open (Table 38, `OPEN-508.2`).
2. *Exact ray-wise Hermitian polarization conservation:* Along every characteristic ray $`x = \phi - \sigma\tau`$ of the envelope PDE, because $`L`$ and the real potential $`-\gamma\lvert u_{-\sigma}\rvert^2`$ act identically on both normal components,
```math
\frac{d}{d\tau}\int_{\mathbb{R}_y} u_\sigma u_\sigma^\dagger\,dy = 0.
```
For rank-one initial data, $`u_\sigma = a_\sigma^0 f_\sigma`$ holds identically for all time with scalar $`f_\sigma`$ completely independent of $`\delta`$, strictly forbidding angle correction for either sign of $`\delta`$ through any radial-mode exchange inside the envelope PDE. With $`B=\int |f_\sigma|^2\,d\phi\,dy`$ on the axial plateau (integrate also in $`Z`$ for the total) and $`\Pi_j`$ the projection in $`y`$ onto oscillator level $`j`$, mode shares $`e_j = \|\Pi_j f_\sigma\|^2/B`$ obey $`\dot{e}_0 = \sum_{j>0} J_{0j}`$, $`J_{0j} = (2\gamma/B)\Im\int \overline{\Pi_0 f_\sigma}\lvert f_{-\sigma}\rvert^2 \Pi_j f_\sigma`$, while contact relative swing obeys (with upper bound $`\cos^2(\delta/2)`$ for $`\lvert\delta\rvert \le \pi/2`$, and $`\max(\cos^2(\delta/2), \sin^2(\delta/2))`$ in general):
```math
C_l = \frac{\int f_+(l\pi) f_-(l\pi)}{B}, \qquad \mathcal{A}_l^2 = \frac{1 + \lvert\cos\delta\rvert\,\lvert C_l\rvert}{2} \le \cos^2(\delta/2) \quad (\lvert\delta\rvert \le \pi/2).
```

**Theorem 8.2 (Narrow-Contact Exact Map, Analytic Reverse Radial-Mode Current, and Asymptotic Depletion; `BACK.md`).**
Rescaling the angular bump to $`G_\beta(x) = \sqrt{2/\beta}\,G_1(x/\beta)/\|G_1\|_2`$ ($`\int G_\beta^2 = 2`$, contact dose $`k = \gamma`$ on the $`H = 1`$ plateau) and taking $`\beta \to 0`$ *after* the envelope limit on any fixed finite number of encounters yields $`O_{k,l}(\beta)`$ convergence to the exact phase-multiplication map ($`U(\pi) = e^{i\pi L/2} = -I`$ on all levels $`2j + 1`$ of $`L/2`$):
```math
F_s(y) = P(y) e^{-i s P(y)^2} \quad (s = l k), \qquad e_0(l) = \lvert F(l k)\rvert^2, \qquad \lvert C_l\rvert = \lvert F((2l + 1)k)\rvert, \qquad F(s) = \int_0^1 \frac{e^{-i s q}\,dq}{\sqrt{-\pi\log q}}.
```
With $`F_2(s) = (I(s) - F(s))/\sqrt{2}`$, $`I(s) = \int_0^1 F(s u)\,du`$, the per-dose current from $`P_2`$ into $`P_0`$ is $`j_{02}(s) = -\tfrac{1}{2}\Im(\overline{F(s)} F_2(s))`$. As $`s \to +\infty`$ with $`\theta = s - \pi/4`$,
```math
\frac{d\lvert F\rvert^2}{ds} = \frac{2\cos\theta + o(1)}{\sqrt{\pi}\,s^{3/2}\sqrt{\log s}}, \qquad j_{02}(s) = \frac{(\cos\theta + o(1))\sqrt{\log s}}{\sqrt{2\pi}\,s^{3/2}}, \qquad \frac{d\lvert F_2\rvert^2}{ds} = -\frac{(2\cos\theta + o(1))\sqrt{\log s}}{\sqrt{\pi}\,s^{3/2}}.
```
Consequently, for fixed $`k>0`$ and sufficiently large $`lk`$ with $`\cos\theta(s)\ge c>0`$ throughout $`[lk,(l+1)k]`$ (e.g. $`k = \pi/4`$ and sufficiently large $`l = 8m`$), ALL THREE reverse-transfer conditions hold simultaneously ($`j_{02} > 0`$, $`\Delta e_0 > 0`$, $`\Delta e_2 < 0`$) and for each such fixed encounter survive sufficiently small nonzero $`\beta > 0`$. Nonetheless, in this limiting map ($`l \to \infty`$ after $`\beta \to 0`$), $`\lvert F(s)\rvert < 1`$ for every $`s \neq 0`$ and $`\lvert F(s)\rvert^2 \sim 1/s \to 0`$, driving $`e_0(l) \to 0`$ and $`\mathcal{A}_l \to 1/\sqrt{2}`$ asymptotically.

### 8.2 Tier II — Coarse-Grid Artifact Rejection, Numerical Certificates, and Tables 27–31

**Transparent resolution-audit disclosure (`TEST.md`, `REJECTED.md`):** At finite width $`\beta = 0.3, k = \pi/4`$, the coarsest grid (`32` rays × `32` even modes) erroneously reported continued fundamental-mode growth at encounter `12` (`de0 = +0.0129892927852`). Refinement to `80x80` (`-0.00249298334918`), `112x128`, `112x160`, and `160x160` (`-0.00204120399331`) decisively rejected the coarse step-12 sign while isolating genuine three-condition reverse transfer at encounter `11` (`j02 = +0.00490205524894`, `de0 = +0.00267854986267`, `de2 = -0.0305532199277`), even as relative swing at $`\delta = \pm 0.3`$ declined monotonically across hits `10, 11, 12`.

Primary JSON certificate (`packet_508/raw/data.json`, `176` audited rows across `thin` and `14` finite-width cases, `13` mutations rejected) satisfies all eight strict outward-rounded error ceilings: `thin_series` $`\le 3.331 \times 10^{-16}`$, `thin_balance` $`\le 2.984 \times 10^{-16}`$, `fine_total_err` $`\le 7.961 \times 10^{-7}`$, `fine_norm` $`\le 1.730 \times 10^{-12}`$, `mode_diff` $`\le 5.478 \times 10^{-5}`$, `ray_diff` $`\le 4.929 \times 10^{-5}`$, `narrow_0003` $`\le 1.168 \times 10^{-3}`$, and `narrow_grid` $`\le 9.746 \times 10^{-7}`$.

**Table 27 (Package 508 — Narrow-Contact Limiting Map Across Sixteen Encounters at Dose `k = pi/4` (`thin`)).**

Exact phase-multiplication map $`F_{lk}(y) = P(y)e^{-ilk P(y)^2}`$ verified against 55-digit decimal power series (`thin_series` $`\le 3.331 \times 10^{-16}`$, `thin_balance` $`\le 2.984 \times 10^{-16}`$): at hit `8`, `j02 = +0.0134901722037 > 0` while total `de0 = -0.0121923900424 < 0`; at hits `9` and `10`, reverse current produces strict net fundamental-mode return (`de0 = +0.00914947532216` and `+0.0101742270935` with `de2 < 0`). `A` is relative swing at $`\delta = \pm 0.3`$, `aligned` at $`\delta = 0`$.

| `hit` | `e0` | `e2` | `de0` | `j02` | `net` | `coh` | `A` | `aligned` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `0.953320621602` | `0.0372116352753` | `-0.0466793783976` | `-0.0376074938577` | `-0.0466793783976` | `0.976381391467` | `0.983049533485` | `0.99407781171` |
| `2` | `0.825122052892` | `0.133683725321` | `-0.128198568711` | `-0.102041170447` | `-0.128198568711` | `0.804311383726` | `0.940315907951` | `0.949818767904` |
| `3` | `0.646916801991` | `0.250426574342` | `-0.1782052509` | `-0.138093010414` | `-0.1782052509` | `0.547455873133` | `0.872640983392` | `0.879618062892` |
| `4` | `0.459430732212` | `0.341181532611` | `-0.187486069779` | `-0.138408689977` | `-0.187486069779` | `0.368871237879` | `0.822312639248` | `0.827306242536` |
| `5` | `0.299707933028` | `0.371605574389` | `-0.159722799184` | `-0.107972185639` | `-0.159722799184` | `0.364723286087` | `0.821107016056` | `0.826051840409` |
| `6` | `0.190573834871` | `0.332633180293` | `-0.109134098157` | `-0.0613000014999` | `-0.109134098157` | `0.37667393398` | `0.824575755657` | `0.829660754158` |
| `7` | `0.136065990134` | `0.242443763993` | `-0.054507844737` | `-0.0161421604683` | `-0.054507844737` | `0.323111795446` | `0.808913001582` | `0.813360865621` |
| `8` | `0.123873600092` | `0.136795122232` | `-0.0121923900424` | `0.0134901722037` | `-0.0121923900424` | `0.265988464516` | `0.791867566528` | `0.795609346513` |
| `9` | `0.133023075414` | `0.0527032308639` | `0.00914947532216` | `0.0220433825862` | `0.00914947532216` | `0.268848388103` | `0.792729674983` | `0.7965074978` |
| `10` | `0.143197302508` | `0.0131257957811` | `0.0101742270935` | `0.0131479726966` | `0.0101742270935` | `0.2786745658` | `0.79568460501` | `0.799585694532` |
| `11` | `0.14188325254` | `0.019312254701` | `-0.00131404996781` | `-0.00351060008989` | `-0.00131404996781` | `0.251238727752` | `0.78740635129` | `0.790961038153` |
| `12` | `0.126938877988` | `0.0534829913241` | `-0.014944374552` | `-0.0173743538211` | `-0.014944374552` | `0.219424774966` | `0.777696757786` | `0.780840820835` |
| `13` | `0.104401232357` | `0.0895584854843` | `-0.0225376456313` | `-0.0217338263103` | `-0.0225376456313` | `0.222794545125` | `0.778730941512` | `0.781918968028` |
| `14` | `0.0833708195301` | `0.106170280145` | `-0.0210304128265` | `-0.0159662134274` | `-0.0210304128265` | `0.230552355709` | `0.781106611822` | `0.784395421873` |
| `15` | `0.0707498632558` | `0.0956994903221` | `-0.0126209562743` | `-0.00463644300256` | `-0.0126209562743` | `0.212677498604` | `0.775621871414` | `0.778677564401` |
| `16` | `0.0682002204754` | `0.0656047081526` | `-0.00254964278037` | `0.00566872550653` | `-0.00254964278037` | `0.191245371375` | `0.768994044727` | `0.771765952661` |

**Table 28 (Package 508 — Resolved Finite-Width Evolution Across Twelve Encounters (`beta = 0.3, ratio = 1, 160 rays x 160 modes`)).**

Finest finite-width integration (`cases[5]`, `fine_total_err` $`\le 7.961 \times 10^{-7}`$, `fine_norm` $`\le 1.730 \times 10^{-12}`$): step `11` exhibits genuine reverse current from $`P_2`$ (`j02 = +0.00490205524894`, `de0 = +0.00267854986267 > 0`, `de2 = -0.0305532199277 < 0`, other channels `-0.00222350538627`), yet relative swing at $`\delta = \pm 0.3`$ decreases monotonically across hits `10, 11, 12` (`0.834303033171 -> 0.831338359339 -> 0.830312963352`), and hit `12` returns to net loss (`de0 = -0.00204120399331`).

| `hit` | `e0` | `e2` | `de0` | `de2` | `j02` | `net` | `coh` | `A` | `aligned` | `norm` | `tail` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `0.9431557215` | `0.0441866191878` | `-0.0568442784998` | `0.0441866191878` | `-0.0434407473514` | `-0.056844370461` | `0.975558737946` | `0.982849647618` | `0.993870901563` | `1.88737914186e-14` | `2.50168580486e-30` |
| `2` | `0.781194588147` | `0.157062559867` | `-0.161961133354` | `0.112875940679` | `-0.116078775731` | `-0.161961511113` | `0.795746440508` | `0.938137945802` | `0.947561723717` | `4.90718576884e-14` | `2.77645568119e-25` |
| `3` | `0.56510560294` | `0.273090689012` | `-0.216088985206` | `0.116028129145` | `-0.141553545978` | `-0.216089781215` | `0.51680987832` | `0.864212744265` | `0.870864478068` | `1.35225164399e-13` | `1.66366267865e-22` |
| `4` | `0.399759077779` | `0.309602442863` | `-0.165346525161` | `0.0365117538509` | `-0.105715972584` | `-0.165347102099` | `0.309254506307` | `0.80481119348` | `0.809090386269` | `2.84439138909e-13` | `2.61386850258e-21` |
| `5` | `0.336218117696` | `0.258486958609` | `-0.0635409600826` | `-0.0511154842535` | `-0.0492664709874` | `-0.0635405497179` | `0.325908856384` | `0.809738421539` | `0.814220134971` | `4.69180250207e-13` | `9.84556212891e-21` |
| `6` | `0.321918455672` | `0.192986270855` | `-0.0142996620244` | `-0.0655006877543` | `-0.0216692272245` | `-0.0142988810379` | `0.365011686313` | `0.821190898297` | `0.826139118525` | `6.71684929898e-13` | `8.99443424329e-20` |
| `7` | `0.298386987744` | `0.169692403527` | `-0.0235314679278` | `-0.0232938673276` | `-0.0243484595133` | `-0.0235311846159` | `0.355592560439` | `0.818446867014` | `0.823283839401` | `8.65529869998e-13` | `9.28641361436e-19` |
| `8` | `0.260662431749` | `0.174621916678` | `-0.0377245559955` | `0.00492951315098` | `-0.0270396522093` | `-0.0377247460388` | `0.371059001161` | `0.822947812266` | `0.827967089068` | `1.04494191078e-12` | `6.35456655734e-18` |
| `9` | `0.231756919902` | `0.164878889828` | `-0.028905511847` | `-0.00974302684996` | `-0.0144860160008` | `-0.0289056379844` | `0.404405533528` | `0.832569325217` | `0.837975397469` | `1.21236354289e-12` | `3.65661217525e-17` |
| `10` | `0.223431680347` | `0.131184525371` | `-0.00832523955482` | `-0.0336943644572` | `0.00120364775263` | `-0.00832502819273` | `0.410455485349` | `0.834303033171` | `0.839778389026` | `1.3842260671e-12` | `3.2149773928e-16` |
| `11` | `0.226110230209` | `0.100631305444` | `0.00267854986267` | `-0.0305532199277` | `0.00490205524894` | `0.00267893793551` | `0.40011759183` | `0.831338359339` | `0.836695163076` | `1.55675472513e-12` | `4.22474675682e-15` |
| `12` | `0.224069026216` | `0.0954924233017` | `-0.00204120399331` | `-0.00513888214181` | `-0.00270223186726` | `-0.00204091321012` | `0.396550575145` | `0.830312963352` | `0.835628678046` | `1.72906133855e-12` | `4.79050812222e-14` |

**Table 29 (Package 508 — Finite-Width Resolution Convergence and Coarse-Grid Artifact Rejection Across Encounters 10–12 (`beta = 0.3, ratio = 1`)).**

All six grids at `beta = 0.3, ratio = 1`: coarse `32x32` spuriously reported positive hit-12 return (`de0 = +0.0129892927852`), which flips negative by `80x80` (`-0.00249298334918`) and converges across `112x128 -> 112x160 -> 160x160` (`mode_diff` $`\le 5.478 \times 10^{-5}`$, `ray_diff` $`\le 4.929 \times 10^{-5}`$).

| `rays` | `m` | `hit` | `e0` | `e2` | `de0` | `de2` | `j02` | `coh` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `32` | `32` | `10` | `0.224722423564` | `0.143705719967` | `-0.0118152937961` | `-0.0245375169985` | `-0.000265653773884` | `0.488922053789` |
| `32` | `32` | `11` | `0.233223950301` | `0.105011000717` | `0.00850152673693` | `-0.0386947192505` | `0.0116568278744` | `0.494009828678` |
| `32` | `32` | `12` | `0.246213243087` | `0.0813459453455` | `0.0129892927852` | `-0.023665055371` | `0.00849346373974` | `0.478202881434` |
| `80` | `48` | `10` | `0.222223527681` | `0.134538792244` | `-0.0114981961886` | `-0.0303345514335` | `-0.000496167884547` | `0.417199314621` |
| `80` | `48` | `11` | `0.224166577816` | `0.100549078312` | `0.00194305013548` | `-0.033989713932` | `0.00591621244165` | `0.416110030371` |
| `80` | `48` | `12` | `0.22647792276` | `0.0875319920207` | `0.00231134494334` | `-0.0130170862911` | `0.000784329051706` | `0.429667566341` |
| `80` | `80` | `10` | `0.223168870142` | `0.131084713923` | `-0.00854846373402` | `-0.0336209261295` | `0.00118952577786` | `0.410700530719` |
| `80` | `80` | `11` | `0.225445837316` | `0.100293227327` | `0.00227696717404` | `-0.0307914865964` | `0.00498778605706` | `0.400449750996` |
| `80` | `80` | `12` | `0.222952853966` | `0.0945841630432` | `-0.00249298334918` | `-0.00570906428372` | `-0.00244812917161` | `0.39705440864` |
| `112` | `128` | `10` | `0.223415566285` | `0.131211146031` | `-0.00834571380054` | `-0.0336687279776` | `0.00119423982402` | `0.410504599368` |
| `112` | `128` | `11` | `0.226090484042` | `0.10062735624` | `0.00267491775618` | `-0.0305837897911` | `0.00491321941477` | `0.400192174581` |
| `112` | `128` | `12` | `0.224063793503` | `0.0954260500737` | `-0.0020266905384` | `-0.00520130616591` | `-0.00267775038123` | `0.39665464262` |
| `112` | `160` | `10` | `0.223423419456` | `0.131206362121` | `-0.00833638458719` | `-0.0336788604931` | `0.00119837906622` | `0.410498539563` |
| `112` | `160` | `11` | `0.226100081664` | `0.100641462116` | `0.00267666220724` | `-0.0305649000049` | `0.00490749101075` | `0.400164309676` |
| `112` | `160` | `12` | `0.224070016841` | `0.0954752086054` | `-0.00203006482218` | `-0.00516625351052` | `-0.00269035252938` | `0.396599864953` |
| `160` | `160` | `10` | `0.223431680347` | `0.131184525371` | `-0.00832523955482` | `-0.0336943644572` | `0.00120364775263` | `0.410455485349` |
| `160` | `160` | `11` | `0.226110230209` | `0.100631305444` | `0.00267854986267` | `-0.0305532199277` | `0.00490205524894` | `0.40011759183` |
| `160` | `160` | `12` | `0.224069026216` | `0.0954924233017` | `-0.00204120399331` | `-0.00513888214181` | `-0.00270223186726` | `0.396550575145` |

**Table 30 (Package 508 — Narrowing-Width Convergence Toward the Analytic Phase-Multiplication Map (`beta = 0.03, 0.003, 112 rays x 128 modes`)).**

Encounters `8–10` at `beta = 0.03` (`cases[7]`) and `beta = 0.003` (`cases[9]`): at `beta = 0.003`, hits `9` and `10` yield `de0 = +0.00929119843922` and `+0.0101624231193`, closing within `1.168e-03` of the exact `thin` limit (`narrow_grid` $`\le 9.746 \times 10^{-7}`$ vs. `80x80`).

| $`\beta`$ | `hit` | `e0` | `e2` | `de0` | `de2` | `j02` | `coh` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.03` | `8` | `0.123912828717` | `0.1265684245` | `-0.00809248309249` | `-0.102283603063` | `0.0130622238777` | `0.244604072748` |
| `0.03` | `9` | `0.132630653526` | `0.0537868530235` | `0.00871782480933` | `-0.0727815714762` | `0.0175542909216` | `0.244850163157` |
| `0.03` | `10` | `0.137807091945` | `0.0259366265873` | `0.00517643841885` | `-0.0278502264362` | `0.00733171988428` | `0.240483212502` |
| `0.003` | `8` | `0.123329869828` | `0.136011915464` | `-0.0119381573182` | `-0.105735805471` | `0.0136332905591` | `0.2655294021` |
| `0.003` | `9` | `0.132621068267` | `0.052143163314` | `0.00929119843922` | `-0.0838687521499` | `0.0220397957623` | `0.268575629632` |
| `0.003` | `10` | `0.142783491386` | `0.0129893299722` | `0.0101624231193` | `-0.0391538333419` | `0.0130181923139` | `0.278259773572` |

**Table 31 (Package 508 — Dose-Perturbation Sensitivity of Reverse Transfer (`beta = 0.3, ratio = 0.95 and 1.05, 112 rays x 128 modes`)).**

Varying contact dose by `±5%` preserves the three-condition reverse transfer (`j02 > 0, de0 > 0, de2 < 0`), shifting onset to hit `12` at `0.95k` (`de0 = +0.00219363281699`) and keeping it at hit `11` at `1.05k` (`de0 = +0.00156577484646`).

| `ratio` | `hit` | `e0` | `e2` | `de0` | `de2` | `j02` | `coh` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.95` | `10` | `0.225127377171` | `0.1503934922` | `-0.0176190449452` | `-0.022374953384` | `-0.00545506816358` | `0.411922013142` |
| `0.95` | `11` | `0.223903594363` | `0.115861977887` | `-0.0012237828078` | `-0.0345315143139` | `0.00458066064238` | `0.40653643426` |
| `0.95` | `12` | `0.22609722718` | `0.0953334980326` | `0.00219363281699` | `-0.020528479854` | `0.0026029869582` | `0.398346509423` |
| `1.05` | `10` | `0.22489790111` | `0.112864737084` | `-0.000793686826911` | `-0.0380254068649` | `0.00505850833126` | `0.404745307467` |
| `1.05` | `11` | `0.226463675957` | `0.0944005205401` | `0.00156577484646` | `-0.018464216544` | `0.00147260844113` | `0.396485448565` |
| `1.05` | `12` | `0.218302134945` | `0.103360658416` | `-0.00816154101161` | `0.00896013787559` | `-0.00823932567605` | `0.396551878969` |

---

<a id="p509"></a>
## 9. Package 509: Three-Lobe Transverse Impulse Transfer, Persistent-Overlap Variance Growth, and Saturated-Ruler Extraction

### 9.1 Tier I — Unitary Fourier-Phase Map, Signed Restoring Impulse, Unavoidable Neighbor Spreading, and Full-Field Ruler Balance (`PATH.md`, `KICK.md`, `REPEAT.md`, `READ.md`)

Retaining the coupled scalar envelope PDE $`(\partial_\tau + \sigma\partial_\phi)u_\sigma = \tfrac{i}{2} L u_\sigma - i\gamma\lvert u_{-\sigma}\rvert^2 u_\sigma`$ from Package `508` (conditionally lifted to the full $`S^2`$ field for smooth solutions on fixed finite intervals with the matching data and envelope regularity of Theorem 8.1 under $`\sup\lvert\partial Y\rvert \le C_T\sqrt{h}`$), prepare THREE separated wave lobes on the $`m = 7, d = 3`$ column at $`\tau = -\pi/2`$: lobe `A` ($`\sigma = +1`$, center $`\phi = \tau`$, back-propagated from displaced profile $`a_b = P(y - b)`$ at $`\tau = 0`$) and two opposite-direction neighbors `B` and `C` ($`\sigma = -1`$, centers $`-\tau`$ and $`\pi/2 - \tau`$, back-propagated from $`P(y)`$ at their first contacts $`\tau = 0`$ and $`\Delta = \pi/4`$). Encounters `A`–`B` occur at $`\tau = l\pi`$ and `A`–`C` at $`\tau = l\pi + \pi/4`$.

**Theorem 9.1 (Unitary Fourier-Phase Map and Signed Restoring Impulse Across Two Contacts; `PATH.md`, `KICK.md`).**
In the narrow-contact limit $`\beta \to 0`$ (on any fixed finite number of encounters, error $`O_{k,l}(\beta)`$), each contact applies $`(a, c) \mapsto (e^{-i k\lvert c\rvert^2} a, e^{-i k\lvert a\rvert^2} c)`$. Because $`U(\pi) = -I`$ returns the exact densities $`q = P^2`$ of both `B` and `C` to every contact while $`U(\pi/4) = e^{i\pi/4}\mathcal{F}`$ ($`(\mathcal{F}f)(s) = \pi^{-1/2}\int e^{2 i s y} f(y)\,dy`$), lobe `A` evolves by the exact unitary map ($`Q f = q f`$, $`D_1 = e^{-i k Q}`$):
```math
g_l = \mathcal{F} D_1 a_l, \qquad a_{l+1} = T a_l, \qquad T = \mathcal{F}^* D_1 \mathcal{F} D_1, \qquad a_0 = a_b.
```
Use $`\langle f,g\rangle=N_P^{-1}\int \bar f g\,dy`$ and its induced norm throughout the discrete map. For radial center $`X = \int y\lvert f\rvert^2\,dy/N_P`$ and transverse momentum $`p = -\Im\int\bar{f}\partial_y f\,dy/N_P`$ ($`N_P = \sqrt{\pi/2}`$), each contact imparts impulse $`K(f) = k\int \lvert f\rvert^2 q'\,dy/N_P`$ (opposite to the partner), yielding $`p_{l+1} = p_l + K_{1,l}`$ and $`X_{l+1} = X_l - K_{2,l}/2`$ ($`K_{1,l} = K(a_l), K_{2,l} = K(g_l)`$, $`K_{1,0} = -\sqrt{2} k b e^{-b^2}`$). Without nearby `B`, $`K_{2,0} = 0`$ identically for all $`b`$. With `B` present:
1. *Exact sign without center approximation:* For EVERY $`0 < k \le \pi`$, $`b > 0 \implies K_{2,0} > 0`$ strictly (and $`b < 0 \implies K_{2,0} < 0`$), proved from the exact kernel $`\mathcal{F}^* q'\mathcal{F}`$ double integral with a factor odd under simultaneous reflection of both variables, $`-(x - x')\sin\{k(q(x) - q(x'))\}`$ and reflection weight ratio $`e^{4 b(x + x')}`$. Moreover, $`\lvert K_{2,0}\rvert \le 4 e^{-1/2} k \lvert b\rvert`$, so $`0 < k < \sqrt{e}/2`$ ensures, for $`b\ne0`$, strict single-cycle center contraction $`0 < X_1/b < 1`$ (while momentum $`p_1 = K_{1,0} \neq 0`$ remains nonzero).
2. *Small-dose linear growth across consecutive contacts:* For any fixed $`l`$ as $`k \to 0`$ ($`V = \mathcal{F}^* q'\mathcal{F}`$),
```math
K_{2,l} = (l + 1) k^2 c(b) + O_l(k^3), \qquad c(b) = \langle a_b, i[Q, V] a_b\rangle = \frac{8 b}{5\sqrt{5}} e^{-4 b^2/5}, \qquad X_l = b - \frac{l(l+1)}{4} k^2 c(b) + O_l(k^3).
```

**Theorem 9.2 (Persistent-Overlap Spectral Floor, Unavoidable Quadratic Neighbor Variance Growth, and Saturated-Ruler Full-Field Extraction; `REPEAT.md`, `READ.md`).**
1. *Persistent overlap and discrete spectrum:* For $`0 < k \le \pi`$, set $`c_* = 2\sin(k/2)`$, $`d = \|(T - I)a_b\|`$, and intensity overlap $`M(f) = \int q\lvert f\rvert^2\,dy/N_P`$. Unitarity of $`T`$ gives $`d = \|(T - I)a_l\| \le \|(D_1 - I)a_l\| + \|(D_1 - I)g_l\|`$, proving for ALL $`l \ge 0`$:
```math
d > c_* \quad \Longrightarrow \quad M(a_l), M(g_l) \ge m_* = \left(\frac{d - c_*}{k}\right)^2 > 0,
```
which holds non-trivially whenever $`(1 + e^{-b^2})/\sqrt{2} - 2k > 1`$ (e.g. $`k = 1/8, \lvert b\rvert \le 1/5`$). Furthermore, because $`(D_1 - I)\mathcal{F}^*(D_1 - I)`$ is Hilbert–Schmidt, every spectral point of $`T`$ with $`\lvert\lambda - 1\rvert > c_*`$ is an isolated eigenvalue of finite multiplicity. For $`0<k<\pi`$ and $`d>c_*`$, the total spectral weight $`\mu`$ of this entire region in $`a_b`$ satisfies $`\mu\ge(d^2-c_*^2)/(4-c_*^2)`$, since $`d^2\le c_*^2(1-\mu)+4\mu`$ by unitarity.
2. *Unavoidable quadratic intermediate spreading of neighbors `B` and `C`:* Assume $`d>c_*`$ in the limiting map, with $`\beta\to0`$ at fixed encounter count before $`L\to\infty`$. After $`L`$ encounters, neighbor `B` carries profile $`P(y)\exp[-i k L s_L(y)]`$ with $`s_L = L^{-1}\sum_{l=0}^{L-1}\lvert a_l(y)\rvert^2 \ge 0`$, $`\int s_L\,dy = N_P`$, and $`\int q s_L\,dy/N_P \ge m_*`$ (and analogously `C` with $`g_l`$). There exists a uniform constant $`c > 0`$ independent of $`L`$ such that $`\inf_{v\in\mathbb{R}}\int q\lvert s_L' - v\rvert^2\,dy/N_P \ge c > 0`$, forcing the intermediate radial variance of BOTH neighbors (evaluated a quarter-period after contact, even after subtracting center motion) to grow quadratically without bound:
```math
\mathrm{Var}_{\mathrm{mid}}(B_L), \mathrm{Var}_{\mathrm{mid}}(C_L) \ge \frac{1}{4}\bigl(\|P'\|^2 + c k^2 L^2\bigr) \to +\infty \quad (L \to \infty).
```
This precludes inferring uniform radial localization for arbitrarily many encounters from a fixed-horizon envelope estimate, since physical radial excursion scales as $`r_*\sqrt{h}\,y`$.
3. *Full-field excess-work transverse momentum extraction:* Because the conditional Package `508` error bound controls main derivatives only to $`O(h^{1/4})`$ whereas radial speed scales as $`O(\sqrt{h})`$, direct pointwise substitution fails. In Cartesian coordinates let $`F_i=-\Pi\cdot N_i-(-N\cdot(N_t\times N_y),N\cdot(N_t\times N_x),0)_i`$. Let $`W_0`$ be the leading excess work of the isolated lobe with the same axial weight in the plateau. Pairing the exact excess-work conservation law $`\partial_t w + \nabla\cdot F = 0`$ ($`w = e - N\cdot(N_x \times N_y) \ge 0`$) on a separated inter-collision window with a moving smooth mask $`\eta`$ and bounded saturated radial ruler $`G_L(y)`$ ($`G_L(y) = y`$ for $`\lvert y\rvert \le L`$, smooth saturation for $`\lvert y\rvert \ge 2L`$) yields the exact identity
```math
\frac{d}{d\tau}\frac{\int \eta G_L w\,d^3x}{W_0} = \frac{R}{W_0}\int \eta G_L'(y)\frac{F_r}{r\sqrt{h}}\,d^3x + \frac{1}{W_0}\int G_L(w\partial_\tau\eta + R F\cdot\nabla\eta)\,d^3x,
```
which, including the moving-mask term and tested against smooth time functions compactly supported inside the gap, converges under the Package `508` conditional lift (followed by $`\beta \to 0`$ then $`L \to \infty`$) to $`dX/d\tau = p`$ and extracts the exact jump $`K(f)`$ without differentiating noisy pointwise velocities (via two-time free-oscillator inversion inside the separated gap with $`\sin(2\Delta\tau)\ne0`$).

### 9.2 Tier II — Resolution Disclosure, Numerical Certificates, and Tables 32–37

**Transparent resolution disclosure (`TEST.md`):** Preliminary `1024`-point limiting-map runs exhibited pair-impulse defects up to `0.00035` and were excluded from the `64`-step runs (executed at `4096` and `8192` points, agreeing within `1.592e-12`). Likewise, at finite width $`\beta = 0.3, b = 0.1`$, the coarse `24x64` mesh exhibited pair-impulse defects up to `0.00232` and failed to control late-step signs, whereas `40x96` and `56x144` agreed to `<= 4.232e-05` across all `24` pairs.

Primary JSON certificate (`packet_509/raw/data.json`, `567` audited rows across `exact, small, finite`, `12` mutations rejected) satisfies all ten strict outward-rounded error ceilings: `fourier_grid` $`\le 1.592 \times 10^{-12}`$, `map_norm` $`\le 1.999 \times 10^{-14}`$, `map_pair` $`\le 6.696 \times 10^{-14}`$, `map_tail` $`\le 9.997 \times 10^{-10}`$, `reset_zero` $`\le 1.388 \times 10^{-17}`$, `weak_k128` $`\le 4.869 \times 10^{-5}`$, `finite_mesh` $`\le 4.232 \times 10^{-5}`$, `finite_pair` $`\le 1.965 \times 10^{-6}`$, `finite_norm` $`\le 8.558 \times 10^{-13}`$, and `thin_k2_diff` $`\le 1.323 \times 10^{-8}`$.

**Table 32 (Package 509 — Fourier Limiting-Map Summary Across Grids, Displacements, and Doses (`exact + small`)).**

Commutator constant $`c(b) = (8b/(5\sqrt{5}))e^{-4b^2/5}`$ (`0.0709840255176` at $`b = 0.1`$), direct first-pass second-kick integral `check` (`0.00110764033806` at $`k = 1/8, b = 0.1`$), zero without nearby `B` (`reset` $`\le 1.388 \times 10^{-17}`$), spectral edge $`c_* = 2\sin(k/2)`$ (`0.124918635685`), and limiting-map overlap floor $`m_* = ((d - c_*)/k)^2`$ (approximately `0.180379902863` at $`k = 1/8, b = 0.1`$).

| $`n`$ | `b` | `k` | `c` | `check` | `reset` | `edge` | `bound` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `4096` | `-0.1` | `0.125` | `-0.0709840255176` | `-0.00110764033806` | `0` | `0.124918635685` | `0.180379902863` |
| `4096` | `0` | `0.125` | `0` | `0` | `9.81307786677e-18` | `0.124918635685` | `0.184787557844` |
| `4096` | `0.1` | `0.125` | `0.0709840255176` | `0.00110764033806` | `0` | `0.124918635685` | `0.180379902863` |
| `8192` | `-0.1` | `0.125` | `-0.0709840255176` | `-0.00110764033806` | `1.38777878078e-17` | `0.124918635685` | `0.180379902863` |
| `8192` | `0` | `0.125` | `0` | `0` | `6.93889390391e-18` | `0.124918635685` | `0.184787557844` |
| `8192` | `0.1` | `0.125` | `0.0709840255176` | `0.00110764033806` | `6.93889390391e-18` | `0.124918635685` | `0.180379902863` |
| `1024` | `0.1` | `0.125` | `0.0709840255176` | `0.00110764033806` | `0` | `0.124918635685` | `0.180379902863` |
| `1024` | `0.1` | `0.0625` | `0.0709840255176` | `0.000277188497547` | `0` | `0.0624898279707` | `0.18139803447` |
| `1024` | `0.1` | `0.03125` | `0.0709840255176` | `6.93145336012e-05` | `0` | `0.0312487284498` | `0.181653221574` |
| `1024` | `0.1` | `0.015625` | `0.0709840255176` | `1.73297216075e-05` | `0` | `0.0156248410548` | `0.181717059289` |
| `1024` | `0.1` | `0.0078125` | `0.0709840255176` | `4.33249841687e-06` | `0` | `0.0078124801318` | `0.181733021277` |

**Table 33 (Package 509 — Small-Dose Leading Commutator Scaling on the First Three Encounters (`small`)).**

Testing $`K_{2,l} = (l+1) k^2 c(b) + O_l(k^3)`$ across $`k = 1/8 \dots 1/128`$ at $`b = 0.1`$: normalized ratio $`K_{2,j-1}/(j k^2 c)`$ exhibits quadratic $`O(k^2)`$ convergence to `1` (`4.00x` error drop per halving of $`k`$, tightening the general $`O_l(k^3)`$ remainder bound), with maximum relative deviation `weak_k128` $`\le 4.869 \times 10^{-5}`$ at $`k = 1/128`$.

| $`k`$ | `j` | `k1` | `k2` | `ratio` |
|---:|---:|---:|---:|---:|
| `0.125` | `1` | `-0.0175017737789` | `0.00110764033806` | `0.998661052528` |
| `0.125` | `2` | `-0.0174435005507` | `0.00220628783576` | `0.99460702925` |
| `0.125` | `3` | `-0.0172808821042` | `0.00328613716083` | `0.987606139831` |
| `0.0625` | `1` | `-0.00875088688946` | `0.000277188497547` | `0.999665133877` |
| `0.0625` | `2` | `-0.00874359711923` | `0.000553813636785` | `0.998649273433` |
| `0.0625` | `3` | `-0.00872319921771` | `0.000829255718578` | `0.99688844266` |
| `0.03125` | `1` | `-0.00437544344473` | `6.93145336012e-05` | `0.999916275389` |
| `0.03125` | `2` | `-0.00437453204797` | `0.000138593836874` | `0.999662162893` |
| `0.03125` | `3` | `-0.0043719801009` | `0.000207799070867` | `0.999221289656` |
| `0.015625` | `1` | `-0.00218772172236` | `1.73297216075e-05` | `0.999979068342` |
| `0.015625` | `2` | `-0.00218760779229` | `3.46572410001e-05` | `0.999915531003` |
| `0.015625` | `3` | `-0.00218728872983` | `5.19801290577e-05` | `0.999805271058` |
| `0.0078125` | `1` | `-0.00109386086118` | `4.33249841687e-06` | `0.999994767054` |
| `0.0078125` | `2` | `-0.00109384661975` | `8.66485919032e-06` | `0.999978882143` |
| `0.0078125` | `3` | `-0.00109380673479` | `1.2996930474e-05` | `0.999951314554` |

**Table 34 (Package 509 — Limiting-Map Long-Horizon Evolution at `n = 8192, b = 0.1, k = 1/8` (`exact[5]` Milestones)).**

Selected milestones across `64` encounters (`fourier_grid` $`\le 1.592 \times 10^{-12}`$ vs. `n = 4096`): distance $`d = 0.178007579753 > 0.124918635685`$ stays invariant, the minimum of `mb, mc` for `b = 0.1, k = 1/8` is approximately `0.692614744546 > 0.180379902863`, while intermediate neighbor variances `vb, vc` grow quadratically from `0.25` to `65.2400249361` and `63.6077401791` by step `64`.

| $`j`$ | `x` | `p` | `k1` | `k2` | `mb` | `mc` | `vb` | `vc` | `d` | `pair` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `0.099446179831` | `-0.0175017737789` | `-0.0175017737789` | `0.00110764033806` | `0.700070951157` | `0.706088910077` | `0.252930189703` | `0.252991189041` | `0.178007579753` | `6.93889390391e-18` |
| `2` | `0.0983430359131` | `-0.0349452743296` | `-0.0174435005507` | `0.00220628783576` | `0.701109271666` | `0.705032946306` | `0.261834677767` | `0.262016979598` | `0.178007579753` | `6.93889390391e-17` |
| `3` | `0.0966999673327` | `-0.0522261564337` | `-0.0172808821042` | `0.00328613716083` | `0.702179279882` | `0.703951465318` | `0.27700985044` | `0.277282116367` | `0.178007579753` | `7.6327832943e-17` |
| `4` | `0.0945311547966` | `-0.0692417421545` | `-0.0170155857207` | `0.00433762507222` | `0.70326818109` | `0.702857439784` | `0.298922531111` | `0.29916177633` | `0.178007579753` | `1.31838984174e-16` |
| `8` | `0.0810377712177` | `-0.132713286682` | `-0.0149966573646` | `0.00808365750255` | `0.707551247786` | `0.698617260316` | `0.469555414507` | `0.466517173479` | `0.178007579753` | `1.38777878078e-16` |
| `12` | `0.0613418010695` | `-0.184826127928` | `-0.0117177498444` | `0.0107481150914` | `0.711127549653` | `0.695172926312` | `0.83333804785` | `0.816809968273` | `0.178007579753` | `2.56739074445e-16` |
| `16` | `0.0380003023268` | `-0.221743715155` | `-0.0076763529496` | `0.0120449419038` | `0.713383192654` | `0.693104695865` | `1.51095614841` | `1.46265365535` | `0.178007579753` | `1.73472347598e-16` |
| `24` | `-0.00848636321403` | `-0.245686259864` | `0.000454208902627` | `0.0105699382562` | `0.71317040247` | `0.693678769822` | `4.47230287684` | `4.2732562201` | `0.178007579753` | `4.99600361081e-16` |
| `32` | `-0.0400423288863` | `-0.215455033216` | `0.00580336303626` | `0.00549676242139` | `0.708688976157` | `0.698286942631` | `10.662870851` | `10.1760883577` | `0.178007579753` | `7.6327832943e-16` |
| `48` | `-0.0368965954562` | `-0.108105994487` | `0.00561748685275` | `-0.00485086701055` | `0.702237234906` | `0.704468818045` | `34.2173306651` | `32.9699201294` | `0.178007579753` | `2.80331313718e-15` |
| `64` | `0.0224322574355` | `-0.0755203803365` | `-0.00151268901218` | `-0.00851426175667` | `0.702885619167` | `0.703730258494` | `65.2400249361` | `63.6077401791` | `0.178007579753` | `1.83186799063e-15` |

**Table 35 (Package 509 — Finite-Width First Double-Pass Comparison With vs. Without Nearby `B` (`40 rays x 80 modes, j = 1`)).**

First double-pass kicks across $`\beta \in \{0.3, 0.05, 0.005\}`$ and $`b = \pm 0.1`$: exact odd parity under $`b \mapsto -b`$, `all_three` vs. `skip_B` ratio `13.392155307` at $`\beta = 0.3`$ (`0.00116469012416` vs. `8.69680867238e-05`), and convergence at $`\beta = 0.005`$ (`0.00110762711648` vs. limiting `check = 0.00110764033806`, difference `<= 1.323e-08`, control `2.76641005936e-08`).

| $`\beta`$ | `b` | `control` | `k1` | `k2` | `relative` | `rp` | `pair` | `norm` |
|---:|---:|---|---:|---:|---:|---:|---:|---:|
| `0.3` | `-0.1` | `all_three` | `0.0171478186487` | `-0.00116469012416` | `-0.0994163475632` | `0.0346623032599` | `1.13797860024e-15` | `1.86517468137e-14` |
| `0.3` | `-0.1` | `skip_B` | `0` | `-8.69680867239e-05` | `-0.0999565159566` | `0.000368285700912` | `7.5894152074e-17` | `1.22124532709e-14` |
| `0.3` | `0.1` | `all_three` | `-0.0171478186487` | `0.00116469012416` | `0.0994163475632` | `-0.0346623032599` | `1.25593979661e-15` | `1.84297022088e-14` |
| `0.3` | `0.1` | `skip_B` | `0` | `8.69680867238e-05` | `0.0999565159566` | `-0.000368285700912` | `2.6786569924e-16` | `1.11022302463e-14` |
| `0.05` | `-0.1` | `all_three` | `0.017492100955` | `-0.00110929765747` | `-0.0994453561866` | `0.0349943647687` | `7.52523043879e-15` | `1.93178806285e-14` |
| `0.05` | `-0.1` | `skip_B` | `0` | `-2.76932457804e-06` | `-0.0999986153377` | `1.02035824807e-05` | `7.44722378654e-16` | `1.44328993201e-14` |
| `0.05` | `0.1` | `all_three` | `-0.017492100955` | `0.00110929765747` | `0.0994453561866` | `-0.0349943647687` | `7.45584149975e-15` | `1.55431223448e-14` |
| `0.05` | `0.1` | `skip_B` | `0` | `2.76932457835e-06` | `0.0999986153377` | `-1.02035824819e-05` | `5.97889640764e-16` | `1.1990408666e-14` |
| `0.005` | `-0.1` | `all_three` | `0.0175016957009` | `-0.00110762711648` | `-0.0994461864756` | `0.0350034926302` | `5.33210628428e-16` | `2.17603712827e-14` |
| `0.005` | `-0.1` | `skip_B` | `0` | `-2.76641008989e-08` | `-0.0999999861679` | `1.01632169625e-07` | `4.21924978129e-18` | `1.46549439251e-14` |
| `0.005` | `0.1` | `all_three` | `-0.0175016957009` | `0.00110762711648` | `0.0994461864756` | `-0.0350034926302` | `4.23272528138e-16` | `1.90958360236e-14` |
| `0.005` | `0.1` | `skip_B` | `0` | `2.76641005936e-08` | `0.0999999861679` | `-1.01632171169e-07` | `2.8071184724e-16` | `1.86517468137e-14` |

**Table 36 (Package 509 — Resolved Finite-Width Twenty-Four-Pair Evolution at `beta = 0.3, b = 0.1` (`56 rays x 144 modes`)).**

Finest finite-width evolution (`finite[2]`, `finite_mesh` $`\le 4.232 \times 10^{-5}`$ vs. `40x96`, `finite_pair` $`\le 1.965 \times 10^{-6}`$): `k2` changes sign between steps `22` and `23` (`+0.000898607096081 -> -0.000993982868385 -> -0.00279964456701`), relative distance `relative` reaches a local minimum `0.00673531774487` at step `23` with large negative relative velocity `rp = -0.330408108693` and rebounds to `0.00731316414014`, while intermediate variances `vb, vc` reach `3.06897777121` and `2.92659864689` (~`3.50x` and `3.42x` initial RMS width `0.5`).

| $`j`$ | `k1` | `k2` | `relative` | `rp` | `vb` | `vc` | `pair` | `norm` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `-0.017147823328` | `0.00116469040282` | `0.099416347778` | `-0.0346623126532` | `0.252642746362` | `0.252735468957` | `2.35445343777e-15` | `3.01980662698e-14` |
| `2` | `-0.0170685344665` | `0.00240481519707` | `0.0981842307137` | `-0.0691651486184` | `0.260700589866` | `0.260940642093` | `2.06388725554e-15` | `5.52891066263e-14` |
| `4` | `-0.0165149633398` | `0.00480419663929` | `0.0938158662902` | `-0.136641513766` | `0.294176380094` | `0.294504326022` | `1.55604695795e-15` | `9.78106484695e-14` |
| `8` | `-0.0137649788783` | `0.00890156861503` | `0.078037298644` | `-0.257830217981` | `0.445582751118` | `0.442664222604` | `2.1732615707e-13` | `1.68753899743e-13` |
| `12` | `-0.00877813737327` | `0.011098669972` | `0.0550584210965` | `-0.345441067821` | `0.754307818797` | `0.738446746102` | `9.36097033222e-11` | `2.25819363209e-13` |
| `16` | `-0.00214734752935` | `0.00992564830223` | `0.0300390765427` | `-0.382975402328` | `1.28358526985` | `1.23936197978` | `8.15613582228e-09` | `2.68562949657e-13` |
| `20` | `0.00385950833549` | `0.00461010735888` | `0.0113833980375` | `-0.36623674646` | `2.06812514843` | `1.97884779128` | `2.0742409651e-07` | `4.38760139332e-13` |
| `21` | `0.00484150057213` | `0.00279331761562` | `0.00878715047935` | `-0.35553252108` | `2.30143911699` | `2.19907288338` | `3.95423233102e-07` | `5.41566791412e-13` |
| `22` | `0.00550998507511` | `0.000898607096081` | `0.00722436530651` | `-0.343349397633` | `2.54719671857` | `2.43144022209` | `7.1134393384e-07` | `6.3793414995e-13` |
| `23` | `0.00583457787641` | `-0.000993982868385` | `0.00673531774487` | `-0.330408108693` | `2.80367979649` | `2.67449568775` | `1.21228646566e-06` | `7.45625783338e-13` |
| `24` | `0.0058055286596` | `-0.00279964456701` | `0.00731316414014` | `-0.31745952157` | `3.06897777121` | `2.92659864689` | `1.96489945103e-06` | `8.55759907381e-13` |

**Table 37 (Package 509 — Finite-Width Resolution Comparison at Late Turnaround Steps 22–24 (`beta = 0.3, b = 0.1`)).**

Comparison across `24x64`, `40x96`, and `56x144`: the coarse `24x64` mesh suffers pair-impulse defect up to `0.00232` and fails to control late signs, whereas `40x96` and `56x144` agree to `<= 4.232e-05` across all `24` steps on `relative, rp, k2`.

| `rays` | `m` | `j` | `k2` | `relative` | `rp` | `vb` | `vc` | `pair` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `24` | `64` | `22` | `0.000560116361365` | `0.00775607523967` | `-0.343583049499` | `2.54644429867` | `2.43066797696` | `0.00117093286528` |
| `24` | `64` | `23` | `-0.00147492299308` | `0.00754675438799` | `-0.330802675192` | `2.80272346084` | `2.67348503466` | `0.00167298358549` |
| `24` | `64` | `24` | `-0.00345920766256` | `0.00851154781067` | `-0.318104590736` | `3.0677748993` | `2.92528440632` | `0.00231170060031` |
| `40` | `96` | `22` | `0.00088727873213` | `0.00724045343316` | `-0.343363655483` | `2.54708595535` | `2.43133544214` | `4.35764571997e-05` |
| `40` | `96` | `23` | `-0.00101132241638` | `0.00676198597843` | `-0.330432884657` | `2.80354877558` | `2.67437022635` | `6.70730520127e-05` |
| `40` | `96` | `24` | `-0.00282503321101` | `0.00735548201373` | `-0.317501528219` | `3.06882372543` | `2.92644878731` | `9.91956770177e-05` |
| `56` | `144` | `22` | `0.000898607096081` | `0.00722436530651` | `-0.343349397633` | `2.54719671857` | `2.43144022209` | `7.1134393384e-07` |
| `56` | `144` | `23` | `-0.000993982868385` | `0.00673531774487` | `-0.330408108693` | `2.80367979649` | `2.67449568775` | `1.21228646566e-06` |
| `56` | `144` | `24` | `-0.00279964456701` | `0.00731316414014` | `-0.31745952157` | `3.06897777121` | `2.92659864689` | `1.96489945103e-06` |

---

## 10. Cross-Package Synthesis: What Packages `502–509` Establish Together

Across eight consecutive `original local review` sealed packages, a single coherent mathematical map emerges for recurrence, redirection, and stability inside the unmodified pure-root action $`\mathcal{L}_0 = 1 - \sqrt{D}`$:

1. **Obstructions to naive recurrence are sharp and multi-layered:** Selected growing long-wave perturbations force nonlinear departure from the homogeneous helical-meridional swing on the $`\log(1/\epsilon)`$ horizon (§2); instantaneous equality of $`N, e, T_{ij}`$ and all three spatial widths/velocities/accelerations still hides reversed flux and subsequent divergence (§3, Theorem 3.1); true share-by-share velocity return requires $`d > 1, U_n < e`$ compensation at almost every rank with positive cost, while two-width oscillation with return of widths and velocities obeys $`4(A_1^2 + A_2^2)/T^2 + C_F + C_X + [(\omega_1^2 + \omega_2^2)/e] \le 12 - 8\sqrt{2}`$ (§3, Theorem 3.2); and identical pre-contact mechanical histories can hide relative internal signs that split post-contact accelerations with opposite signs (§3, Theorem 3.3).
2. **Genuine self-contained recurrence mechanisms exist — each with a sharp geometric boundary:** In 1+1D two-tangent dynamics at constant speed, spatial periodicity plus exact sine-Gordon curvature yields both an all-amplitude elliptic refocusing family and all-time $`H^2 \times H^1`$ orbital stability of the homogeneous angle orbit for winding one, $`K>s>0`$ and small $`\|\beta'-K\|_{H^1}`$ on one cell (using the higher integral $`\mathcal{F}`$ and internal momentum $`Q`$), whereas compactly supported velocity on a constant initial map on the line gives clean finite-time separation after $`\ell_\sigma/2`$ (§4). In open 3+1D space without walls or periodicity, a static degree $`m = 7`$ holomorphic column (realizable locally on any prescribed finite horizon via a large finite-energy tube at fixed frequency and sufficiently small amplitude) naturally guides counterpropagating packets into repeated encounters, cleanly separating recoverable radial phase mismatch ($`\Delta = -240`$) from axial dispersion $`\lvert I(S)\rvert`$ (§5).
3. **Weak-coupling feedback channels separate cleanly by observable and order:** Nonzero admissible meridional speeds supported near the signal ring at $`d\approx3`$ give immediate all-amplitude contraction on active slices ($`\to -5/4`$) with a limiting second-order fast-time zero on a flat axial plateau (`1.45042326117`) and localized second-order secular expansion (`3/8` for $`n,t\to\infty`$, $`t\le CnR`$, $`|z|=o(t)`$) on both sides of $`\kappa_* = -240`$, ruling out two-sided scale-mode self-tuning (§6). Pairwise high-frequency contacts carry a signed normalized difference-phase coefficient `(-3 cos delta, -2 sin delta)` in a mixed response that vanishes to all algebraic orders in the separated gap, while the quartic leading interaction $`2\lvert p\rvert^2\lvert q\rvert^2`$ is strictly angle-blind — producing phase delay, coherent $`P_2`$ excitation, and signed transverse axial work flux without correcting the relative orientation angle $`\delta`$ (§7).
4. **Finite-phase-shift restructuring yields partial reverse currents and restoring transverse impulses, yet faces an unavoidable spreading cost:** In the envelope equation, the scaling $`n\epsilon^2 = \gamma`$ preserves ray-wise Hermitian polarization identically (ruling out angle correction at this order) while enabling genuine reverse energy transfer from $`P_2`$ back into $`P_0`$ in both the analytic narrow-contact map and resolved finite-width simulations — with asymptotic fundamental-mode depletion proved only in the limiting map (§8). In the limiting map with $`0<k\le\pi`$ and $`b>0`$, adding a third lobe with contact-time offset $`\Delta = \pi/4`$ converts the phase shift into a genuine signed restoring transverse impulse $`K_{2,0} > 0`$ and, when $`d>c_*`$, guarantees a uniform persistent-overlap floor $`m_* = ((d - c_*)/k)^2`$, yet the very same overlap forces unbounded quadratic intermediate variance growth in both neighbor lobes, with no uniform-in-time full-field conclusion at fixed $`h`$ (§9).

---

## 11. Tier III — Unified `24`-Item `OPEN` Ledger Across Packages `502–509`

Every unresolved pure-PDE question recorded in `packet_502..509/OPEN.md` is preserved verbatim in scope and polarity below (`24` open problems, `0` promoted to closed claims).

**Table 38 (Unified `24`-Item `OPEN` Ledger Across Packages `502–509`).**

Complete archive-bound inventory of all `24` open mathematical problems across `packet_502/OPEN.md` through `packet_509/OPEN.md`.

| Open ID | Pkg | Unresolved Pure-PDE Problem | Archive Source | Status |
|---|---|---|---|---|
| `OPEN-502.1` | 502 | Determine what governs whether layer-width curvature $`L_{aa}`$ reverses compression velocity before $`L = 0`$, by measuring how $`\theta_a`$ builds up toward the first small $`L`$ minimum across the two-rebound vs. early-stop phase-shift cases. | `packet_502/OPEN.md` | OPEN |
| `OPEN-502.2` | 502 | Determine whether releasing the second internal polarization avoids loss of common winding: separate the zeros of each tangent direction beyond meridional symmetry and track their combined phase. | `packet_502/OPEN.md` | OPEN |
| `OPEN-502.3` | 502 | Determine whether a distinct large-amplitude stable periodic cycle exists nearby after departing the small neighborhood of the homogeneous map (not excluded by the local escape theorem). | `packet_502/OPEN.md` | OPEN |
| `OPEN-503.1` | 503 | Construct a free non-trivial finite-energy solution reproducing the moving-plane share projections $`(X, v)`$ along two directions with distinct internal data at the two endpoints (beyond flux sign flip or separate starts). | `packet_503/OPEN.md` | OPEN |
| `OPEN-503.2` | 503 | Sharpen the two-width speed bound $`12 - 8\sqrt{2}`$ by incorporating compatibility of tangent sphere derivatives and sustained spatial localization (since the scalar-relaxation extremal mixture is not realized by a smooth field). | `packet_503/OPEN.md` | OPEN |
| `OPEN-503.3` | 503 | Characterize the minimal relative-motion data that must be adjoined to mechanical slice histories to predict post-contact reaction for a continuous connected $`S^2`$ map (beyond four disjoint copies). | `packet_503/OPEN.md` | OPEN |
| `OPEN-504.1` | 504 | Determine the fate of the exact elliptic refocusing family under transverse perturbations along $`y, z`$ after subtracting the per-`2P` global rotation, testing whether finite $`\delta`$ shifts the Package `502` long-wave growth boundary or opens stability windows. | `packet_504/OPEN.md` | OPEN |
| `OPEN-504.2` | 504 | Determine whether an exact non-homogeneous periodic repetition of relative orientations exists with strictly zero internal angular momentum and non-vanishing amplitudes (beyond small orbital deviation). | `packet_504/OPEN.md` | OPEN |
| `OPEN-504.3` | 504 | In open 3D space with free edges, quantify what fraction of two colliding waves can be re-focused by lateral motion prior to final escape, comparing against the flat-strip escape time while separating global rotation from lateral work flux. | `packet_504/OPEN.md` | OPEN |
| `OPEN-505.1` | 505 | Compute the back-reaction of a weak signal on the local static column scale across one encounter and summed passes, checking sign on both sides of $`\Delta`$ compensation and axial propagation of scale perturbations (advanced for the uniform scale mode in Package `506`, open for full non-uniform feedback). | `packet_505/OPEN.md` | OPEN |
| `OPEN-505.2` | 505 | Determine whether axial dispersion of a finite packet and accumulated angular phase mismatch can be suppressed simultaneously at nonzero absolute field amplitude (a single geometric parameter does not remove axial frequency spread). | `packet_505/OPEN.md` | OPEN |
| `OPEN-505.3` | 505 | Determine the effect of arbitrary small breakings of circular column symmetry and whether discrete radius tuning can be replaced by a condition holding across a broad class of free shapes. | `packet_505/OPEN.md` | OPEN |
| `OPEN-506.1` | 506 | Compute the relative-rotation shift between the two wave directions at the next pass under the freely generated column deformation, comparing the full response against uniform scale shift including cross-section bending at fixed mean scale. | `packet_506/OPEN.md` | OPEN |
| `OPEN-506.2` | 506 | Establish whether a controlled joint limit exists with amplitude $`O(1/n)`$ and encounter count $`O(n)`$ where formal scale drift rivals the Package `505` tuning offset, requiring uniform control of wave back-reaction. | `packet_506/OPEN.md` | OPEN |
| `OPEN-506.3` | 506 | Determine the initial scale-mode acceleration when the second internal polarization is active at identical energy budgets, including the angular-gradient phase contribution absent for real meridional speed. | `packet_506/OPEN.md` | OPEN |
| `OPEN-507.1` | 507 | Subtracting the common leading delay, compute the first nonzero contribution odd in $`\delta`$ to the outgoing relative-angle shift by combining full single-wave second variations, frame-rotation corrections, the mixed standing imprint, and subleading quartic terms. | `packet_507/OPEN.md` | OPEN |
| `OPEN-507.2` | 507 | Derive the back-reaction of the coherently accumulating second even radial mode $`P_2`$ jointly with all resonant modes and test whether sensitivity to $`\delta`$ changes at fixed energy uniformly in contact count (partially advanced in Package `508`, uniform contact-count control open). | `packet_507/OPEN.md` | OPEN |
| `OPEN-507.3` | 507 | Compare total axial spreading against the negative contact work-flux moment while simultaneously tracking autonomous column-radius evolution, edge losses, angle error, local work retention, and swing recovery. | `packet_507/OPEN.md` | OPEN |
| `OPEN-508.1` | 508 | Identify the first term of the full $`S^2`$ equation that alters the ray-wise Hermitian polarization matrix after removing known frame rotation, isolate its part odd in $`\delta`$, compare against coherence loss on the same horizon, and test sensitivity to $`P_2`$ phase at fixed energy. | `packet_508/OPEN.md` | OPEN |
| `OPEN-508.2` | 508 | Prove the uniform gradient hypothesis $`\sup\lvert\partial Y\rvert \le C_T\sqrt{h}`$ for the joint scaling $`\epsilon = \sqrt{\gamma h}`$ or identify the first mechanism violating it via resolved full-map $`S^2`$ PDE measurements. | `packet_508/OPEN.md` | OPEN |
| `OPEN-508.3` | 508 | Determine whether a finite-width envelope can maintain nonzero contact coherence over long horizons even without angle correction, testing increasing mode counts across the full axial length where narrow-limit identities do not transfer automatically. | `packet_508/OPEN.md` | OPEN |
| `OPEN-509.1` | 509 | Determine whether finite contact duration or additional wave spacing can cause both neighbor profiles `B, C` to restructure their densities so as to arrest phase-gradient accumulation while preserving strong overlap (beyond exact density return per $`\pi`$). | `packet_509/OPEN.md` | OPEN |
| `OPEN-509.2` | 509 | Derive a finite-width analogue of the persistent-overlap criterion $`d > c_*`$ with explicit horizon estimates and energy distribution outside the narrow radial layer, tracking relative velocities even at matching centers. | `packet_509/OPEN.md` | OPEN |
| `OPEN-509.3` | 509 | Derive from the unmodified action an explicit horizon bound over which full-map gradients remain $`O(\sqrt{h})`$ while $`h \to 0`$ and encounter count grows simultaneously; until then, full-map transfer remains conditional. | `packet_509/OPEN.md` | OPEN |

---
