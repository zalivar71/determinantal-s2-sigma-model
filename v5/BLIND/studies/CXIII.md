# Study CXIII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action, Dynamical Regimes, and Limit Hierarchy

We study smooth classical maps $`N : \mathcal{M} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on flat Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta),\ \eta=\mathrm{diag}(-1,1,1,1)`$ governed by the unmodified, potential-free determinantal root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

Its exact symmetric stress-energy tensor $`T^{\mu\nu} = \eta^{\mu\nu} - \sqrt{D}\,g^{\mu\nu}`$ satisfies exact local conservation $`\partial_\mu T^{\mu\nu} = 0`$. On the invariant equatorial great-circle subsector $`N = (\cos u, \sin u, 0)`$ with $`D = 1 + \lvert\nabla u\rvert^2 - u_t^2 > 0`$, $`d = \sqrt{D}`$, $`V = u_t`$, $`G = \nabla u`$, $`q = V/d`$, the exact PDE, energy density above vacuum, and energy flux take the forms

```math
\partial_t q = \mathrm{div}(G/d), \qquad (\partial_t^2 - \Delta)u = \frac{Q(u)}{D}, \qquad e = \frac{1 + \lvert G\rvert^2}{d} - 1, \qquad S = -q G, \qquad \partial_t e + \mathrm{div}\,S = 0,
```

where $`Q(u) = -u^\mu u^\nu u_{\mu\nu}`$ (equivalently $`-\tfrac{1}{2}\partial^\mu u\,\partial_\mu(\partial^\nu u\,\partial_\nu u)`$ in $`(+,-,-,-)`$ notation, which is used consistently in §§5–7 when writing $`\square u = Q(u)/D`$). Packages `494–501` advance four tightly coupled dynamical regimes of this single unmodified action:

1. **All-amplitude global bounds and finite-window virial decay on the equatorial subsector (§§2–3, Packages `494–495`):** Exact nonlinear projection balances against outgoing test waves, interval-certified admissibility ceilings, and weak-zone derivative obstructions without small-amplitude truncation, paired with high-order retarded Kirchhoff expansions for exterior-layer payouts and replenishment.
2. **Sequential asymptotic limits for echo compression, consecutive crossings, focus re-emission, and large-slope stretching (§§4–7, Packages `496–499`):** Weak-amplitude then large-radius limits ($`\epsilon \to 0`$ at fixed $`R`$, then $`R \to \infty`$, and in Theorem 6.2 then $`d \to \infty`$), contrasted directly against the fixed-slope large-radius regime $`w_R = R B w`$ (§7.1) and all-amplitude radial turnaround speed ceilings (Theorem 4.2).
3. **Two-tangent $`S^2`$ radial collisions and self-similar causal strong-layer return (§§7–8, Packages `499–500`):** Exact planar sine-Gordon reductions $`\phi_{sv} = -\sin\phi`$ lifted to large spheres, exact self-similar radial patches $`\phi = \mathrm{const} + r F(t/r)`$ certified by pure-integer outward interval arithmetic, iso-mechanical transverse perturbations, and global characteristic-closure obstructions.
4. **Full 3+1D helical-meridional oscillations with transverse exchange (§9, Package `501`):** Exact reduced 1+1D PDE for $`N_1 + i N_2 = e^{ikx}\sin f(t,y), N_3 = \cos f(t,y)`$, symplectic Floquet monodromy, implicit-function nonlinear zero branches, and compactly supported 3+1D Cauchy realizations on arbitrary prescribed finite horizons.

**Symbol-disambiguation notice:** Local symbols reused across sections ($`a, b, c, d, e, f, g, h, j, k, l, m, n, p, q, r, s, t, u, v, w, x, y, z, A, B, C, D, E, F, G, H, I, J, K, L, M, N, P, Q, R, S, T, U, V, W, X, Y, Z, \beta, \gamma, \delta, \epsilon, \eta, \theta, \kappa, \lambda, \mu, \xi, \rho, \sigma, \tau, \phi, \psi, \omega`$) follow each section's explicit local definitions (e.g., $`q`$ denotes conjugate momentum $`V/d`$ in §§2–3, spatial axis in §§4–6, and zero-crossing slope in §8; $`k`$ denotes minimum-shift coefficient in §3, profile weight in §6, flip coefficient in §8, and azimuthal wavenumber $`k = 2`$ in §9; $`\alpha`$ in §8 denotes a linear transport coefficient, never the action parameter $`\alpha = 0`$). Across §§2–8, spatial energies often omit the solid-angle factor $`4\pi`$ as explicitly noted per section.

### 1.2 Sealed Provenance, Curated Archive, and Two-Tier Verification Scope

Source citations refer to the full sealed packages. For strict single-provenance lightweight Markdown-only archival and zero-leak hygiene, `PAPER_CXIII_PRIMARY_INPUTS.zip` omits workflow-linked notes (`FREEZE.md`, `PLAN.md`, `README.md`, `REPRO.md`, `TABLES.md`), `INPUTS.sha256`, `source table`, `2` rendered figures (`501/swing.svg`, `501/swing.png`), `38` primary repository `science/*` scripts (`4` each in `494, 496, 497, 498`, `5` each in `495, 499, 500`, `7` in `501`), and `27` derivation `.md` files carrying internal repository cross-links (`494/CORE.md, FRONT.md, SIX.md, SWING.md`; `495/LAUNCH.md, LAYER.md, MATCH.md, REPEAT.md`; `496/AXIS.md, ECHO.md, RESPONSE.md, SPEED.md, STRONG.md`; `497/CHAIN.md, SIGN.md`; `498/CENTER.md, MEET.md, TURN.md`; `499/FOCUS.md, OUT.md, STRONG.md`; `500/LIMIT.md, PATCH.md, PHASE.md, TURN.md`; `501/PAIR.md, SPACE.md`). All `168` primary `SHA256SUMS` digests remain verbatim inside the bundled `packet_494..501/SHA256SUMS` seals and the exact disjoint partition (`45 + 123 = 168`) in `manifest.json`, and all pure-PDE setups, theorems, proof sketches, diagnostic/preregistration records, and `24` open problems are reproduced cleanly in Sections 2–11.

This monograph is the series' seventeenth **eight-package** consolidation, uniting eight consecutive `original local review` sealed primary packages forming an unbroken parent chain from Paper CXII (`Package 493`, `eb2dcc72f`):

- **Package 494** (`packet_494/`, `original local review`, sealed commit `a2717b42c17e24d929a8177a818a1a21c8fa6ea8`, preregistration `b2658eca6e148721efe78da4733c3d1176c453cc`, stages `01f33cf4f`, `3013256f5`, scientific parent `eb2dcc72ff410e3ea5077b8e5f3520bb1eaac54f`),
- **Package 495** (`packet_495/`, `original local review`, sealed commit `745cee73293a50e786134a4b110f892e616aaa43`, preregistration `ea29e863a2af5d0a9c91ac2b678b04cb3f3be3e0`, stages `e74305362`, `e9c9f5084`, `bbb30d6fd`, `94687b418`, scientific parent `a2717b42c17e24d929a8177a818a1a21c8fa6ea8`),
- **Package 496** (`packet_496/`, `original local review`, sealed commit `ed578d16323e238b3aaf75310c320c0d410f746b`, preregistration `1fa7003bd83ae621a31c018f29a05cdac3aecd46`, stages `fd3c52914`, `aae2241ea`, `67fa06464`, `cd4adc5cd`, scientific parent `745cee73293a50e786134a4b110f892e616aaa43`),
- **Package 497** (`packet_497/`, `original local review`, sealed commit `4e0c41cfc8911a71934a60a40459c3823a511446`, preregistration `c7740121446f976bb675303c343f3ae018b0cb63`, stages `3254c6b5b`, `772a56ea9`, `12384837b`, scientific parent `ed578d16323e238b3aaf75310c320c0d410f746b`),
- **Package 498** (`packet_498/`, `original local review`, sealed commit `3b74ff74e35bc84bf550d0af7eaa37e1d93b6fa5`, preregistration `cfd6fe1fd6817029da69af2cc16edd65eefd0a9e`, stages `af42e793c`, `1440711fe`, scientific parent `4e0c41cfc8911a71934a60a40459c3823a511446`),
- **Package 499** (`packet_499/`, `original local review`, sealed commit `1e4c833162f9f69ad1ae5863002c8600b6c8a084`, preregistration `0b4deaaae66cbb7e33eed5cae5854acefc66e0e2`, stages `a3e29cd3e`, `dbea5fd4d`, scientific parent `3b74ff74e35bc84bf550d0af7eaa37e1d93b6fa5`),
- **Package 500** (`packet_500/`, `original local review`, sealed commit `291bd79580825f2ce1266a7f08a471dd0ed12366`, preregistration `f47db74ebebc30e86aacb2e4655fc963ed0c3e67`, stages `e8cf190d3`, `ade5e3820`, `910541f18`, scientific parent `1e4c833162f9f69ad1ae5863002c8600b6c8a084`),
- **Package 501** (`packet_501/`, `original local review`, sealed commit `259e7a1f81bdccd3178f42c53763503e537f242e`, preregistration `10837406c1e25c08c037350b6dc3ad23af4533ef`, stages `3c33478ab`, `d5d8dace3`, `5a0c35fad`, scientific parent `291bd79580825f2ce1266a7f08a471dd0ed12366`).

The accompanying archive `PAPER_CXIII_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **45 of 168** source `SHA256SUMS` entries (`36` clean verbatim pure-PDE `.md` files — including all `8` `OPEN.md`, all `8` `REJECTED.md`, all `8` `TEST.md`, and `12` derivation/certificate/addendum `.md` files — plus all `9` clean verbatim primary JSON certificates: `packet_494..501/raw/data.json` and `packet_495/raw/four.json`), together with all `8` verbatim `SHA256SUMS` manifests and root `manifest.json` (`54` ZIP members total, fixed UTC timestamp `2026-12-20 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders).

**Honest scope of independent recomputation vs. primary-archive audit (`verify_paper_cxiii.py`):**

- **Recomputed independently from scratch in pure Python stdlib:**
  - *Package 494:* All `725` exact rational identity/inequality checks on $`1 + x^2 + y^2 - v^2 = d^2`$, exact rational virial threshold checks (`K = 3/2, 2, 3`), exact repeat margin (`21/1000`) and swing constant, exact `Fraction` certification of all `6` shell multipliers at $`T = 10^7`$, and independent 160-node pure-stdlib Gauss–Legendre recomputation of `direct` (`648.4458729422321`).
  - *Package 495:* All `329` exact rational weak-zone inequality tests ($`p \le 0.18`$) and exact strong-zone margin `0.007492` (`7492/1000000`), exact rational limits `share = 51^3/(51^3+58^3)`, `ratio = 25/4194304`, three-shell window predictions, and four-shell ratio limits `(10-xi)(21-2xi)/(65536 xi)`.
  - *Package 496:* All `1,619` (`1,330 + 289`) exact rational radial causal and planar collision checks, exact rational `budgets()` and `swings()` tables, 512-panel Simpson + closed-form exact `speed()` ceiling, pure-stdlib Gauss–Legendre recomputation of `I` ($`\gamma = 0, 1`$), `W`, `plane`, `stress`, `peak = sqrt(2)/(1-0.7^2)`, and exact analytic formulas for all `14` dipole/quadrupole angular moments.
  - *Package 497:* Exact `Fraction` angular moments (`cross, turn, angular, full, bare, relative, normalized`) across all `5` cases and all `8` amplitude-shift rows, plus independent pure-stdlib Gauss–Legendre recomputation of radial polynomial integrals `I` and `W` (dipole and quadrupole).
  - *Package 498:* Exact `Fraction` spherical-polynomial and spherical-Laplacian algebra recomputing all `6` axis/sensitivity observables across all `3` values of $`\sigma`$, all `16` moment-cancellation finite-difference zeros + nonzero 16th moment, and independent pure-stdlib Gauss–Legendre recomputation of `radial(24, R)` (`R = 200, 2000, 20000`) and `sphere` meeting integrals (`d = 8, 32, 128`).
  - *Package 499:* Pure-stdlib recomputation of the 16,500-step exact integer certificate (`scale = 10^18`, `radius = 0.005`) matching `bound` identically, plus independent pure-stdlib Gauss–Legendre + bisection recomputation of `stretch(256)` (`B = 0.5, 1, 2, 3`) and all algebraic identities of `strong`.
  - *Package 500:* Pure-stdlib recomputation of the 900-step order-13 exact integer outward-interval certificate (`B = 10^52`, `scale = 10^10`) matching `cert` bit-for-bit across all `10` ranges, `8` event rows, and `share = 73/837`, plus exact recomputation of all `5` `phases` rows and analytical potential `work = 64(0.41^3 - 0.36^3)/3`.
  - *Package 501:* Independent pure-stdlib Gauss–Legendre recomputation of `H = 5/3`, `m = 4/9`, `fmax`, elliptic period `T = 4 H K(m)/k`, and exact trace-slope formula `-s P_s int / H^2 = -4.26105410593`, exact algebraic verification of all linear Floquet `pred` sequences and symplectic invariants, and exhaustive consistency audit across all `85` nonlinear rows.
- **Audited directly against archived `raw/*.json`:** High-precision `mpmath`/`longdouble` Kirchhoff radial expansions (`N = 96, 192`, `T = 10^4..10^11`) in Package `495`; radial precursor convolutions (`n = 112, 192`) in Package `496`; 3D polynomial volume contractions (`(24,8), (30,10)`) in Package `497`; 15th-order Jacobi-polynomial `mixed` harmonic encounters in Package `498`; DOP853 and `192x192` Picard integrations in Package `499`; DOP853 numerical control trajectories and 5-point derivative checks in Package `500`; and spectral DOP853 periodic PDE evolutions (`n = 24, 40`, `8T`/`10T` traces) in Package `501`.

> [Line omitted in this extract.]

---

<a id="p494"></a>
## 2. Package 494: Amplitude-Independent Escape Floors, Recurrent-Release Budgets, and Uniform Virial Decay

### 2.1 Tier I — Exact Nonlinear Projection, Repeat-Budget, and Virial Decay Theorems (`FRONT.md`, `SIX.md`, `AGAIN.md`, `CORE.md`, `SWING.md`)

Consider smooth compactly supported data on the equatorial subsector $`N = (\cos u, \sin u, 0)`$ with $`D = 1 + \lvert G\rvert^2 - V^2 > 0`$, $`d = \sqrt{D}`$, $`q = V/d`$, $`e = (1+\lvert G\rvert^2)/d - 1`$, $`S = -q G`$, and exterior energy $`M_s(t) = \int_{r > t+s} e\,d^3x`$ satisfying the exact characteristic-cone monotonicity $`M_s(0) - M_s(t) = \int_0^t \int_{r=\lambda+s} (e - S_r)\,dA\,d\lambda \ge 0`$.

**Theorem 2.1 (Inverse-Determinant-Free Front-Projection Bound, Separated-Shell Escape Floor, and Reassembly Amplitude Ceiling; `FRONT.md`, `SIX.md`, `SWING.md`).**
1. *Exact nonlinear projection without small-amplitude expansion:* Let $`w`$ be any smooth compactly supported solution of the free wave equation $`w_{tt} = \Delta w`$ supported in the outgoing shell $`a \le r - t \le b`$ ($`a > 0`$) with constant linear energy $`W = \frac{1}{2}\int(w_t^2 + \lvert\nabla w\rvert^2)\,d^3x > 0`$. Setting $`C(t) = \int (q w_t + G\cdot\nabla w)\,d^3x`$, integration by parts yields identically
```math
C'(t) = \int \left(\frac{1}{d} - 1\right)(V w_{tt} - G\cdot\nabla w_t)\,d^3x.
```
Using the exact pointwise identities $`2d(e - S_r) = (V + G_r)^2 + \lvert G_\perp\rvert^2 + (d-1)^2`$ and $`2e - (d-1)^2/d = (V^2 + \lvert G\rvert^2)/d`$, both inverse powers of $`\min D`$ cancel:
```math
\left\lvert\frac{1}{d} - 1\right\rvert \lvert V + G_r\rvert \le e - S_r, \qquad \left\lvert\frac{1}{d} - 1\right\rvert \lvert G\rvert \le e.
```
Consequently, with $`A = \int_a^b \sup_{\lambda\ge 0, n} \lvert w_{tt}(\lambda, (\lambda+s)n)\rvert\,ds + \int_0^\infty \|\nabla w_t + n w_{tt}\|_\infty\,dt`$ and $`\beta(t) = \|(w_t, \nabla w)\|_\infty`$, the energy $`L(t) = M_a(t) - M_b(t)`$ remaining inside the outgoing test shell obeys
```math
C(0) - A M_a(0) \le 2\sqrt{W L(t)} + \beta(t) L(t), \qquad L(t) \ge \frac{[C(0) - (A + \beta(t)) M_a(0)]_+^2}{4W}.
```
If the initial data on $`r \ge a`$ agree with $`w`$ and satisfy $`m_f \le d \le M_f`$ there (with $`M_a(0) = E_f`$), then $`C(0) = \int_{r>a}(1+d)e`$ and $`W = \int_{r>a}[de - (d-1)^2/2]`$, yielding the exact all-amplitude escape floor
```math
\frac{L(t)}{E_f} \ge \frac{[1 + m_f - A - \beta(t)]_+^2}{4 M_f}.
```
2. *Uniform admissibility ceiling and escape floor for the Package `493` six-shell family:* For any nonzero smooth compactly supported outgoing dipole $`w = n\cdot(F'(s)/r - F(s)/r^2)`$ with $`s=r-t,\ n=x/r`$ and initial support away from the origin, $`X = \lvert\nabla w\rvert^2 - w_t^2`$ is strictly negative somewhere on the initial slice. Indeed, put $`v=(F/r)'`$ and take the first attainment of any level $`0<\alpha<\max |v|`$. There $`n=v/|v|`$ gives $`n\cdot v'\ge0`$ and $`|F/r|<r|v|`$, so the angular gradient vanishes and $`-w_t>w_r\ge0`$, enforcing a sharp open admissibility ceiling $`\lvert\epsilon\rvert < 1/\sqrt{-\min X}`$. On the Package `493` six-shell family (`T = 10^7, sigma = 0.04, R = 7`), innermost shell `0` caps $`\lvert\epsilon\rvert < 0.012`$, keeping shell `5` ($`a = 5.1, b = 5.8`$) strictly in $`0.999 < d < 1.001`$, shells `1..5` in $`0.996 < d < 1.004`$, and shell `0` bounded in angular average by $`3\pi/2 < 4.72`$ times its linear energy (via $`d \ge \sqrt{1 - (l\cdot n)^2}`$), proving for EVERY nonzero admissible $`\epsilon`$ throughout smooth existence with $`D>0`$
```math
\frac{E_7(t)}{E_0} < 0.965 \quad (t \ge 1.9), \qquad \limsup_{t\to\infty} \frac{E_7(t)}{E_0} < 0.958,
```
with the second bound holding for any global smooth $`D > 0`$ continuation. Moreover, because $`de/dz = (A d^2 + B)/(2d^3) \ge 0`$ ($`z = \epsilon^2`$ and, locally in this derivative, $`A=|\nabla w|^2,\ B=w_t^2`$ for the unscaled full profile $`w`$) and $`E_0 - E(\lambda\epsilon) \le 3\pi\sqrt{1-\lambda^2} W_{\mathrm{all}}`$ ($`W_{\mathrm{all}}`$ is the linear energy including the factor $`\epsilon^2`$, $`W_{\mathrm{all}} < 1.26 E_0`$), reassembling the same angle and velocity profiles at $`t\ge1.9`$ with relative amplitude $`\lambda`$ ($`|\lambda|<1`$ by monotonicity and escape) inside $`B_7`$ requires $`12\sqrt{1-\lambda^2} > 0.035`$ across the entire admissible range.

**Theorem 2.2 (Recurrent-Release Budget Obstruction and Finite-Window Uniform Virial Decay; `AGAIN.md`, `CORE.md`).**
1. *Non-overlapping recurrent-release sum:* For any sequence of launch times $`t_i`$ separated by more than $`b - a`$, resetting the probe to its time-zero data at each launch and setting $`C_i = \int(q w_t + G\cdot\nabla w)_{t=t_i}`$, $`H_i = \int_{a < r < b + 2l} e(t_i)`$ ($`l > 0`$), and $`A_l`$ for the tail cost over $`[l, \infty)`$, pairwise disjointness of the outgoing strips at large $`t`$ yields on any globally smooth history
```math
\sum_i \frac{[C_i - A H_i - A_l E_0]_+^2}{4W} \le E_0.
```
In particular, infinitely repeating a fixed weakened copy of shell `5` ($`C_i \ge 1.999 E_f, A < 0.626`$) with $`A_l E_0 \le 0.1 E_f`$ is impossible whenever the front buffer $`b < r < b + 2l`$ holds at most $`2 E_f`$ (margin $`> 0.021 E_f`$), forcing $`\liminf_i H_i \ge (1.999 E_f - A_l E_0)/0.626`$.
2. *Uniform virial decay under bounded $`d`$:* Suppose $`0 < m \le d \le M < \infty`$ ($`m \le 1 \le M`$) holds everywhere over a time interval $`I`$ of length $`L \ge R > 0`$, and suppose $`2M - 1 < (M+4)m`$ (equivalently there exists $`c > 0`$ with $`(2M-1)/(M+1) < c < 3m/(1+m)`$; for symmetric $`1/K \le d \le K`$, this holds iff $`K < 2`$ with $`c = 1, \gamma = 2/K - 1`$). Then $`Z = \mathrm{tr}\,T + c(d - 1/d) \ge \gamma e`$ with $`\gamma = \min(1, c - 2 + (1+c)/M, (3-c)m - c) > 0`$. Testing the exact identities $`\partial_t(x\cdot S) + \mathrm{div}(Tx) = \mathrm{tr}\,T`$ and $`\partial_t(-uq) + \mathrm{div}(uG/d) = d - 1/d`$ against $`\psi = \min(1, (R/r)^\delta)\,\xi(r/L)`$ yields
```math
\frac{1}{L} \int_I E_R(t)\,dt \le C(m, M, c)\, E_0 \left(\frac{R}{L}\right)^\delta,
```
with explicit $`B = M+1, F = 2/m, D_1 = 1 + 4cB/m, \delta = \min(1/2, \gamma/(2D_1))`$, and $`C = 2[\gamma + 4(1 + 4c\sqrt{BF}) + 2D_1]/\gamma`$. Consequently, no globally smooth equatorial solution staying within one fixed virial range $`2M - 1 < (M+4)m`$ can sustain recurrent peaks $`E_R \ge P > 0`$ at bounded intervals (even if the profile reshapes arbitrarily).

### 2.2 Tier II — Verified Interval Certificates and Rational Identity Controls (Tables 1–2)

*Preserved preregistration & diagnostic record (`packet_494/PLAN.md`, `TEST.md`, `REJECTED.md`):* Preliminary point probes were used prior to preregistration solely to identify an admissibility witness at $`r = 0.1165, n = e_y`$ on innermost shell `0`; strict interval certification of $`F_0, F_1, F_2, \int\lvert F'''\rvert`$, $`X_{\mathrm{upper}}`$, and all escape fractions was then registered in `3013256f5` and executed on two grid widths (`n = 2048, 4096`) with zero time extrapolation. As recorded in `REJECTED.md`, the `3.5%` floor is NOT a per-period deduction without a fresh separated launch satisfying the recurrent-release sum bound of Theorem 2.2, and violating the virial band $`2M - 1 < (M+4)m`$ leaves both decay and persistence open.

**Table 1 (Package 494 — Interval-Certified Dipole Profile Envelopes and Third-Derivative Total Variation (`grid`)).**
*Interval-arithmetic upper bounds across `n = 2048, 4096` partitions of `[0, 0.99]` plus analytic tail `[0.99, 1]`. All numerical estimates are rounded to the nearest displayed digit for display. The certified TV sums round to `670.562415` and `659.420861`. Outward bounds are `670.562415` and `659.420862`, respectively. The 160-node Gauss–Legendre estimate is `648.4458729`. Theorem 2.1 uses the conservative bound `700`.*

| Grid $`n`$ | Upper $`F_1`$ (`G`) | Upper $`F_2`$ (`H`) | Upper $`\int \lvert F'''\rvert`$ (`TV`) |
|---:|---:|---:|---:|
| `2048` | `1.16499259` | `108.000143` | `670.562415` |
| `4096` | `1.16128053` | `106.787205` | `659.420861` |

**Table 2 (Package 494 — Initial-Slice Admissibility Ceiling, Layer Deviations, and Amplitude-Independent Escape Floors (`start`)).**
*Certified for both orientations $`\eta = \pm 1`$ of the six-shell dipole family (`T = 10^7, sigma = 0.04, R = 7`, absolute shell weights (rounded cube roots of rational magnitudes) `0.321829698, 0.405480052, 0.321829763, 0.321829216, 0.405479484, 0.321829344`). Audit ceilings (`packet_494/raw/data.json`, plus `725` exact rational identity tests): `near` $`\le 6.687 \times 10^{-3}`$, `far` $`\le 3.430 \times 10^{-5}`$, `A` $`\le 6.254 \times 10^{-1}`$, `beta` $`\le 1.184 \times 10^{-1}`$.*

| `Xupper` | `near` | `far` | Test cost $`A`$ | $`\sup\beta`$ | Front share `front` | Exit share `early` | Limit share `late` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `-7293.2999` | `0.00668692614` | `3.42957333e-05` | `0.625326228` | `0.118305716` | `0.0907264978` | `0.392736264` | `0.470811439` |

---

<a id="p495"></a>
## 3. Package 495: Exterior-Layer Replenishment, Bilateral Payouts, Four-Shell Tuning, and Strong-Correction Necessity

### 3.1 Tier I — Shifted-Minimum Bilateral Flux Law, Equal-Payout Tuning, and Weak-Zone Obstruction (`LAYER.md`, `LAUNCH.md`, `MATCH.md`, `REPEAT.md`)

On concentric stationary spheres $`0 < a < b`$ with inward fluxes $`P_R = -\int_{\lvert x\rvert = R} S_r\,dA`$, $`\dot E_R = P_R`$, and annulus energy $`H = E_b - E_a`$ ($`\dot H = P_b - P_a`$), a bilateral payout on a time interval shorter than $`b - a`$ is defined by $`P_a > 0 > P_b`$ (causal speed $`\lvert S\rvert \le e`$ prevents outside energy from traversing $`b \to a`$ within $`h < b - a`$).

**Theorem 3.1 (Radial-Order Expansion, Bilateral Layer Payouts, Intervening Replenishment, and Four-Shell Exact Matching; `LAYER.md`, `LAUNCH.md`, `MATCH.md`).**
1. *Radial-order energy and shifted-minimum flux law:* After direct outgoing dipole fronts leave $`B_b`$, write the retarded cubic angle of the shifted launches below as $`A U`$, with $`A=\epsilon^3\kappa T^{-5-m}`$ and $`\kappa>0`$ the single-copy leading dipole coefficient. Let the normalized field at $`t = T\tau`$ have the form $`U(\tau, x) = X_T(\tau)\cdot x + P_3(\tau, x) + O(T^{-4})`$ with $`X_T = C + O(T^{-1})`$ and $`\Delta U = T^{-2} U_{\tau\tau}`$. Here $`P_3=O(T^{-2})`$ is homogeneous cubic in space, and the estimates hold with the required derivatives on fixed balls and compact positive time ranges in $`\tau`$. Then $`P_3 = \frac{\lvert x\rvert^2}{10 T^2} X_T''\cdot x + H_3`$ ($`\Delta H_3 = 0`$), and harmonic mean cancellation yields, for $`F_T = \lvert X_T\rvert^2`$ and $`\mathcal{V}_R = 4\pi R^3/3`$,
```math
\frac{2 E_R(T\tau)}{A^2 \mathcal{V}_R} = F_T + \frac{R^2}{10 T^2} F_T'' + O(T^{-4}).
```
Near any non-degenerate zero $`\rho`$ of $`F = \lvert C\rvert^2`$ with $`F''(\rho) > 0, F'''(\rho) < 0`$, let $`\rho_T = \rho + O(T^{-1})`$ be the unique nearby minimum of $`F_T`$ and set $`k = -F'''(\rho)/(10 F''(\rho)) > 0`$. On $`t = T\rho_T + h/T`$,
```math
P_R(t) = \frac{A^2 \mathcal{V}_R}{2 T^3}\bigl[F''(\rho)(h - k R^2) + o(1)\bigr].
```
For every interior compact subinterval of $`k a^2 < h < k b^2`$, exact full solutions satisfy $`P_a > 0 > P_b`$ for sufficiently large $`T`$ (and small $`\epsilon = T^{-m-8}`$). Integrating the signed fluxes over the full scaled window $`k a^2\le h\le k b^2`$ gives
```math
(\Delta E_a, -\Delta E_b) = \frac{A^2 F''(\rho)}{4 T^4}\bigl[k(b^2 - a^2)\bigr]^2 (\mathcal{V}_a, \mathcal{V}_b) + o(A^2 T^{-4}),
```
giving an exact limiting inward share $`a^3/(a^3 + b^3)`$ of the layer's short-window depletion (on any centered subwindow of fixed fractional width $`0<\nu<1`$, both coefficients acquire the factor $`\nu`$ with the same share).
2. *Single-launch replenishment and prescribed finite episode count:* Using $`m+1`$ disjoint co-oriented shifted copies with real cube-root weights $`\sqrt[3]{b_i}`$ strictly inside $`a`$ (enlarge the two fixed radii if needed for fixed $`m`$, taking $`a=5.1,b=5.8`$ for the examples) with moments for $`0\le p\le m`$, $`\sum_i b_i h_i^p = (-1)^p v_p T^{p-m}/\binom{p+4}{4}`$ ($`\prod_{j=1}^m(\tau - \rho_j) = \sum_{p=0}^m v_p \tau^{m-p}`$), $`C(\tau) = \tau^{-5-m}\prod_j(\tau - \rho_j)e_x`$ for distinct positive roots with $`k_j>0`$ realizes any prescribed finite number $`m`$ of bilateral payout windows (e.g., $`\rho_j = 2^{j-1}`$ ensures $`k_j > 0`$ for all $`j`$) separated by open replenishment intervals where $`F' > 0`$ and $`P_b > P_a > 0`$. For $`m = 2`$ ($`h_i = 0, 1, 2`$, $`\rho = 1, 2`$, $`k = 4.8, 1.5`$), the second-to-first payout ratio tends to $`25/4194304`$.
3. *Exact equal payouts at fixed initial energy ($`m = 3`$):* With four shells ($`h_i = 0, 1, 2, 3`$) and roots $`\rho_0 = 1 - (9-\xi)^{-1}, \rho_1 = 1, \rho_2 = 2`$ ($`\xi \in [10^{-3}, 10^{-2}]`$), fixed-length windows $`\Delta/T`$ ($`\Delta = 0.002`$) centered at $`T\rho_{j,T}+k_j(a^2+b^2)/(2T)`$ for $`j=1,2`$ yield, with $`B_j=\Delta E_a`$ on the respective window, the asymptotic ratio
```math
\frac{B_2}{B_1} \longrightarrow \frac{(10 - \xi)(21 - 2\xi)}{65536\,\xi},
```
exceeding `3` at $`\xi = 0.001`$ and falling below `1/3` at $`\xi = 0.01`$. Tuning $`\epsilon(\xi, T)`$ continuously to hold fixed total initial energy $`E_0(T) = T^{-22}`$ proves by intermediate-value continuity the existence of $`\xi_T`$ realizing exact $`B_2 = B_1 > 0`$ on full smooth solutions (each payout of order $`T^{-86}`$, i.e. $`O(T^{-64}) E_0`$, without equating full field profiles or guaranteeing stability).

**Theorem 3.2 (Necessary Strong-Zone Signed Nonlinear Correction for Infinite Repetition; `REPEAT.md`).**
For any globally smooth equatorial history and separated launch times $`t_i`$ ($`t_{i+1} - t_i > b - a`$) tested against outgoing wave $`w`$ (probe time $`s=t-t_i`$ and $`Z_i=(1/d-1)(Vw_{ss}-G\cdot\nabla w_s)`$, $`C_i(s) = \int(q w_s + G\cdot\nabla w)`$, $`C_i'(s) = \int Z_i`$),
```math
\sum_i \frac{\lvert C_i(\infty)\rvert^2}{4W} \le E_0, \qquad \int_0^l\!\!\int Z_i = -C_i(0) + r_i, \qquad \lvert r_i\rvert \le \lvert C_i(\infty)\rvert + A_l E_0,
```
so infinite repetition at fixed $`W`$ forces $`C_i(\infty) \to 0`$. Defining $`p = \sqrt{V^2 + \lvert G\rvert^2}`$, every weak region $`p \le p_* < 1`$ obeys the exact pointwise inequalities
```math
\left\lvert\frac{1}{d} - 1\right\rvert \lvert V + G_r\rvert \le \frac{2\sqrt{2}\,p_*}{1 + \sqrt{1 - p_*^2}}(e - S_r), \qquad \left\lvert\frac{1}{d} - 1\right\rvert \lvert G\rvert \le \frac{p_*}{\sqrt{1 - p_*^2}} e.
```
Substituting any fixed relative amplitude $`\lambda \in (0, 1]`$ of the Package `494` outer dipole copy ($`A_0 < 0.626\lambda`$, $`C_i(0) \ge 0.179\lambda^2 E_0`$) with $`p_* = 0.18\lambda`$ and $`l = 320/\lambda`$ yields the strict strong-zone lower bound
```math
\liminf_i \frac{-\int_0^l \int_{p > 0.18\lambda} Z_i}{\lambda^2 E_0} \ge 0.179 - 0.258 \times 0.626 - 0.01 = 0.007492 > 0.007,
```
proving that a weak distributed exterior cannot sustain infinite repetition even with the entire energy budget: every sufficiently late launch must encounter a signed nonlinear correction strictly inside $`p > 0.18\lambda`$ (the threshold for $`p`$ is at least `1.5` times the derivative bound on the emitted copy).

### 3.2 Tier II — Verified Numerical Certificates and Four-Shell Controls (Tables 3–7)

*Preserved diagnostic & finite-horizon record (`packet_495/EXTRA.md`, `TEST.md`, `REJECTED.md`):* In a draft implementation of the four-shell script, the radius-linear product entered the remainder twice and generated spurious sign reversals; this bug was corrected prior to sealing and cross-checked against the independent volume-integral formula (`ball <= 2.909e-7` at $`10^5`$, `<= 3.323e-13` at $`10^9, 10^{11}`$). Furthermore, `EXTRA.md` explicitly preserves the pre-asymptotic finite $`T`$ regime at $`T = 10^5, 10^7`$, where window `1` still exhibits inward loss (`pa < 0`) before clean asymptotic bracketing emerges at $`T = 10^9, 10^{11}`$.

**Table 3 (Package 495 — Three-Shell Exterior-Layer Bilateral Payouts at $`\rho = 1, 2`$ (`N = 192, order = 10`)).**
*Retarded cubic Kirchhoff surface-flux evaluations on concentric spheres $`a = 5.1, b = 5.8`$ anchored at the computed central minimum $`\rho_T`$. At the sampled points in these windows, $`P_a > 0 > P_b`$ (`first > 0, inner > 0, outer < 0, last < 0`), while the inward share of layer depletion converges to $`51^3/(51^3+58^3) = 0.404716207`$. Audit ceilings (`packet_495/raw/data.json`, both `N = 96, 192` grids): `grid_relative` $`\le 9.209 \times 10^{-11}`$, `amount` $`\le 3.048 \times 10^{-2}`$, `share_dev` $`\le 3.279 \times 10^{-3}`$.*

| $`T`$ | $`\rho`$ | `shift` | `first` | `inner` | `outer` | `last` | `pay` | `pred` | `share` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `10000` | `1` | `-14.6412069` | `18.5034024` | `37.2295317` | `-37.7402713` | `-19.0139942` | `681.746933` | `670.658688` | `0.401437694` |
| `10000` | `2` | `6.33701456` | `0.000347462399` | `0.000696246645` | `-0.000699277963` | `-0.000350493443` | `0.00398427129` | `0.00399743729` | `0.403669985` |
| `100000` | `1` | `-14.6508545` | `18.3311675` | `36.6842256` | `-36.7344278` | `-18.3813683` | `671.761537` | `670.658688` | `0.40438678` |
| `100000` | `2` | `6.34696346` | `0.000349091544` | `0.000698316323` | `-0.000698621875` | `-0.000349397094` | `0.00399611515` | `0.00399743729` | `0.404610823` |
| `1000000` | `1` | `-14.6518214` | `18.313917` | `36.6300193` | `-36.6350309` | `-18.3189286` | `670.768913` | `670.658688` | `0.404683254` |
| `1000000` | `2` | `6.34796041` | `0.000349255458` | `0.000698524249` | `-0.000698554829` | `-0.000349286037` | `0.00399730502` | `0.00399743729` | `0.404705666` |

**Table 4 (Package 495 — Intervening Exterior-Layer Replenishment at $`\tau = 1.07`$ and Second-to-First Payout Ratio (`N = 192`)).**
*Between the two bilateral payout episodes (`rho = 1, 2`), both spheres admit inward flux (`refillA, refillB > 0`) with strictly positive net layer growth `net > 0`; the payout ratio converges to exact $`25/4194304 = 5.96046448 \times 10^{-6}`$. Audit ceiling: `ratio_limit` $`\le 1.975 \times 10^{-4}`$.*

| $`T`$ | `refillA` | `refillB` | `net` | `ratio` |
|---:|---:|---:|---:|---:|
| `10000` | `0.0218322201` | `0.0218321992` | `0.0218321549` | `5.84420859e-06` |
| `100000` | `0.0219121652` | `0.021912165` | `0.0219121645` | `5.94871086e-06` |
| `1000000` | `0.0219192029` | `0.0219192029` | `0.0219192029` | `5.95928782e-06` |

**Table 5 (Package 495 — Unshifted-Clock Negative Control (`naiveA, naiveB`) and Direct Surface-Flux Cancellation Control (`relDirect`)).**
*Evaluating fluxes around unshifted $`\rho`$ instead of $`\rho_T`$ collapses the sign separation (`naiveA * naiveB > 0`: both positive at `rho = 1`, both negative at `rho = 2`). Anchoring the radius-linear part via `log1p`/`expm1` eliminates catastrophic cancellation (`relDirect` reaches `0.001605` at `T = 10^6`). Audit ceiling: `relDirect` $`\le 1.606 \times 10^{-3}`$.*

| $`T`$ | $`\rho`$ | `naiveA` | `naiveB` | `relDirect` |
|---:|---:|---:|---:|---:|
| `10000` | `1` | `0.00289122036` | `0.00289050669` | `1.40412318e-08` |
| `10000` | `2` | `-7.7608823e-08` | `-7.76228724e-08` | `1.41645102e-08` |
| `100000` | `1` | `0.000292646718` | `0.000292639412` | `4.16481406e-08` |
| `100000` | `2` | `-7.75029201e-09` | `-7.7504318e-09` | `1.196308e-06` |
| `1000000` | `1` | `2.92999388e-05` | `2.92998656e-05` | `0.000202575159` |
| `1000000` | `2` | `-7.74922856e-10` | `-7.74924253e-10` | `0.00160530603` |

**Table 6 (Package 495 — Four-Shell Equal-Payout Tuning Ratio Bracket Across $`T = 10^5 \dots 10^{11}`$ (`raw/four.json`)).**
*At $`T = 10^5, 10^7`$ finite-horizon corrections still dominate window `1` (`ratio < 0`); at $`T = 10^9, 10^{11}`$ the ratio cleanly brackets unity (`3.21027338` vs. `0.319874342` against asymptotic limits `3.20372012` and `0.319809265`), certifying an exact continuum solution $`\xi_T`$ with $`B_2 = B_1 > 0`$. Audit ceilings (`packet_495/raw/four.json`): `four_ball` $`\le 2.909 \times 10^{-7}`$, `four_ball_highT` $`\le 3.323 \times 10^{-13}`$, `four_asymptote` $`\le 2.046 \times 10^{-3}`$.*

| $`T`$ | $`\xi`$ | `ratio` | `pred` | `ball` |
|---:|---:|---:|---:|---:|
| `100000` | `0.001` | `-0.00160227925` | `3.20372012` | `2.90456444e-07` |
| `100000` | `0.01` | `-0.00161210801` | `0.319809265` | `2.9083716e-07` |
| `10000000` | `0.001` | `-0.165063289` | `3.20372012` | `2.90059717e-11` |
| `10000000` | `0.01` | `-0.309270719` | `0.319809265` | `2.90511937e-11` |
| `1000000000` | `0.001` | `4.02543692` | `3.20372012` | `6.12970503e-14` |
| `1000000000` | `0.01` | `0.326450844` | `0.319809265` | `2.9351261e-13` |
| `100000000000` | `0.001` | `3.21027338` | `3.20372012` | `1.259522e-13` |
| `100000000000` | `0.01` | `0.319874342` | `0.319809265` | `3.32273271e-13` |

**Table 7 (Package 495 — Four-Shell Equal-Length Bilateral Payout Windows ($`\Delta = 0.002`$) at $`j = 1, 2`$ (`raw/four.json`)).**
*Shows pre-asymptotic inward loss at `j = 1` for $`T \le 10^7`$ (`pa < 0, pay < 0`) transitioning cleanly to strict bilateral layer payout (`pa > 0 > pb`, `pay > 0, out > 0`) on BOTH windows at $`T = 10^9, 10^{11}`$.*

| $`T`$ | $`\xi`$ | Window $`j`$ | `pa` | `pb` | `pay` | `out` |
|---:|---:|---:|---:|---:|---:|---:|
| `100000` | `0.001` | `1` | `-0.113182688` | `-0.146460062` | `-0.000226314332` | `0.000292971168` |
| `100000` | `0.001` | `2` | `0.000181271704` | `-0.000180789941` | `3.62618758e-07` | `3.61655231e-07` |
| `100000` | `0.01` | `1` | `-0.112520138` | `-0.146811364` | `-0.000224989136` | `0.000293673869` |
| `100000` | `0.01` | `2` | `0.000181315711` | `-0.000180834019` | `3.62706787e-07` | `3.61743403e-07` |
| `10000000` | `0.001` | `1` | `-0.00112193151` | `-0.00152408088` | `-2.19445227e-06` | `3.09757251e-06` |
| `10000000` | `0.001` | `2` | `0.000181074078` | `-0.000181069263` | `3.6222351e-07` | `3.62213879e-07` |
| `10000000` | `0.01` | `1` | `-0.00061050636` | `-0.00203232527` | `-1.17150304e-06` | `4.11416021e-06` |
| `10000000` | `0.01` | `2` | `0.00018111811` | `-0.000181113295` | `3.62311589e-07` | `3.62301959e-07` |
| `1000000000` | `0.001` | `1` | `2.02944033e-05` | `-4.67595122e-05` | `8.99826691e-08` | `1.42912887e-07` |
| `1000000000` | `0.001` | `2` | `0.000181072103` | `-0.000181072054` | `3.62219559e-07` | `3.62219463e-07` |
| `1000000000` | `0.01` | `1` | `0.000530172728` | `-0.000556606019` | `1.10983826e-06` | `1.16270485e-06` |
| `1000000000` | `0.01` | `2` | `0.000181116135` | `-0.000181116086` | `3.62307638e-07` | `3.62307542e-07` |
| `100000000000` | `0.001` | `1` | `3.17188346e-05` | `-3.19834891e-05` | `1.12831363e-07` | `1.13360672e-07` |
| `100000000000` | `0.001` | `2` | `0.000181072083` | `-0.000181072082` | `3.62219519e-07` | `3.62219518e-07` |
| `100000000000` | `0.01` | `1` | `0.00054158169` | `-0.000541846017` | `1.13265602e-06` | `1.13318467e-06` |
| `100000000000` | `0.01` | `2` | `0.000181116115` | `-0.000181116114` | `3.62307599e-07` | `3.62307598e-07` |

---

<a id="p496"></a>
## 4. Package 496: Echo-Compression Feedback, Budget Dependence, Strong Plane-to-Sphere Transfer, Turnaround Speed Ceiling, and Angular Decoupling

### 4.1 Tier I — Exact Echo Compression, Budget Derivatives, Strong Collisions, and Radial Speed Ceiling (`ECHO.md`, `GAIN.md`, `RESPONSE.md`, `STRONG.md`, `SPEED.md`, `AXIS.md`)

On the radial equatorial subsector, launch two separated compactly supported nonzero profiles odd about their respective interval midpoints, $`f`$ on $`0 < s < 1`$ and $`g`$ on $`-3 < s < -2`$ ($`F = A f + B g`$, $`s = r - t - R`$, $`L = R - 5`$, zero initial data inside $`B_L`$) under either free-wave outgoing data ($`\gamma = 0`$) or graph-characteristic outgoing data ($`\gamma = 1`$):

```math
u(0, r) = \epsilon \frac{F(r - R)}{r}, \qquad u_t(0, r) = -\frac{\epsilon F'(r - R)}{r\sqrt{1 + \gamma \epsilon^2 F(r - R)^2/r^4}}, \qquad \gamma \in \{0, 1\}.
```

**Theorem 4.1 (Self-Generated Echo Compression Gain and Premature-Reading Sign Reversal; `ECHO.md`, `GAIN.md`, `RESPONSE.md`).**
1. *Fifth-order compression ODE:* Expand $`u=\epsilon w+\epsilon^3 z+\epsilon^5 v+O_R(\epsilon^7)`$ at fixed large $`R`$ before taking $`R\to\infty`$. Behind the direct fronts through $`y=R+1`$, in null coordinates $`x = t - r, y = t + r`$, the cubic echo $`r z = G(y)`$ of the unit outer shell satisfies $`G'(R + Y) = R^{-4} H_f(Y) + O(R^{-5})`$ with $`H_f = \frac{\gamma-1}{4} f^2 f' - \frac{1}{2}\int_{-\infty}^Y f f'^2\,ds`$ and $`I_f = \int H_f^2\,dY > 0`$. Upon traversing the outgoing inner shell $`h(x) = g(-x-R)`$, the mixed fifth-order correction $`r(v_{AB} - v_{A0} - v_{0B}) = A^3 B^2 K(y)`$ satisfies identically
```math
K' = -(M G')' + C G, \qquad M = \int\left(\frac{h'^2}{r^2} - \frac{h^2}{2r^4}\right)dx, \qquad C = \int\left(\frac{h^2}{r^6} - \frac{h'^2}{2r^4}\right)dx.
```
2. *Sign-definite compression gain vs. premature delay loss:* For the interaction excess even in $`B`$, $`\mathcal{D} = \frac{1}{2}(\mathcal{E}_{AB} + \mathcal{E}_{A,-B}) - \mathcal{E}_{A0} - \mathcal{E}_{0B}`$, inside $`B_L`$ at $`t = 6`$ (in $`4\pi`$ units, $`W_g = \int g'^2 > 0`$), $`\mathcal{D} = \epsilon^8 A^6 B^2 I(G, K) + O_R(\epsilon^{10})`$ with
```math
I(G, K) = -[M G'^2]_R^{R+1} - \int M' G'^2 + [C G^2]_R^{R+1} - \int C' G^2 - \frac{G(R+1)K(R+1)}{L} = R^{-11} W_g I_f + O(R^{-12}) > 0,
```
where $`J`$ is the unit inner cubic echo in the same normalization and $`I(Z,K)=2\int_R^{R+1} Z' K'\,dy-Z(R+1)K(R+1)/L`$. The estimate $`I(J, K) = O(R^{-12})`$ ensures positivity even for a single sign of $`B`$ against the sum of evolved single-shell fields. The positive leading term originates strictly from differential delay ($`-M' > 0`$, compressing the echo); terminating observation early at $`Y \in (0, 1)`$ with $`H_f(Y) \ne 0`$ makes the boundary delay term $`-M G'^2 \sim -R^{-10}W_g H_f(Y)^2`$ dominate with the OPPOSITE sign.
3. *Fixed-environment vs. shared-budget derivative:* With $`c_f=I_f/W_f^3`$ and $`W_f=\int (f^{\prime})^2`$, writing initial shell energies $`Y = \epsilon^2 A^2 W_f + O_R(\epsilon^4)`$ and $`X = \epsilon^2 B^2 W_g + O_R(\epsilon^4)`$, $`\mathcal{D}/\mathcal{E}_{A0}(6) = (X/R^3)[1 + o(1)]`$, so holding the exterior shell $`Y`$ fixed yields $`\partial_X \mathcal{D}|_Y = R^{-11} c_f Y^3[1 + o(1)] > 0`$ (no stabilizing negative slope). By contrast, holding the combined initial budget $`S_0 = X + Y`$ fixed yields $`\mathcal{D} = (c_f S_0^4/R^{11}) x_0(1 - x_0)^3[1 + o(1)]`$ ($`x_0 = X/S_0`$), where the leading shape factor has derivative $`(1-x_0)^2(1-4x_0)`$ that turns negative for $`x_0 > 1/4`$ solely because raising $`X`$ reduces the initial outer wave $`Y`$ before the echo is created.

**Theorem 4.2 (Strong Planar Peak Amplification vs. Spherical Pressure Transfer and All-Amplitude Radial Turnaround Ceiling; `STRONG.md`, `SPEED.md`).**
1. *Exact strong plane collision and spherical lift:* For compactly supported zero-mean derivative profiles $`f(\xi), g(\eta)`$ with $`\sup\lvert fg\rvert < 1`$, the hodograph solution $`t - z = \xi + \int_{-\infty}^\eta g^2`$, $`t + z = \eta + \int_{-\infty}^\xi f^2`$, $`u = \int_{-\infty}^\xi f + \int_{-\infty}^\eta g`$ yields $`u_t = (f+g)/(1+fg)`$, $`u_z = (g-f)/(1+fg)`$, $`d = (1-fg)/(1+fg)`$, and $`dt\,dz = \frac{1}{2}(1 - f^2 g^2)\,d\xi\,d\eta`$. Equal opposite peaks $`p_0`$ amplify the derivative norm by $`\sqrt{2}/(1 - p_0^2)`$ (`2.77297` at $`p_0 = 0.7`$) with ZERO planar net energy transfer; transferring the same initial slice onto a large sphere $`r = R + z`$ yields the leading pressure transfer with $`X=\int f^2,\ Y=\int g^2`$
```math
\Delta\mathsf{E}_{\mathrm{in}} = -\frac{1}{R}\int(1 - d)\,dt\,dz + O(R^{-2}) = \frac{X Y}{R} + O(R^{-2}),
```
matching the weak relative gain $`E_{\mathrm{out}}^{\mathrm{start}}/(4\pi R^3)`$ in the opposite limit order.
2. *Universal radial two-tangent turnaround speed ceiling:* For ANY smooth finite-energy radial $`S^2`$ solution with $`D>0`$ on its smooth interval (both tangent directions free, arbitrary amplitude), with compactly supported initial derivatives and initially quiet in $`r < R_0`$, with $`h=1+e=(1+|N_r|^2)/d`$, $`d=\sqrt D`$ and $`S=-N_t\cdot N_r/d`$, setting $`M = \int e r^2 dr > 0`$, $`P = \int S r^2 dr`$, $`B = (M-P)/2`$, and $`\theta = \arcsin\sqrt{B/M} \in [0, \pi/2]`$, the exact radial inequality $`e^2 - S^2 \ge (h/d)(d-1)^2 \ge (d-1)^2`$ and $`\dot P = 2\int r(1-d)\,dr`$ enforce $`\lvert\dot B\rvert \le 2\sqrt{B(M-B)}/(R_0 - t)`$, hence, with $`\mathcal E_{R_0}=\int_0^{R_0}er^2\,dr`$ per steradian, throughout smooth existence for $`0 < t < R_0`$ ($`z = t/R_0`$)
```math
\theta(t) \le \theta(0) + \log\frac{R_0}{R_0 - t}, \qquad \frac{\mathcal{E}_{R_0}(t)}{M} \le \min\!\left(1, \frac{2}{z}\int_0^z \sin^2\!\left[\min\!\left(\frac{\pi}{2}, \theta(0) - \log(1 - v)\right)\right]dv\right).
```
For pointwise purely outgoing data ($`N_t = -N_r \implies \theta(0) = 0`$), the right side before taking the minimum with one equals $`1 - [1 - (1-z)(\cos 2l - 2\sin 2l)]/(5z)`$ ($`l = -\log(1-z) \le \pi/2`$), strictly capping returned energy at $`< 0.2435 M`$ by $`t = R_0/2`$.

**Theorem 4.3 (Non-Radial Dipole and Quadrupole Angular Gain vs. Axis-Turn Decoupling; `AXIS.md`).**
Replacing the two radial shells at $`\gamma = 0`$ by an outgoing dipole along axis $`p`$ ($`P = n\cdot p`$) and a second outgoing dipole ($`B_q = Q = n\cdot q`$) or quadrupole ($`B_q = (3Q^2 - 1)/2`$, $`z = (p\cdot q)^2`$, $`q = c p + s_0 l, l \perp p,\ 0\le c\le1,\ s_0=\sqrt{1-c^2}`$), the leading joint angular energy density at $`t = 6`$ is $`\Delta\mu(n) = \epsilon^8 A^6 B^2 [R^{-11} I_f W_g P^6 B_q(n)^2 + O(R^{-12})] + O_R(\epsilon^{10})`$. Exact spherical averages give:
- *Two dipoles:* energy gain factor $`\langle P^6 Q^2\rangle = (1 + 6z)/63`$ (varying 7-fold between $`z = 0`$ and $`z = 1`$) and principal-axis turn factor $`\langle P^7(n\cdot l) Q^2\rangle = 2 c s_0 / 99 > 0`$ for $`0<c<1`$ (zero at the endpoints, otherwise strictly toward $`q`$);
- *Dipole and quadrupole:* energy gain factor $`\langle P^6 B_q^2\rangle = (18z^2 - 6z + 5)/231`$ (minimum at $`z = 1/6`$) and principal-axis turn factor $`\langle P^7(n\cdot l) B_q^2\rangle = c s_0 (18z - 4)/429`$, which switches sign at a DIFFERENT angle $`z = 2/9`$ (turning away from $`q`$ for $`0 < z < 2/9`$ and toward $`q`$ for $`2/9 < z < 1`$, detectable even without single-shell subtraction at small fixed $`B/A`$).

### 4.2 Tier II — Verified Numerical Certificates and Angular Controls (Tables 8–14)

*Preserved diagnostic fix (`packet_496/TEST.md`, `REJECTED.md`):* In a draft computation of `STRONG.md`, normalizing the profile derivative peak by the maximum quadrature node caused mesh drift; before sealing, this was replaced with the exact analytic extremum $`z^2 = \sqrt{7} - 2`$. As noted in `REJECTED.md`, pointwise pure exit $`S = e`$, linear $`ru`$ exit ($`\gamma = 0`$), and graph-characteristic exit ($`\gamma = 1`$) are three distinct conditions, and angular energy moments are NOT mechanical angular momentum.

**Table 8 (Package 496 — Leading Amplitude Perturbation Response Around Equal Split (`RESPONSE.md`)).**
*Contrasts fixed exterior layer (`fixed = lambda^2`: `0.81, 1, 1.21` — strictly increasing with launch amplitude) against shared total initial budget (`shared = lambda^2 (2 - lambda^2)^3`: `1.36497879, 1, 0.59657719` — strictly decreasing only because weakening launch 2 enlarges launch 1 at $`t = 0`$).*

| Amplitude $`\lambda`$ | `fixed` | `shared` | `sumFixed` | `sumShared` |
|---:|---:|---:|---:|---:|
| `0.9` | `0.81` | `1.36497879` | `0.7657205` | `1.1083` |
| `1` | `1` | `1` | `1` | `1` |
| `1.1` | `1.21` | `0.59657719` | `1.3857805` | `1.1323` |

**Table 9 (Package 496 — Leading Gain Coefficient Across Split Fraction $`x = X / (X + Y)`$ Under Fixed Layer vs. Shared Budget).**
*Under shared budget, the peak of $`x(1-x)^3`$ occurs at $`x = 0.25`$ (`slope = 0`), while symmetric offsets $`x = 0.45, 0.55`$ carry identical leading total single-shell return `allLeading = 0.2575` yet opposite-ordered interaction gains `0.07486875` vs. `0.05011875`.*

| Fraction $`x`$ | `fixedLayer` | `shared` | `slope` | `allLeading` |
|---:|---:|---:|---:|---:|
| `0.2` | `0.025` | `0.1024` | `0.128` | `0.52` |
| `0.25` | `0.03125` | `0.10546875` | `0` | `0.4375` |
| `0.3` | `0.0375` | `0.1029` | `-0.098` | `0.37` |
| `0.45` | `0.05625` | `0.07486875` | `-0.242` | `0.2575` |
| `0.5` | `0.0625` | `0.0625` | `-0.25` | `0.25` |
| `0.55` | `0.06875` | `0.05011875` | `-0.243` | `0.2575` |

**Table 10 (Package 496 — Two-Grid Radial Integrals (`I, W`) and Strong Plane-to-Sphere Pressure Transfer Control (`STRONG.md`)).**
*Verifies exact identity between planar energy product `plane` and pressure-Jacobian integral `stress` (`0.0228491436`), together with strong local derivative peak amplification `peak = sqrt(2)/(1 - 0.7^2) = 2.77296777` at zero planar net exchange. Audit ceilings (`packet_496/raw/data.json`, plus `1,619` exact rational cases): `plane_stress` $`\le 1.041 \times 10^{-17}`$.*

| Grid $`n`$ | $`\gamma`$ | $`I_f`$ | $`W_g`$ | `plane` | `stress` | `peak` |
|---:|---:|---:|---:|---:|---:|---:|
| `112` | `0` | `0.00482360692` | `2.78061657` | `0.0228491436` | `0.0228491436` | `2.77296777` |
| `112` | `1` | `0.00495281549` | `2.78061657` | `0.0228491436` | `0.0228491436` | `2.77296777` |
| `192` | `0` | `0.00482360692` | `2.78061657` | `0.0228491436` | `0.0228491436` | `2.77296777` |
| `192` | `1` | `0.00495281549` | `2.78061657` | `0.0228491436` | `0.0228491436` | `2.77296777` |

**Table 11 (Package 496 — Self-Generated Echo Compression Gain at Full Return (`end = 1`, `n = 192`)).**
*For both initial outgoing definitions ($`\gamma = 0, 1`$), the normalized gain `ratio` converges to `1` (`0.998939182` and `0.998946287` at $`R = 1280`$) driven by `compression -> 1`, while single-sign lower bound `phaseMin` exceeds `0.989` at $`R = 1280`$. Audit ceilings across both `n = 112, 192` grids: `grid` $`\le 1.292 \times 10^{-9}`$, `decomp` $`\le 1.126 \times 10^{-9}`$, `phaseMin` $`\le 2.479 \times 10^{-13}`$.*

| $`\gamma`$ | $`R`$ | `base` | `ratio` | `delay` | `compression` | `rest` | `interference` | `phaseMin` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `20` | `0.861275739` | `0.985233955` | `-0.112315812` | `1.03190871` | `0.0656410522` | `-0.664462261` | `0.320771695` |
| `0` | `80` | `0.964472657` | `0.986297328` | `-0.0348692005` | `1.00669263` | `0.014473901` | `-0.155228447` | `0.831068881` |
| `0` | `320` | `0.991046794` | `0.995922632` | `-0.0092167836` | `1.00159596` | `0.00354345551` | `-0.0378797149` | `0.958042917` |
| `0` | `1280` | `0.997756988` | `0.998939182` | `-0.00233674936` | `1.0003942` | `0.000881728356` | `-0.00941070853` | `0.989528473` |
| `1` | `20` | `0.859739536` | `0.983505905` | `-0.109385728` | `1.0290047` | `0.0638869334` | `-0.646648565` | `0.33685734` |
| `1` | `80` | `0.964096555` | `0.986279932` | `-0.0339595361` | `1.00614515` | `0.0140943161` | `-0.151172768` | `0.835107164` |
| `1` | `320` | `0.990954317` | `0.995944451` | `-0.00897633703` | `1.00146989` | `0.00345089753` | `-0.0368914223` | `0.959053029` |
| `1` | `1280` | `0.997733981` | `0.998946287` | `-0.00227578847` | `1.00036336` | `0.000858718739` | `-0.00916520147` | `0.989781085` |

**Table 12 (Package 496 — Premature (`end = 0.5`) vs. Full (`end = 1`) Return Sign Reversal and Dual-Evaluation Error Controls (`n = 192`)).**
*Stopping measurement halfway through the return (`end = 0.5`) reverses the interaction gain to $`-O(R)`$ in $`R^{-11}`$ units (`-48.8757` to `-3356.235` at $`\gamma = 0`$) because boundary delay dominates before tail compression finishes. Audit ceilings across all `32` rows (`n = 112, 192`): `sourceError` $`\le 3.381 \times 10^{-16}`$, `Kerror` $`\le 4.789 \times 10^{-16}`$, `fluxError` $`\le 1.126 \times 10^{-9}`$.*

| $`\gamma`$ | $`R`$ | `end` | `ratio` | `fluxError` | `Kerror` | `sourceError` |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `20` | `0.5` | `-48.8756995` | `3.42688588e-12` | `2.55909052e-17` | `2.47981206e-16` |
| `0` | `20` | `1` | `0.985233955` | `1.49668413e-11` | `2.84499409e-16` | `2.6775664e-16` |
| `0` | `80` | `0.5` | `-206.367342` | `1.36593623e-11` | `0` | `1.704106e-16` |
| `0` | `80` | `1` | `0.986297328` | `6.75804931e-11` | `1.2173545e-16` | `1.55632387e-16` |
| `0` | `320` | `0.5` | `-836.331131` | `5.49265364e-11` | `1.39336967e-17` | `1.61395888e-16` |
| `0` | `320` | `1` | `0.995922632` | `2.79303997e-10` | `3.56675324e-17` | `1.69754019e-16` |
| `0` | `1280` | `0.5` | `-3356.23498` | `2.17393449e-10` | `2.79793384e-17` | `1.77206749e-16` |
| `0` | `1280` | `1` | `0.998939182` | `1.1255933e-09` | `4.81118942e-18` | `1.45420553e-16` |
| `1` | `20` | `0.5` | `-47.5984794` | `1.08512274e-12` | `2.08492448e-16` | `2.48754014e-16` |
| `1` | `20` | `1` | `0.983505905` | `6.73069373e-12` | `4.78832367e-16` | `3.12355709e-16` |
| `1` | `80` | `0.5` | `-200.97306` | `4.52818785e-12` | `1.97616204e-16` | `1.62516145e-16` |
| `1` | `80` | `1` | `0.986279932` | `3.05685674e-11` | `1.96405307e-16` | `2.56012412e-16` |
| `1` | `320` | `0.5` | `-814.500561` | `1.84881452e-11` | `1.50508324e-16` | `3.13305349e-16` |
| `1` | `320` | `1` | `0.995944451` | `1.26590198e-10` | `5.32984043e-17` | `2.41281205e-16` |
| `1` | `1280` | `0.5` | `-3268.66495` | `7.20756118e-11` | `2.01442346e-16` | `2.26619514e-16` |
| `1` | `1280` | `1` | `0.998946287` | `5.10638597e-10` | `3.73737067e-18` | `1.33604227e-16` |

**Table 13 (Package 496 — All-Amplitude Two-Tangent Radial Turnaround Speed Ceiling at $`\theta(0) = 0`$ (`SPEED.md`)).**
*Exact closed-form turnaround speed ceiling of Theorem 4.2 verified against 512-panel Simpson quadrature: by half the initial inner radius ($`z = 0.5`$), strictly less than `24.35%` (`0.243480299`) of total energy can enter the initially empty core for compactly supported smooth radial $`S^2`$ data with $`N_t = -N_r`$. Audit ceiling: `speed_quad` $`\le 2.613 \times 10^{-13}`$.*

| $`z = t/R_0`$ | Exact ceiling `upper` | 512-panel `simpson` |
|---:|---:|---:|
| `0.05` | `0.00173064167` | `0.00173064167` |
| `0.1` | `0.00719050645` | `0.00719050645` |
| `0.25` | `0.0504281166` | `0.0504281166` |
| `0.5` | `0.243480299` | `0.243480299` |

**Table 14 (Package 496 — Non-Radial Dipole (`D`) and Quadrupole (`Q`) Angular Energy Gain and Axis-Turn Moments (`n = 192`)).**
*Demonstrates a 7-fold gain ratio between parallel (`z = 1`, `1/9`) and orthogonal (`z = 0`, `1/63`) dipoles, and decouples energy gain from axis rotation for dipole–quadrupole encounters: energy reaches its minimum at $`z = 1/6`$ (`0.0194805195`), whereas the axis-turn coefficient flips sign at $`z = 2/9`$ (`-0.000372960373` at $`z = 1/5`$ to `+0.00582750583` at $`z = 1/2`$). Audit ceiling: `angular` $`\le 7.495 \times 10^{-16}`$.*

| $`z = (p\cdot q)^2`$ | Shape | `energy` | `turn` |
|---:|---|---:|---:|
| `0` | `D` | `0.0158730159` | `0` |
| `0` | `Q` | `0.0216450216` | `-3.00926554e-36` |
| `0.111111111` | `D` | `0.0264550265` | `0.00634888243` |
| `0.111111111` | `Q` | `0.0197210197` | `-0.00146512672` |
| `0.166666667` | `D` | `0.0317460317` | `0.00752884841` |
| `0.166666667` | `Q` | `0.0194805195` | `-0.000868713278` |
| `0.2` | `D` | `0.0349206349` | `0.00808080808` |
| `0.2` | `Q` | `0.0195670996` | `-0.000372960373` |
| `0.222222222` | `D` | `0.037037037` | `0.00839878201` |
| `0.222222222` | `Q` | `0.0197210197` | `2.16840434e-19` |
| `0.5` | `D` | `0.0634920635` | `0.0101010101` |
| `0.5` | `Q` | `0.0281385281` | `0.00582750583` |
| `1` | `D` | `0.111111111` | `0` |
| `1` | `Q` | `0.0735930736` | `0` |

---

<a id="p497"></a>
## 5. Package 497: Consecutive-Crossing Lateral Flux and Signed Delayed Feedback

### 5.1 Tier I — Seventh-Order Triple-Interaction Law and Phase-Averaging-Free Realization (`CHAIN.md`, `READ.md`, `SIGN.md`, `ONE.md`)

Launch three non-overlapping compactly supported outgoing linear waves $`\epsilon(A w_a + B w_b + C w_c)`$ on $`x = t - r + R \in (-1, 0), (2, 3), (5, 6)`$ along spatial axes $`p, q, d`$ ($`P = n\cdot p, Q_0 = n\cdot q, U = n\cdot d`$), with double-lobed outer profile $`h_a`$ ensuring compact $`F`$ ($`F' = H_f, I = \int F'^2 > 0`$) and $`\beta(n) = W_b Q_0^2`$, $`\gamma(n) = W_c U^2`$ (or $`W_c U^4`$ for the quadrupole probe `c` in `ONE.md`). Measure the energy $`\mathcal{E}`$ inside the initially empty core $`r \le R - 7`$ at $`t = 9`$ (ending at $`y = 2`$). Here $`y=t+r-R`$. Work at fixed sufficiently large $`R`$ with sufficiently small $`\epsilon`$ and fixed nonzero amplitudes. Write $`E_{ab}`$ for the reading with only `a` and `b` present and similarly for the other subsets, with the indicated sign averaging when used. Put $`D_c(B)=E_{abc}-E_{ab}-E_{bc}+E_b`$, $`L(B)=E_{ab}-E_b`$ and $`\eta_b=\epsilon^2 B^2 W_b/R^3`$.

**Theorem 5.1 (Fifth-Order Lateral Flux, Exact Seventh-Order Triple-Interaction Coefficient, and Signed Delayed Feedback; `CHAIN.md`, `READ.md`, `SIGN.md`, `ONE.md`).**
1. *Lateral flux induced by the first crossing:* Across the free gap $`x = 4`$ between crossings `b` and `c`, the first crossing adds $`\epsilon^2 B^2 K_b`$ with $`K_b = -\beta R^{-2} H' + \beta R^{-3}(y - \bar x_b) H' + O(R^{-4})`$ to the cubic echo $`H = F(y)P^3 + O(R^{-1})`$, inducing a non-vanishing integrated lateral flux $`J(H) = -\int_0^2 H_y \nabla H\,dy`$:
```math
\mathrm{d}J[H](K_b) = R^{-2} I P^6 \nabla\beta + O(R^{-3}).
```
2. *Exact three-effect decomposition of the triple-interaction energy:* Isolating the genuine triple interaction $`\mathcal{T} = D_c(B) - D_c(0)`$ (via sign averaging over $`A, B, C`$ in `SIGN.md`, or WITHOUT any sign averaging by choosing orthonormal $`p, q, l`$ and the parity-symmetric quadrupole probe $`w_c = (d\cdot\nabla)^2(h_{-2}(x)/r)`$ with $`d \in \{q, l\}`$ in `ONE.md`) yields $`\mathcal{T} = \epsilon^{10} A^6 B^2 C^2 R^{-8} \mathrm{d}\mathcal{G}_c[H](K_b) + O_R(\epsilon^{12})`$. Evaluating the exact volume contraction $`-\frac{1}{4}\langle\int_5^6\int_0^2 r^2\partial_t L^{\mu\nu} Z_\mu Z_\nu\,dy\,dx\rangle`$ with rigorous $`O(R^{-7})`$ boundary control on $`y = 2`$ gives
```math
\mathcal{T} = \epsilon^{10} A^6 B^2 C^2 R^{-14} I \left[\frac{1}{2}\bigl\langle P^6(\nabla\beta\cdot\nabla\gamma - \beta\gamma)\bigr\rangle + O(R^{-1})\right] + O_R(\epsilon^{12}),
```
which, after dividing the angular factor by $`W_b W_c`$, decomposes into compression ($`+T = +\langle P^6 \beta\gamma\rangle/(W_b W_c)`$), outward radial shift of the meeting locus ($`-3T/2`$), and lateral-flux steering ($`+V = +\langle P^6 \nabla\beta\cdot\nabla\gamma\rangle/(2W_b W_c)`$), with combined angular coefficient $`K = V - T/2`$. Here $`m_b=\langle P^6\beta\rangle/W_b`$, $`m_c=\langle P^6\gamma\rangle/W_c`$ and the normalized slope below is $`K/m_c-7m_b`$.
3. *Exact rational sign reversal and magnitude hierarchy:* Without free angular evolution on strip `c`, $`K_{\mathrm{bare}} = -T/2 < 0`$ in EVERY geometry. With full lateral flux:
   - *Two dipoles at $`45^\circ`$ to $`p`$ (`SIGN.md`, $`q=(p+l)/\sqrt2,\ l\perp p,\ |l|=1,\ m_b = m_c = 4/63`$):* aligned $`d = q`$ yields $`T = 54/1386, V = 68/1386, K = +41/1386`$ (`relative = +41/88`, `normalized = +17/792`), whereas reflected $`d = (p-l)/\sqrt{2}`$ yields $`T = 26/1386, V = -52/1386, K = -65/1386`$ (`relative = -65/88`, `normalized = -937/792`).
   - *Quadrupole probe without phase averaging (`ONE.md`, $`m_b = 1/63, m_c = 1/231`$):* parallel $`d = q`$ yields $`K/m_c = +59/26`$ (`normalized = +505/234`), whereas orthogonal $`d = l`$ yields $`K/m_c = -9/26`$ (`normalized = -107/234`), reversing the sign of $`[D_c(\lambda B) - D_c(B)]/D_c(0)`$ (`+0.0657692308 eta_b` at $`\lambda = 0.9`$, `-0.0726923077 eta_b` at $`\lambda = 1.1`$) while the global principal axes remain fixed by symmetry.
   - *Weak-regime hierarchy caveat:* Because $`[D_c(\lambda B) - D_c(B)]/[L(\lambda B) - L(B)] = \eta_c[K/m_b + o(1)]`$ ($`\eta_c = \epsilon^2 C^2 W_c/R^3 \ll 1`$), the combined branch return $`L(B) + D_c(B)`$ still increases with $`B`$, and wave `c` is pre-installed on the initial slice rather than self-generated.

### 5.2 Tier II — Verified Dual-Method Volume Contraction Controls (Tables 15–16)

*Preserved diagnostic record (`packet_497/TEST.md`, `REJECTED.md`):* An extraneous $`H`$ term in an early draft of the fifth-order crossing perturbation $`K_b`$ (Theorem 5.1) was eliminated via the Package `496` primitive $`-M H'`$ before freezing. On the inner core at $`t = 9, y = 0`$, $`x`$ reaches `18` (2 source-free units beyond $`x = 16`$), where the free spherical-wave equation $`H_{xy} = \Delta_\Omega H/(4r^2)`$ continues cleanly.

**Table 15 (Package 497 — Consecutive-Crossing Volume Contraction, Lateral Flux, and Bare-Control Comparison Across Both Grids).**
*Cases `+/-1` are aligned/reflected dipole triples (`SIGN.md`), `0` is all-collinear along $`p`$, and `+/-2` are phase-averaging-free quadrupole-probe triples (`ONE.md`). Removing free angular evolution on strip `c` (`bare = -cross/2`) leaves EVERY geometry negative; lateral flux (`turn`) flips aligned cases (`+1, +2`) positive (`41/1386`, `59/6006`) and reinforces the negative sign in orthogonal/reflected cases (`-1, -2`: `-65/1386`, `-9/6006`). Audit ceilings (`packet_497/raw/data.json`): `maxError` $`\le 1.274 \times 10^{-12}`$, `grid` $`\le 1.506 \times 10^{-13}`$, `contraction` $`\le 1.412 \times 10^{-13}`$, `zero_coeff` $`\le 3.034 \times 10^{-16}`$, `one_coeff` $`\le 4.169 \times 10^{-15}`$, `turn_id` $`\le 8.909 \times 10^{-14}`$.*

| `case` | $`n`$ | $`k`$ | `zero` | `one` | `cross` | `turn` | `angular` | `full` | `bare` | `relative` | `normalized` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `24` | `8` | `2.50812923e-17` | `-4.64809138e-16` | `0.038961039` | `0.0490620491` | `0.0295815296` | `0.0295815296` | `-0.0194805195` | `0.465909091` | `0.0214646465` |
| `-1` | `24` | `8` | `1.84096118e-17` | `1.49686297e-16` | `0.0187590188` | `-0.0375180375` | `-0.0468975469` | `-0.0468975469` | `-0.00937950938` | `-0.738636364` | `-1.18308081` |
| `0` | `24` | `8` | `3.03362628e-16` | `1.43584873e-15` | `0.0909090909` | `0.0404040404` | `-0.00505050505` | `-0.00505050505` | `-0.0454545455` | `-0.0454545455` | `-0.823232323` |
| `2` | `24` | `8` | `-2.47941335e-18` | `-4.02704341e-17` | `0.00166500167` | `0.0106560107` | `0.00982350982` | `0.00982350982` | `-0.000832500833` | `2.26923077` | `2.15811966` |
| `-2` | `24` | `8` | `-8.6460322e-19` | `2.68012982e-18` | `0.000333000333` | `-0.00133200133` | `-0.0014985015` | `-0.0014985015` | `-0.000166500167` | `-0.346153846` | `-0.457264957` |
| `1` | `30` | `10` | `1.91372126e-17` | `2.70865162e-16` | `0.038961039` | `0.0490620491` | `0.0295815296` | `0.0295815296` | `-0.0194805195` | `0.465909091` | `0.0214646465` |
| `-1` | `30` | `10` | `1.03046529e-17` | `-2.94418655e-17` | `0.0187590188` | `-0.0375180375` | `-0.0468975469` | `-0.0468975469` | `-0.00937950938` | `-0.738636364` | `-1.18308081` |
| `0` | `30` | `10` | `-2.79697722e-16` | `-4.16896815e-15` | `0.0909090909` | `0.0404040404` | `-0.00505050505` | `-0.00505050505` | `-0.0454545455` | `-0.0454545455` | `-0.823232323` |
| `2` | `30` | `10` | `-7.06604771e-18` | `-4.09830767e-17` | `0.00166500167` | `0.0106560107` | `0.00982350982` | `0.00982350982` | `-0.000832500833` | `2.26923077` | `2.15811966` |
| `-2` | `30` | `10` | `1.10406996e-18` | `-9.8924668e-18` | `0.000333000333` | `-0.00133200133` | `-0.0014985015` | `-0.0014985015` | `-0.000166500167` | `-0.346153846` | `-0.457264957` |

**Table 16 (Package 497 — Leading Delayed-Feedback Increment on Crossing `c` in Units of $`\eta_b`$ Under $`\lambda = 0.9, 1.1`$).**
*In reflected dipole (`case = -1`) and orthogonal quadrupole (`case = -2`, zero phase averaging) configurations, weakening launch `b` to `90%` increases the delayed gain of crossing `c` (`+0.140340909 eta_b` and `+0.0657692308 eta_b`), while strengthening `b` to `110%` decreases it (`-0.155113636 eta_b` and `-0.0726923077 eta_b`); aligned configurations (`+1, +2`) exhibit the exact opposite sign.*

| `case` | Amplitude $`\lambda`$ | Energy shift (`energy`) | Normalized fraction (`fraction`) |
|---:|---:|---:|---:|
| `1` | `0.9` | `-0.0885227273` | `-0.00407828283` |
| `1` | `1.1` | `0.0978409091` | `0.00450757576` |
| `-1` | `0.9` | `0.140340909` | `0.224785354` |
| `-1` | `1.1` | `-0.155113636` | `-0.24844697` |
| `2` | `0.9` | `-0.431153846` | `-0.410042735` |
| `2` | `1.1` | `0.476538462` | `0.453205128` |
| `-2` | `0.9` | `0.0657692308` | `0.0868803419` |
| `-2` | `1.1` | `-0.0726923077` | `-0.096025641` |

---

<a id="p498"></a>
## 6. Package 498: Self-Generated Focus Re-Emission, Autonomous Orthogonal Axis Switching, and Sixth-Power Secondary Exchange

### 6.1 Tier I — Central-Focus Pass, Orthogonal Axis Switching, and Self-Generated Secondary Exchange (`CENTER.md`, `TURN.md`, `MEET.md`)

Launch a single compactly supported outgoing linear wave $`w = f(s)h(n)/r + O(r^{-2})`$ ($`s=r-t-R,\ 0 < s < 1`$, $`h`$ a spherical polynomial of degree $`\le L`$) with $`3L + 2`$ equally spaced non-overlapping translates of one nonzero smooth bump whose moments of degrees $`0`$, …, $`L-1`$ already vanish (e.g. a sufficiently high odd derivative of an even bump), weighted by $`a_j = \sqrt[3]{(-1)^j \binom{3L+1}{j}}`$ so that the first $`L`$ moments of $`f`$ and all moments of $`H(y) = \frac{1}{4}\int_{-\infty}^y (-f^2 f'' - 4f f'^2)\,ds`$ of degree $`0 \dots 3L`$ vanish identically (preserving $`I_f = \int H^2 > 0`$). Take the exact outgoing harmonic completion with compact profile primitives and scale its initial data by $`\epsilon B`$. Expand in $`\epsilon`$ at fixed $`R`$ and denote the coefficient of $`(\epsilon B)^3`$ by $`z`$.

**Theorem 6.1 (Smooth Focus Re-Emission and Autonomous Orthogonal Principal-Axis Switching; `CENTER.md`, `TURN.md`).**
1. *Focus pass and antipodal reflection:* At fixed $`(\tau, \mathbf{x})`$ ($`\tau = t - R`$), the cubic field satisfies the smooth central limit
```math
R^4 z(R + \tau, \mathbf{x}) \longrightarrow Z_h(\tau, \mathbf{x}) = 2\bigl\langle h(m)^3 H(\tau + m\cdot\mathbf{x})\bigr\rangle_m.
```
After taking this central limit, at large read radius $`r > 1`$ (first fix the read radius, then choose $`R`$ sufficiently large for the finite experiment), moment cancellation eliminates the interior tail, leaving (with primitive $`F' = H, F(-\infty) = 0`$) two sharp spherical strips $`r Z_h = h(n)^3 F(\tau + r) + O(r^{-1})`$ (incoming, $`0 < \tau + r < 1`$) and $`r Z_h = -h(-n)^3 F(\tau - r) + O(r^{-1})`$ (outgoing, $`0 < \tau - r < 1`$), with leading angular energy densities $`\epsilon^6 B^6 R^{-8} I_f h(n)^6`$ and $`\epsilon^6 B^6 R^{-8} I_f h(-n)^6`$ respectively. Because antipodal reflection preserves every second-moment tensor, a pure axisymmetric dipole cannot switch principal axis.
2. *Autonomous $`90^\circ`$ principal-axis switch ($`p \to q`$) and focus-induced sensitivity flip:* For orthonormal $`(p, q, l)`$ and $`L = 5`$, set
```math
v = \sqrt{693}\, P Q_0^3 L_0, \qquad h = 1 + \sigma v + \sigma^2(2 P^2 - k Q_0^2), \qquad 0 < k < \frac{49}{13}.
```
Exact $`\pi`$ rotation symmetries around all three axes keep total linear momentum, angular momentum, and off-diagonal second moments strictly zero. Writing $`D_{ab}(b_0) = \langle[(n\cdot a)^2 - (n\cdot b)^2] b_0\rangle`$, cubic nonlinearity weights $`v^2`$ by `15` vs. `1` relative to $`2P^2 - k Q_0^2`$ (`6` vs. `2`), giving at $`k = 15/13`$
```math
D_{pl}(h^2) = \frac{8}{15}\sigma^2 + O(\sigma^4), \quad D_{ql}(h^2) = O(\sigma^4), \qquad D_{qp}(h(-n)^6) = \frac{136}{65}\sigma^2 + O(\sigma^4) > 0,
```
switching the dominant energy-moment axis for fixed admissible $`k`$, sufficiently small fixed nonzero $`\sigma`$, large read radius, then large $`R`$ and sufficiently small $`\epsilon`$, from the original launch ($`h^2`$) along $`p`$ to the outgoing echo ($`h(-n)^6`$) along the orthogonal $`q`$ (and tuning $`k`$ continuously near $`15/13`$ equates the initial $`q`$ and $`l`$ second moments so that a twin rotated by $`\pi/2`$ shares the EXACT same initial second-moment tensor yet emits along $`l`$ instead of $`q`$). Simultaneously, antipodal reflection reverses the Package `497` angular gradient sensitivity $`\mathcal{V} = \frac{1}{2}\langle\nabla_\Omega(h^2)\cdot\nabla_\Omega(h(-n)^6)\rangle = -\frac{504}{5}\sigma^2 + O(\sigma^4) < 0`$ from its positive pre-focus value without rotating the symmetry frame.

**Theorem 6.2 (Positive Sixth-Power Secondary Exchange Without a Prepared Third Launch; `MEET.md`).**
Keep only two outgoing shells on $`t = 0`$: inner shell `b` (radius $`R`$, profile $`f, h`$, amplitude $`\epsilon B`$) and spherical outer shell `a` (radius $`R + 2d`$, profile $`g`$, amplitude $`\epsilon A`$). Comparing the nonlinear core energy at $`t_+ = R + d + 3`$ inside $`r < d`$ against the free linear evolution of the actual field at $`t_- = R + d - 3`$ ($`M(A, B) = [\mathcal{E}_{r<d}(u) - \mathcal{E}_{r<d}(u_{\mathrm{lin}})]_{t_+}`$, $`\mathcal{D}_2 = \frac{1}{2}[M(A,B)+M(A,-B)] - M(A,0) - M(0,B)`$) yields, in the sequential limit $`\epsilon \to 0`$, then $`R \to \infty`$, then $`d \to \infty`$,
```math
\lim_{R\to\infty}\lim_{\epsilon\to 0} \frac{R^{16}\mathcal{D}_2}{\epsilon^{12} A^6 B^6} = \mathcal{G}(d) = d^{-3} I_f I_g \langle h(-n)^6\rangle + O(d^{-4}) > 0.
```
Even without sign averaging over $`\pm B`$, in the scaled limit on the left of the preceding formula the term odd in $`B`$ is $`O(d^{-4})`$ by self-adjointness and $`Q(Z_a) = O(d^{-5})`$. Crucially, because `b` supplies its own post-focus re-emission, $`\mathcal{D}_2 \sim \epsilon^{12} A^6 B^6 R^{-16}d^{-3}I_f I_g\langle h(-n)^6\rangle`$ is strictly increasing to leading order for positive $`A,B`$ and nonzero profiles with nonzero $`h`$, breaking direct transfer of the Package `497` negative-slope mechanism.

### 6.2 Tier II — Verified Spherical-Algebra, Focus-Pass, and Secondary-Meeting Controls (Tables 17–20)

*Preserved diagnostic record (`packet_498/TEST.md`, `REJECTED.md`):* In the high-derivative `mixed` harmonic test (`F` proportional to the 15th derivative of $`(1-v^2)^{20}`$), the control odd in $`B`$ fell to roundoff (`<= 3.133e-14`), so an asymmetric `sphere` profile ($`(1-v^2)^5(1+v)`$) was retained explicitly to confirm $`O(d^{-2})`$ relative decay (`0.0008776 -> 3.4335e-6`).

**Table 17 (Package 498 — Leading Self-Generated Secondary-Exchange Scaling with First-Wave Amplitude (`MEET.md`)).**
*Because launch `b` now generates its own post-focus outgoing wave (without a pre-installed third wave `c`), the leading secondary exchange scales as $`\lambda^6`$ (`0.531441` at `90%`, `1.771561` at `110%`), strictly increasing with $`\lambda`$ for every nonzero angular profile $`h`$.*

| Amplitude $`\lambda`$ | Launch expense $`\lambda^2`$ | Secondary exchange $`\lambda^6`$ |
|---:|---:|---:|
| `0.9` | `0.81` | `0.531441` |
| `1` | `1` | `1` |
| `1.1` | `1.21` | `1.771561` |

**Table 18 (Package 498 — Autonomous Orthogonal Principal-Axis Switching ($`p \to q`$) and Pre-/Post-Focus Gradient Sensitivity (`axes`)).**
*Across all three amplitudes $`\sigma \in \{0.02, 0.05, 0.1\}`$ and both grids (`n = 24, 30`), initial dominance lies strictly on $`p`$ (`pl > ql > 0`), post-focus re-emission switches dominant axis strictly to orthogonal $`q`$ (`qp > 0`), and the angular gradient product reverses from positive before focus (`before > 0`) to negative after focus (`turn < 0`). Audit ceilings (`packet_498/raw/data.json`): `angles` $`\le 1.780 \times 10^{-15}`$, `parseval` $`\le 6.662 \times 10^{-16}`$.*

| Grid $`n`$ | $`\sigma`$ | `pl` | `ql` | `qp` | `turn` | `before` | `mass` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `24` | `0.02` | `0.00021339241` | `1.02789518e-08` | `0.0008371228` | `-0.0403913803` | `0.0405781511` | `1.00668505` |
| `24` | `0.05` | `0.00133564103` | `4.01521555e-07` | `0.00523833198` | `-0.254766834` | `0.26212198` | `1.04204878` |
| `24` | `0.1` | `0.00537025641` | `6.42434489e-06` | `0.0210303049` | `-1.05105011` | `1.17212361` | `1.17203324` |
| `30` | `0.02` | `0.00021339241` | `1.02789519e-08` | `0.0008371228` | `-0.0403913803` | `0.0405781511` | `1.00668505` |
| `30` | `0.05` | `0.00133564103` | `4.01521555e-07` | `0.00523833198` | `-0.254766834` | `0.26212198` | `1.04204878` |
| `30` | `0.1` | `0.00537025641` | `6.42434489e-06` | `0.0210303049` | `-1.05105011` | `1.17212361` | `1.17203324` |

**Table 19 (Package 498 — Central-Focus Pass Convergence Across $`R = 200, 2000, 20000`$ at $`r = 6`$ (`radial`)).**
*Confirms clean $`O(R^{-1})`$ convergence of both incoming (`inError`, `0.0080789 -> 8.1304e-5`) and post-focus outgoing (`outError`, `0.012199 -> 1.3097e-4`) radial profiles to $`H`$ and $`-H`$. Audit ceiling: `radial_grid` $`\le 1.681 \times 10^{-9}`$.*

| Grid $`n`$ | $`R`$ | `inError` | `outError` |
|---:|---:|---:|---:|
| `24` | `200` | `0.0080789261` | `0.01219929` |
| `24` | `2000` | `0.000812564444` | `0.00130077305` |
| `24` | `20000` | `8.13035263e-05` | `0.000130974723` |
| `30` | `200` | `0.00807892442` | `0.0121992885` |
| `30` | `2000` | `0.00081256427` | `0.00130077289` |
| `30` | `20000` | `8.13035089e-05` | `0.000130974707` |

**Table 20 (Package 498 — Self-Generated Secondary Encounter Transfer (`direct, stress, odd`) Across $`d = 8, 32, 128`$ (`meeting`)).**
*Normalized by the asymptotic transfer law of Theorem 6.2, both the high-multipole (`mixed`, harmonics up to `15`) and asymmetric spherical (`sphere`) encounters converge to `1` at rate $`O(d^{-2})`$, while the non-phase-averaged correction odd in $`B`$ (`odd`) decays as $`O(d^{-2})`$ (`0.0008776 -> 3.4335e-6` in `sphere`, roundoff in `mixed`). Audit ceilings: `meeting_grid` $`\le 3.969 \times 10^{-12}`$, `source_diff` $`\le 6.000 \times 10^{-13}`$, `mixed_odd` $`\le 3.133 \times 10^{-14}`$.*

| Grid $`n`$ | $`d`$ | Shape | `direct` | `stress` | `odd` |
|---:|---:|---|---:|---:|---:|
| `40` | `8` | `mixed` | `1.00115738` | `1.00115738` | `-4.74595995e-16` |
| `40` | `8` | `sphere` | `1.00029068` | `1.00029068` | `0.000877603354` |
| `40` | `32` | `mixed` | `1.00007225` | `1.00007225` | `-8.69252556e-15` |
| `40` | `32` | `sphere` | `1.00001815` | `1.00001815` | `5.49080785e-05` |
| `40` | `128` | `mixed` | `1.00000452` | `1.00000452` | `-1.81828799e-15` |
| `40` | `128` | `sphere` | `1.00000113` | `1.00000113` | `3.433478e-06` |
| `46` | `8` | `mixed` | `1.00115738` | `1.00115738` | `2.44995277e-15` |
| `46` | `8` | `sphere` | `1.00029068` | `1.00029068` | `0.000877603354` |
| `46` | `32` | `mixed` | `1.00007225` | `1.00007225` | `2.60289462e-15` |
| `46` | `32` | `sphere` | `1.00001815` | `1.00001815` | `5.49080785e-05` |
| `46` | `128` | `mixed` | `1.00000452` | `1.00000452` | `-3.13247405e-14` |
| `46` | `128` | `sphere` | `1.00000113` | `1.00000113` | `3.43347801e-06` |

---

<a id="p499"></a>
## 7. Package 499: Large-Slope Characteristic Stretching vs. Strong Two-Tangent Sine-Gordon Reversal

### 7.1 Tier I — Fixed-Slope Large-Radius Stretching and Two-Tangent Sine-Gordon Reversal (`OUT.md`, `FOCUS.md`, `STRONG.md`, `CERT.md`)

**Theorem 7.1 (Large-Slope Characteristic Echo Stretching and $`b^6 I + b^8 J`$ Secondary Scaling; `OUT.md`, `FOCUS.md`).**
Replace weak scaling $`\epsilon B w`$ by fixed-slope large-radius scaling $`w_R = R B w = b f(s) R/r + O(R^{-1})`$ ($`b = B h(n)`$, arbitrary fixed $`B > 0`$, $`R \to \infty`$, initial energy $`O(R^2)`$). On fixed strips use $`x=t-r+R,\ y=t+r-R,\ s=-x`$, $`q=-f^2 f^{\prime\prime}-4f(f^\prime)^2`$, $`W(s)=\int_{-\infty}^s(f^\prime)^2`$, $`W=W(\infty)`$, $`H(s)=\frac14\int_{-\infty}^s q`$. In the expansion $`u = w_R + R^{-2} v + O(R^{-3})`$ the leading correction $`v`$ obeys the characteristic transport PDE $`(\partial_x + b^2 f'(-x)^2 \partial_y) v_y = b^3 q(-x)/4`$, with zero initial correction. Behind the front this gives, labeling the starting point by $`s`$ and putting $`F_y=v_y,\ F(-\infty,n)=0`$,
```math
y = s + b^2 W(s), \qquad v_y(y, n) = b^3 H(s), \qquad \frac{dy}{ds} = 1 + b^2 f'(s)^2,
```
stretching the echo duration from `1` to $`1 + b^2 W`$ and upgrading the echo energy integral to
```math
\mathcal{I}(b) = \int F_y^2\,dy = b^6 I + b^8 J, \qquad I = \int H^2 > 0, \qquad J = \int H^2 f'^2 > 0,
```
whose logarithmic slope in $`|b|>0`$ lies strictly in $`(6, 8)`$. Using four equally spaced disjoint translates of a single smooth odd bump with the first $`L`$ moments zero, weighted $`+,-,-,+`$, preserves zero `0`th and `1`st moments of $`F_y`$ in the stretched coordinate $`y`$ for ALL $`b`$. For an additional outer spherical shell `a` at radius $`R + 2d`$, with the same moment preparation and $`A,B`$ in a compact positive range, energy estimates in $`H^m`$ ($`m \ge 5`$) show that the focal field stays weak ($`R u(R+\tau, \mathbf{x}) \to Z_a + Z_b`$, i.e., $`O_d(R^{-1})`$), and the outer profile acquires the shift $`F_g(y-2d-b^2 W;A)`$. Use the sign-averaged excess of Theorem 6.2 in units of $`4\pi`$, now at $`t_\pm=R+d\pm T`$ with fixed $`T`$ exceeding all widths and delays relative to the two profile origins. Then
```math
\lim_{d\to\infty} d^3 \lim_{R\to\infty} R^4 \mathcal{D} = (A^6 I_g + A^8 J_g)\bigl(B^6 I_f \langle h^6\rangle + B^8 J_f \langle h^8\rangle\bigr),
```
with the limiting coefficient strictly increasing in $`B`$ (gain factor between $`\lambda^6`$ and $`\lambda^8`$ under $`B\mapsto\lambda B,\ \lambda>1`$) for every nonzero profile.

**Theorem 7.2 (Exact Two-Tangent Sine-Gordon Collision Transfer and Certified Amplitude-Response Reversal; `STRONG.md`, `CERT.md`).**
Now remove the great-circle restriction and prepare a strong radial collision of two compactly supported geodesic $`S^2`$ arcs of nonnegative speeds $`f(\xi), g(\eta)`$ ($`\sup fg < 1`$, arc lengths $`S = \int f, T = \int g`$, energies $`X = \int f^2, Y = \int g^2`$) meeting from a common base point at initial tangent angle $`\phi_0`$.
1. *Exact planar sine-Gordon reduction and spherical lift:* In hodograph coordinates $`t - z = \xi + \int g^2, t + z = \eta + \int f^2`$, $`s = \int f, v = \int g`$, the exact $`\mathcal{L}_0`$ PDE $`N_{sv} = -(N_s\cdot N_v) N`$ ($`\lvert N_s\rvert = \lvert N_v\rvert = 1`$) reduces identically to the oriented tangent-angle PDE
```math
\phi_{sv} = -\sin\phi, \qquad \phi(s, 0) = \phi(0, v) = \phi_0,
```
with planar determinant and energy density $`\sqrt{D} = (1 + f^2 g^2 - 2fg\cos\phi)/(1 - f^2 g^2)`$, $`1 + e = (1+f^2)(1+g^2)/(1 - f^2 g^2)`$ (the planar energy is independent of $`\phi`$, whereas the determinant depends on it). Lifting onto a large sphere $`r = R + z`$ makes $`\phi`$ mechanically visible via transverse pressure $`1 - \sqrt{D}`$, yielding exact leading inward transfer
```math
\Delta\mathsf{E}_{\mathrm{in}} = \frac{C}{R} + O(R^{-2}), \qquad C = X Y - \int_0^S\int_0^T \cos\phi(s, v)\,dv\,ds.
```
2. *Exact reversal criterion:* Scaling $`f \mapsto \lambda f`$ with $`\lambda>0,\ \sup\lambda fg<1`$ at fixed incoming arc $`g`$ gives $`\phi(s, v) = \psi(sv)`$ obeying $`(p\psi')' = -\sin\psi, \psi(0) = \phi_0`$. With monotone averages $`a(p) = p^{-1}\int_0^p \cos\psi = \cos\psi - \frac{1}{2} p(\psi')^2`$ and $`b(p) = p^{-1}\int_0^p a(t)\,dt`$ ($`Z = ST, \rho = XY/Z`$),
```math
C(\lambda) = \lambda^2 X Y - \lambda Z b(\lambda Z), \qquad C'(\lambda) = Z\bigl[2\lambda\rho - a(\lambda Z)\bigr],
```
so positive inward transfer with NEGATIVE amplitude derivative ($`C > 0, C' < 0`$) is equivalent to
```math
b(\lambda Z) < \lambda\rho < \frac{a(\lambda Z)}{2}.
```
In particular, reversal is strictly impossible whenever $`\lambda\rho \ge 1/2`$ or on any single great circle ($`\phi_0 \in \{0, \pi\}`$).
3. *Integer-certified reversal window:* At $`Z = 3, S = T = \sqrt{3}, \cos\phi_0 = -3/5, \sin\phi_0 = 4/5, \rho = 3/20`$ (smooth bump profiles with peak $`\sqrt{0.9}`$), pure-integer outward-error arithmetic (`h = 1/5000`, `scale = 10^18`, total radius `< 0.005`) certifies $`a(2.7) > 0.40`$ and $`b(3.3) < 0.05`$, hence uniformly on $`\lambda \in [0.9, 1.1]`$
```math
C'(\lambda) < 3(0.33 - 0.40) = -0.21 < 0, \qquad C(\lambda) > 2.7(0.135 - 0.05) = 0.2295 > 0,
```
with the transfer and derivative signs persisting at sufficiently large finite $`R`$ uniformly in $`\lambda`$.

### 7.2 Tier II — Verified Integer Certificates, 2D Picard Convergence, and Stretching Controls (Tables 21–24)

*Preserved preregistration & diagnostic fix record (`packet_499/PLAN.md`, `CERT.md`, `TEST.md`, `REJECTED.md`):* Exploratory ODE integration was used prior to freezing `STRONG.md` to locate the reversal window (explicitly recorded as example selection, not blind prediction). In a first draft of `bound.py`, signs of the 1st and 3rd mod-4 derivatives of $`(\cos, \sin)`$ were swapped and rejected by verification; after fixing them prior to sealing, all three integer certificates passed cleanly. As stressed in `REJECTED.md`, `STRONG.md` pre-installs both arcs before collision and does NOT follow from `OUT.md`, where the focal field stays $`O_d(R^{-1})`$ and `C` stays $`O(R^{-1})`$ of outgoing expenditure.

**Table 21 (Package 499 — Strong Two-Tangent Sine-Gordon Collision Transfer, Derivative, and Constant-Angle Control (`strong`)).**
*At $`Z = 3, \rho = 3/20, \cos\phi_0 = -3/5`$, increasing outgoing amplitude from `0.9` to `1.1` raises planar collision density `peak` from `8.5525` to `198.452` while STRICTLY REDUCING spherical inward transfer `C` (`109.65% -> 100% -> 89.19%`, `slope < -0.428`), whereas the frozen-circle control `constant` ($`\phi_0 = \pi`$) strictly increases (`3.0645 -> 3.8445`).*

| Amplitude $`\lambda`$ | `peak` | Transfer $`C`$ | `relative` | `slope` | `share` | `constant` |
|---:|---:|---:|---:|---:|---:|---:|
| `0.9` | `8.55248619` | `0.536579159` | `1.0965144` | `-0.428722922` | `0.987512324` | `3.0645` |
| `1` | `18` | `0.48934985` | `1` | `-0.507930121` | `0.729479687` | `3.45` |
| `1.1` | `198.452261` | `0.43646616` | `0.891930712` | `-0.542992214` | `0.537723418` | `3.8445` |

**Table 22 (Package 499 — One-Dimensional ODE vs. Two-Dimensional Rectangle Picard Convergence for $`(a, b)`$ (`strong`)).**
*Independently cross-checks the 1D ODE reduction `(a, b)` against 2D midpoint Picard integration (`96x96` `rect1` and `192x192` `rect2`, clean 4x error reduction) and symmetric finite-difference derivative `difference`. Audit ceilings (`packet_499/raw/data.json`): `cert_diff` $`\le 7.084 \times 10^{-5}`$, `rectangle` $`\le 3.764 \times 10^{-6}`$, `variation` $`\le 1.803 \times 10^{-10}`$.*

| Amplitude $`\lambda`$ | `a` | `b` | `rect1` | `rect2` | `difference` |
|---:|---:|---:|---:|---:|---:|
| `0.9` | `0.412907641` | `-0.0637330217` | `-0.0637232685` | `-0.0637305835` | `-0.428722922` |
| `1` | `0.46931004` | `-0.0131166168` | `-0.0131042625` | `-0.0131135283` | `-0.507930121` |
| `1.1` | `0.510997405` | `0.0327375272` | `0.0327525829` | `0.032741291` | `-0.542992214` |

**Table 23 (Package 499 — Pure-Integer Arithmetic Interval Certificate for $`a(p), b(p)`$ Across $`p = 2.7, 3.0, 3.3`$ (`bound`)).**
*Certified at step $`h = 1/5000`$ (`scale = 10^18`, guaranteed total enclosure radius `0.005` including rounding and 32-term Taylor remainder), proving $`a > 0.40, b < 0.05`$, hence $`C' < -0.21`$ and $`C > 0.2295`$ uniformly on $`\lambda \in [0.9, 1.1]`$.*

| Step `index` | Certified `a` | Certified `b` | Enclosure `radius` |
|---:|---:|---:|---:|
| `13500` | `0.412836802` | `-0.0637825177` | `0.005` |
| `15000` | `0.469247844` | `-0.0131659289` | `0.005` |
| `16500` | `0.51094293` | `0.0326886667` | `0.005` |

**Table 24 (Package 499 — Strong-Launch Characteristic Stretching (`b^6 I + b^8 J`) Across `n = 256, 512, 1024` (`stretch`)).**
*Independent delayed-time bisection quadrature confirms exact $`b^6 I + b^8 J`$ scaling (`slope` rising from `6.7068` at `B = 0.5` to `7.9033` at `B = 3` as window length stretches to `10.2429`). Audit ceilings: `stretch_256` $`\le 1.536 \times 10^{-4}`$, `stretch_512` $`\le 1.457 \times 10^{-5}`$, `stretch_1024` $`\le 1.648 \times 10^{-7}`$.*

| Grid $`n`$ | $`B`$ | `length` | `peak` | `law` | `read` | `error` | `slope` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `256` | `0.5` | `1.25674717` | `1` | `2.58599063e-06` | `2.58599063e-06` | `4.6629367e-15` | `6.7068175` |
| `256` | `1` | `2.0269887` | `4` | `0.000340974449` | `0.000340974449` | `1.99840144e-12` | `7.37231044` |
| `256` | `2` | `5.10795479` | `16` | `0.0667429533` | `0.066742572` | `5.71297731e-06` | `7.79476979` |
| `256` | `3` | `10.2428983` | `36` | `1.61303325` | `1.61278556` | `0.000153554919` | `7.90327228` |
| `512` | `0.5` | `1.25674717` | `1` | `2.58599063e-06` | `2.58599063e-06` | `1.33226763e-15` | `6.7068175` |
| `512` | `1` | `2.0269887` | `4` | `0.000340974449` | `0.000340974449` | `2.33146835e-15` | `7.37231044` |
| `512` | `2` | `5.10795479` | `16` | `0.0667429533` | `0.0667429504` | `4.25202826e-08` | `7.79476979` |
| `512` | `3` | `10.2428983` | `36` | `1.61303325` | `1.61300976` | `1.45604593e-05` | `7.90327228` |
| `1024` | `0.5` | `1.25674717` | `1` | `2.58599063e-06` | `2.58599063e-06` | `2.10942375e-15` | `6.7068175` |
| `1024` | `1` | `2.0269887` | `4` | `0.000340974449` | `0.000340974449` | `3.55271368e-15` | `7.37231044` |
| `1024` | `2` | `5.10795479` | `16` | `0.0667429533` | `0.0667429533` | `1.1071144e-12` | `7.79476979` |
| `1024` | `3` | `10.2428983` | `36` | `1.61303325` | `1.61303352` | `1.64716308e-07` | `7.90327228` |

---

<a id="p500"></a>
## 8. Package 500: Self-Generated Causal Radial Layer Return, Isolated-Zero Half-Turn Phase Flip, and Characteristic-Closure Obstruction

### 8.1 Tier I — Exact Self-Similar Patch, Iso-Mechanical Transverse Tilt, Half-Turn Flip, and Closure Obstruction (`PATCH.md`, `TURN.md`, `PHASE.md`, `FLIP.md`, `LIMIT.md`, `CERT.md`)

On the equatorial circle $`N = (\cos\phi, \sin\phi, 0)`$, prescribe compactly supported radial initial data with nonnegative outward mechanical flux, strictly positive where the cutoff is nonzero ($`D = 1, e = S = 64\chi^2, c_+ = 1`$):

```math
\phi_r(0, r) = 8\chi(r), \qquad \phi_t(0, r) = -8\chi(r),
```

with smooth cutoff $`0 \le \chi \le 1`$ equal to `1` on the plateau $`[0.20, 0.62]`$ and `0` outside $`(0.19, 0.64)`$ (note that $`N_t = -N_r`$ sets mechanical inward flux to zero everywhere, distinct from the linear $`r\phi`$ outgoing condition).

**Theorem 8.1 (Certified Self-Generated Causal Radial Return Exceeding `8.72%` of Initial Energy; `PATCH.md`, `CERT.md`).**
Inside the causal domain of dependence of the plateau, uniqueness forces the exact self-similar patch $`\phi(t, r) = \mathrm{const} + r F(\tau)`$ ($`\tau = t/r`$, $`V = F' = \phi_t`$, $`G = F - \tau V = \phi_r`$), governed by the exact ODE system
```math
V' = \frac{2 G D}{K}, \qquad G' = -\tau V', \qquad (G, V)(0) = (8, -8), \qquad D = 1 + G^2 - V^2, \qquad K = 1 + (G + \tau V)^2 - \tau^2,
```
with $`h=1+e`$ and characteristic speeds $`c_\pm = (S \pm 1)/h`$, backward ray-foot maps $`r_{0,\pm} = r \exp(-L_\pm(\tau))`$ ($`L_\pm' = c_\pm/(1 - \tau c_\pm),\ L_\pm(0)=0`$), and conserved radial flux-label potential $`U = e - \tau S`$ ($`U' = -3S`$, $`a = r(U/64)^{1/3}`$, $`r(\tau, a) = a(64/U)^{1/3}`$). Exact order-13 integer-arithmetic interval integration over `900` steps (`scale = 10^52`) certifies across $`\tau \in [0, 1.8]`$ that:
1. $`G, D, K, e, U > 0`$ everywhere, $`V`$ crosses zero strictly inside $`(0.9, 1.0)`$, and both ray-foot ratios satisfy $`r_{0,\pm}/a \in (0.57, 1.50)`$, keeping the initial domain of dependence of the strip $`a \in [0.36, 0.41]`$ strictly inside the plateau $`[0.20, 0.62]`$;
2. On $`r = 1`$, $`a(1, \tau)`$ falls from $`> 0.41`$ at $`\tau = 0.60`$ to $`< 0.36`$ at $`\tau = 0.80`$, then rises from $`< 0.36`$ at $`\tau = 1.40`$ to $`> 0.41`$ at $`\tau = 1.80`$, proving that the strip exits and returns across $`r = 1`$ carrying exact work $`64(0.41^3 - 0.36^3)/3 \approx 0.474986666667`$ per steradian — at least `73/837 ≈ 8.721625%` of the initial energy, by the upper bound on the latter — while $`S \le -1.127933004 < -1.05`$ on $`[1.4, 1.8]`$ and $`c_+ < -0.21`$ at $`\tau = 1.8`$.

**Theorem 8.2 (Iso-Mechanical Transverse Tilt Generation and Isolated-Zero Half-Turn Phase Flip; `TURN.md`, `PHASE.md`, `FLIP.md`).**
Write $`A_\pm = N_t + c_\pm N_r`$, $`D_\pm = \partial_t + c_\pm\partial_r`$, complex amplitudes in an oriented orthonormal tangent frame $`a_\pm = e_1\cdot A_\pm + i e_2\cdot A_\pm`$, $`u_\pm = \lvert a_\pm\rvert = \sqrt{1 - c_\pm^2}`$, and frame-invariant $`C = \overline{a_+} a_- = A_+\cdot A_- + i\omega`$, where $`\omega = N\cdot(A_+\times A_-)`$.
1. *Iso-mechanical transverse excitation:* Perturbing initial latitude by $`\lambda b(r)`$ ($`b(r) = \delta\psi((r - r_{0,+})/\delta)`$ with smooth compactly supported profile $`\psi \in C_c^\infty(-1, 1)`$ normalized by $`\psi(0) = 0`$ and $`\psi'(0) = 1`$, localized at the plus-ray foot of $`E = (1.5, 1)`$) while adjusting $`\phi_r^\lambda = \sqrt{(8\chi)^2 - \lambda^2 b'^2}/\cos(\lambda b)`$ and preserving $`N_t = -N_r`$ keeps initial $`e, S`$ and all stresses IDENTICAL at $`t = 0`$, yet linear normal-bundle transport yields strictly nonzero
```math
\lim_{\delta\to 0} \partial_\lambda\omega(E)\big|_0 = -\frac{2}{65}(V + c_+ G)_E \exp\!\left[\int_0^{1.5} \frac{c_-}{1 - \tau c_+}\,d\tau\right] \in (-0.052, -0.048),
```
producing an open returning region with both $`S < -1`$ and $`\omega \ne 0`$ (hence strictly altered transverse pressure $`1 - \sqrt{D}`$).
2. *Continuous $`\pm\pi`$ phase flip with vanishing mechanical leverage:* Along the mid-label $`a = 0.385`$, $`(V - G)' = (1+\tau)2GD/K > 0`$ enforces a unique planar zero $`V = G`$ at $`\tau_b \approx 1.79210220517`$ ($`D = 1, c_- = -1, a_- = 0`$). In a separate experiment, centering the iso-mechanical perturbation at the plus-ray foot of $`(\tau_b, a)`$ gives
```math
C(\tau, \lambda) = q(\tau - \tau_b) + i k_\delta \lambda + O_\delta\bigl((\lvert\tau - \tau_b\rvert + \lvert\lambda\rvert)^2\bigr), \qquad q > 0, \quad k_\delta < 0,
```
so the continuous relative-phase change over $`[1.5, 1.8]`$ tends to $`+\pi`$ as $`\lambda \to 0^+`$ and $`-\pi`$ as $`\lambda \to 0^-`$. Yet within $`O_\delta(|\lambda|)`$ of $`\tau_b`$ around the crossing $`\Re C=0`$, $`u_- = O_\delta(\lvert\lambda\rvert)`$, so the total phase-adjustable range $`2 u_+ u_-`$ of $`-r D_- c_+`$ collapses to $`O_\delta(\lvert\lambda\rvert)`$ (and its actual change to $`O_\delta(\lambda^2)`$).

**Theorem 8.3 (Radial Characteristic-Loss Identity, Parallel-Transport Turn Cost, and Smooth-Continuation Closure Obstruction; `PHASE.md`, `LIMIT.md`).**
For arbitrary smooth two-tangent radial $`S^2`$ solutions with $`D>0`$, $`c_+`$ tracked along the incoming characteristic $`r' = c_-`$ obeys identically
```math
-r D_- c_+ = \frac{2(\lvert N_r\rvert^2 - S)}{h^2} = u_+^2 - \Re C = u_+(u_+ - u_-) + B, \qquad B = u_+ u_- - \Re C = 2 u_+ u_- \sin^2\!\left(\frac{\theta}{2}\right) \ge 0,
```
and in a parallel-transported frame ($`\beta = \arg a_+`$), $`r u_+^2 D_- \beta = -c_+ \Im C`$ enforces on any strictly inward-flux interval $`[t_0, t_1]`$ outside the origin
```math
\lvert\beta(t_1) - \beta(t_0)\rvert^2 \le \left[c_+(t_0) - c_+(t_1) - \int \frac{u_+(u_+ - u_-)}{r}\,dt\right] \int \frac{2 c_+^2 u_-}{r u_+^3}\,dt.
```
Even at perfect phase alignment ($`B = 0`$), inward flux $`S < 0`$ strictly drains $`c_+`$. Once $`S < -1`$ at any event $`(t_*, r_*)`$ ($`c_+(t_*, r_*) = -b < 0`$), $`S < -1`$ persists along the incoming ray and forces
```math
r(t) \le r_* - b(t - t_*) - \int_{t_*}^t (t - s)\left(\frac{2\lvert S\rvert}{r h^2} + \frac{\omega^2}{2r}\right)(s)\,ds,
```
which cannot meet a smooth origin ($`c_+ > 0`$) past $`t_* + r_*/b`$. For the Theorem 8.1 data ($`t_* = 1.8, r_* = 1, b > 0.20`$, persisting under small non-planar perturbations), **no global smooth $`D > 0`$ solution exists on the interval `[0, 6.8]`**. Conversely, any globally smooth radial future satisfies $`S > -1`$ everywhere, capping inward transfer across a stationary sphere by $`E_{\mathrm{in}} < 4\pi R^2 T`$ while remaining subject to the Package `424` radial annulus-decay obstruction.

### 8.2 Tier II — Verified Integer Interval Enclosures and Independent Numerical Controls (Tables 25–30)

*Preserved preregistration & post-observation refinement record (`packet_500/PLAN.md`, `ADD.md`, `TEST.md`, `REJECTED.md`):* Exploratory `solve_ivp` runs selected the plateau $`[0.20, 0.62]`$ and labels $`[0.36, 0.41]`$ prior to interval certification; `ADD.md` / `FLIP.md` explicitly record that the zero-crossing of `minusA` between $`\tau = 1.5`$ and $`1.8`$ was noticed from the first certified table and investigated as an unpreregistered post-observation addendum. As stressed in `REJECTED.md`, smoothness of the exterior cutoff transitions up to $`t = 1.8`$ is not claimed globally: any global smooth continuation must coincide on the certified causal patch, and an earlier exterior breakdown already excludes a global smooth oscillator.

**Table 25 (Package 500 — Pure-Integer Order-13 Outward Interval Enclosures Across $`\tau \in [0, 1.8]`$ (`cert.ranges`)).**
*Computed in exact integer arithmetic (`900` steps, order `13`, internal denominator $`10^{52}`$, outwardly rounded to $`10^{-10}`$). Certifies strict positivity of `G, D, K, e, U`, ray-foot containment $`(0.57^3, 1.50^3)`$ (`plus3, minus3`), strong return flux $`S \le -1.127933004`$ on $`[1.4, 1.8]`$, and strictly nonzero transverse tilt `omega1` in `[-0.0514833262, -0.0489870945]` at event $`E`$. Audit ceiling (`packet_500/raw/data.json`): `cert_width` $`\le 1.000 \times 10^{-10}`$.*

| Quantity `name` | Certified `lower` | Certified `upper` |
|---|---:|---:|
| `G` | `1.262805663` | `8` |
| `D` | `0.986375215` | `19.8788480926` |
| `K` | `7.5651747515` | `65` |
| `e` | `1.2585999167` | `64.0002580285` |
| `U` | `1.912404791` | `64.0002580285` |
| `plus3` | `0.2877553004` | `1.0157429951` |
| `minus3` | `0.9941744597` | `2.8061062449` |
| `width` | `0` | `1e-10` |
| `inflow` | `-1.6136117442` | `-1.127933004` |
| `omega1` | `-0.0514833262` | `-0.0489870945` |

**Table 26 (Package 500 — Independent DOP853 Numerical Slice Comparison at $`\tau = 0 \dots 1.8`$ (`points`)).**
*All 8 slices agree with the integer interval enclosures within $`3 \times 10^{-9}`$; shows velocity sign reversal between `0.9` and `1.0`, characteristic closure $`c_+ < 0`$ for $`\tau \ge 1.4`$ (`-0.234444` at `1.8`), and sign change of `minusA` between `1.5` (`-0.247755`) and `1.8` (`+0.00539854`). Audit ceiling: `ray_error` $`\le 7.166 \times 10^{-10}`$.*

| $`\tau`$ | `G` | `V` | `S` | $`c_+`$ | `A` | `minusA` | `U` | `plus` | `minus` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `8` | `-8` | `64` | `1` | `0` | `-0.246153846154` | `64` | `1` | `1` |
| `0.6` | `6.75957707364` | `-5.38915502028` | `8.67124581304` | `0.870161258015` | `0.492767069769` | `-0.723606126354` | `4.91156692683` | `0.423386917538` | `0.475043521913` |
| `0.8` | `4.0747169766` | `-1.53225201826` | `1.59850541495` | `0.576557491951` | `0.817056582175` | `-0.991143306055` | `2.22812767608` | `0.313386031488` | `0.416115878138` |
| `0.9` | `3.11612034872` | `-0.398356720504` | `0.3821456318` | `0.419192449314` | `0.907897400832` | `-0.982285646861` | `1.9532314496` | `0.28752360633` | `0.417054927998` |
| `1` | `2.50873783347` | `0.244175501613` | `-0.227752838301` | `0.28477252983` | `0.95859512113` | `-0.891640541622` | `1.93955640363` | `0.272779087063` | `0.427425718913` |
| `1.4` | `1.54664575524` | `1.08626555317` | `-1.12958920608` | `-0.0568204716119` | `0.998384411941` | `-0.357919000771` | `2.86210300338` | `0.260191336547` | `0.499576161825` |
| `1.5` | `1.44759638901` | `1.15470948055` | `-1.25920061149` | `-0.11115411798` | `0.993803180744` | `-0.247754845574` | `3.22070383007` | `0.262153219423` | `0.51996847277` |
| `1.8` | `1.26280744187` | `1.26818757939` | `-1.61249308509` | `-0.234444318036` | `0.972129549875` | `0.0053985394361` | `4.51501870864` | `0.273030130814` | `0.582121716603` |

**Table 27 (Package 500 — Causal Flux-Label Trajectories Across $`r = 1`$ (`paths`)).**
*The three sampled flux labels $`a \in [0.36, 0.41]`$ exit $`r = 1`$ on $`[0.6205, 0.7048]`$, reach peak radius $`[1.1578, 1.3187]`$, and return across $`r = 1`$ on $`[1.4357, 1.7784]`$ while the initial domain of dependence of the entire strip lies strictly inside the initial plateau $`[0.20, 0.62]`$.*

| Label $`a`$ | Exit `out` | Peak radius `peak` | Peak time `at` | Return `back` |
|---:|---:|---:|---:|---:|
| `0.36` | `0.704717515361` | `1.15787482676` | `1.10588237291` | `1.4357954775` |
| `0.385` | `0.65866551436` | `1.23828280084` | `1.18267975992` | `1.60853440343` |
| `0.41` | `0.620564433964` | `1.31869077492` | `1.25947714693` | `1.77831833777` |

**Table 28 (Package 500 — Dual-Quadrature Exit/Return Flux vs. Exact Analytical Potential (`flux`)).**
*Confirms conservation of the returning strip work, approximately `0.474986666667` per steradian (`73/837 ≈ 8.721625%` of total upper-bound initial energy). Audit ceiling: `flux_err` $`\le 3.333 \times 10^{-12}`$.*

| Exit quadrature `out` | Return quadrature `back` | Exact potential `work` |
|---:|---:|---:|
| `0.47498666667` | `0.474986666667` | `0.474986666667` |

**Table 29 (Package 500 — Pointwise Relative-Phase Loss and Parallel-Transport Rotation Sweep at Event $`E`$ (`phases`)).**
*At fixed local mechanics `(h, S)` of event $`E`$, varying relative phase by quarters spans characteristic loss `loss = direct` from `0.741425` (aligned, `quarter = 0`) to `1.233864` (antiparallel, `quarter = +/-2`), with exact mirror antisymmetry in `area` and `rotation`. Audit ceilings: `phase_direct` $`\le 5.552 \times 10^{-16}`$, `phase_same` $`\le 1.333 \times 10^{-15}`$.*

| `quarter` | `dot` | `area` | `rotation` | `loss` | `direct` | `h` | `S` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `-2` | `-0.246219553577` | `-5.56446766025e-17` | `-6.26250974606e-18` | `1.23386431563` | `1.23386431563` | `2.33190291283` | `-1.25920061149` |
| `-1` | `4.27862139529e-17` | `-0.246219553577` | `-0.0277106894691` | `0.987644762056` | `0.987644762056` | `2.33190291283` | `-1.25920061149` |
| `0` | `0.246219553577` | `-9.66696180378e-18` | `-1.08796467528e-18` | `0.74142520848` | `0.74142520848` | `2.33190291283` | `-1.25920061149` |
| `1` | `-1.70692886536e-17` | `0.246219553577` | `0.0277106894691` | `0.987644762056` | `0.987644762056` | `2.33190291283` | `-1.25920061149` |
| `2` | `-0.246219553577` | `9.66696180378e-18` | `1.08796467528e-18` | `1.23386431563` | `1.23386431563` | `2.33190291283` | `-1.25920061149` |

**Table 30 (Package 500 — Isolated Planar Zero-Crossing Event $`V = G`$ on the Mid-Label Trajectory $`a = 0.385`$ (`flip`)).**
*At $`\tau_b = 1.79210220517`$, $`a_- = 0`$, $`D = 1`$, $`c_- = -1`$, $`q = 0.668570565206 > 0`$, and $`k = -0.0392570044866 < 0`$, certifying continuous $`\pm\pi`$ relative-phase flips under small transverse perturbations $`\lambda \to 0^\pm`$ precisely where mechanical phase leverage vanishes as $`O(\lvert\lambda\rvert)`$. Audit ceiling: `flip_loss_id` $`\le 2.221 \times 10^{-16}`$.*

| $`\tau_b`$ | $`r`$ | $`t`$ | `foot` | $`S`$ | $`c_-`$ | `q` | `k` | `loss` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1.79210220517` | `0.934388717227` | `1.67452008063` | `0.25478541401` | `-1.60342294415` | `-1` | `0.668570565206` | `-0.0392570044866` | `0.946277751309` |

---

<a id="p501"></a>
## 9. Package 501: Reversible Transverse Exchange, Non-Vanishing Large Amplitudes, Incompatible Zeros, and Compact-Support Realization

### 9.1 Tier I — Helical-Meridional Reduction, Symplectic Floquet Exchange, Separate Nonlinear Zeros, and 3+1D Finite-Horizon Realization (`PAIR.md`, `RETURN.md`, `PEAK.md`, `ZERO.md`, `SPACE.md`)

Leaving radial symmetry, consider the exact 3+1D helical-meridional class
```math
N_1 + i N_2 = e^{ikx} \sin f(t, y), \qquad N_3 = \cos f(t, y), \qquad k > 0,
```
with $`p = f_y, v = f_t, A^2 = 1 + k^2\sin^2 f, B = A_f/A, W = 1 + p^2 - v^2 > 0`$, $`D = A^2 W`$. Variation of $`1 - A\sqrt{W}`$ yields the exact 1+1D quasilinear PDE and transverse energy conservation law
```math
(1 + p^2) f_{tt} - 2 v p f_{ty} - (1 - v^2) f_{yy} + B W = 0, \qquad h = 1 + e = \frac{A(1 + p^2)}{\sqrt{W}}, \qquad J = -\frac{A v p}{\sqrt{W}}, \qquad h_t + J_y = 0.
```

**Theorem 9.1 (Non-Vanishing Characteristic Amplitudes, Symplectic Floquet Exchange, Long-Wave Instability, and Incompatible Error Zeros; `PAIR.md`, `RETURN.md`, `PEAK.md`).**
1. *Exact local amplitudes and homogeneous strong baseline:* In the oriented tangent frame $`(\partial_f N, (-\sin kx, \cos kx, 0))`$, the signal-cone extremes projected along $`x`$ carry lateral drift $`b = -pv/(1+p^2)`$, speeds $`c_\pm = \pm\sqrt{W}/(A\sqrt{1+p^2})`$, and conjugate amplitudes $`a_+ = v/(1+p^2) + i k\sin f\,c_+`$, $`a_- = \overline{a_+}`$, $`C = \overline{a_+}^2`$. At an even center ($`p = 0, a_+ = u e^{i\beta}, d = k\sin f/h`$),
```math
\frac{h_t}{h} = v f_{yy}, \qquad \dot\beta = \frac{k\cos f}{h} - \frac{d}{u^2} f_{yy}, \qquad \arg C = -2\beta \pmod{2\pi}.
```
For the homogeneous baseline $`f = F(t)`$ ($`F(0) = 0, \dot F(0) = s \in (0, 1), H = (1-s^2)^{-1/2}, 0 < m = (H^2-1)/k^2 < 1`$), $`\dot F^2 = s^2 - k^2\sin^2 F/H^2`$, period $`T = 2P = \frac{4H}{k} K(m)`$, peak $`F_* = \arcsin\sqrt{m}`$, and BOTH amplitudes stay identically constant $`u_+ = u_- = s`$ while $`\arg C`$ sweeps exactly $`-\pi`$ (`-1/2` turn) from pole to turning point and $`-4\pi`$ per full period $`T`$.
2. *Symplectic Floquet monodromy and incompatible energy/height zeros:* Launching iso-budget modulated data $`f(0,y) = 0, f_t(0,y) = s_\epsilon + \epsilon\cos(ly)`$ ($`\langle(1 - f_t^2)^{-1/2}\rangle_y = H`$, $`s_\epsilon = s + O(\epsilon^2)`$, zero initial flux $`J = 0`$), the first variation $`w`$ solves $`(p_0 w')' + H^{-2}(\lambda + B_f(F))w = 0`$ ($`p_0 = A(F)^{-2}, \lambda = l^2, v_0 = \dot F`$) in state $`(w,p_0 w^\prime)`$ with half-period monodromy matrix $`M(\lambda)`$ satisfying $`\det M = 1, M^{-1} = R M R`$ ($`R = \mathrm{diag}(1,-1)`$), equal diagonal entries $`d(\lambda)`$, and
```math
\partial_\lambda \mathrm{tr}\,M(0) = -\frac{s P_s}{H^2}\int_0^P \left(\frac{v_0}{s}\right)^2 dt < 0,
```
proving exponential linear instability ($`d < -1`$) for all sufficiently long waves ($`l \ll 1`$), while WKB asymptotics $`d = \cos(l L) + O(l^{-1})`$ with $`L=\int_0^P A(F(t))/H\,dt`$ guarantee infinitely many bounded-exchange bands ($`\lvert d\rvert < 1, d = \cos\mu`$). On every bounded band, the normalized linear energy excess after $`n`$ periods $`E_n = \cos(2n\mu)`$ and next turning-point height difference $`R_n = \sin((4n+1)\mu/2)/\sin(\mu/2)`$ obey the exact invariant
```math
E_n^2 + \frac{1 - d}{1 + d}(R_n - E_n)^2 = 1, \qquad \max(\lvert E_n\rvert, \lvert R_n\rvert) \ge \sqrt{\frac{1 + d}{5 - 3d}} > 0,
```
forbidding simultaneous linear zeroing of energy and turning-point height (e.g., $`d = -1/\sqrt{2}`$ gives $`E_1 = 0, R_1 = 1 - \sqrt{2}`$ with `4T` return; $`d = \cos(4\pi/5)`$ gives $`R_1 = 0, E_1 = (\sqrt{5}-1)/4`$ with `5T` return).

**Theorem 9.2 (Nonlinear Continuation of Separate Zeros and Compact-Support 3+1D Finite-Horizon Realization; `ZERO.md`, `SPACE.md`).**
1. *Transversality and separate exact nonlinear zeros:* Letting $`(c(t), b(t))`$ denote the first row of the identity-initialized fundamental matrix $`\Phi(t)`$ ($`\Phi(0) = I`$) of the linearized ODE, inside every open band $`\lvert d\rvert < 1`$ one has $`2\partial_\lambda d = H^{-2}(M_{21}\int_0^P b^2 - M_{12}\int_0^P c^2) \ne 0`$ (since $`M_{12} M_{21} = d^2 - 1 < 0`$). Put $`Y=ly`$ and $`b_*=\Phi_{12}(P/2)\ne 0`$ in the open band. Define $`\mathcal E`$ as the integral of $`h-H`$ over $`-\pi/2<Y<\pi/2`$ at $`T`$ divided by the same integral at zero. Define $`\mathcal R`$ as the difference of the next maxima of $`f`$ after $`T`$ at $`Y=0,\pi`$ respectively, divided by $`2\epsilon b_*`$. By parity in $`\epsilon`$ and Sobolev energy estimates in $`H^{j+1} \times H^j`$ ($`j \ge 4`$), the exact one-period nonlinear observables $`\mathcal{E}(\epsilon, l)`$ and $`\mathcal{R}(\epsilon, l)`$ are smooth and even in $`\epsilon`$, yielding two distinct smooth branches $`l_E(\epsilon) = l_E(0) + O(\epsilon^2)`$ (exact one-period energy equalization with $`\mathcal{R} = 1 - \sqrt{2} + O(\epsilon^2)`$) and $`l_R(\epsilon) = l_R(0) + O(\epsilon^2)`$ (exact one-period height equalization with $`\mathcal{E} = (\sqrt{5}-1)/4 + O(\epsilon^2)`$), while simultaneous equalization is excluded on every compact subset of $`\lvert d\rvert < 1`$ for sufficiently small nonzero $`\epsilon`$.
2. *Compactly supported free-space realization on arbitrary finite horizon:* For any prescribed horizon $`t_f > 0`$, smooth compactly supported 3+1D Cauchy data $`N(0, \mathbf{x}) = e_3`$, $`N_t(0, \mathbf{x}) = \chi(\mathbf{x}/L)(s_\epsilon + \epsilon\cos ly)(\cos kx, \sin kx, 0)`$ ($`0\le\chi\le1,\ \chi \equiv 1`$ on $`B_1`$, $`\chi \equiv 0`$ outside $`B_2`$, finite total energy, zero initial momentum, $`D > 0`$) evolve smoothly on ALL of $`\mathbb{R}^3 \times [0, t_f]`$ for sufficiently large $`L`$ and small $`\epsilon`$, reproducing the exact interior exchange of the spatially periodic solution inside $`B_{L - t}`$ with no spatial walls (without implying eternal localization or autonomous creation of the strong baseline).

### 9.2 Tier II — Verified Floquet Monodromy, Nonlinear Evolution, Separate Zeros, and Two-Exchange Controls (Tables 31–35)

*Preserved follow-up record (`packet_501/TEST.md`, `ZERO.md`, `REJECTED.md`):* Following the preregistered small $`\epsilon`$ (`0.001, 0.002`) verification, `ZERO.md` (`5a0c35fad`) and the larger-amplitude `two-exchange` (`8T` / `10T`) runs at $`\epsilon = 0.02`$ (using the unmodified linear wavenumbers without re-tuning) were added explicitly as follow-up tests. As noted in `REJECTED.md`, half-turn phase rotation with large amplitudes already occurs on the homogeneous baseline of Theorem 9.1, so proving transverse exchange requires both the linearized density–flux balance ($`h = H + \epsilon b\cos(ly), J = \epsilon H l v_0 w\sin(ly), b' = -H\lambda v_0 w`$) and the integrated boundary flux; moreover, single-mode short-horizon growth at $`l = 0.1`$ establishes linear instability, not finite-time blowup.

**Table 31 (Package 501 — Half-Period Floquet Monodromy Matrix $`M`$ for `energy`, `height`, and `long` Modes (`cases`)).**
*For $`k = 2, s = 4/5`$ ($`H = 5/3, m = 4/9, T = 6.03222498496, f_{\max} = 0.729727656227`$), exact trace slope at $`\lambda = 0`$ is `-4.26105410593` (finite difference `-4.26105410593`). Audit ceilings (`packet_501/raw/data.json`): `trace_slope` $`\le 7.268 \times 10^{-12}`$, `det` $`\le 1.621 \times 10^{-14}`$, `symmetry` $`\le 5.333 \times 10^{-12}`$.*

| Mode `name` | $`l`$ | Half-trace $`d`$ | $`b_*`$ | `det` | `symmetry` |
|---|---:|---:|---:|---:|---:|
| `energy` | `1.72650320946` | `-0.707106781187` | `1.33804279422` | `1` | `7.32747196253e-14` |
| `height` | `1.69464169709` | `-0.809016994374` | `1.38852968965` | `1` | `4.18554080284e-14` |
| `long` | `0.1` | `-1.02116302815` | `3.09822329724` | `1` | `5.33262323188e-12` |

**Table 32 (Package 501 — Full Nonlinear Periodic PDE Runs Across $`\epsilon \in \{0.001, 0.002, 0.02\}`$ and $`n = 24, 40`$ (`tests` + `repeat`)).**
*Across the sampled grids of `13` nonlinear runs and `6` zero searches, both characteristic amplitudes have recorded minima (`minAmp >= 0.778552373412`) and the recorded determinant stays positive (`minD >= 0.328896047762`). Audit ceilings (including all `6` zero runs): `flux` $`\le 7.779 \times 10^{-10}`$, `meanWork` $`\le 4.985 \times 10^{-11}`$, `balance_id` $`\le 7.958 \times 10^{-9}`$.*

| Mode `name` | $`\epsilon`$ | Grid $`n`$ | `start` | `minAmp` | `minD` | `meanWorkError` | `fluxError` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `energy` | `0.002` | `24` | `0.00858066094743` | `0.797985840142` | `0.356808698108` | `3.14661630085e-11` | `5.80066827904e-11` |
| `energy` | `0.001` | `24` | `0.00429039045355` | `0.798996464988` | `0.358402170611` | `2.32738273098e-11` | `4.16527940611e-11` |
| `energy` | `0.001` | `40` | `0.00429039045355` | `0.798996464988` | `0.358402170611` | `2.11637374292e-11` | `3.85088246013e-11` |
| `height` | `0.002` | `24` | `0.00874198875813` | `0.79798846026` | `0.356808698108` | `3.06004110939e-11` | `5.77713744898e-11` |
| `height` | `0.001` | `24` | `0.00437105548661` | `0.798997117346` | `0.358402170611` | `2.15596429598e-11` | `3.92056647563e-11` |
| `height` | `0.001` | `40` | `0.00437105548661` | `0.798997117347` | `0.358402170611` | `3.83133524906e-11` | `7.09175513453e-11` |
| `long` | `0.002` | `24` | `0.14814538665` | `0.797743187617` | `0.356585937248` | `2.47990517011e-11` | `7.74564801187e-10` |
| `long` | `0.001` | `24` | `0.0740737288788` | `0.79887224637` | `0.358402170611` | `2.48299159011e-11` | `7.77805556074e-10` |
| `long` | `0.001` | `40` | `0.0740737288788` | `0.79887224637` | `0.358402170611` | `2.46189735265e-11` | `7.7119807762e-10` |
| `energy` | `0.02` | `24` | `0.0856487485899` | `0.778552373413` | `0.328896047762` | `3.2631009006e-11` | `6.59883120369e-11` |
| `energy` | `0.02` | `40` | `0.0856487485899` | `0.778552373413` | `0.328896047762` | `3.8087755172e-11` | `6.4525065846e-11` |
| `height` | `0.02` | `24` | `0.0872590587028` | `0.778838656317` | `0.328896047762` | `3.3814062661e-11` | `6.26448337648e-11` |
| `height` | `0.02` | `40` | `0.0872590587028` | `0.77883865632` | `0.328896047762` | `4.98472374488e-11` | `9.53301187989e-11` |

**Table 33 (Package 501 — Small-Mismatch ($`\epsilon = 0.001, n = 40`$) Nonlinear Evolution vs. Linear Floquet Predictions (`energy`, `height`, `long`)).**
*Matches linear Floquet predictions for reversible energy exchange (`energy`: 4-period cycle), height exchange (`height`: 5-period cycle), and long-wave growth (`long`: `E_1 = 1.08555, R_1 = 1.12882`), with exact `-1/2`-turn phase swing on every pole-to-peak arc (`phase` error $`\le 6.916 \times 10^{-13}`$) and symplectic invariant `invariant` near `1`. Audit ceilings across all `9` small $`\epsilon`$ tests: `linearError` $`\le 2.181 \times 10^{-4}`$, `phase` $`\le 6.916 \times 10^{-13}`$.*

| Mode | $`j`$ | `E` | `R` | `fast` | `Epred` | `Rpred` | `invariant` | `phase` | `field` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `energy` | `0` | `1` | `0.99999742801` | `1` | `1` | `1` | `1.00000000004` | `5.31796828795e-14` | `0` |
| `energy` | `1` | `5.0187384477e-06` | `-0.414202967353` | `5.38525196658e-06` | `-2.40827735202e-14` | `-0.414213562373` | `0.999973075537` | `6.61082300013e-13` | `0.00100139584602` |
| `energy` | `2` | `-1.00000078681` | `-1.00000073399` | `-1.00000502553` | `-1` | `-1` | `1.00000157361` | `5.05151476204e-14` | `0.00200155587111` |
| `energy` | `3` | `-1.32642867363e-05` | `0.414195618714` | `-1.82094602175e-05` | `2.9986875153e-14` | `0.414213562373` | `0.999977406296` | `6.91446899737e-13` | `0.00100166805523` |
| `energy` | `4` | `1.00000029451` | `1.00000723273` | `0.999999344365` | `1` | `1` | `1.0000005893` | `5.4733995114e-14` | `9.15304427295e-06` |
| `height` | `0` | `1` | `0.99999729684` | `1` | `1` | `1` | `1.00000000007` | `1.45439216226e-14` | `0` |
| `height` | `1` | `0.309022406142` | `8.03284673216e-06` | `0.309022148533` | `0.309016994372` | `-3.875912294e-12` | `0.999988000676` | `4.28213020598e-13` | `0.000691979982128` |
| `height` | `2` | `-0.809012689537` | `-0.999992611377` | `-0.809011015631` | `-0.809016994378` | `-1` | `0.999981877496` | `1.3933298959e-14` | `0.00180917856656` |
| `height` | `3` | `-0.809025792111` | `-0.618047908671` | `-0.809025076288` | `-0.80901699437` | `-0.618033988742` | `0.99999570312` | `2.39808173319e-13` | `0.00180963669927` |
| `height` | `4` | `0.308999714505` | `0.618011916` | `0.308996453532` | `0.309016994386` | `0.618033988761` | `0.999961262958` | `2.34035013591e-13` | `0.00069214742847` |
| `height` | `5` | `0.999999833672` | `1.0000047241` | `1.00000244332` | `1` | `0.999999999995` | `0.99999966757` | `1.36557432029e-14` | `1.02257927553e-05` |
| `long` | `0` | `1` | `1.00000945038` | `1` | `1` | `1` | `0.999999991471` | `4.10782519111e-15` | `0` |
| `long` | `1` | `1.08554702446` | `1.1288241592` | `1.08555859478` | `1.08554786012` | `1.12876966393` | `0.999541095142` | `4.98157071149e-13` | `0.0172654166685` |

**Table 34 (Package 501 — Separate Exact Nonlinear Zeros $`l_E(\epsilon)`$ and $`l_R(\epsilon)`$ at $`\epsilon = 0.01, 0.02`$ (`zeros`)).**
*Numerically realizes Theorem 9.2: tuning `l` to `1.72672065664` nearly zeros one-period energy excess (`E = 9.73e-13`) while leaving normalized peak mismatch `R = -0.412578494752` (vs. linear $`1 - \sqrt{2} = -0.41421356`$), whereas tuning `l` to `1.69486540921` nearly zeros peak mismatch (`R = 5.25e-12`) while leaving energy excess `E = 0.308855798274` (vs. linear $`(\sqrt{5}-1)/4 = 0.30901699`$). Audit ceilings: `zero_res` $`\le 5.255 \times 10^{-12}`$, `zero_grid` $`\le 5.704 \times 10^{-11}`$, `zero_phase` $`\le 7.217 \times 10^{-15}`$.*

| Mode `name` | $`\epsilon`$ | Grid $`n`$ | $`l`$ | `shift` | `E` | `R` | `minAmp` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `energy` | `0.02` | `24` | `1.7267206567` | `0.543618103656` | `3.74702976275e-13` | `-0.41257849545` | `0.779209345795` |
| `energy` | `0.01` | `24` | `1.72655807618` | `0.548667273113` | `-4.96846390372e-12` | `-0.41380322484` | `0.789802146725` |
| `energy` | `0.02` | `40` | `1.72672065664` | `0.543617961062` | `9.72981035956e-13` | `-0.412578494752` | `0.779209345795` |
| `height` | `0.02` | `24` | `1.69486540921` | `0.559280309858` | `0.308855798821` | `8.81748148067e-13` | `0.779209345795` |
| `height` | `0.01` | `24` | `1.69469815739` | `0.564603028743` | `0.308976704035` | `-2.61475377083e-12` | `0.789802146725` |
| `height` | `0.02` | `40` | `1.69486540921` | `0.559280308662` | `0.308855798274` | `5.25449916807e-12` | `0.779209345795` |

**Table 35 (Package 501 — Two Full Reversible Exchanges at $`\epsilon = 0.02, n = 40`$ Without Re-Tuning (`energy` `8T`, `height` `10T`)).**
*Demonstrates two full exchanges (`energy`: `j = 0..8`, `left` turning angles `0.75586 -> 0.70265 -> 0.75599 -> 0.75613`; `height`: `j = 0..10`) where global clock drift (`field` `0.00727` / `0.00811`) dominates the residual shape error after clock alignment (`aligned` `0.000230` / `0.000202`). Audit ceiling (`n = 24` vs. `40`): `repeat_grid` $`\le 6.958 \times 10^{-10}`$.*

| Mode | $`j`$ | `E` | `out` | `left` | `right` | `R` | `field` | `time_shift` | `aligned` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `energy` | `0` | `1` | `0` | `0.75585570666` | `0.702389056719` | `0.998971224457` | `0` | `0` | `0` |
| `energy` | `1` | `0.0019823824262` | `0.998017617216` | `0.718908291062` | `0.740853461018` | `-0.410023693761` | `0.0205281831884` | `-0.00112481595303` | `0.0205063022541` |
| `energy` | `2` | `-1.00030526361` | `2.00030526366` | `0.70264554523` | `0.75618103301` | `-1.00025739109` | `0.0406602872436` | `-0.00224507655503` | `0.0406566604669` |
| `energy` | `3` | `-0.00524267122134` | `1.00524267102` | `0.740590982312` | `0.718801911824` | `0.407107130319` | `0.0207277265501` | `-0.00337378516469` | `0.0208018763316` |
| `energy` | `4` | `1.00007753637` | `-7.75361133686e-05` | `0.755986385027` | `0.702315322394` | `1.00279047248` | `0.00363884232846` | `-0.00448952775154` | `0.00011748899083` |
| `energy` | `5` | `0.00934914223743` | `0.990650857677` | `0.719197179521` | `0.74066554349` | `-0.401115047701` | `0.0203186379707` | `-0.0056233841244` | `0.0202241675249` |
| `energy` | `6` | `-1.00017026811` | `2.00017026843` | `0.70250081347` | `0.756233858808` | `-1.00394855774` | `0.0406488432338` | `-0.00673520895544` | `0.0406165701662` |
| `energy` | `7` | `-0.0125827700487` | `1.01258277036` | `0.740303839235` | `0.719021944699` | `0.397631051624` | `0.0208897148564` | `-0.00787238639992` | `0.0210820395202` |
| `energy` | `8` | `0.999906359131` | `9.36413885703e-05` | `0.756127489595` | `0.702261511291` | `1.00643227812` | `0.00727253394378` | `-0.00897909651001` | `0.000230179213615` |
| `height` | `0` | `1` | `0` | `0.7568478383` | `0.701366702443` | `0.998918789246` | `0` | `0` | `0` |
| `height` | `1` | `0.311151960091` | `0.688848039653` | `0.730075309619` | `0.729899598097` | `0.00316362557497` | `0.014186320092` | `-0.00118364518644` | `0.0141682117397` |
| `height` | `2` | `-0.807320517458` | `1.80732051758` | `0.701534594935` | `0.756912875238` | `-0.997066910341` | `0.0362176868287` | `-0.0017292265421` | `0.036197468919` |
| `height` | `3` | `-0.812474323332` | `1.81247432318` | `0.712214340321` | `0.746844614846` | `-0.62350619478` | `0.0364541454374` | `-0.00330228108934` | `0.0364878312231` |
| `height` | `4` | `0.302188925183` | `0.697811074591` | `0.746621918718` | `0.712780312565` | `0.609306491704` | `0.0143740093903` | `-0.00385436311969` | `0.0144408247447` |
| `height` | `5` | `0.999874973173` | `0.00012502720473` | `0.75706602867` | `0.701426071795` | `1.00177830711` | `0.00409001244453` | `-0.00502524376747` | `0.000369619499625` |
| `height` | `6` | `0.319328687747` | `0.680671312139` | `0.730189312379` | `0.729419351277` | `0.0138628851042` | `0.0142763404842` | `-0.00621863643906` | `0.0142043475548` |
| `height` | `7` | `-0.801754352839` | `1.80175435296` | `0.701655952772` | `0.756815586064` | `-0.993130246025` | `0.0361507671732` | `-0.00675602776072` | `0.0361157239402` |
| `height` | `8` | `-0.817552009901` | `1.81755201042` | `0.712154386159` | `0.747244623662` | `-0.631787670168` | `0.0364787363264` | `-0.00832820588218` | `0.0365196092403` |
| `height` | `9` | `0.294088540969` | `0.705911459316` | `0.746247507913` | `0.712866157657` | `0.601019742407` | `0.0145890671526` | `-0.00888743826811` | `0.0147772102509` |
| `height` | `10` | `0.999798122325` | `0.000201878371735` | `0.757109840399` | `0.70126430835` | `1.00547961748` | `0.00811007251793` | `-0.0100473294186` | `0.000202383055843` |

---

## 10. Synthesis Across Packages 494–501: From Scalar Escape Obstructions to Two-Tangent Reversible Exchange

Across Packages `494–501`, the unmodified pure-root sigma model $`\mathcal{L}_0 = 1 - \sqrt{D}`$ reveals a sharp structural architecture governing self-generated return, feedback signs, and persistence in open 3+1D space:

1. **Exact obstructions to naive scalar self-sustainment (`Packages 494, 495, 496, 498, 499`):** Increasing the launch amplitude of the Package `493` dipole family cannot eliminate outward escape (`> 3.5%` from $`t = 1.9`$ while smooth, `> 4.2%` asymptotically for global smooth solutions, at all nonzero admissible $`\epsilon`$), uniform bounds on $`d`$ ($`1/K \le d \le K < 2`$) force time-averaged virial decay regardless of reshaping, weak distributed exteriors cannot satisfy the signed strong-zone correction (`> 0.007` in units of $`\lambda^2 E_0`$ for fixed $`0<\lambda\le1`$ in $`p > 0.18\lambda`$) required for infinite repetition, and smooth radial solutions with compactly supported initial derivatives and initially quiet in $`r<R_0`$ with $`N_t=-N_r`$ initially face the universal speed ceiling (`< 24.35%` by $`t = R_0/2`$). Even in the strong-slope large-radius limit (`499`), autonomous scalar echo generation stretches duration and yields strictly positive amplitude slope (the spherical case has $`B^6 I + B^8 J`$) for the prepared nonzero profiles in the sequential limit.
2. **Genuine nonlinear mechanisms uncovered inside unmodified $`\mathcal{L}_0`$ (`Packages 495, 496, 497, 498, 499, 500, 501`):** Despite these sharp obstructions, unmodified $`\mathcal{L}_0`$ natively produces (i) self-generated exterior-layer replenishment and exact equal bilateral payouts (`495`), (ii) strict differential-delay echo compression gain and decoupled dipole–quadrupole axis turns (`496`), (iii) lateral-flux sign reversal of delayed crossing gain without rotating symmetry axes (`497`), (iv) autonomous $`90^\circ`$ principal-axis switching between the initial launch and the post-focus echo even for equal initial transverse second moments (`498`), (v) integer-certified strong two-tangent sine-Gordon reversal of inward transfer slope (`499`), (vi) a certified `> 8.72%` causal radial return from purely outward mechanical flux and a separate iso-mechanical two-tangent tilt (`500`), and (vii) non-vanishing large-amplitude half-turn phase swings with transverse energy/height exchange realized by compactly supported 3+1D Cauchy data on arbitrary finite horizons (`501`).
3. **Two distinct examples (`Packages 500–501`).** In the radial example (`500`), $`S<-1`$ closes the outgoing cone ($`c_+<0`$), excluding global smooth continuation through $`t_*+r_*/b`$ and hence on `[0, 6.8]`. The constructed phase flip passes near an isolated zero with vanishing leverage in the small-tilt limit. In the helical class (`501`), the homogeneous half-turn has nonzero constant amplitudes. The modulated runs give sampled minima bounded below by `0.778552373412` for the amplitudes and `0.328896047762` for $`D`$. The `4T` and `5T` returns are linear predictions. Exact nonlinear one-period equalizations concern separate observables. Long-wave instability and radiation from the localized boundary remain obstacles to persistent localization (`OPEN-501.1–501.3`).

---
