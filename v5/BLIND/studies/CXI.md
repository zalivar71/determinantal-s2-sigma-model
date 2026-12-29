# Study CXI

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action, Stable Cross-Colour Orbital Circle, and Limit Hierarchy

We study smooth classical maps $`N : \mathcal{M} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on flat Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta)`$ with signature $`(-, +, +, +)`$ governed by the unmodified, potential-free determinantal root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

The full-PDE launches underlying Packages `478–485` use the exact static degree-one column section $`w = (x + iy)/R`$ embedded inside a compactly supported open-3D $`\lvert H\rvert = 1`$ Hopf core (or identically a $`H = 0`$ control) whose exterior closure lies outside the backward causal cone of each prescribed finite-horizon experiment, with the closure chosen for that horizon (Paper CX, `Packages 476–477`). For $`0 < R^2 < 4/27`$, parametrized by $`\nu \in (0, 1/3)`$ via

```math
R^2 = \nu(1 - \nu)^2, \qquad r_*^2 = \nu(1 - \nu^2), \qquad c = [(1 + \nu)(1 - \nu^2)]^{-1/2}, \qquad A_* = -\nu, \qquad B = \frac{\Omega}{2} = \frac{1}{2}\sqrt{1 - 3\nu},
```

the radial effective operator admits a unique confining null circle at radius $`r = r_*`$ with transverse curvature $`\gamma`$, fast characteristic labels $`s = ct`$, $`x_\sigma = \sigma\phi - s`$ ($`\sigma = \pm 1`$), rescaled radial coordinate $`X = \sqrt{m\gamma}(r - r_*)`$ (or $`y = \sqrt{m}(r - r_*)`$ in §2), radial momentum $`P = -i\partial_X`$, harmonic-oscillator number operator $`\mathcal{N} = (P^2 + X^2 - 1)/2`$ with normalized Hermite functions $`G_n(X) = G(X) H_n(X)/\sqrt{2^n n!}`$ ($`G = G_0 = e^{-X^2/2}`$, measure $`dX/\sqrt{\pi}`$), and free radial propagator $`U_\theta = e^{-i\theta\mathcal{N}}`$. Two values of the geometric parameter recur across the monograph: the linear double-stop resonance $`\nu = 1/4`$ ($`B = 1/4, \Omega = 1/2, R^2 = 9/64, r_* = \sqrt{15}/8, \gamma = 32/15`$, §§2–5) and the quarter-frequency pendulum circle $`\nu = 5/16`$ ($`B = 1/8, \Omega = 1/4, h = \pi\Omega = \pi/4`$, §§5–9).

**Strict distinction between full-PDE Taylor limits and reduced envelope/kick models across §§2–9:** Every section separates (i) **exact full-PDE symmetries and fixed-$`M`$ amplitude Taylor coefficients** obtained in the strict separated limit order — amplitude/phase derivatives first at fixed $`m, w, M`$, followed by $`m \to \infty`$ (extracting leading $`O(1)`$ or first width-sensitive $`O(m^{-1/2})`$ terms) and then narrow angular window $`w \to 0`$ — from (ii) **standalone long-time reduced slow-averaged envelope ODEs** (§§2, 4, 5, 8, 9) and **finite-strength short-contact kick maps** $`z \mapsto U_h[z \exp(i\epsilon \lvert z(-X)\rvert^2)]`$ (§§5–9). No theorem in this monograph claims convergence of the full 3+1D $`\mathcal{L}_0`$ PDE to the reduced slow ODE or finite-$`\epsilon`$ kick map on $`M\epsilon = O(1)`$ time scales; that bridge remains explicitly open in Section 11.

**Symbol-disambiguation notice:** Local symbols reused across sections ($`a, b, c, d, e, f, g, h, j, k, l, m, n, p, q, r, s, t, u, v, w, x, y, z, A, B, C, D, E, F, G, H, I, J, K, L, M, N, P, Q, R, S, T, U, V, W, X, \alpha, \beta, \gamma, \delta, \epsilon, \varepsilon, \zeta, \eta, \theta, \kappa, \lambda, \mu, \nu, \xi, \rho, \sigma, \tau, \phi, \Phi, \chi, \psi, \omega, \Omega`$) follow each section's explicit local definitions (in particular, $`h`$ denotes radial width $`m^{-1/2}`$ in §3 and the quarter-oscillator step $`\pi/4`$ in §§5–9, while $`D`$ denotes the determinant in §1.1, a phase factor in §3, a tangent variation in §8, a quartic polynomial in §9, and impulse/transfer coefficients in §§6–7).

### 1.2 Sealed Provenance, Curated Archive, and Two-Tier Verification Scope

Source citations refer to the full sealed packages. The curated ZIP omits the four setup files whose headers carry an internal repository cross-link (`478/RETURN.md`, `479/ANGLE.md`, `480/SYMMETRY.md`, `481/CONTACT.md`), the auxiliary user-clarification note (`481/PIVOT.md`), workflow-linked plan/freeze/readme/repro/method/tables notes, `INPUTS.sha256`, `source table`, `6` binary figures/animations (`481/pendulum.gif`, `481/pendulum.png`, `482/swing.png`, `483/shape.png`, `484/clock.png`, `485/return.png`), and `44` `science/*` scripts (`4` each in `478–480`, `5` in `481`, `7` each in `482–484`, `6` in `485`). All `175` hashes remain in the verbatim package `SHA256SUMS` seals and exact disjoint exclusion lists in `manifest.json`.

This monograph is the series' fifteenth **eight-package** consolidation, uniting eight consecutive `original local review` sealed primary packages forming an unbroken parent chain from Paper CX (`Package 477`, `ebb75e0d5`):

- **Package 478** (`packet_478/`, `original local review`, sealed commit `3b436e9f7b1fd9890d0ee0114fd2893727f358d4`, preregistration `7db34b44a06ca93a565bdc371d149ab5294dedb1`, stages `fdf39bc5a`, `a5f20ccb7`, scientific parent `ebb75e0d56e7710a40d0cad863da051b8f5a6dc9`),
- **Package 479** (`packet_479/`, `original local review`, sealed commit `4d4e7bc94fc9d8aa3ca33716da935f1cb1f42b7b`, preregistration `15da0676e3f6faa678fdc45aa4a052d033275289`, stages `74a93467d`, `34be1abd4`, scientific parent `3b436e9f7b1fd9890d0ee0114fd2893727f358d4`),
- **Package 480** (`packet_480/`, `original local review`, sealed commit `87886f1363df3497d732cfee15776d03936402de`, preregistration `4737109130e4d203b647cc5dc242ee9e2fbfe701`, stages `64b874d0d`, `1edc32394`, `54faa37ec`, `e6af4a612`, scientific parent `4d4e7bc94fc9d8aa3ca33716da935f1cb1f42b7b`),
- **Package 481** (`packet_481/`, `original local review`, sealed commit `5702aa18220d6bcd8e454415ed67813a9abeabb1`, preregistration `24f9b21df4e4545a98841700f1763211c2db38d1`, stages `f357360ca`, `e7a30c41d`, `8263b878c`, scientific parent `87886f1363df3497d732cfee15776d03936402de`),
- **Package 482** (`packet_482/`, `original local review`, sealed commit `f18aed2de592d7fe29b2939b5f57b44179050186`, preregistration `fcbc13d4fd9766a9c6b685589ec04785d69780ee`, stages `8093b7fd2`, `afe308389`, scientific parent `5702aa18220d6bcd8e454415ed67813a9abeabb1`),
- **Package 483** (`packet_483/`, `original local review`, sealed commit `33990e71c5553d229cb1183f8289012a30489147`, preregistration `62db377161be8430289c5ac011b6d4c220d43f78`, stages `141c0e553`, `08023a7fc`, scientific parent `f18aed2de592d7fe29b2939b5f57b44179050186`),
- **Package 484** (`packet_484/`, `original local review`, sealed commit `5988cf7918f2d71b2a707a97ff45daf4d03d524f`, preregistration `1554dcb70d82bc552dcf1fbdffe96d78c863367a`, stages `299172099`, `df885e47d`, `544334ea3`, scientific parent `33990e71c5553d229cb1183f8289012a30489147`),
- **Package 485** (`packet_485/`, `original local review`, sealed commit `1ffa99515c84c7b49c401b25590f21bfef918209`, preregistration `7cbbcb8f32e97566393b2b358296faae5a484e45`, stages `6739642de`, `8b78bce36`, `9a3878214`, `7876576b0`, scientific parent `5988cf7918f2d71b2a707a97ff45daf4d03d524f`).

The accompanying archive `PAPER_CXI_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **62 of 175** source `SHA256SUMS` entries (`54` clean verbatim pure-PDE `.md` derivations, open ledgers, exclusion records, and test summaries — including all `8` `packet_478..485/OPEN.md`, `8` `packet_478..485/REJECTED.md`, and `8` `packet_478..485/TEST.md` files — plus all `8` clean verbatim primary numerical certificates `packet_478..485/raw/data.json`), together with all `8` clean verbatim package `SHA256SUMS` manifests and root `manifest.json` (`71` ZIP members total, fixed UTC timestamp `2026-12-20 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders). All `113` omitted entries are itemized by exact SHA-256 and concise neutral reason in `manifest.json`.

**Honest scope of independent recomputation vs. primary-archive audit (`verify_paper_cxi.py`):**

- **Recomputed independently from scratch in pure Python stdlib:**
  - *Package 478:* **100%** of `test` (`40` rows via pure-stdlib `48`-node Gauss–Legendre quadrature and exact Hermite overlaps), exact `512`-node Simpson `weights(B)` and analytic bounds $`0 < P < Q < 5P`$, plus pure-stdlib RK4 integration of the reduced slow-envelope ODE at `cut = 8, nx = 16, steps = 60` (`15` rows across $`k \in \{-0.03, 0, +0.03\}`$ via Golub–Welsch Gauss–Hermite).
  - *Package 479:* Complex-step `1e-18` derivation of $`K = -11\sqrt{2}/16`$, exact closed-form shear (`theory(M, s, d)`, `34` rows) and offset-pair (Theorem 3.2, `20` `pairs` rows) formulas across all `54` rows, plus pure-stdlib symmetric tridiagonal eigensolver (`_tridiag_eigh`) and Golub–Welsch Hermite `kick` recomputation of `controls` (`n = 20, 40` and `K = 0`) and `pairs` (`b = 0, ±1`, `h = 0.001`).
  - *Package 480:* Exact closed-form $`R_{2j+1, 3}^2`$ series (`rate()`, certifying $`4S_1 > 2A_1`$) plus pure-stdlib radix-2 FFT recomputation of `contact` at `N = 256` (`den = 2, 6`, `8` rows) and shared-intensity `common = True` at `N = 512` (`den = 2`, `4` rows).
  - *Package 481:* Exact integer-factorial $`R(m, n)`$ (`2|R(3,5)| > R(2,2)`), exact closed-form $`2\times 2`$ matrix-exponential audit across all `16` `slow` series, plus pure-stdlib Golub–Welsch Hermite `train` recomputation for `contact` (`cut = 36, den = 8, ζ = -1`, $`M = 4, 8`$).
  - *Package 482:* **100%** exact `Fraction` recomputation in $`\mathbb{Q}[\sqrt{5}]`$ of `cubic(±1)`, **100%** independent `50`-digit `Decimal` recomputation of the propagated-Gaussian two-contact matrix $`K_{jl}`$ verifying all `8` archived integer `enclosures`, plus pure-stdlib FFT `Grid(1024)` recomputation of `AB(d, -1)` (`d = 0.01, 0.00025`), `matrix(-1)`, and `path(0.01, 0.08, kick = 0)` (`64` contacts).
  - *Package 483:* Exact 60-term `theory(±1)` recursion ($`D_1, A, g, g_0`$), plus pure-stdlib FFT `Grid(1024)` recomputation of matched-copy `two(g, 0.01)` and `track(g, 0.08, 0.01, -1, n = 8)` (`det M_2 < 1`, `det M_8 > 1`).
  - *Package 484:* Exact three-mode clock ($`\omega, L, M`$) and complete independent block/turn/counterfactual recomputation across all `6` fine trajectories (`N = 4096, 8192`) and `8` trial sets (plus coarse-diagnostic edge verification on all `3` `N = 2048` trajectories), together with pure-stdlib FFT `Grid(2048)` recomputation of the first `24` steps of `ε = 0.08, δ = 0.01`.
  - *Package 485:* **100%** exact `Fraction` recomputation of the four Hermite quartic moments $`(A_1, \dots, A_4)/r`$ plus pure-stdlib bisection and `64`-node Gauss–Legendre quadrature of the exact two-mode period $`T = 15.1598755892\dots`$, plus pure-stdlib RK4 integration of the `n = 2` and `n = 3` averaged projections through $`\tau = T`$.
- **Audited directly against archived `raw/data.json`:** Finer slow-ODE grids in Package `478` (`cut = 16, 24`) and all slow-tangent ODE grids in Package `480`; remaining `n = 60, 80` matrix rows and finite-duration `widths` rows in Package `479`; finer `N = 512, 1024` FFT grids in Package `480`, `spatial`/`previous`/`cut = 56`/`slow` grids in Package `481`, `N = 2048, 4096` paths and finite differences in Packages `482–483`, full `N = 4096, 8192` trajectories in Package `484`, and `n = 6..48` ODE projections together with `N = 8192..131072` kick-map trajectories and `j = 232..255` transfer quadratures in Package `485` — all `140` error groups across all `8` packages verified exhaustively against their analytical laws, refinement bounds, and conservation balances.

> [Line omitted in this extract.]

---

<a id="p478"></a>
## 2. Package 478: Quintic Radial-Mode Phase Feedback, Sign Reversal, and Reduced Overlap Balance

### 2.1 Tier I — Exact Continuum Theorems (Package 478 `RETURN.md`, `LIFT.md`, `SIGN.md`, `SLOW.md`, `REJECTED.md`)

On the Paper CX (`Packages 476–477`) stable static-column circle, launch two counter-orbiting waves with equal amplitudes $`\lambda`$, arbitrary constant initial polarization directions, nonzero real smooth even angular envelope $`H(x)`$ supported in $`\lvert x\rvert < \eta < \pi/4`$, and unit axial plateau $`h(z) = 1`$ (compact exterior closure outside the causal cone). Average inside the plateau with the same smooth weight of nonzero integral at entry and exit. Using positive temporal frequency for both directions (complex-conjugating the negative-direction test), set

```math
s = ct, \qquad x = \sigma\phi - s, \qquad B = \frac{1}{2}\sqrt{1 - 3\nu}, \qquad p(x) = \frac{H^2(x)}{\int H^2}, \qquad \epsilon = \frac{1}{2}\lambda^2 c^2 \int H^2,
```

and define radial Hermite overlaps $`r_n = \int G_n G_0^3 / \int G_0^2`$ ($`r_{2l} = (-1)^l\sqrt{(2l)!}/(\sqrt{2}\,4^l l!)`$, $`r_0 = 1/\sqrt{2}`$, odd $`r_n = 0`$), angular Fourier weights $`f_n = \int p(x)e^{-inBx}\,dx`$, $`w_n = r_n^2 \lvert f_n\rvert^2`$, and $`\omega_n = 2\pi n B`$. Over $`M`$ complete encounters from $`s = -\pi/2`$ to $`s = (M - 1/2)\pi`$, take the odd part of the fundamental projection, divide by $`\lambda`$ (by continuity at zero), and expand the resulting even $`P_M`$ about its limiting constant term 1 up to $`\epsilon^2`$ (fifth order in $`\lambda`$) at fixed $`M`$ and $`H`$, and then send $`m \to \infty`$.

**Theorem 2.1 (Full-PDE Fifth-Order Phase Feedback, Factor-Three Law, and Universal Sign Reversal; `RETURN.md`, `LIFT.md`, `SIGN.md`).**
1. *Fifth-order reduction from the unmodified root action:* In the normal frame of `Package 477`, rotational covariance forces odd-order angular harmonics to remain separated from zero ($`\lvert m_\phi\rvert > m/2`$ up to fifth order after tail truncation beyond $`m/20`$), yielding an extra inverse factor $`m`$ for displacement norms ($`\|u_3\|_2 = O(m^{-7/4})`$, $`E_4 = O(m^{-5/4})`$, $`\|u_2\|_\infty = O(m^{-5/4+\xi})`$, $`\|u_3\|_\infty = O(m^{-3/4})`$ for $`0 < \xi < 1/8`$). Every fifth-order quadratic/cubic/quartic/quintic channel is $`o(m^{-3/4})`$ in $`L^2`$ except the single iterated quartic-gradient insertion $`(1,1,3)`$ (whose non-resonant $`(1,3)`$ carrier harmonics carry symbol gap $`\pm 8c^2 m^2`$). Hence, through fifth order at fixed $`M`$, the limiting normalized full-PDE projection $`\int p(x)\langle G_0,a(x)\rangle\,dx`$ agrees with two iterations of the scalar envelope equation
```math
\partial_s a(x) = 2i\epsilon\, p(v)\, U_s^{-1}\bigl[(U_s a(x))\lvert U_s a(v)\rvert^2\bigr], \qquad U_s = e^{-2iBs\mathcal{N}}, \qquad v = 2\pi j - x - 2s, \qquad a|_{s=-\pi/2} = G_0.
```
2. *Exact subtracted phase memory and depletion balance:* Let $`\Phi_M`$ denote the $`\epsilon^2`$ coefficient of $`\arg P_M`$ (after the $`\epsilon`$ delay $`M r_0`$). Subtracting $`M`$ identical single-encounter phases removes all intra-contact terms ($`\Phi_1 = -3\sum_n r_n^2\,\mathrm{Im}\,I_n`$, where $`I_n = \int_{w>v} p(v)p(w)e^{inB(v-w)}\,dv\,dw`$) and isolates pure inter-contact memory with exact factor `3` (for $`d=j-l>0`$, the own mode contributes $`-w_n e^{-i\omega_n d}`$ and the partner terms give $`w_n(-e^{-i\omega_n d}+e^{i\omega_n d})`$, so the latter have zero net real part):
```math
\mathcal{F}_M = \Phi_M - M\Phi_1 = 3\sum_{n>0} w_n \sum_{d=1}^{M-1}(M - d)\sin(\omega_n d), \qquad \Phi_{M+1} - 2\Phi_M + \Phi_{M-1} = 3\sum_{n>0} w_n \sin(\omega_n M),
```
```math
[\epsilon^2]\log\lvert P_M\rvert = -\frac{1}{2}\sum_{n>0} w_n \left\lvert\sum_{j=0}^{M-1} e^{i\omega_n j}\right\rvert^2,
```
with zero orthogonal-polarization projection at this order (so the circular-component discrepancy $`M(2\nu - 1/2)`$ is untouched).
3. *Universal sign reversal between $`M = 2`$ and $`M \ge 3`$:* At $`B_0 = 1/4`$, defining $`P = \sum_{n=4,8,\dots} n w_n(1/4)`$ and $`Q = \sum_{n=2,6,\dots} n w_n(1/4)`$, differentiation at fixed $`\epsilon`$ gives
```math
\mathcal{F}'_M(1/4) = 6\pi\left[\frac{M(M^2 - 1)}{6}\,P - \mathbf{1}_{M\text{ even}}\frac{M}{2}\,Q\right].
```
From $`\sum_{l\ge 1} 2l r_{2l}^2 = 1/(3\sqrt{3})`$, $`Q_{\max} = \frac{1}{2}(1/(3\sqrt{3}) + 1/(5\sqrt{5}))`$, and $`u = f_4 = \int p(x)\cos x\,dx \ge 1/\sqrt{2}`$ (giving $`f_2^2 \le (1+u)/2`$, $`0 \le f_6 \le u`$), every nonzero real smooth even envelope supported in $`\lvert x\rvert < \pi/4`$ satisfies the strict universal inequalities $`0 < P < Q < 5P`$ ($`P \le 1/(3\sqrt{3}) - 1/8 < 0.068`$, $`Q \ge \cos^2(\pi/8)/8 > 0.106`$, $`5P - Q > 0.001`$). Consequently, sufficiently close to $`B = 1/4`$ for each fixed $`M`$, memory **amplifies** small detuning at $`M = 2`$ (whereas retaining only $`n = 4`$ predicts the opposite, wrong sign) and provides a **restoring** cumulative contribution for every $`M \ge 3`$ — without establishing a uniform detuning width across all $`M`$, monotone step-by-step reduction, or dominance over the $`O(\epsilon)`$ common delay.

**Theorem 2.2 (Reduced Slow-Envelope Averaging Limit and Exact Overlap-Excitation Conservation Law; `SLOW.md`, `REJECTED.md`).**
In the standalone slow limit $`B = 1/4 + \epsilon k`$, $`\tau = j\epsilon`$, $`b_j = e^{-2\pi i j\epsilon k \mathcal{N}} a_j`$ of the reduced envelope equation (explicitly NOT proved to approximate full $`\mathcal{L}_0`$ on $`M\epsilon = O(1)`$), four-step averaging on fixed compact smooth existence intervals in $`C([-\eta, \eta]; \mathcal{H}^1)`$ yields $`i\partial_\tau b = 2\pi k\mathcal{N} b - T(b)`$, where $`T(b)(x) = \frac{1}{4}\sum_{l=0}^3 \int p(v)\,V_l^{-1}\bigl[(V_l b(x))\lvert V_l b(v)\rvert^2\bigr]\,dv`$ with $`V_l = e^{-2\pi i l B_0 \mathcal{N}} e^{i B_0(x+v)\mathcal{N}}`$ and $`\langle u, v\rangle_p = \int p(x)\langle u(x), v(x)\rangle\,dx`$ ($`b(0, x) = G_0`$, preserving the $`n \equiv 0 \pmod 4`$ subspace and pointwise radial norm `1` at every $`x`$) with exact conservation law
```math
W - W(0) = 4\pi k I, \qquad W(0) = r_0 = \frac{1}{\sqrt{2}}, \qquad I = \langle b, \mathcal{N} b\rangle_p, \qquad W = \langle b, T(b)\rangle_p,
```
and mode-averaged phase rates $`\mathrm{Im}\langle a, \partial_\tau a\rangle_p = W`$, $`\mathrm{Im}\langle b, \partial_\tau b\rangle_p = (W + W(0))/2`$. For $`k < 0`$ this immediately bounds $`I \le W(0)/(4\pi\lvert k\rvert)`$, and for $`k > 0`$ the 1D Sobolev bound $`W \le C\sqrt{1 + I}`$ likewise bounds $`I`$ uniformly on the existence interval; at $`k = 0`$, $`W \equiv 1/\sqrt{2}`$ remains exact on its existence interval even while $`I(\tau) = P\tau^2 + o(\tau^2)`$ grows immediately and fundamental-mode phase departs from the mode-averaged integral $`\int_0^\tau W`$.

### 2.2 Tier II — Verified Numerical Certificates (Tables 1–3)

*Preserved diagnostic and fix record (`packet_478/REPRO.md`, `packet_478/TEST.md`):* An initial run stopped on machine-integer overflow in $`2^n`$ polynomial normalization; casting $`n`$ explicitly to Python `int` resolved it completely before generating the archived data. Across all `40` `test` rows (`B ∈ {0.249, 0.25, 0.251, 0.25 ± 1e-6}`, `M = 1..8`) and `75` `runs` rows, all `12` error groups pass; invariant preservation under Galerkin truncation does not by itself bound the infinite-dimensional truncation remainder (measured separately by `cut 8 -> 16 -> 24`).

**Table 1 (Package 478 — Fifth-Order Phase Feedback, Single-Mode Control, and Depletion Balance Across $`B \in \{0.249, 0.25, 0.251\}`$ and $`M = 1 \dots 8`$ (`test` slice)).**
*Direct `48`-node Gauss–Legendre angular integration (`H(x) = exp[1 - 1/(1 - (6x/pi)^2)]` on $`\lvert x\rvert < \pi/6`$, `P = 0.04944367678`, `Q = 0.1387085364`). At $`M = 2`$, `F` reverses sign relative to $`B - 1/4`$ (`+0.001682618649` at `0.249`, `-0.001682564481` at `0.251`), whereas the single-mode `fourth` control (`-0.000856240836` / `+0.0008558076037`) gives the wrong sign; for $`M \ge 3`$, `F` matches the sign of $`B - 1/4`$ (`-0.06767063655` vs. `+0.0676228022` at $`M = 8`$). Audit maxima (`packet_478/raw/data.json`, all `40` rows including $`B = 0.25 \pm 10^{-6}`$): `feedback` $`\le 9.644 \times 10^{-14}`$, `depletion` $`\le 4.471 \times 10^{-13}`$, `balance` $`\le 6.440 \times 10^{-15}`$, `normalised slope` $`\le 2.664 \times 10^{-9}`$.*

| $`B`$ | $`M`$ | Total `phi` | Feedback $`\mathcal{F}_M`$ | `fourth` ($`n=4`$) | Depletion `loss` | Mode `transfer` |
|---:|---:|---:|---:|---:|---:|---:|
| `0.249` | `1` | `0.01441444648` | `0` | `0` | `0.03812059497` | `0.03812059497` |
| `0.249` | `2` | `0.03051151162` | `0.001682618649` | `-0.000856240836` | `0.02370224991` | `0.02370224991` |
| `0.249` | `3` | `0.03951623716` | `-0.003727102288` | `-0.003424422524` | `0.08548122194` | `0.08548122194` |
| `0.249` | `4` | `0.05356854644` | `-0.004089239492` | `-0.008559163781` | `0.09474109606` | `0.09474109606` |
| `0.249` | `5` | `0.053448703` | `-0.01862352941` | `-0.01711346223` | `0.1800667987` | `0.1800667987` |
| `0.249` | `6` | `0.06174059126` | `-0.02474608764` | `-0.02993815563` | `0.2129130931` | `0.2129130931` |
| `0.249` | `7` | `0.04880550521` | `-0.05209562017` | `-0.04788138447` | `0.321606501` | `0.321606501` |
| `0.249` | `8` | `0.04764493531` | `-0.06767063655` | `-0.07178805624` | `0.3778800486` | `0.3778800486` |
| `0.25` | `1` | `0.01447072374` | `0` | `0` | `0.03811620617` | `0.03811620617` |
| `0.25` | `2` | `0.02894144748` | `1.387778781e-17` | `-8.67361738e-18` | `0.02369296681` | `0.02369296681` |
| `0.25` | `3` | `0.04341217122` | `-4.163336342e-17` | `-3.295974604e-17` | `0.08550213979` | `0.08550213979` |
| `0.25` | `4` | `0.05788289496` | `-4.163336342e-17` | `-8.500145032e-17` | `0.09477186724` | `0.09477186724` |
| `0.25` | `5` | `0.0723536187` | `-2.081668171e-16` | `-1.700029006e-16` | `0.180274007` | `0.180274007` |
| `0.25` | `6` | `0.08682434244` | `-2.775557562e-16` | `-2.983724379e-16` | `0.2132367013` | `0.2132367013` |
| `0.25` | `7` | `0.1012950662` | `-5.273559367e-16` | `-4.753142324e-16` | `0.3224318079` | `0.3224318079` |
| `0.25` | `8` | `0.1157657899` | `-6.800116026e-16` | `-7.042977312e-16` | `0.379087469` | `0.379087469` |
| `0.251` | `1` | `0.01452698215` | `0` | `0` | `0.03811180093` | `0.03811180093` |
| `0.251` | `2` | `0.02737139983` | `-0.001682564481` | `0.0008558076037` | `0.02368861922` | `0.02368861922` |
| `0.251` | `3` | `0.04730563857` | `0.003724692115` | `0.003422689868` | `0.08544519278` | `0.08544519278` |
| `0.251` | `4` | `0.06219245619` | `0.004084527578` | `0.0085548331` | `0.09468662689` | `0.09468662689` |
| `0.251` | `5` | `0.09124640196` | `0.01861149119` | `0.01710480333` | `0.1799764063` | `0.1799764063` |
| `0.251` | `6` | `0.1118888874` | `0.02472699444` | `0.02992300782` | `0.212790738` | `0.212790738` |
| `0.251` | `7` | `0.1537508412` | `0.05206196614` | `0.04785715792` | `0.3214348303` | `0.3214348303` |
| `0.251` | `8` | `0.1838386594` | `0.0676228022` | `0.07175173363` | `0.3776630261` | `0.3776630261` |

**Table 2 (Package 478 — Reduced Slow-Envelope Evolution at `cut = 24, nx = 24, steps = 120` Across $`k \in \{-0.03, 0, +0.03\}`$ (`runs` finest slice)).**
*Overlap $`W`$ decreases for $`k = -0.03`$ (`0.7071067812 -> 0.6721502327`), stays constant at $`k = 0`$ (`0.7071067812`) despite `I = 0.1236701071`, and increases for $`k = +0.03`$ (`0.7519732943`), while fundamental `phase` and integrated overlap `all` separate (`gap = -0.007288612626`, `-0.003073628136`, `+0.003479589155`). Audit maxima (`packet_478/raw/data.json`): `invariant` $`\le 1.675 \times 10^{-9}`$, `normalisation` $`\le 6.679 \times 10^{-10}`$, `phase accounting` `0` (exact), `initial growth` $`\le 7.589 \times 10^{-7}`$.*

| $`k`$ | Slow Time $`\tau`$ | Excitation $`I`$ | Overlap $`W`$ | Main Amp. | Main `phase` | Integrated `all` | Phase `gap` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `-0.03` | `0` | `0` | `0.7071067812` | `1` | `0` | `0` | `0` |
| `-0.03` | `0.0125` | `7.72545592e-06` | `0.7071038688` | `0.9999990745` | `0.008838827449` | `0.008838822618` | `-4.830259876e-09` |
| `-0.03` | `0.5` | `0.01206959341` | `0.7025566516` | `0.9985515245` | `0.3530915275` | `0.3527878304` | `-0.0003036971265` |
| `-0.03` | `1` | `0.04523190734` | `0.6900547538` | `0.9945534658` | `0.7035400172` | `0.7012233163` | `-0.002316700929` |
| `-0.03` | `1.5` | `0.09272512436` | `0.6721502327` | `0.9888151821` | `1.049231503` | `1.041942891` | `-0.007288612626` |
| `0` | `0` | `0` | `0.7071067812` | `1` | `0` | `0` | `0` |
| `0` | `0.0125` | `7.725633048e-06` | `0.7071067812` | `0.9999990745` | `0.008838836551` | `0.008838834755` | `-1.796209282e-09` |
| `0` | `0.5` | `0.01251207724` | `0.7071067812` | `0.9985047018` | `0.3536680237` | `0.3535533902` | `-0.0001146335334` |
| `0` | `1` | `0.05187554033` | `0.7071067812` | `0.9938463771` | `0.7080212752` | `0.7071067804` | `-0.0009144948502` |
| `0` | `1.5` | `0.1236701071` | `0.7071067812` | `0.9855186611` | `1.063733799` | `1.060660171` | `-0.003073628136` |
| `0.03` | `0` | `0` | `0.7071067812` | `1` | `0` | `0` | `0` |
| `0.03` | `0.0125` | `7.725664533e-06` | `0.7071096937` | `0.9999990745` | `0.008838845653` | `0.008838846891` | `1.23782244e-09` |
| `0.03` | `0.5` | `0.01257630822` | `0.7118479377` | `0.9984985596` | `0.3542516029` | `0.3543383425` | `8.67396612e-05` |
| `0.03` | `1` | `0.0521359093` | `0.726761556` | `0.9938339031` | `0.7126977567` | `0.7135445055` | `0.0008467487919` |
| `0.03` | `1.5` | `0.1190121221` | `0.7519732943` | `0.9860930693` | `1.079365132` | `1.082844721` | `0.003479589155` |

**Table 3 (Package 478 — Slow-Envelope Radial-Cutoff, Angular-Grid, and Time-Step Convergence at $`\tau = 1.5`$ (`runs` convergence slice)).**
*Increasing `cut` from `8 -> 16 -> 24` reduces maximum spread across the five observables from `0.004328876181` to `0.0002601925470`; angular refinement (`16 -> 24`) changes outputs by at most `1.612e-07`, and step doubling (`60 -> 120`) by at most `1.874e-08`. Audit maxima (`packet_478/raw/data.json`): `cut 8 to 16` $`\le 4.329 \times 10^{-3}`$, `cut 16 to 24` $`\le 2.602 \times 10^{-4}`$, `angle` $`\le 1.612 \times 10^{-7}`$, `time` $`\le 1.874 \times 10^{-8}`$.*

| $`k`$ | Cutoff `cut` | Nodes $`n_x`$ | Steps | Excitation $`I`$ | Overlap $`W`$ | Main `phase` | Integrated `all` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `-0.03` | `8` | `16` | `60` | `0.09283682946` | `0.6721081194` | `1.049230649` | `1.041926405` |
| `-0.03` | `16` | `16` | `60` | `0.09271929772` | `0.6721524278` | `1.049232025` | `1.041943857` |
| `-0.03` | `24` | `16` | `60` | `0.09272507774` | `0.6721502487` | `1.049231498` | `1.041942883` |
| `-0.03` | `24` | `24` | `60` | `0.09272511692` | `0.672150234` | `1.049231491` | `1.041942873` |
| `-0.03` | `24` | `24` | `120` | `0.09272512436` | `0.6721502327` | `1.049231503` | `1.041942891` |
| `0` | `8` | `16` | `60` | `0.1220537465` | `0.7071067816` | `1.063776612` | `1.060660152` |
| `0` | `16` | `16` | `60` | `0.1236098132` | `0.7071067816` | `1.063733443` | `1.060660152` |
| `0` | `24` | `16` | `60` | `0.1236700059` | `0.7071067816` | `1.063733784` | `1.060660152` |
| `0` | `24` | `24` | `60` | `0.1236701022` | `0.7071067816` | `1.063733786` | `1.060660152` |
| `0` | `24` | `24` | `120` | `0.1236701071` | `0.7071067812` | `1.063733799` | `1.060660171` |
| `0.03` | `8` | `16` | `60` | `0.1144228888` | `0.7502431953` | `1.079091892` | `1.082291042` |
| `0.03` | `16` | `16` | `60` | `0.1187517649` | `0.7518751433` | `1.079355455` | `1.082819042` |
| `0.03` | `24` | `16` | `60` | `0.1190119575` | `0.7519732336` | `1.0793651` | `1.082844677` |
| `0.03` | `24` | `24` | `60` | `0.1190121186` | `0.7519732943` | `1.079365119` | `1.082844702` |
| `0.03` | `24` | `24` | `120` | `0.1190121221` | `0.7519732943` | `1.079365132` | `1.082844721` |

---

<a id="p479"></a>
## 3. Package 479: Finite-Width Polarization Shear and Balanced-Pair Cancellation

### 3.1 Tier I — Exact Continuum Theorems (Package 479 `ANGLE.md`, `LIFT.md`, `TURN.md`, `PAIR.md`, `REJECTED.md`)

Keeping the radial width scale $`h = m^{-1/2}`$ ($`X = \sqrt{\gamma}(r - r_*)/h`$, $`\Omega = 2B = \sqrt{1 - 3\nu}`$) in the exact normal frame of the static column, the rotation connection along $`\phi`$ is $`A(r) = a\omega = \omega + r a'/(2a)`$ ($`d = 4R^2/(R^2+r^2)^2, a = 1/(1+d), \omega = -2r^2/(R^2+r^2)`$), expanding around $`r_*`$ as

```math
A(r) = A_* + h K X + O(h^2 X^2), \qquad A_* = -\nu, \qquad K = \frac{A'_* }{\sqrt{\gamma}} = -\frac{\nu(3 - \nu)}{r_*\sqrt{\gamma}},
```

which evaluates to $`K = -11\sqrt{2}/16`$ at $`\nu = 1/4`$. Expanding the two real normal components along the unit direction $`p_\sigma(s)`$ rotated by $`-\sigma A_*s`$ from its reference axis and its quarter-turn (basis $`p_\sigma(s)`$ and $`J p_\sigma(s)`$) with $`\lambda_\sigma m^{-3/2} H(x)e^{i(mx - Bs)} (f_\sigma, h g_\sigma)`$ ($`\epsilon_\sigma = c^2\lambda_\sigma^2/2`$, smooth even $`H`$ supported in $`\lvert x\rvert < w < \pi/4`$, $`\int H^2 = 1`$), the linearized polarization ellipse angle where $`f_\sigma\ne 0`$ in the narrow-contact limit is $`\Theta_\sigma(X) = h\,\mathrm{Re}(g_\sigma/f_\sigma)`$, with integral mean and shear observables (in units of $`h`$)

```math
C_\sigma = \frac{\mathrm{Re}\langle f, g\rangle}{\|f\|^2}, \qquad L_\sigma = \frac{\mathrm{Re}\langle X f, g\rangle}{\langle f, X^2 f\rangle},
```

read relative to solo launches. Here $`v=2\pi j-x-2s`$ is the partner label, $`H(x)=w^{-1/2}H_0(x/w)`$ is real, and the centered data at $`s=-d_0`$, $`w<d_0<\pi-w`$, are $`f=G,\ g=0`$ with free launch velocities. Read the limiting fields by projection on fixed radial windows. The quotient is not a uniform tail estimate.

**Theorem 3.1 (Full-PDE $`O(h)`$ Polarization System and Cycle-Accumulating Spatial Polarization Shear; `ANGLE.md`, `LIFT.md`, `TURN.md`).**
1. *Justification from the unmodified root action:* Conjugating the `Package 476` linear operator into exact normal coordinates yields $`-i\partial_s + \Omega\mathcal{N} + h\mathcal{B}_{\mathrm{sc}} - ih\sigma K X J + O(h^2)`$ (with scalar corrector $`h f_1`$ preserving Schwartz regularity). In the mixed cubic coefficient $`\lambda_\sigma \lambda_{-\sigma}^2`$ at fixed $`M, w`$, the quartic derivative block is strictly diagonal in polarization ($`V_\sigma = 2\epsilon_{-\sigma} H^2(v)\lvert f_{-\sigma}(v)\rvert^2`$ acts identically on $`f_\sigma`$ and $`g_\sigma`$), while (temporarily writing $`F, G`$ for the linear waves on sides $`\sigma, -\sigma`$ — distinct from the Gaussian $`G = e^{-X^2/2}`$ of §1.1 — and $`E = m^{-3/4}`$) the two iterated quadratic channels are subleading: $`u_{2,GG}\partial^2 F`$ has a scalar polarization coefficient (orthogonal to the leading perpendicular test, leaving $`O(m^{-3/4+\xi}) = o(h)`$), and $`u_{2,FG}\partial^2 G`$ carries non-resonant fast symbol $`\pm 4c^2 m^2`$ (giving $`\|\partial u_{2,FG}\|_2 = O(m^{-7/4})`$ and total error $`O(m^{-3/2+\xi}) = o(E h)`$). Thus, in the weak radial sense for every fixed $`M, w`$, the $`O(h)`$ mixed cubic response obeys
```math
i f'_\sigma = (\Omega\mathcal{N} - V_\sigma)f_\sigma, \qquad i g'_\sigma = (\Omega\mathcal{N} - V_\sigma)g_\sigma - i\sigma K X f_\sigma,
```
with zero direct contact-torque term: polarization rotation arises solely because radial deformation transports amplitude into neighbouring radii with different normal-bundle connection $`A(r)`$.
2. *Spatial shear at exact resonance $`\nu = 1/4, \Omega = 1/2`$:* In the subsequent narrow-window limit $`w \to 0`$ (contact factor $`1 + i\epsilon_{-\sigma} W_{-\sigma, j}`$), reading at $`s=M\pi-2w`$ after $`M=4q`$ contacts of equal-work centered Gaussians $`f_\pm = G`$ leaves leading intensity $`\partial_\epsilon\lvert f\rvert^2 = 0`$ even pointwise and mean angle $`\partial_\epsilon C_\sigma = 0`$, yet generates an odd spatial polarization shear. After $`M = 4`$ contacts:
```math
\partial_\epsilon(\Theta_\sigma / h)\big|_4 = \frac{\sigma K X}{\Omega}\left[\frac{4(1 - \cos(\Omega d_0))}{3\sqrt{3}}\,e^{X^2/3} - 4e^{-X^2}\right], \qquad \partial_\epsilon L_\sigma(4q) = -\frac{2q\,\sigma K}{\Omega\sqrt{2}}\cos(\Omega d_0).
```
At $`d_0 = \pi/2`$, each 4-contact cycle adds $`\frac{11\sqrt{2}}{8}\sigma`$ (`1.944543648` for $`\sigma = +1`$) to the shear slope, while the three-point second difference $`\big[\partial_\epsilon(\Theta_+/h)\big]_{X=1} - 2\big[\partial_\epsilon(\Theta_+/h)\big]_{X=1/2} + \big[\partial_\epsilon(\Theta_+/h)\big]_{X=0}`$ (`-3.331566469` at $`M = 4`$) eliminates constant rotations and the affine corrections induced by small time shifts, center shifts and radial rescalings at this order. The shear persists on exact resonance and is an internal deformation rather than a detuning-sign-selecting restoring force.

**Theorem 3.2 (Weighted Mean-Angle Conservation Law and Offset-Pair Geometric Turn; `PAIR.md`, `REJECTED.md`).**
For smooth rapidly decreasing normalized radial profiles with zero initial perpendicular component and works $`\epsilon_\pm`$ in the coupled $`O(h)`$ system, Ehrenfest differentiation gives $`C'_\sigma = -\sigma K q_\sigma`$, $`q'_\sigma = \Omega p_\sigma^{\mathrm{rad}}`$, and $`(p_\sigma^{\mathrm{rad}})' = -\Omega q_\sigma + \int \lvert f_\sigma\rvert^2 \partial_X V_\sigma\,dX/\sqrt{\pi}`$. With $`q_\sigma=\langle f_\sigma,X f_\sigma\rangle`$ and $`p_\sigma^{\rm rad}=\langle f_\sigma,P f_\sigma\rangle`$, average the differences below over the angular label with weight $`H^2(x)\,dx`$, using the same axial window. The substitution $`x\leftrightarrow v`$ preserves the measure up to orientation. Integrating $`\partial_X(\lvert f_+\rvert^2\lvert f_-\rvert^2)`$ by parts yields exact weighted conservation relative to solo launches:
```math
\epsilon_+ \Delta q_+ + \epsilon_- \Delta q_- = 0, \qquad \epsilon_+ \Delta C_+ - \epsilon_- \Delta C_- = 0.
```
These identities are exact for the coupled system. Only the first mixed coefficient is proved here for the full PDE. At **equal works** ($`\epsilon_+ = \epsilon_-`$), the mean relative polarization angle shift vanishes identically even when profiles are radially offset. For offset coherent Gaussians $`f_\pm^0 = G(X - q_\pm^0)`$ ($`b = q_+^0 - q_-^0`$) prepared untilted at contact by inverse free evolution, with **unequal works**, at first mixed order in the narrow-contact limit after a free interval $`T`$ following the first contact ($`J_b = -b e^{-b^2/2}/\sqrt{2}`$):
```math
\Delta(\Theta_+^{\mathrm{mean}} - \Theta_-^{\mathrm{mean}}) = -h\,\frac{K}{\Omega}(\epsilon_- - \epsilon_+) J_b (1 - \cos(\Omega T)),
```
which reverses sign under reversing $`b`$ or swapping works and vanishes identically once the center-motion prediction is subtracted — establishing a purely geometric response to prepared asymmetry without autonomous sign selection.

### 3.2 Tier II — Verified Numerical Certificates (Tables 4–7)

*Preserved refinement record (`packet_479/TEST.md`):* Independent two-circular-component matrix propagation ($`H_\pm = \Omega\mathcal{N} \pm h\sigma K X`$) verified all `18` error groups. The finite-duration check originally stopped at $`w = 0.00625`$ (where `slope` differed from the $`w \to 0`$ limit by `0.0121`) and was extended down to $`w = 0.0001953125`$, confirming monotone convergence to within `3.634e-04` (`slope`), `6.733e-04` (`curve`), and `6.321e-04` (`density`).

**Table 4 (Package 479 — Centered-Pair Polarization Shear, Nonlinear Curvature, and Mean Cancellation Across $`\sigma = \pm 1`$ and $`M \in \{1, 2, 3, 4, 8\}`$ (`center`)).**
*Evaluated at `n = 80, h = 0.001, d_0 = pi/2, K = -0.9722718241`. Mean angle cancels to `5.367e-18`; shear slope doubles from `1.944527289` (`M = 4`) to `3.889054579` (`M = 8`, exact `1.944543648` and `3.889087297`), with opposite signs for $`\sigma = \pm 1`$ and vanishing leading density shift. Audit maxima (`packet_479/raw/data.json`): `K` $`\le 5.552 \times 10^{-16}`$, `slope` $`\le 4.866 \times 10^{-5}`$, `curve` $`\le 1.256 \times 10^{-4}`$, `density` $`\le 9.082 \times 10^{-6}`$, `cancel` $`\le 5.367 \times 10^{-18}`$, `cycle` $`\le 3.272 \times 10^{-5}`$.*

| Dir. $`\sigma`$ | $`M`$ | Mean `mean` | Shear `slope` | 2nd Diff. `curve` | Max `density` |
|---:|---:|---:|---:|---:|---:|
| `1` | `1` | `-3.90045569e-18` | `-2.347243201` | `-0.3944215454` | `2.302106021e-06` |
| `1` | `2` | `-5.366954176e-18` | `0.4026795184` | `-3.590597585` | `9.081815594e-06` |
| `1` | `3` | `-1.571988291e-18` | `1.944527289` | `-3.331503707` | `3.923772565e-06` |
| `1` | `4` | `-2.108282716e-19` | `1.944527289` | `-3.331503707` | `3.923772565e-06` |
| `1` | `8` | `-4.213347e-19` | `3.889054579` | `-6.663007414` | `7.847545129e-06` |
| `-1` | `1` | `3.90045569e-18` | `2.347243201` | `0.3944215454` | `2.302106021e-06` |
| `-1` | `2` | `5.366954176e-18` | `-0.4026795184` | `3.590597585` | `9.081815594e-06` |
| `-1` | `3` | `1.571988291e-18` | `-1.944527289` | `3.331503707` | `3.923772565e-06` |
| `-1` | `4` | `2.108282716e-19` | `-1.944527289` | `3.331503707` | `3.923772565e-06` |
| `-1` | `8` | `4.213347e-19` | `-3.889054579` | `6.663007414` | `7.847545129e-06` |

**Table 5 (Package 479 — Sensitivity to Basis Size $`n`$, Width Parameter $`h`$, and Zero-Coupling Control $`K = 0`$ at $`M = 4, \sigma = +1`$ (`controls`)).**
*Confirms $`O(h^2)`$ finite-difference scaling of `slope` (`1.944542626` at `h = 0.00025` vs. exact `1.944543648`) and `curve` (`-3.331562546` vs. `-3.331566469`), basis stability from `n = 40 -> 80`, and exact zero shear/curvature when $`K = 0`$. Audit maxima (`packet_479/raw/data.json`): `slope scaled` $`\le 1.636 \times 10^{1}`$, `cut` $`\le 6.277 \times 10^{-5}`$, `curve scaled` $`\le 6.277 \times 10^{1}`$, `no coupling` `0` (exact).*

| Basis $`n`$ | Width $`h`$ | Coupling $`K`$ | Shear `slope` | 2nd Diff. `curve` | Max `density` |
|---:|---:|---:|---:|---:|---:|
| `20` | `0.001` | `-0.9722718241` | `1.944527289` | `-3.334918544` | `3.899641538e-06` |
| `40` | `0.001` | `-0.9722718241` | `1.944527289` | `-3.331521796` | `3.923769234e-06` |
| `60` | `0.001` | `-0.9722718241` | `1.944527289` | `-3.331503706` | `3.923772596e-06` |
| `80` | `0.02` | `-0.9722718241` | `1.938008305` | `-3.306538769` | `0.001562046629` |
| `80` | `0.01` | `-0.9722718241` | `1.94290826` | `-3.325295072` | `0.0003919135075` |
| `80` | `0.005` | `-0.9722718241` | `1.944134704` | `-3.329997714` | `9.806619513e-05` |
| `80` | `0.00025` | `-0.9722718241` | `1.944542626` | `-3.331562546` | `2.452385318e-07` |
| `80` | `0.001` | `0` | `0` | `0` | `6.411884296e-16` |

**Table 6 (Package 479 — Offset-Pair Mean Polarization Rotation Across $`q = -\mathrm{peer} \in \{-0.5, -0.25, 0, 0.25, 0.5\}`$, $`\sigma = \pm 1`$, and $`h \in \{0.004, 0.001\}`$ (`pairs`)).**
*Both propagation directions produce identical normalized mean shifts per unit partner work (`0.83398471` at $`b = -1`$, `-0.83398471` at $`b = +1`$, exact `-0.8339796571`), so equal works cancel to `2.443e-15`, `2:1` work ratio yields `-0.83398471` (`2 to 1` $`\le 5.053 \times 10^{-6}`$), and reversing $`b`$ flips sign identically. Audit maxima (`packet_479/raw/data.json`): `offset` $`\le 8.083 \times 10^{-5}`$, `equal work` $`\le 2.443 \times 10^{-15}`$, `2 to 1` $`\le 5.053 \times 10^{-6}`$, `reflection` $`\le 2.443 \times 10^{-15}`$.*

| Center $`q`$ | Partner `peer` | Dir. $`\sigma`$ | Width $`h`$ | Mean `mean` |
|---:|---:|---:|---:|---:|
| `-0.5` | `0.5` | `1` | `0.004` | `0.8340604869` |
| `0.5` | `-0.5` | `-1` | `0.004` | `0.8340604869` |
| `-0.5` | `0.5` | `1` | `0.001` | `0.83398471` |
| `0.5` | `-0.5` | `-1` | `0.001` | `0.83398471` |
| `-0.25` | `0.25` | `1` | `0.004` | `0.6067507773` |
| `0.25` | `-0.25` | `-1` | `0.004` | `0.6067507773` |
| `-0.25` | `0.25` | `1` | `0.001` | `0.6067187561` |
| `0.25` | `-0.25` | `-1` | `0.001` | `0.6067187561` |
| `0` | `0` | `1` | `0.004` | `-9.274164621e-18` |
| `0` | `0` | `-1` | `0.004` | `9.274164621e-18` |
| `0` | `0` | `1` | `0.001` | `-9.487114643e-18` |
| `0` | `0` | `-1` | `0.001` | `9.487114643e-18` |
| `0.25` | `-0.25` | `1` | `0.004` | `-0.6067507773` |
| `-0.25` | `0.25` | `-1` | `0.004` | `-0.6067507773` |
| `0.25` | `-0.25` | `1` | `0.001` | `-0.6067187561` |
| `-0.25` | `0.25` | `-1` | `0.001` | `-0.6067187561` |
| `0.5` | `-0.5` | `1` | `0.004` | `-0.8340604869` |
| `-0.5` | `0.5` | `-1` | `0.004` | `-0.8340604869` |
| `0.5` | `-0.5` | `1` | `0.001` | `-0.83398471` |
| `-0.5` | `0.5` | `-1` | `0.001` | `-0.83398471` |

**Table 7 (Package 479 — Finite Angular Contact Duration Convergence Across $`w \in [0.0001953125, 0.1]`$ and $`N \in \{24, 48\}`$ at $`M = 4, \sigma = +1, n = 48, h = 0.001`$ (`widths`)).**
*Duhamel integration over realistic finite angular contacts converges smoothly to the narrow-contact limits `1.944543648` (`slope`), `-3.331566469` (`curve`), and `0` (`density`), reaching `1.944907047`, `-3.330893194`, and `0.0006320840565` at $`w = 0.0001953125`$. Audit maxima (`packet_479/raw/data.json`): `duration grid` $`\le 1.475 \times 10^{-7}`$, `narrow slope` $`\le 3.634 \times 10^{-4}`$, `narrow curve` $`\le 6.733 \times 10^{-4}`$, `narrow density` $`\le 6.321 \times 10^{-4}`$.*

| Half-Width $`w`$ | Nodes $`N`$ | Mean `mean` | Shear `slope` | 2nd Diff. `curve` | Max `density` |
|---:|---:|---:|---:|---:|---:|
| `0.1` | `24` | `1.213561243e-19` | `2.128943617` | `-2.434107647` | `0.2989776751` |
| `0.1` | `48` | `2.560589917e-19` | `2.128943617` | `-2.4341075` | `0.2989776499` |
| `0.05` | `24` | `1.771067524e-19` | `2.039284041` | `-3.01477874` | `0.1583423874` |
| `0.05` | `48` | `7.705185705e-20` | `2.039284041` | `-3.01477868` | `0.1583423837` |
| `0.025` | `24` | `1.027464164e-19` | `1.992528298` | `-3.211961269` | `0.0803528579` |
| `0.025` | `48` | `6.191684182e-20` | `1.992528298` | `-3.211961251` | `0.08035285742` |
| `0.0125` | `24` | `-2.081771968e-19` | `1.968681595` | `-3.281997443` | `0.04032716951` |
| `0.0125` | `48` | `-5.543895881e-27` | `1.968681595` | `-3.281997439` | `0.04032716945` |
| `0.00625` | `24` | `-1.780079961e-24` | `1.956642657` | `-3.309374885` | `0.02018303298` |
| `0.00625` | `48` | `1.720216898e-19` | `1.956642657` | `-3.309374884` | `0.02018303297` |
| `0.0015625` | `24` | `1.921826978e-19` | `1.947563271` | `-3.326469521` | `0.005048136037` |
| `0.0015625` | `48` | `-1.557386455e-19` | `1.947563271` | `-3.326469521` | `0.005048136037` |
| `0.000390625` | `24` | `4.072992703e-23` | `1.94528673` | `-3.330276874` | `0.001262961275` |
| `0.000390625` | `48` | `2.980045579e-19` | `1.94528673` | `-3.330276874` | `0.001262961275` |
| `0.0001953125` | `24` | `-2.107876749e-19` | `1.944907047` | `-3.330893194` | `0.0006320840565` |
| `0.0001953125` | `48` | `1.926817133e-19` | `1.944907047` | `-3.330893194` | `0.0006320840565` |

---

<a id="p480"></a>
## 4. Package 480: Exact Mirror Obstruction, Phase-Driven Centre Splitting, and Timing-Independent Mismatch Growth

### 4.1 Tier I — Exact Continuum Theorems (Package 480 `SYMMETRY.md`, `PASS.md`, `GAP.md`, `TIMING.md`, `ALL.md`, `LIMIT.md`, `SLOW.md`, `REJECTED.md`)

Testing whether common detuning $`B - 1/4`$ can spontaneously generate the work-and-center product of Theorem 3.2 requires separating exact mirror symmetry of the full PDE from small asymmetric phase perturbations.

**Theorem 4.1 (Exact Full-PDE Mirror Symmetry Obstruction and Phase-Driven Centre Separation; `SYMMETRY.md`, `PASS.md`, `LIMIT.md`, `ALL.md`).**
1. *Exact mirror obstruction in unmodified $`\mathcal{L}_0`$:* On the straight column section $`w = (x+iy)/R`$ inside the causal cone away from exterior closure, the combined spatial-and-target reflection $`S: (\phi, w) \mapsto (-\phi, \bar w)`$ preserves $`\mathcal{L}_0`$ and the static background while swapping counterpropagating waves. By uniqueness of smooth full-PDE evolution, mirror-symmetric Cauchy data satisfy
```math
E_+ = E_-, \qquad \int_+ F(r, z) e\,d^3x = \int_- F(r, z) e\,d^3x
```
for every scalar weight $`F(r, z)`$ across mirror windows — holding for **every** common detuning $`B - 1/4`$ and an entire family of initial relative polarization angles $`(\cos\theta, \pm\sin\theta)`$ (local symmetry on the causal cone, NOT global reflection of a compact $`\lvert H\rvert = 1`$ map which flips Hopf index). On fixed smooth horizons with smooth mirror windows and center denominators bounded away from zero, under an odd perturbation $`\delta`$, work difference and center difference are each $`O(\delta)`$, so their product is $`O(\delta^2)`$ (even in $`\delta`$).
2. *Pure-phase centre separation without free drift or work imbalance:* Prepare opposite cubic internal phases $`f_\pm(s_0) = G \exp(\pm i\delta\psi)`$, $`\psi = (2X^3 - 3X)/\sqrt{3} = G_3/G`$, with launch time $`d_0 \in (0, \pi)`$ before the first encounter ($`\theta_j = \Omega(d_0 + j\pi)`$). Use equal amplitudes, disjoint mirror cutoffs, even envelopes, free launch velocities and initial axes related by the simultaneous spatial and target rotation through $`2d_0`$. Even at finite $`m`$, a $`\pi`$-rotation (or $`2d_0`$ rotation for general $`d_0`$) combined with time reversal proves exact equality of initial works and radial distributions, while solo oscillator envelopes keep $`\langle X\rangle = \langle P\rangle = 0`$ at arbitrary $`\delta`$. In the separated limit order of `LIMIT.md` (amplitude/phase derivatives first, then $`m \to \infty`$, then $`w \to 0`$), opposite encounter impulses $`J_j = (\sqrt{6}/2)\sin(3\theta_j)`$ (units $`\epsilon\delta`$) produce, after any full cycle $`M = 4l > 0`$ at $`\Omega = 1/2`$ and elapsed time $`T`$ from launch to a separated reading after the last and before the next contact,
```math
[\epsilon\delta](v + i b) = \frac{i M\sqrt{6}}{2}\,e^{i(\Omega T - 4\theta_0)}
```
($`b = q_+ - q_-`$, $`v = p_+^{\mathrm{rad}} - p_-^{\mathrm{rad}}`$). The state modulus $`M\sqrt{6}/2`$ is strictly invariant under both launch time and reading time: vanishing center separation (e.g., $`d_0 = \pi/6`$ at $`s=(M-1/2)\pi`$) implies maximal velocity tilt and vice versa, while envelope norms remain individually conserved at these orders (closing off the Package 479 product mechanism).

**Theorem 4.2 (Single-Encounter Shrinkage vs. Timing-Independent Full-Cycle Mismatch Growth and Slow-Tangent Invariant; `GAP.md`, `TIMING.md`, `ALL.md`, `SLOW.md`).**
1. *Phase-minimized full-profile mismatch:* Write $`a_\pm = a \pm \delta d + O(\delta^2)`$ ($`a(0) = G, d(0) = i G_3, \langle a, d\rangle = 0`$) so $`\lim_{\delta\to 0}\min_\chi\|a_+ - e^{i\chi} a_-\|^2/(4\delta^2) = \|d\|^2`$. Put $`U_j=U_{\theta_j},\ F=U_j a,\ D=U_j d,\ R_{nm}=\langle G_n,G^2 G_m\rangle`$. Across a short contact, $`\dot a = i U_j^{-1}(\lvert F\rvert^2 F)`$ and $`\dot d = -i U_j^{-1}(F^2\bar D)`$ (including background evolution $`F^2`$). At $`\Omega=1/2`$ and first order, $`[\epsilon]\|d\|^2 = -2 R_{33}\sum_j \sin(6\theta_j)`$ ($`R_{33} = 5/(16\sqrt{2})`$): at $`d_0 = \pi/6`$, the first encounter strictly **shrinks** the mismatch by $`-5/(8\sqrt{2}) = -0.4419417382`$ (driven by opposite partner intensities; vanishing in the shared-intensity control), while the second encounter cancels the linear gain identically.
2. *Strict positive growth on every full cycle for ALL launch times $`d_0 \in (0, \pi)`$:* On any $`M = 4l > 0`$ at $`\Omega = 1/2`$, setting $`S_1 = \sum_{n\equiv 1\pmod 4} R_{n3}^2`$ ($`R_{2j+1, 3}^2 = \frac{(2j+1)!(2j+3)^2}{96\cdot 2^{4j+1}(j!)^2}`$) and $`A_1 = \int G_3^2 G e^{-X^2/6}\,dX/\sqrt{3\pi} = 9/(25\sqrt{5})`$,
```math
[\epsilon^2]\|d\|^2 = 2M^2 S_1 + 2 M A_1 \cos(3d_0) > 0, \qquad [\epsilon^2]\lvert\langle G_3, d\rangle\rvert^2 = M^2 S_1 + 2 M A_1 \cos(3d_0) > 0.
```
Even retaining only $`n = 1, 5, 9`$ gives $`S_1 > 0.0828`$, whence $`4 S_1 > 0.3312 > 2 A_1 = 18/(25\sqrt{5}) \approx 0.3220`$: no launch phase $`d_0`$ (including the minimizing choice $`d_0 = \pi/3`$, $`\cos(3d_0) = -1`$) converts single-contact shrinkage into full-cycle reduction, even within the original $`G_3`$ mode alone.
3. *Exact sector-difference invariant of the reduced slow-tangent ODE:* In the separate finite-window slow-averaged tangent system (`SLOW.md`, unproved for full $`\mathcal{L}_0`$ at slow times) over a freely evolving $`0 \pmod 4`$ background $`b`$, the complex-linear part preserves each mod-4 sector norm while the antilinear coupling exchanges sectors `1` and `3` equally, conserving
```math
\|d_{[3]}\|_p^2 - \|d_{[1]}\|_p^2 = 1, \qquad \|d\|_p^2 = 1 + 2\|d_{[1]}\|_p^2 \ge 1
```
for every detuning $`k`$ on the existence interval (becoming strictly $`> 1`$ for sufficiently small $`\tau>0`$ via $`\lvert\partial_\tau d_1(0)\rvert = \lvert R_{13}\rvert\lvert\int p(v)e^{iv}\,dv\rvert > 0`$).

### 4.2 Tier II — Verified Numerical Certificates (Tables 8–11)

*Preserved bug-fix and post-check strengthening record (`packet_480/TEST.md`, `packet_480/ALL.md`):* An initial slow-ODE script mistakenly routed the antilinear conjugate output into the same mod-4 sector as its input, leaving sector 1 identically zero and violating the difference invariant by `0.55`; it was rejected and replaced by explicit 4-phase averaging (`difference invariant` $`\le 2.712 \times 10^{-10}`$). The additional launch-time runs (`den = 3, 4, 5, 9` in Table 10) were added in a separate recorded stage (`e6af4a612`) after the preregistered `den = 2, 6` tests to verify the post-check analytical strengthening `ALL.md`.

**Table 8 (Package 480 — Short-Contact Mismatch Drift, Full-Cycle Growth, and Centre/Momentum Splitting at $`d_0 = \pi/2, \pi/6`$ (`test` finest slice: `N = 1024, delta = 0.00025, step = 0.0005`)).**
*At $`M = 1`$, `drift` flips sign from `+0.4419415131` ($`\pi/2`$) to `-0.4419416947` ($`\pi/6`$, coefficients $`\pm 5/(8\sqrt{2})\approx\pm 0.4419417382`$ in that order); at $`M = 2`$, linear drift cancels; at $`M = 4, 8`$, quadratic `growth` (`2.681139354`, `10.72454256`) and `third` (`1.340568406`, `5.362265645`) are strictly positive and equal for both timings while `sep` and `tilt` swap `±4.898977` / `±9.797951` (length $`M\sqrt{6}/2`$). Audit maxima (`packet_480/raw/data.json`): `free centre` $`\le 1.969 \times 10^{-16}`$, `wave norm` $`\le 1.111 \times 10^{-15}`$, `first order` $`\le 1.293 \times 10^{-5}`$, `separation` $`\le 1.402 \times 10^{-5}`$, `tilt` $`\le 1.794 \times 10^{-5}`$, `gap growth` $`\le 6.205 \times 10^{-5}`$, `original mode` $`\le 3.666 \times 10^{-5}`$.*

| $`\pi/d_0`$ | $`M`$ | Linear `drift` | Quad. `growth` | Mode-3 `third` | Centre `sep` | Mom. `tilt` |
|---:|---:|---:|---:|---:|---:|---:|
| `2` | `1` | `0.4419415131` | `0.2993662349` | `0.1985110991` | `1.224744547` | `1.224744546` |
| `2` | `2` | `2.231287377e-07` | `0.670285107` | `0.3351422637` | `2.449488937` | `-1.546679934e-07` |
| `2` | `4` | `8.928812134e-07` | `2.681139354` | `1.340568406` | `-4.898977368` | `6.191686422e-07` |
| `2` | `8` | `3.571241303e-06` | `10.72454256` | `5.362265645` | `-9.797950681` | `2.476480348e-06` |
| `6` | `1` | `-0.4419416947` | `0.2993668438` | `0.1985113998` | `1.224744782` | `1.224744782` |
| `6` | `2` | `-2.562679957e-06` | `0.6702883835` | `0.3351444575` | `3.038362895e-06` | `-2.449486526` |
| `6` | `4` | `-5.571783035e-06` | `2.681151084` | `1.340576385` | `-6.38622461e-06` | `4.898972545` |
| `6` | `8` | `-1.292897855e-05` | `10.72458558` | `5.362294796` | `-1.401049283e-05` | `9.797941037` |

**Table 9 (Package 480 — Grid, Phase-Step, Contact-Step Sensitivity, and Shared-Intensity (`common = 1`) Controls at $`M = 8`$ (`test` $`M = 8`$ slice)).**
*Shared-intensity (`common = 1`) eliminates both linear and quadratic mismatch growth (`common control` $`\le 1.190 \times 10^{-7}`$), proving opposite partner intensities drive the mismatch evolution. Audit maxima (`packet_480/raw/data.json`): `common control` $`\le 1.190 \times 10^{-7}`$, `spatial grid` $`\le 2.063 \times 10^{-7}`$, `phase step` $`\le 5.056 \times 10^{-4}`$, `contact step` $`\le 2.339 \times 10^{-4}`$, `joint refinement` $`\le 1.844 \times 10^{-4}`$.*

| $`\pi/d_0`$ | Grid $`N`$ | $`\delta`$ | Step | Common | Linear `drift` | Quad. `growth` | Centre `sep` | Mom. `tilt` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `2` | `256` | `0.001` | `0.002` | `0` | `5.713557111e-05` | `10.72361893` | `-9.797826334` | `3.962584193e-05` |
| `2` | `512` | `0.001` | `0.002` | `0` | `5.713562035e-05` | `10.72361891` | `-9.797826334` | `3.962577673e-05` |
| `2` | `512` | `0.0005` | `0.002` | `0` | `5.713617685e-05` | `10.72412449` | `-9.797857567` | `3.962591382e-05` |
| `2` | `512` | `0.0005` | `0.001` | `0` | `1.428433938e-05` | `10.72435819` | `-9.797925813` | `9.90662038e-06` |
| `2` | `1024` | `0.0005` | `0.001` | `0` | `1.42843255e-05` | `10.72435821` | `-9.797925813` | `9.906602378e-06` |
| `2` | `1024` | `0.00025` | `0.0005` | `0` | `3.571241303e-06` | `10.72454256` | `-9.797950681` | `2.476480348e-06` |
| `2` | `512` | `0.0005` | `0.001` | `1` | `-7.538414337e-11` | `8.926193118e-08` | `-4.898971888` | `4.953408417e-06` |
| `6` | `256` | `0.001` | `0.002` | `0` | `-0.0002068412304` | `10.72429677` | `-0.0002241793392` | `9.797672021` |
| `6` | `512` | `0.001` | `0.002` | `0` | `-0.0002068412474` | `10.72429677` | `-0.0002241793526` | `9.797672021` |
| `6` | `512` | `0.0005` | `0.002` | `0` | `-9.456426553e-05` | `10.72429399` | `-8.5764317e-05` | `9.797818989` |
| `6` | `512` | `0.0005` | `0.001` | `0` | `-5.171445372e-05` | `10.72452788` | `-5.604507122e-05` | `9.797887233` |
| `6` | `1024` | `0.0005` | `0.001` | `0` | `-5.171446515e-05` | `10.72452768` | `-5.604503681e-05` | `9.797887233` |
| `6` | `1024` | `0.00025` | `0.0005` | `0` | `-1.292897855e-05` | `10.72458558` | `-1.401049283e-05` | `9.797941037` |
| `6` | `512` | `0.0005` | `0.001` | `1` | `-6.106226635e-12` | `1.189048859e-07` | `-2.802261544e-05` | `4.898952599` |

**Table 10 (Package 480 — Timing-Independent Full-Cycle Growth Across Additional Launch Phases $`d_0 = \pi/\mathrm{den}`$, `den` $`\in \{3, 4, 5, 9\}`$, `N = 1024, delta = 0.00025, step = 0.0005` (`extra`)).**
*Even at the minimizing timing $`d_0 = \pi/3`$ (`den = 3`), both full mismatch (`1.393180764` at $`M = 4`$, `8.148660479` at $`M = 8`$) and original $`G_3`$ growth (`0.05260433733`, `2.786361102`) stay strictly positive, while $`\sqrt{\mathrm{sep}^2 + \mathrm{tilt}^2} = M\sqrt{6}/2`$ holds uniformly (`4.898979` at $`M = 4`$, `9.797959` at $`M = 8`$). Audit maxima (`packet_480/raw/data.json`): `timing state` $`\le 3.712 \times 10^{-5}`$, `timing growth` $`\le 7.383 \times 10^{-5}`$, `timing original` $`\le 3.770 \times 10^{-5}`$.*

| $`\pi/d_0`$ | $`M`$ | Linear `drift` | Quad. `growth` | Mode-3 `third` | Centre `sep` | Mom. `tilt` |
|---:|---:|---:|---:|---:|---:|---:|
| `3` | `4` | `3.358542666e-06` | `1.393180764` | `0.05260433733` | `-3.464098631` | `3.464104537` |
| `3` | `8` | `6.71694611e-06` | `8.148660479` | `2.786361102` | `-6.92819527` | `6.928207082` |
| `4` | `4` | `-8.619470693e-07` | `1.770425947` | `0.429846752` | `-1.874758111` | `4.526066415` |
| `4` | `8` | `-2.986615844e-06` | `8.903156961` | `3.540848199` | `-3.749515815` | `9.052129557` |
| `5` | `4` | `-3.989120811e-06` | `2.283150914` | `0.9425734322` | `-0.7663726844` | `4.838660808` |
| `5` | `8` | `-9.676574431e-06` | `9.928598407` | `4.566296797` | `-1.532745956` | `9.677317806` |
| `9` | `4` | `-6.293580102e-06` | `3.325124462` | `1.984556206` | `1.267937855` | `4.732039176` |
| `9` | `8` | `-1.413332895e-05` | `12.01250594` | `6.650239758` | `2.535873465` | `9.464074116` |

**Table 11 (Package 480 — Reduced Slow-Tangent Sector-Difference Invariant $`\|d_{[3]}\|_p^2 - \|d_{[1]}\|_p^2 = 1`$ Across $`k \in \{-0.03, 0, +0.03\}`$ (`slow` finest and convergence slices)).**
*Sector `1` activates immediately at $`\tau = 0.0125`$ (`~1.201e-05`) and reaches `0.07857760487`, `0.06832730078`, `0.04562054078` at $`\tau = 1`$, pushing total squared mismatch to `1.157155`, `1.136655`, `1.091241` while `three - one = 1` holds to `2.712e-10`. Audit maxima (`packet_480/raw/data.json`): `background norm` $`\le 4.250 \times 10^{-10}`$, `difference invariant` $`\le 2.712 \times 10^{-10}`$, `cut 11 to 19` $`\le 8.928 \times 10^{-4}`$, `cut 19 to 27` $`\le 3.801 \times 10^{-5}`$, `angular grid` $`\le 4.000 \times 10^{-8}`$, `slow time step` $`\le 2.956 \times 10^{-9}`$.*

| $`k`$ | `cut` | $`n_x`$ | Steps | Time $`\tau`$ | Sector-1 `one` | Sector-3 `three` | Mode-3 `leading` | Bg. `norm` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `-0.03` | `11` | `12` | `40` | `1` | `0.07778123051` | `1.077781231` | `1.077206141` | `4.249555152e-10` |
| `-0.03` | `19` | `12` | `40` | `1` | `0.07856812739` | `1.078568128` | `1.077926201` | `4.204088189e-10` |
| `-0.03` | `27` | `12` | `40` | `1` | `0.07857764191` | `1.078577642` | `1.077936227` | `4.207245663e-10` |
| `-0.03` | `27` | `16` | `40` | `1` | `0.07857760192` | `1.078577602` | `1.077936189` | `4.211591076e-10` |
| `-0.03` | `27` | `16` | `80` | `0` | `0` | `1` | `1` | `0` |
| `-0.03` | `27` | `16` | `80` | `0.0125` | `1.200626163e-05` | `1.000012006` | `1.000012006` | `1.929567617e-13` |
| `-0.03` | `27` | `16` | `80` | `0.5` | `0.01933443446` | `1.019334434` | `1.019286775` | `1.132027805e-11` |
| `-0.03` | `27` | `16` | `80` | `1` | `0.07857760487` | `1.078577605` | `1.077936192` | `2.628641749e-11` |
| `0` | `11` | `12` | `40` | `1` | `0.06739653845` | `1.067396538` | `1.066778085` | `2.548348199e-10` |
| `0` | `19` | `12` | `40` | `1` | `0.06828932818` | `1.068289328` | `1.067534635` | `2.623334883e-10` |
| `0` | `27` | `12` | `40` | `1` | `0.06832733376` | `1.068327334` | `1.067565107` | `2.622213557e-10` |
| `0` | `27` | `16` | `40` | `1` | `0.06832730085` | `1.068327301` | `1.067565076` | `2.633147034e-10` |
| `0` | `27` | `16` | `80` | `0` | `0` | `1` | `1` | `0` |
| `0` | `27` | `16` | `80` | `0.0125` | `1.200599138e-05` | `1.000012006` | `1.000012006` | `1.765254609e-13` |
| `0` | `27` | `16` | `80` | `0.5` | `0.018656244` | `1.018656244` | `1.018606248` | `7.55928653e-12` |
| `0` | `27` | `16` | `80` | `1` | `0.06832730078` | `1.068327301` | `1.067565076` | `1.626476731e-11` |
| `0.03` | `11` | `12` | `40` | `1` | `0.0453728026` | `1.045372803` | `1.045004116` | `3.357019107e-10` |
| `0.03` | `19` | `12` | `40` | `1` | `0.04560628003` | `1.04560628` | `1.045184156` | `3.421489758e-10` |
| `0.03` | `27` | `12` | `40` | `1` | `0.04562054389` | `1.045620544` | `1.045195647` | `3.421467554e-10` |
| `0.03` | `27` | `16` | `40` | `1` | `0.04562054217` | `1.045620542` | `1.045195645` | `3.426781081e-10` |
| `0.03` | `27` | `16` | `80` | `0` | `0` | `1` | `1` | `0` |
| `0.03` | `27` | `16` | `80` | `0.0125` | `1.200525677e-05` | `1.000012005` | `1.000012005` | `1.616484724e-13` |
| `0.03` | `27` | `16` | `80` | `0.5` | `0.01690347117` | `1.016903471` | `1.016860369` | `8.614442493e-12` |
| `0.03` | `27` | `16` | `80` | `1` | `0.04562054078` | `1.045620541` | `1.045195644` | `2.116617992e-11` |

---

<a id="p481"></a>
## 5. Package 481: Zero-Imbalance Transverse Pendulum, Synchronized Compression, and Filled-Ring Phase Locking

### 5.1 Tier I — Exact Continuum Theorems (Package 481 `CONTACT.md`, `PENDULUM.md`, `RING.md`, `LOCK.md`, `NONLINEAR.md`, `REJECTED.md`)

To test whether eliminating the Package 480 invariant $`J = \|d_{[3]}\|^2 - \|d_{[1]}\|^2`$ permits resonance restoration or periodic spatial oscillation, prepare opposite internal phases

```math
f_\pm = G \exp(\pm i\delta\psi_\zeta), \qquad \psi_\zeta = \frac{G_3 + \zeta G_5}{\sqrt{2}\,G}, \qquad \zeta = \pm 1,
```

which carry zero initial radial center, zero mean momentum, identical initial intensities, equal leading works, and exact zero tangent sector imbalance $`J = 0`$ ($`E(0) = \|d\|^2 = 1`$).

**Theorem 5.1 (Zero-Imbalance Drift Bifurcation and Eight-Interval Transverse Pendulum With Synchronized Compression; `CONTACT.md`, `PENDULUM.md`).**
1. *Full-cycle drift sign at $`\Omega = 1/2`$:* In the separated limit order of §4, after $`M = 4l`$ encounters with launch delay $`d_0`$,
```math
[\epsilon]E_M = -2 M \zeta R_{35} \sin(4 d_0), \qquad R_{nm} = \frac{(-1)^{a+m} (2a)!}{\sqrt{2}\,4^a a! \sqrt{n! m!}} \quad (n + m = 2a),
```
with $`R_{35} = -0.1729370595 < 0`$. Thus $`J = 0`$ allows shrinkage ($`\zeta = -1`$) or growth ($`\zeta = +1`$) at $`d_0 = \pi/8`$, and gives zero linear drift at $`d_0 = \pi/4`$ despite $`J = 0`$.
2. *Transverse pendulum on the $`B = 1/8, \nu = 5/16`$ circle ($`\Omega = 1/4, h = \pi/4, d_0 = \pi/2`$):* Without external re-injection, partner encounters impart impulses $`A_l = (a_3\sin 3\theta_l + \zeta a_5\sin 5\theta_l)/\sqrt{2}`$ ($`a_n = -4\sqrt{2} R_{1n}`$; $`a_3 = \sqrt{3/2}, a_5 = -\sqrt{15/32}`$) repeating as $`(-1)^b A(1, 1 - \sqrt{2}, 1 - \sqrt{2}, 1)`$ ($`\theta_l=h(l+1/2),\ A=A_0=\cos(\pi/8)(a_3+\zeta a_5)/\sqrt{2} > 0`$). Writing $`u = (s - s_{\mathrm{first}})/\pi = 4b + j + y/h`$ ($`0 \le y < h`$, $`j \in \{0, 1, 2, 3\}`$), the $`(\epsilon\delta)`$ center $`q(u)`$, momentum $`p(u)=q^\prime(u)/h`$ (right limit at a contact), and $`(\epsilon/(2\sqrt{2}))`$ variance reduction $`w(u)`$ relative to solo evolution at $`\delta=0`$ obey exact piecewise laws:
```math
q(u) = (-1)^b A \cdot \begin{cases} \sin y, & j = 0, \\ (\cos y + (\sqrt{2} - 1)\sin y)/\sqrt{2}, & j = 1, \\ \sin(h - y), & j = 2, \\ 0, & j = 3, \end{cases} \qquad w(u) = \begin{cases} \sin 2y, & j = 0, \\ \cos 2y + \sin 2y, & j = 1, \\ \cos 2y, & j = 2, \\ 0, & j = 3. \end{cases}
```
At these orders for any fixed number of blocks, free turning points occur strictly **between** contacts at $`u = 1.5 + 4b`$ ($`p = 0, q'' = -h^2 q`$, $`\langle X\rangle_+ \sim (-1)^b \epsilon\delta(a_3 + \zeta a_5)/2`$) simultaneously with strict maximum compression $`\Delta\mathrm{Var}_+ X \sim -\epsilon/2`$ ($`w = \sqrt{2}`$), followed by exact simultaneous quiet pauses $`q = p = w = 0`$ throughout $`3 \le u \bmod 4 < 4`$. The free variance correction is lower order for $`\delta^2=o(\epsilon)`$. The controls show: (i) at $`\delta = 0`$, compression persists at $`q \equiv 0`$; (ii) without partner interaction, both vanish; (iii) shifting launch to $`d_0 = \pi/3`$ separates turn from peak compression; and (iv) on the prior $`\Omega = 1/2, d_0 = \pi/2`$ circle, the same inputs grow linearly as $`q(4b) = -2b\tilde A, p(4b) = (2b+1)\tilde A`$ with $`\tilde A = (a_3 - \zeta a_5)/2`$.

**Theorem 5.2 (Polarized Non-Uniformity Obstruction, Filled-Ring Phase Criterion, and Conditional Nonlinear Convergence; `RING.md`, `LOCK.md`, `NONLINEAR.md`).**
1. *No open-neighborhood contraction on $`J = 0`$:* Polarizing the Package 480 tangent invariant over two odd tangent solutions on the same background $`d, h`$ gives $`\|d(\tau)\|\|h(\tau)\| \ge \lvert\mathrm{Re}(\langle d_{[3]}, h_{[3]}\rangle - \langle d_{[1]}, h_{[1]}\rangle)\rvert_0`$, proving that decay of one nonzero $`J = 0`$ perturbation forces growth of a partner perturbation; no open neighborhood on $`J = 0`$ can contract simultaneously.
2. *Filled-ring averaged envelope model (`p = 1/(2π)`, separate from full $`\mathcal{L}_0`$ at slow times):* Return to $`B=1/4+\epsilon k,\ \tau=\epsilon s/\pi`$. The two participants obey $`i\partial_\tau b_\pm=2\pi k\mathcal N b_\pm-T(b_\pm,b_\mp)`$, with the operator of Theorem 2.2 integrated over the circle, first input in the linear slot and second inside the squared modulus. In the basis $`G_n e^{iqx}`$ use squared norm $`\sum_{n,q}(1+n+q^2)^h\lvert b_{nq}\rvert^2`$ for even integer $`h\ge4`$. Averaging continuous contacts yields an exact finite-amplitude invariant $`\mathcal{L} = \sum_{\pm, n, q}(n + 2q)\lvert b_{\pm, nq}\rvert^2 = \mathrm{const}`$ and closed two-mode linearization $`d = e^{-2ix}(a G_3 + b G_5)`$ about the common rotating Gaussian. For $`E=\lvert a\rvert^2+\lvert b\rvert^2>0`$, $`J=\lvert a\rvert^2-\lvert b\rvert^2=0`$, and $`\phi=\arg(ab)`$, this pair obeys
```math
\dot E/E = -2C\sin\phi, \qquad \dot\phi = -2(S + C\cos\phi), \qquad E(S + C\cos\phi) = \mathrm{const} \qquad \bigl(C = R_{35} < 0,\; S = (D_3 + D_5)/2,\; D_n = 2\pi k n + r_0 - R_{nn}\bigr).
```
For $`\lvert S\rvert > \lvert C\rvert`$, $`E`$ beats periodically with period $`\pi/\sqrt{S^2 - C^2}`$ and positive lower bound; for $`\lvert S\rvert < \lvert C\rvert`$ ($`\gamma = \sqrt{C^2 - S^2}`$), $`E/E(0) = e^{-2\gamma\tau}`$ decays exponentially along the unique phase ray $`\bar b/a = (-S - i\gamma)/C`$ while a phase offset $`0<\lvert\Delta\rvert<\pi/2`$ from that ray at $`S = 0`$ gives a minimum of the ratio $`E/E(0)`$ equal to $`\lvert\sin\Delta\rvert`$ before growing.
3. *Full-linearization spectral gap and conditional nonlinear convergence:* Across ALL radial-angular blocks of the filled-ring linearization at $`S = 0`$, $`\|\exp(tL)\| \le C_h e^{\rho\lvert t\rvert}`$ with $`\rho = R_{22} = 3/(8\sqrt{2}) = 0.2651650429 < 2\lvert R_{35}\rvert = 2\gamma = 0.3458741191`$. Consequently, (a) for small positive $`\delta`$ along the decaying direction $`z_*=(d,-d)`$ in the rotating frame, unadjusted normalized data track $`\delta z_*`$ with error $`O(\delta^2 e^{\rho\tau})`$ on $`0 \le \tau \le \log(1/\delta)/(2(\rho + \gamma))`$, and (b) with a tailored $`O(\delta^2)`$ initial correction (zero subsequent forcing), contraction of $`r(t) = -\int_t^\infty e^{(t-s)L} F(\delta z_*(s) + r(s))\,ds`$ yields an exact asymptotically converging nonlinear solution $`u(t) = \delta z_*(t) + O(\delta^2 e^{-2\gamma t})`$ in the averaged ring model (without establishing an open basin of attraction).

### 5.2 Tier II — Verified Numerical Certificates (Tables 12–17)

*Preserved diagnostic and sign-fix records (`packet_481/TEST.md`):* (i) In the added $`\Omega = 1/2`$ comparison check, an initial script mistakenly wrote $`+\zeta a_5`$ instead of $`-\zeta a_5`$ for the second impulse and failed verification; direct evaluation $`\sin(15\pi/4) = -1/\sqrt{2}`$ fixed the check script (`previous` $`\le 8.004 \times 10^{-6}`$) without modifying the derivation or data generator. (ii) Coarse `cut = 36` `contact 36` error (`0.007081`) exceeded the fine `0.002` target and was separated in `audit.py` from fine `cut = 56` (`contact 56` $`\le 4.435 \times 10^{-4}`$).

**Table 12 (Package 481 — Zero-Imbalance Separated-Contact Mismatch Drift at $`\Omega = 1/2, \mathrm{cut} = 56`$ (`contact` fine non-common slice)).**
*At $`d_0 = \pi/8`$, $`\zeta = -1`$ shrinks mismatch (`-1.383488624`, `-2.766976851`) while $`\zeta = +1`$ enlarges it (`+1.38327505`, `+2.766549525`, exact $`\mp 1.383496476, \mp 2.766992953`$); at $`d_0 = \pi/4`$, linear drift vanishes despite $`J = 0`$. Audit maxima (`packet_481/raw/data.json`, all `32` rows): `contact 36` $`\le 7.081 \times 10^{-3}`$, `contact 56` $`\le 4.435 \times 10^{-4}`$.*

| $`\pi/d_0`$ | $`M`$ | Sign $`\zeta`$ | Linear `drift` |
|---:|---:|---:|---:|
| `8` | `4` | `-1` | `-1.383488624` |
| `8` | `8` | `-1` | `-2.766976851` |
| `4` | `4` | `-1` | `4.487709315e-06` |
| `4` | `8` | `-1` | `8.97081387e-06` |
| `8` | `4` | `1` | `1.38327505` |
| `8` | `8` | `1` | `2.766549525` |
| `4` | `4` | `1` | `0.0001726037735` |
| `4` | `8` | `1` | `0.0003451980581` |

**Table 13 (Package 481 — Transverse Pendulum Coefficients and Finite-Profile Moments at $`\Omega = 1/4, \zeta = -1, d_0 = \pi/2`$ (`spatial` fine slice, half-integer $`u`$)).**
*Free turning points at $`u = 1.5, 5.5, 9.5, 13.5`$ achieve `q = +0.9547034141`, `-0.9547034097`, `+0.9547033875`, `-0.9547033538` (exact $`\pm 0.9546990341`$) with peak compression `w = 1.414213561` (`V = 0.4999380043` vs. `0.5` at finite $`\epsilon = 0.000125, \delta = 0.00025`$), alternating with exact quiet pauses at $`u = 3.5, 7.5, 11.5, 15.5`$. Audit maxima (`packet_481/raw/data.json`, across all `5` `spatial` series): `free` $`\le 1.188 \times 10^{-14}`$, `moments 36` $`\le 4.531 \times 10^{-3}`$, `finite center 36` $`\le 4.358 \times 10^{-4}`$, `finite variance 36` $`\le 1.655 \times 10^{-2}`$, `pause 36` $`\le 4.531 \times 10^{-3}`$, `moments 56` $`\le 2.844 \times 10^{-4}`$, `finite center 56` $`\le 6.538 \times 10^{-5}`$, `finite variance 56` $`\le 4.138 \times 10^{-3}`$, `pause 56` $`\le 2.844 \times 10^{-4}`$.*

| $`u`$ | Coeff. $`q`$ | Coeff. $`p`$ | Compr. $`w`$ | Finite $`X`$ | Finite $`P`$ | Variance $`V`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `0.5` | `0.4773495902` | `1.152423854` | `0.7071067812` | `1.491717472e-08` | `3.601324542e-08` | `0.4999690009` |
| `1.5` | `0.9547034141` | `1.022388645e-05` | `1.414213561` | `2.98326523e-08` | `-4.097151234e-12` | `0.4999380043` |
| `2.5` | `0.4773640537` | `-1.152409377` | `0.7071067718` | `1.491325049e-08` | `-3.601452482e-08` | `0.4999690049` |
| `3.5` | `2.044735177e-05` | `-4.41170868e-08` | `-8.468450685e-09` | `-4.454610642e-12` | `-1.358760751e-15` | `0.5000000011` |
| `4.5` | `-0.4773351427` | `-1.152438275` | `0.7071067806` | `-1.49210994e-08` | `-3.601196426e-08` | `0.499968999` |
| `5.5` | `-0.9547034097` | `-3.066757607e-05` | `1.414213557` | `-2.983265211e-08` | `1.229153329e-11` | `0.4999380064` |
| `6.5` | `-0.4773785356` | `1.152394852` | `0.7071067523` | `-1.490932698e-08` | `3.601580273e-08` | `0.4999690111` |
| `7.5` | `-4.088212759e-05` | `1.814552627e-07` | `-3.387757096e-08` | `8.909342189e-12` | `5.811501784e-15` | `0.5000000043` |
| `8.5` | `0.4773207071` | `1.15245264` | `0.70710677` | `1.492502464e-08` | `3.601068159e-08` | `0.4999689992` |
| `9.5` | `0.9547033875` | `5.111581433e-05` | `1.414213551` | `2.983265149e-08` | `-2.048569508e-11` | `0.4999380107` |
| `10.5` | `0.4773930206` | `-1.15238026` | `0.7071067228` | `1.490540345e-08` | `-3.601707844e-08` | `0.4999690195` |
| `11.5` | `6.132437335e-05` | `-3.934230566e-07` | `-7.622736083e-08` | `-1.336410737e-11` | `-1.235999948e-14` | `0.5000000097` |
| `12.5` | `-0.4773062746` | `-1.152466944` | `0.7071067493` | `-1.492894963e-08` | `-3.600939679e-08` | `0.4999690016` |
| `13.5` | `-0.9547033538` | `-7.156301452e-05` | `1.414213542` | `-2.98326506e-08` | `2.867997971e-11` | `0.4999380172` |
| `14.5` | `-0.4774075314` | `1.152365617` | `0.7071066833` | `-1.49014808e-08` | `3.601835275e-08` | `0.49996903` |
| `15.5` | `-8.177015603e-05` | `7.054499945e-07` | `-1.355140521e-07` | `1.781858878e-11` | `2.230047102e-14` | `0.5000000172` |

**Table 14 (Package 481 — Transverse Pendulum Coefficients and Finite-Profile Moments at $`\Omega = 1/4, \zeta = +1, d_0 = \pi/2`$ (`spatial` fine slice)).**
*Confirms the smaller-amplitude pendulum ($`(a_3 + a_5)/2 = 0.2700458373`$, measured `0.2700314286` at $`u = 1.5`$) with identical compression `w = 1.414213561` and identical quiet pauses at $`u = 3.5, 7.5, 11.5, 15.5`$.*

| $`u`$ | Coeff. $`q`$ | Coeff. $`p`$ | Compr. $`w`$ | Finite $`X`$ | Finite $`P`$ | Variance $`V`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `0.5` | `0.1350230777` | `0.3259745504` | `0.7071067812` | `4.219470965e-09` | `1.018670478e-08` | `0.4999690009` |
| `1.5` | `0.2700314286` | `-3.556222954e-05` | `1.414213561` | `8.436895297e-09` | `-4.94239185e-12` | `0.4999380043` |
| `2.5` | `0.1349728013` | `-0.3260247976` | `0.7071067718` | `4.216330913e-09` | `-1.018440137e-08` | `0.4999690048` |
| `3.5` | `-7.109271463e-05` | `3.54776206e-09` | `-8.468450685e-09` | `-2.18632342e-12` | `-1.208836008e-16` | `0.5000000011` |
| `4.5` | `-0.1350733374` | `-0.3259242553` | `0.7071067806` | `-4.222611288e-09` | `-1.018900684e-08` | `0.4999689992` |
| `5.5` | `-0.2700313922` | `0.0001066928729` | `1.414213557` | `-8.436894334e-09` | `1.482764283e-11` | `0.4999380064` |
| `6.5` | `-0.1349225054` | `0.326075008` | `0.7071067523` | `-4.213189758e-09` | `1.018209693e-08` | `0.4999690108` |
| `7.5` | `0.0001421862538` | `-4.634037236e-09` | `-3.387757096e-08` | `4.37313449e-12` | `5.468679231e-17` | `0.5000000043` |
| `8.5` | `0.1351235839` | `0.3258739201` | `0.70710677` | `4.225751024e-09` | `1.019130727e-08` | `0.4999689996` |
| `9.5` | `0.2700313284` | `-0.0001778270698` | `1.414213551` | `8.436892335e-09` | `-2.471324199e-11` | `0.4999380107` |
| `10.5` | `0.1348721952` | `-0.3261251849` | `0.7071067228` | `4.210048e-09` | `-1.017979154e-08` | `0.4999690189` |
| `11.5` | `-0.0002132798794` | `-2.513389947e-09` | `-7.622736083e-08` | `-6.559891199e-12` | `-3.047069445e-16` | `0.5000000097` |
| `12.5` | `-0.1351738151` | `-0.3258235517` | `0.7071067493` | `-4.228890129e-09` | `-1.01936068e-08` | `0.4999690022` |
| `13.5` | `-0.2700312308` | `0.0002489543837` | `1.414213542` | `-8.436889323e-09` | `3.459843155e-11` | `0.4999380171` |
| `14.5` | `-0.1348218725` | `0.326175316` | `0.7071066833` | `-4.206906014e-09` | `1.017748461e-08` | `0.4999690293` |
| `15.5` | `0.0002843687943` | `8.395906502e-09` | `-1.355140521e-07` | `8.746336663e-12` | `5.400449613e-16` | `0.5000000172` |

**Table 15 (Package 481 — Shifted-Launch Extrema-Separation Control at $`\Omega = 1/4, \zeta = -1, d_0 = \pi/3`$ (`spatial` fine slice)).**
*Shifting launch to $`d_0 = \pi/3`$ leaves peak compression `w = 1.414213561` fixed at $`u = 1.5, 5.5, 9.5, 13.5`$ while moving the turning point off $`u = 1.5`$ (`p = +0.02595467035`, `-0.02596502377`, `+0.02597537829`, `-0.02598572978`), demonstrating causal separation of compression and turnaround.*

| $`u`$ | Coeff. $`q`$ | Coeff. $`p`$ | Compr. $`w`$ | Finite $`X`$ | Finite $`P`$ | Variance $`V`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `0.5` | `0.4132978161` | `0.9977891881` | `0.7071067812` | `1.291555668e-08` | `3.118091214e-08` | `0.4999689362` |
| `1.5` | `0.8373464084` | `0.02595467035` | `1.414213561` | `2.616503631e-08` | `8.061608894e-10` | `0.4999379957` |
| `2.5` | `0.4240537776` | `-1.023731352` | `0.7071067718` | `1.32466022e-08` | `-3.199401967e-08` | `0.4999690697` |
| `3.5` | `1.036166001e-05` | `-2.279296802e-09` | `-8.472218907e-09` | `-4.04728047e-12` | `4.122511184e-12` | `0.5000000097` |
| `4.5` | `-0.4132904758` | `-0.9977964674` | `0.7071067806` | `-1.291796874e-08` | `-3.118108629e-08` | `0.4999689343` |
| `5.5` | `-0.8373463709` | `-0.02596502377` | `1.414213557` | `-2.616430567e-08` | `-7.983999927e-10` | `0.4999379979` |
| `6.5` | `-0.4240610944` | `1.023723937` | `0.7071067523` | `-1.324175266e-08` | `3.199620289e-08` | `0.4999690759` |
| `7.5` | `-2.072303379e-05` | `7.978341553e-08` | `-3.388385133e-08` | `8.094294859e-12` | `-8.242498339e-12` | `0.500000013` |
| `8.5` | `0.4132831386` | `0.9978037021` | `0.70710677` | `1.292038079e-08` | `3.118125937e-08` | `0.4999689346` |
| `9.5` | `0.8373463224` | `0.02597537829` | `1.414213551` | `2.616357504e-08` | `7.906393489e-10` | `0.4999380021` |
| `10.5` | `0.4240684268` | `-1.023716465` | `0.7071067228` | `1.32369036e-08` | `-3.199838424e-08` | `0.4999690843` |
| `11.5` | `3.108858961e-05` | `-2.327679119e-07` | `-7.623489728e-08` | `-1.21414256e-11` | `1.236031304e-11` | `0.5000000185` |
| `12.5` | `-0.4132758126` | `-0.9978108911` | `0.7071067493` | `-1.292279316e-08` | `-3.118143074e-08` | `0.499968937` |
| `13.5` | `-0.8373462619` | `-0.02598572978` | `1.414213542` | `-2.616284366e-08` | `-7.828784899e-10` | `0.4999380085` |
| `14.5` | `-0.424075779` | `1.023708941` | `0.7071066833` | `-1.323205505e-08` | `3.200056388e-08` | `0.4999690948` |
| `15.5` | `-4.145789432e-05` | `4.684281464e-07` | `-1.355228446e-07` | `1.618818908e-11` | `-1.647555604e-11` | `0.5000000261` |

**Table 16 (Package 481 — Prior-Geometry Linear-Growth Comparison at $`\Omega = 1/2, d_0 = \pi/2, \zeta = \pm 1`$ (`previous` slice at $`u \in \{0, 4, 8, 12\}`$)).**
*On the prior $`\Omega = 1/2`$ circle, the exact same $`J = 0`$ inputs fail to oscillate and instead grow linearly every 4 contacts ($`q(4b) = -2b\tilde A, p(4b) = (2b+1)\tilde A`$, with $`\tilde A = 0.2700458373`$ for $`\zeta = -1`$ and `0.9546990341` for $`\zeta = +1`$). Audit maximum (`packet_481/raw/data.json`): `previous` $`\le 8.004 \times 10^{-6}`$.*

| Sign $`\zeta`$ | $`u`$ | Coeff. $`q`$ | Coeff. $`p`$ | Compr. $`w`$ | Finite $`X`$ | Finite $`P`$ | Variance $`V`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `-1` | `0` | `-2.490748683e-10` | `0.2700447428` | `0` | `-2.352813667e-17` | `8.438898208e-09` | `0.50000025` |
| `-1` | `4` | `-0.5400894664` | `0.8101342098` | `0` | `-1.688329858e-08` | `2.531119123e-08` | `0.5000002573` |
| `-1` | `8` | `-1.080178863` | `1.350223598` | `1.256073967e-12` | `-3.377393217e-08` | `4.217614464e-08` | `0.5000002903` |
| `-1` | `12` | `-1.620268126` | `1.890312857` | `-1.256073967e-12` | `-5.067189865e-08` | `5.903375719e-08` | `0.5000003491` |
| `1` | `0` | `2.755723497e-09` | `0.9546988393` | `0` | `-1.665338445e-17` | `2.983433872e-08` | `0.50000025` |
| `1` | `4` | `-1.909397652` | `2.864096504` | `0` | `-5.966898354e-08` | `8.95027089e-08` | `0.5000002571` |
| `1` | `8` | `-3.818795208` | `4.773494085` | `1.256073967e-12` | `-1.193383727e-07` | `1.491706678e-07` | `0.5000002899` |
| `1` | `12` | `-5.728192597` | `6.682891534` | `-1.256073967e-12` | `-1.790081658e-07` | `2.088382137e-07` | `0.5000003485` |

**Table 17 (Package 481 — Filled-Ring Averaged-Envelope Phase Locking, Bounce, and Beating Controls at `cut = 9, Q = 2, steps = 24` (`slow` fine slice)).**
*At $`S = 0, \Delta = 0, \delta = 0.003`$, relative squared mismatch decays to `0.0628512476` by $`\tau = 8`$; flipping phase by $`\pi`$ gives growth to `15.90858125`; phase offset `0.3` bounces at `0.295559453` before climbing to `0.4167986879`; detuning `offset = 2` beats with minimum `0.6666649997` while unwrapped phase runs from `-1.570796327` to `-12.03110121`. Audit maxima (`packet_481/raw/data.json`, all `16` series): `E 0.012` $`\le 2.149 \times 10^{-3}`$, `phase 0.012` $`\le 4.326 \times 10^{-3}`$, `budgets` $`\le 1.180 \times 10^{-12}`$, `E 0.003` $`\le 1.343 \times 10^{-4}`$, `phase 0.003` $`\le 2.704 \times 10^{-4}`$.*

| Detuning `offset` | Phase $`\Delta`$ | $`\delta`$ | End $`\tau`$ | Min $`E_{\min}`$ | Final $`E_{\mathrm{final}}`$ |
|---:|---:|---:|---:|---:|---:|
| `0` | `0` | `0.012` | `8` | `0.06285953814` | `0.06285953814` |
| `0` | `0` | `0.003` | `8` | `0.0628512476` | `0.0628512476` |
| `0` | `3.141592654` | `0.012` | `8` | `1` | `15.87652757` |
| `0` | `3.141592654` | `0.003` | `8` | `1` | `15.90858125` |
| `0` | `0.3` | `0.012` | `8` | `0.2957891703` | `0.4173580563` |
| `0` | `0.3` | `0.003` | `8` | `0.295559453` | `0.4167986879` |
| `2` | `0` | `0.012` | `16` | `0.6666330779` | `1.752934087` |
| `2` | `0` | `0.003` | `16` | `0.6666649997` | `1.754478306` |

---

<a id="p482"></a>
## 6. Package 482: Cubic Swing-Amplitude Drift and Synchronized Eight-Contact Return Obstruction

### 6.1 Tier I — Exact Continuum Theorems (Package 482 `SWING.md`, `CUBIC.md`, `STRENGTH.md`, `OBSTRUCTION.md`, `REJECTED.md`)

On the Package 481 pendulum circle ($`B = 1/8, h = \pi/4, u = 0`$ at first contact, launch at $`u = -1/2`$), let $`f(X) = G(X)e^{i\Phi(X)}`$ for any real odd phase $`\Phi`$ with Schwartz profile $`f`$ and $`\int G^2\Phi' = 0`$ (mirror partner $`f(-X) = \bar f(X)`$), and use $`dX/\sqrt{\pi}`$ in radial integrals. In this section $`q,p`$ are the coefficients of $`\epsilon`$ in the mean position and momentum without division by $`\delta`$. Define $`\theta_j=h(j+1/2)`$, $`I_\theta(X) = \lvert U_\theta f(X)\rvert^2`$, $`F(\theta) = \int I_\theta(X)\partial_X[I_\theta(-X)]\,dX/\sqrt{\pi}`$, $`s = \sin(\pi/8)`$, $`c_0 = \cos(\pi/8)`$.

**Theorem 6.1 (Non-Linearized First-$`\epsilon`$ Swing Criterion, Exact $`\mathbb{Q}[\sqrt{5}]`$ Cubic Drift, and Zero-Selection Family; `SWING.md`, `CUBIC.md`).**
1. *Exact midpoint/pause criterion at arbitrary odd $`\Phi`$:* Reflection-conjugation symmetry $`F(\pi - \theta) = F(\theta), F(\theta + \pi) = -F(\theta)`$ reduces all first-$`\epsilon`$ impulses in block $`b`$ to $`(-1)^b(A, D, D, A)`$ ($`A = F(\pi/8), D = F(3\pi/8)`$). Setting $`Q = c_0 A + s D`$ and $`V = s A + c_0 D`$, midpoint ($`u_b = 4b + 1.5`$) and pause ($`4b + 3.5`$) moments obey
```math
(-1)^b(q, p)(u_b) = (Q, (2b + 1)V), \qquad (-1)^b(q, p)(4b + 3.5) = (2(b + 1)V, 0).
```
For $`Q > 0`$ and $`\lvert(2b+1)V\rvert < Q\tan(h/2)`$, the true free-arc turning time shifts to $`u_{\mathrm{turn}} = u_b + \frac{1}{h}\arctan((2b+1)V/Q)`$ and the free-arc radius grows monotonically as $`R_{b+1}^2 - R_b^2 = 8(b + 1)V^2`$ for BOTH signs of $`V \neq 0`$ — even while the fixed-clock height $`(-1)^b q(u_b) = Q`$ repeats identically! Thus $`V = 0`$ is necessary and sufficient for exact 8-contact return of these two moments at $`O(\epsilon)`$.
2. *Exact cubic drift for the Package 481 phase and counterexample curve:* With $`\Phi=\delta\psi_\zeta`$, exact rational Fourier–Hermite arithmetic in $`\mathbb{Q}[\sqrt{5}]`$ proves $`V = v_3\delta^3 + O(\delta^5)`$ with
```math
v_3 = \frac{-539271/128 - \zeta\,1743309\sqrt{5}/512}{12\sqrt{3}} = \begin{cases} +163.6082704047\dots, & \zeta = -1, \\ -569.0096467278\dots, & \zeta = +1. \end{cases}
```
Adding $`\xi G_7/G`$ yields $`\partial_\xi V|_0 = a_7 = -4\sqrt{2} R_{17} \neq 0`$, hence by the implicit function theorem a smooth curve $`\xi_*(\delta) = -v_3\delta^3/a_7 + O(\delta^5)`$ of first-order $`V = 0`$ repeats with varying small swing amplitudes. Fixing $`\int G^2(\Phi^\prime)^2 = 8\delta^2 + 14\xi^2`$ instead allows transverse errors of either sign near each nonzero tuned point. Indeed $`d\delta/d\xi=O(\delta^2)`$ there, so the transverse derivative remains nonzero, ruling out amplitude selection.

**Theorem 6.2 (Second-Order Kick Selection Rule and Obstruction to Synchronized Eight-Contact Return; `STRENGTH.md`, `OBSTRUCTION.md`).**
1. *Exact $`O(\epsilon^2\delta)`$ impulse law:* For the uncorrected phase $`\delta\psi_\zeta`$ with $`j,l\in\{0,1,2,3\}`$, write $`g_l = U_{\theta_l} f`$ and define the impulse functional by $`\mathcal{F}_{\mathrm{imp}}(g) = \int \lvert g(X)\rvert^2 \partial_X[\lvert g(-X)\rvert^2]\,dX/\sqrt{\pi}`$ (so $`F(\theta) = \mathcal{F}_{\mathrm{imp}}(U_\theta f)`$). Let $`K_{jl} = [\eta\delta]\mathcal{F}_{\mathrm{imp}}\bigl(U_{\theta_j - \theta_l}(g_l e^{i\eta\lvert g_l(-X)\rvert^2})\bigr)`$ ($`K_{jj} = 0`$, $`K_{3-j, 3-l} = -K_{jl}`$). Then block-$`b`$ impulses equal $`(-1)^b(L_j + b H_j)`$ ($`L_j = \sum_{l<j} K_{jl}`$, $`H_j = \sum_{l=0}^3 K_{jl}`$). Four-angle phase orthogonality enforces the exact selection rule $`H_j = \alpha_* \cos(3\theta_j)`$, yielding exact midpoint and pause second-order moments:
```math
(-1)^b[\epsilon^2\delta](\langle X\rangle, \langle P\rangle)(u_b) = K_{10}\bigl(s, (2b + 1)c_0\bigr), \qquad (-1)^b[\epsilon^2\delta](\langle X\rangle, \langle P\rangle)(4b + 3.5) = \bigl(2(b + 1)V_E, 0\bigr),
```
where $`V_H = s H_0 + c_0 H_1`$ and $`2 V_E = 2 c_0 K_{10} - V_H`$.
2. *Synchronized eight-contact return obstruction:* Because $`X_* = 2P_*`$ holds identically at $`O(\epsilon)`$ even at finite $`\delta`$ ($`P_* = \langle P\rangle(1.5)`$, $`X_* = \langle X\rangle(3.5)`$), forming the combination eliminates the entire $`O(\epsilon)`$ launch kick:
```math
X_* - 2 P_* = -V_H \epsilon^2\delta + O(\epsilon^2\delta^3 + \epsilon^3\delta), \qquad [X(11.5) - X(3.5)] - [P(9.5) - P(1.5)] = -2 V_H \epsilon^2\delta + O(\epsilon^2\delta^3 + \epsilon^3\delta).
```
Rigorous interval enclosures of propagated Gaussian integrals certify $`V_H \neq 0`$ for both orientations ($`V_H \in [-0.957370589, -0.957370585]`$ for $`\zeta = -1`$, $`[-1.970604310, -1.970604306]`$ for $`\zeta = +1`$). Hence no small-parameter path $`(\epsilon, \delta) \to (0, 0)`$ with $`\epsilon\delta \neq 0`$ preserves synchronized 8-contact center-and-momentum return for this preparation: for $`\zeta = -1`$, balancing $`\epsilon \simeq 144.7\,\delta^2`$ cancels the first turn-time shift ($`v_3 > 0`$ vs. $`c_0 K_{10} \approx -1.130666 < 0`$) while necessarily leaving a nonzero coordinate at the pause; for $`\zeta = +1`$, both timing shifts reinforce.

### 6.2 Tier II — Verified Numerical Certificates (Tables 18–23)

*Preserved scope and finite-strength record (`packet_482/TEST.md`, `packet_482/REPRO.md`):* All `20` error groups pass across `N = 1024, 2048, 4096`, with `4096`-node edge tails below `6.683e-17` and `2048 -> 4096` span agreement within `9.077e-12`. Even at the largest tested kick $`\epsilon = 0.16, \delta = 0.01`$ (cycle 6), absolute center span is `0.00452` in $`X`$ vs. initial Gaussian standard deviation `0.707`, while oscillator action $`I`$ grows from `0.00847` to `1.443`; finite-$`\epsilon`$ trajectories belong strictly to the short-contact map.

**Table 18 (Package 482 — Exact $`\mathbb{Q}[\sqrt{5}]`$ Cubic Coefficients and Rigorous Propagated-Gaussian Interval Enclosures in Units of $`10^{-9}`$ (`jets` & `enclosures`)).**
*Exact rational arithmetic reproduces $`v_3`$ with zero discrepancy (`rational` `0` exact); independent `34`-digit interval arithmetic (`enclosures`, confirmed independently at `50`-digit `Decimal` precision) certifies strict nonvanishing of $`K_{10}`$, $`c_0 K_{10}`$, $`V_H`$, and $`2 V_E`$ for both $`\zeta = \pm 1`$. Audit maxima (`packet_482/raw/data.json`): `rational` `0` (exact), `symmetry` $`\le 3.109 \times 10^{-15}`$, `selection` $`\le 8.327 \times 10^{-15}`$, `jet 0.001` $`\le 7.855 \times 10^{-3}`$, `return 0.001` $`\le 1.398 \times 10^{-3}`$, `jet 0.00025` $`\le 4.931 \times 10^{-4}`$, `return 0.00025` $`\le 8.819 \times 10^{-5}`$.*

| Sign $`\zeta`$ | Exact $`\mathbb{Q}`$ Part | Exact $`\sqrt{5}`$ Coeff. | Numeric $`v_3`$ | $`10^9 K_{10}`$ Enclosure | $`10^9 c_0 K_{10}`$ Enclosure | $`10^9 V_H`$ Enclosure | $`10^9 (2 V_E)`$ Enclosure |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `-1` | `-539271/128` | `1743309/512` | `163.6082704` | `[-1223824024, -1223824020]` | `[-1130665967, -1130665963]` | `[-957370589, -957370585]` | `[-1303961345, -1303961341]` |
| `1` | `-539271/128` | `-1743309/512` | `-569.0096467` | `[-1061555447, -1061555443]` | `[-980749350, -980749346]` | `[-1970604310, -1970604306]` | `[9105609, 9105613]` |

**Table 19 (Package 482 — Direct Non-Linearized First-$`\epsilon`$ Evaluation of $`Q`$, $`V`$, and $`V/\delta^3`$ Across $`\zeta = \pm 1`$ at `N = 4096` (`jets.test`)).**
*As $`\delta`$ decreases from `0.02` to `0.00025`, $`V/\delta^3`$ converges smoothly to exact $`v_3 = +163.6082704`$ ($`\zeta = -1`$, reaching `163.5796305`) and `-569.0096467` ($`\zeta = +1`$, reaching `-568.8510842`), while illustrating that cubic asymptotics alone fail at $`\delta = 0.02`$ (`74.80245269` and `-189.1285853`). Audit maximum (`packet_482/raw/data.json`): `small phase` $`\le 2.787 \times 10^{-4}`$.*

| Sign $`\zeta`$ | $`\delta`$ | $`Q`$ | $`V`$ | Scaled $`V/\delta^3`$ |
|---:|---:|---:|---:|---:|
| `-1` | `0.02` | `0.01935998605` | `0.0005984196215` | `74.80245269` |
| `-1` | `0.01` | `0.00960014468` | `0.0001227173282` | `122.7173282` |
| `-1` | `0.002` | `0.001909952531` | `1.293508075e-06` | `161.6885094` |
| `-1` | `0.001` | `0.000954768945` | `1.631436529e-07` | `163.1436529` |
| `-1` | `0.0005` | `0.000477358274` | `2.043666717e-08` | `163.4933373` |
| `-1` | `0.00025` | `0.0002386758537` | `2.555931726e-09` | `163.5796305` |
| `1` | `0.02` | `0.004818878055` | `-0.001513028683` | `-189.1285853` |
| `1` | `0.01` | `0.00254754855` | `-0.0003818363313` | `-381.8363313` |
| `1` | `0.002` | `0.0005382814268` | `-4.469800315e-06` | `-558.7250393` |
| `1` | `0.001` | `0.000269816349` | `-5.664609905e-07` | `-566.4609905` |
| `1` | `0.0005` | `0.0001349941334` | `-7.104685118e-08` | `-568.3748095` |
| `1` | `0.00025` | `6.750785808e-05` | `-8.88829819e-09` | `-568.8510842` |

**Table 20 (Package 482 — Eight-Cycle Peak-to-Peak Swing Spans in Units of $`2\epsilon\delta`$ at `N = 4096`, Including $`\pm 10\%`$ Center-Perturbed Launches (`paths`)).**
*Compares unperturbed (`shift = 0`) and `±10%` center-kicked launches across `8` full cycles (`64` contacts). Audit maxima (`packet_482/raw/data.json`, all `36` paths across `N = 1024, 2048, 4096`): `norm` $`\le 1.233 \times 10^{-14}`$, `edge 1024` $`\le 2.791 \times 10^{-8}`$, `impulse` $`\le 2.382 \times 10^{-13}`$, `radial 1024` $`\le 3.717 \times 10^{-8}`$, `center` $`\le 5.010 \times 10^{-13}`$, `span 1024` $`\le 1.992 \times 10^{-7}`$, `arc check` $`\le 4.578 \times 10^{-7}`$, `edge 2048` $`\le 8.540 \times 10^{-12}`$, `radial 2048` $`\le 3.611 \times 10^{-12}`$, `span 2048` $`\le 9.077 \times 10^{-12}`$, `edge 4096` $`\le 6.683 \times 10^{-17}`$, `radial 4096` $`\le 8.050 \times 10^{-16}`$.*

| $`\delta`$ | $`\varepsilon`$ | Shift | Cyc. `1` | Cyc. `2` | Cyc. `3` | Cyc. `4` | Cyc. `5` | Cyc. `6` | Cyc. `7` | Cyc. `8` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.01` | `0.02` | `0` | `0.9509939085` | `0.9521627741` | `0.9542648213` | `0.9568486094` | `0.9592833972` | `0.9608064098` | `0.960574527` | `0.9577148578` |
| `0.01` | `0.02` | `-0.1` | `0.8691672182` | `0.8573888879` | `0.8602939993` | `0.8642358094` | `0.8686380734` | `0.8727978927` | `0.8759280521` | `0.8771980529` |
| `0.01` | `0.02` | `0.1` | `1.046036876` | `1.047005549` | `1.048477989` | `1.04998898` | `1.050856714` | `1.050260987` | `1.047303067` | `1.041064833` |
| `0.01` | `0.08` | `0` | `0.9372814559` | `1.001132279` | `1.024638894` | `0.9324474164` | `0.7510357123` | `0.6729946919` | `0.5524705311` | `0.7876075632` |
| `0.01` | `0.08` | `-0.1` | `0.8687964196` | `0.9086377728` | `0.9465169091` | `0.884344829` | `0.71168182` | `0.6267171156` | `0.5474963408` | `0.6979233774` |
| `0.01` | `0.08` | `0.1` | `1.028282792` | `1.093690265` | `1.102760723` | `0.9818015586` | `0.8017694611` | `0.7192720503` | `0.5574446372` | `0.8779397089` |
| `0.01` | `0.16` | `0` | `0.9441721843` | `0.979733977` | `0.7411163962` | `0.585557269` | `1.312846269` | `1.41163028` | `1.042048842` | `0.8119552422` |
| `0.01` | `0.16` | `-0.1` | `0.8884471862` | `0.9093463497` | `0.6809658585` | `0.4931150969` | `1.228158653` | `1.368099034` | `1.003906316` | `0.7307549388` |
| `0.01` | `0.16` | `0.1` | `1.02683158` | `1.050121348` | `0.8061286491` | `0.6786692217` | `1.398297192` | `1.459206142` | `1.084853848` | `0.8958737732` |
| `0.02` | `0.02` | `0` | `0.9589771461` | `0.9590505601` | `0.9591110637` | `0.958983486` | `0.9583987146` | `0.9569860565` | `0.9542633822` | `0.9496258807` |
| `0.02` | `0.08` | `0` | `0.9388190604` | `0.9670516221` | `0.9607457067` | `0.848812325` | `0.6217242973` | `0.5591404742` | `0.5899284824` | `0.9450561182` |
| `0.02` | `0.16` | `0` | `0.9391679315` | `0.9437027646` | `0.6613334301` | `0.6540426479` | `1.294364923` | `1.274027401` | `0.761732282` | `0.7771295043` |

**Table 21 (Package 482 — First-Cycle-Normalized Swing Percentages Across Cycles `1–8` at $`\delta = 0.01, \mathrm{shift} = 0, N = 4096`$ (`paths`)).**
*Shows near-constancy at $`\epsilon = 0.02`$ (`100%` to `101.0318154%`), dip-and-rebound at $`\epsilon = 0.08`$ (`58.94393062% -> 84.0310622%`), and large dip-then-overshoot at $`\epsilon = 0.16`$ (`62.01805971% -> 149.5098356%`).*

| $`\varepsilon`$ | Cyc. `1` (%) | Cyc. `2` (%) | Cyc. `3` (%) | Cyc. `4` (%) | Cyc. `5` (%) | Cyc. `6` (%) | Cyc. `7` (%) | Cyc. `8` (%) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.02` | `100` | `100.1229099` | `100.3439468` | `100.6156402` | `100.8716658` | `101.0318154` | `101.0074322` | `100.706729` |
| `0.08` | `100` | `106.8123425` | `109.3202994` | `99.48424889` | `80.12915519` | `71.8028387` | `58.94393062` | `84.0310622` |
| `0.16` | `100` | `103.7664521` | `78.49377566` | `62.01805971` | `139.0473359` | `149.5098356` | `110.3663992` | `85.99652221` |

**Table 22 (Package 482 — Relative Euclidean $`(X, P)`$ Separation Between $`\pm 10\%`$ Center-Perturbed Launches Across `64` Contacts at $`\delta = 0.01, N = 4096`$ (`paths`)).**
*Even when cycle-7 spans at $`\epsilon = 0.08`$ coincide within `1.82%` (before diverging `25.8%` on cycle 8), phase-space `(X, P)` separation remains strictly above `1` at the sampled post-launch contacts (`min = 1.000118755, 1.00528198, 1.010134827`), ruling out phase-space contraction below the initial separation for this tested perturbation at these samples.*

| $`\varepsilon`$ | Min Rel. Dist. | Max Rel. Dist. | Final Rel. Dist. |
|---:|---:|---:|---:|
| `0.02` | `1.000118755` | `1.03146473` | `1.020167152` |
| `0.08` | `1.00528198` | `1.137695298` | `1.075929894` |
| `0.16` | `1.010134827` | `1.32200564` | `1.081260022` |

**Table 23 (Package 482 — Per-Cycle Summed Changes in Quadratic Center Measure $`\Delta C \times 10^6`$ at $`\delta = 0.01, \mathrm{shift} = 0, N = 4096`$ (`paths.changes`)).**
*Demonstrates repeated bidirectional energy exchange between center motion $`C = \frac{1}{2}(\langle X\rangle^2 + p^2)`$ and internal profile structure (`-0.9791702903` on cycle 4 vs. `+1.537253325` and `+2.294411564` on cycles 5–6 at $`\epsilon = 0.16`$), without any mechanism forcing return to a preferred swing.*

| $`\varepsilon`$ | Cyc. `1` | Cyc. `2` | Cyc. `3` | Cyc. `4` | Cyc. `5` | Cyc. `6` | Cyc. `7` | Cyc. `8` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.02` | `5.096112078e-07` | `6.903581045e-06` | `2.894982214e-05` | `7.553799197e-05` | `0.0001533374746` | `0.0002661018226` | `0.0004141595209` | `0.0005941343354` |
| `0.08` | `0.009213578167` | `0.03999294681` | `0.08626912705` | `0.1106711641` | `0.06682335882` | `-0.04239575937` | `-0.1395906232` | `-0.1216046703` |
| `0.16` | `0.2399386922` | `0.8092021048` | `-0.02063404281` | `-0.9791702903` | `1.537253325` | `2.294411564` | `-1.950059677` | `-1.437862311` |

---

<a id="p483"></a>
## 7. Package 483: Shape-Memory Regulation, Symplectic Area Reversal, and Window Sensitivity

### 7.1 Tier I — Exact Continuum Theorems (Package 483 `MEMORY.md`, `CYCLE.md`, `HEIGHT.md`, `REJECTED.md`)

Decomposing $`z(X) = e^{ipX} f(X - q)`$ with centered profile $`f`$ ($`J = \lvert f\rvert^2`$), each contact applies $`p^+ = p + \epsilon F(q, f)`$, $`F(q, f) = -\int J(y) J'(-y - 2q)\,dy/\sqrt{\pi}`$, $`F_q = 2\int J(y) J''(-y - 2q)\,dy/\sqrt{\pi}`$ ($`F_q = -\sqrt{2}`$ at $`z = G, q = 0`$). For any wave variation $`v`$ with center variation $`(\xi, \eta)`$, the pure shape-memory force variation is $`dF_{\mathrm{shape}} = dF - F_q \xi`$.

**Theorem 7.1 (Shape-Memory Transfer Kernel, Exact Symplectic Area Identity, and 2- vs. 8-Contact Determinant Reversal; `MEMORY.md`, `CYCLE.md`).**
1. *First-order shape-memory transfer:* A pure position shift $`\xi`$ at contact $`j`$ imprints the zero-center internal variation $`i\epsilon\xi[-2J'(-y - 2q) - F_q y]f^+(y)`$, which converts into intensity change under free rotation and alters the impulse at contact $`j + d`$ around $`z = G`$ ($`\delta = 0`$) at leading order for fixed $`d`$ by
```math
\Delta p_{\mathrm{shape}} = \epsilon^2 D_d \xi_j, \qquad D_d = \frac{1}{2}\sum_{n=3,5,\dots} a_n^2 \sin(ndh) = 2\,\mathrm{Im}\!\left[e^{idh}\bigl\{(1 - e^{2idh}/4)^{-3/2} - 1\bigr\}\right], \qquad a_{2k+1}^2 = 4\frac{(3/2)_k}{k!\,4^k}.
```
At $`d = 1`$, $`D_1 = 0.3323994457 > 0`$: an upward shift weakens the next negative direct kick (confirmed without modifying the dynamics by comparing two identical-center/momentum copies after contact `0`).
2. *Exact symplectic decomposition and determinant reversal:* Every contact changes the center Jacobian $`M`$ via $`\det M^+ - \det M = \epsilon\det\binom{x}{f}`$ ($`f`$ the row of two $`dF_{\mathrm{shape}}`$ variations), whereas the rigid-shape tangent comparison $`M_0`$ (retaining only $`F_q\xi`$ on the evolving background) has $`\det M_0 \equiv 1`$. Any two tangent variations of the normalized kick-map profile preserve the symplectic pairing. For the unit initial displacement and tilt at fixed shape, $`M`$ is the Jacobian of $`(q,p)`$ with respect to these parameters and $`x`$ is its first row. Subtract $`-\xi\partial_X z+i\eta Xz`$ from each variation to obtain its internal part. Integration by parts fixes the initial pairing at unity, giving:
```math
1 = 2\,\mathrm{Im}\langle v_1, v_2\rangle = \det M + 2\,\mathrm{Im}\langle v_{1,\mathrm{int}}, v_{2,\mathrm{int}}\rangle.
```
For each fixed contact count and sufficiently small positive strength, at $`\delta = 0`$ (and by continuity at $`O_m(\epsilon^2\delta^2 + \epsilon^3)`$ for small $`\delta`$), $`\det M_m = 1 - \epsilon^2\sum_{d=1}^{m-1}(m - d)\sin(dh)D_d + O_m(\epsilon^3)`$ **contracts** after `2` contacts ($`\det M_2 = 1 - \sin(h)D_1\,\epsilon^2 + \dots = 1 - 0.2350419021\,\epsilon^2 + \dots < 1`$) yet **expands** after every full 8-contact cycle $`m = 8l > 0`$:
```math
\det M_m = 1 + \frac{m^2\epsilon^2}{8}\sum_{j\ge 1}\bigl(a_{8j-1}^2 - a_{8j+1}^2\bigr) + O_m(\epsilon^3) = 1 + 0.790661521\,\epsilon^2 + O(\epsilon^3) \quad (m = 8),
```
because modes `3` and `5` cancel identically while every bracket $`a_{8j-1}^2 - a_{8j+1}^2 > 0`$ is strictly positive ($`a_{2k+3}^2/a_{2k+1}^2 = (k + 3/2)/(4k + 4) < 1`$). Consequently, after a full 8-contact cycle the largest singular value strictly exceeds `1`, guaranteeing at least one amplifying error direction.

**Theorem 7.2 (Phase-Resolved Vertex-Height Sensitivity vs. Rigid Control; `HEIGHT.md`, `REJECTED.md`).**
Let $`M,M_0`$ act from $`u=1.5`$ to $`9.5`$, $`r_b`$ be the unit vector along the reference means at $`u_b=1.5+4b`$, and $`Q_1=(a_3+\zeta a_5)/2`$. Starting from the first nominal midpoint $`u_0 = 1.5`$ at $`\delta > 0, \delta^2 = o(\epsilon)`$, perturbing along the initial radial unit vector $`r_0`$ shifts initial height without changing phase; palindromic symmetry of the background $`F_q`$ sequence at $`\delta=0`$ gives $`\|M_0 e_q\| = 1 + O(\epsilon^3)`$ and $`\|M e_q\| = 1 + \frac{1}{2}A\epsilon^2 + O(\epsilon^3)`$ ($`A = \lim_{\epsilon\to 0}(\det M_8 - 1)/\epsilon^2 \approx 0.790661521`$). For small positive $`\delta`$ the norm remainders also include $`O(\epsilon\delta^2)`$. Including the leading $`O(\epsilon)`$ rotation mismatch between $`M r_0`$ (angle $`4\epsilon\kappa`$, $`\kappa = -\sqrt{2}`$) and the background trajectory $`r_2`$ (angle $`4\epsilon c_0 K_{10}/Q_1`$) gives the exact next-cycle vertex-height derivative $`g = r_2^\top M r_0`$:
```math
g = 1 + \epsilon^2\!\left[\frac{A}{2} - 8\!\left(\kappa - \frac{c_0 K_{10}}{Q_1}\right)^2\right] + o(\epsilon^2), \qquad g - g_0 = \frac{A}{2}\epsilon^2 + o(\epsilon^2) > 0.
```
Thus, on the same endpoint axes, shape-memory transfer **degrades** height stabilization relative to the rigid-shape control $`g_0`$ (`-0.02749 ε²` vs. `-0.42282 ε²` for $`\zeta = -1`$; `-38.946 ε²` vs. `-39.341 ε²` for $`\zeta = +1`$), while any apparent height reduction stems from phase-angle drift rather than norm contraction.

### 7.2 Tier II — Verified Numerical Certificates (Tables 24–30)

*Preserved diagnostic record (`packet_483/TEST.md`):* On the coarsest grid `N = 1024` at $`\epsilon = 0.16`$, the symplectic decomposition error (`7.814e-09`) exceeded the strict `1e-10` target; `N = 1024` was retained as a coarse tier (`1e-08` threshold) while fine `N = 2048` (`4.396e-13`) and `N = 4096` (`1.799e-14`) met `1e-10` with four orders of magnitude margin. Independent finite-difference trajectories confirm both the full Jacobian matrix (`FD matrix` $`\le 3.030 \times 10^{-9}`$) and the true-extrema half-span sensitivities (`FD swing 1e-07` $`\le 3.599 \times 10^{-8}`$).

**Table 24 (Package 483 — Matched-Copy Shape-Memory Transfer `gain` and Center-Momentum `mismatch` Across `N = 1024, 2048, 4096` (`pairs`)).**
*After contact `0`, both copies match center and momentum to `1.943e-16`; at contact `1`, shape memory weakens the negative kick with normalized mixed coefficient `0.332399358` vs. exact $`D_1 = 0.3323994457`$ (`O(ε²)` correction `0.2251 ε²`). Audit maxima (`packet_483/raw/data.json`): `matched` $`\le 1.943 \times 10^{-16}`$, `pair / e²` $`\le 2.251 \times 10^{-1}`$.*

| Grid $`N`$ | Strength $`\varepsilon`$ | Transfer `gain` | Center `mismatch` |
|---:|---:|---:|---:|
| `1024` | `0.01` | `0.332377141` | `9.020562075e-17` |
| `1024` | `0.0025` | `0.3323980518` | `1.804112415e-16` |
| `1024` | `0.000625` | `0.3323993578` | `1.942890293e-16` |
| `2048` | `0.01` | `0.332377141` | `9.36750677e-17` |
| `2048` | `0.0025` | `0.3323980518` | `1.734723476e-16` |
| `2048` | `0.000625` | `0.3323993586` | `8.67361738e-17` |
| `4096` | `0.01` | `0.332377141` | `1.387778781e-16` |
| `4096` | `0.0025` | `0.3323980518` | `1.439820485e-16` |
| `4096` | `0.000625` | `0.332399358` | `1.804112415e-16` |

**Table 25 (Package 483 — Small-$`\epsilon`$ Asymptotic Coefficients at $`\delta = \epsilon^2, N = 2048, \zeta = \pm 1`$ (`series`)).**
*Confirms opposite signs of the scaled determinant changes `T2 = -0.2350422459` vs. `T8 = +0.7906723515` (theory `-0.2350419021`, `+0.790661521`), positive norm growth `size = +0.3954300178` (exact $`A/2 = 0.3953307605`$), and $`g > g_0`$ for both $`\zeta = -1`$ (`-0.02754011703` vs. `-0.422868433`) and $`\zeta = +1`$ (`-38.92475592` vs. `-39.3200012`). Audit maxima (`packet_483/raw/data.json`): `weak projection` $`\le 2.655 \times 10^{-4}`$, `height -1` $`\le 5.017 \times 10^{-5}`$, `height 1` $`\le 2.111 \times 10^{-2}`$.*

| Sign $`\zeta`$ | $`\varepsilon`$ | $`(\det M_2 - 1)/\varepsilon^2`$ | $`(\det M_8 - 1)/\varepsilon^2`$ | Norm `size` | Height `g` | Rigid `g0` |
|---:|---:|---:|---:|---:|---:|---:|
| `-1` | `0.01` | `-0.2350639139` | `0.7913534575` | `0.4016441704` | `-0.03218810059` | `-0.427370127` |
| `-1` | `0.005` | `-0.2350473972` | `0.7908347614` | `0.3969174192` | `-0.02864227725` | `-0.4239344852` |
| `-1` | `0.0025` | `-0.2350432755` | `0.7907048469` | `0.3957279469` | `-0.02777478077` | `-0.423095817` |
| `-1` | `0.00125` | `-0.2350422459` | `0.7906723515` | `0.3954300178` | `-0.02754011703` | `-0.422868433` |
| `1` | `0.01` | `-0.2350637184` | `0.7913631468` | `0.412479515` | `-37.55296074` | `-37.94294703` |
| `1` | `0.005` | `-0.235047385` | `0.7908353678` | `0.3995846365` | `-38.59053918` | `-38.98451046` |
| `1` | `0.0025` | `-0.2350432748` | `0.7907048845` | `0.3963920165` | `-38.85659751` | `-39.2515869` |
| `1` | `0.00125` | `-0.2350422459` | `0.7906723543` | `0.395596221` | `-38.92475592` | `-39.3200012` |

**Table 26 (Package 483 — Cycle-by-Cycle Center-Jacobian Diagnostics Across $`\varepsilon \in \{0.02, 0.08, 0.16\}`$ at `N = 4096` (`paths`, `n = 1..7`)).**
*Across all `7` eight-contact returns and all three strengths — even when $`\det M`$ later dips below `1` (`0.9933948661` at $`\epsilon = 0.08, n = 7`$; `0.9601572853` at $`\epsilon = 0.16, n = 7`$) — the largest singular value `max` remains strictly $`> 1`$ (`1.003212943`, `1.050472178`, `1.199203863` at $`n = 1`$; `min max = 1.003212943`). Audit maxima (`packet_483/raw/data.json`, all `9` paths across `N = 1024, 2048, 4096`): `full` $`\le 1.488 \times 10^{-14}`$, `rigid` $`\le 1.999 \times 10^{-15}`$, `transfer 1024` $`\le 7.814 \times 10^{-9}`$, `center kick` $`\le 4.917 \times 10^{-12}`$, `edge 1024` $`\le 2.791 \times 10^{-8}`$, `area step 1024` $`\le 2.798 \times 10^{-9}`$, `matrix 1024` $`\le 3.726 \times 10^{-9}`$, `transfer 2048` $`\le 4.396 \times 10^{-13}`$, `edge 2048` $`\le 8.539 \times 10^{-12}`$, `area step 2048` $`\le 1.274 \times 10^{-14}`$, `matrix 2048` $`\le 4.018 \times 10^{-13}`$, `transfer 4096` $`\le 1.799 \times 10^{-14}`$, `edge 4096` $`\le 9.770 \times 10^{-15}`$, `area step 4096` $`\le 7.279 \times 10^{-15}`$, `FD matrix` $`\le 3.030 \times 10^{-9}`$.*

| $`\varepsilon`$ | Cycles $`n`$ | $`\det M`$ | Max Sing. `max` | Radial `gain` | Rigid `control` | Vector `size` |
|---:|---:|---:|---:|---:|---:|---:|
| `0.02` | `1` | `1.000315895` | `1.003212943` | `0.9977746401` | `0.9976066362` | `1.000547175` |
| `0.02` | `2` | `1.001255624` | `1.006712356` | `0.9908418221` | `0.990161357` | `1.00205723` |
| `0.02` | `3` | `1.002788641` | `1.010447898` | `0.97882709` | `0.9772748302` | `1.004464412` |
| `0.02` | `4` | `1.00485985` | `1.01435709` | `0.9611971406` | `0.9583908189` | `1.007662012` |
| `0.02` | `5` | `1.007390379` | `1.018366224` | `0.9373356425` | `0.9328617384` | `1.011507293` |
| `0.02` | `6` | `1.010279015` | `1.022391643` | `0.9066333048` | `0.9000389024` | `1.015827964` |
| `0.02` | `7` | `1.01340446` | `1.026341433` | `0.8685829704` | `0.8593685428` | `1.020429804` |
| `0.08` | `1` | `1.005688479` | `1.050472178` | `1.01016777` | `1.007327509` | `1.030130795` |
| `0.08` | `2` | `1.020322072` | `1.09864456` | `0.9815765183` | `0.96832952` | `1.086200992` |
| `0.08` | `3` | `1.03521776` | `1.131526221` | `0.8592029925` | `0.8241004896` | `1.130339047` |
| `0.08` | `4` | `1.038881409` | `1.137555695` | `0.6631819239` | `0.5898661605` | `1.134390468` |
| `0.08` | `5` | `1.025743035` | `1.112638605` | `0.5467888896` | `0.414837198` | `1.094525908` |
| `0.08` | `6` | `1.003983706` | `1.064547745` | `0.8311562584` | `0.6500125832` | `1.035780515` |
| `0.08` | `7` | `0.9933948661` | `1.012069815` | `0.9615133452` | `0.7862196706` | `1.003080198` |
| `0.16` | `1` | `1.028603884` | `1.199203863` | `1.057706419` | `1.041521013` | `1.189188215` |
| `0.16` | `2` | `1.061559972` | `1.279905973` | `0.780256063` | `0.681221913` | `1.262880794` |
| `0.16` | `3` | `1.012899021` | `1.13514775` | `1.01711093` | `0.7929769925` | `1.064526424` |
| `0.16` | `4` | `1.002898671` | `1.078976004` | `0.9639871354` | `0.6173423788` | `1.062679476` |
| `0.16` | `5` | `1.111319273` | `1.292947817` | `0.5921217349` | `-0.4767082448` | `1.292946595` |
| `0.16` | `6` | `1.098467391` | `1.27161259` | `-0.06435022954` | `-0.8634818413` | `1.226998738` |
| `0.16` | `7` | `0.9601572853` | `1.026129396` | `0.9973774368` | `-0.5315176389` | `0.9974312015` |

**Table 27 (Package 483 — Cycle-by-Cycle True-Extrema Half-Span Sensitivities Across $`\varepsilon \in \{0.02, 0.08, 0.16\}`$ at `N = 4096` (`paths`, `cycle = 2..8`)).**
*Shape memory transiently lowers half-span sensitivity on cycle 7 at $`\epsilon = 0.08`$ (`-0.02147926689` vs. `-0.2345657713`) and at $`\epsilon = 0.16`$ (`0.3126075153` vs. `-0.8267252703`), yet `worstM` stays large (`0.9097257068`, `0.8800433583`) and cycle 8 rebounds above `rigid` (`0.9520572363` vs. `0.7498255252`; `0.9582502999` vs. `0.4885468197`). Audit maxima (`packet_483/raw/data.json`, `6` finite-difference runs): `FD swing 1e-06` $`\le 3.598 \times 10^{-6}`$, `FD swing 1e-07` $`\le 3.599 \times 10^{-8}`$.*

| $`\varepsilon`$ | Cycle | Span | Top $`u`$ | Bottom $`u`$ | Full `M` | Rigid `rigid` | Worst `worstM` | Worst `worstrigid` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.02` | `2` | `0.9521627741` | `9.433391401` | `13.40721707` | `0.9963451171` | `0.9960708992` | `1.000011303` | `0.9997524166` |
| `0.02` | `3` | `0.9542648213` | `17.38149924` | `21.35635087` | `0.9881709608` | `0.9872956254` | `1.000235619` | `0.9994237411` |
| `0.02` | `4` | `0.9568486094` | `25.33187278` | `29.30815193` | `0.9747893457` | `0.9729483408` | `1.000503334` | `0.9988402668` |
| `0.02` | `5` | `0.9592833972` | `33.28526003` | `37.26325281` | `0.9556409163` | `0.952444683` | `1.000752835` | `0.9979678446` |
| `0.02` | `6` | `0.9608064098` | `41.24216945` | `45.22203253` | `0.9301052117` | `0.9251308708` | `1.000915303` | `0.9967764131` |
| `0.02` | `7` | `0.960574527` | `49.2028482` | `53.1846065` | `0.89759254` | `0.890375927` | `1.000924665` | `0.9952497392` |
| `0.02` | `8` | `0.9577148578` | `57.16728189` | `61.1508337` | `0.8576387853` | `0.8476676417` | `1.00072684` | `0.9933941894` |
| `0.08` | `2` | `1.001132279` | `9.016082882` | `13` | `0.9881805662` | `0.9829444368` | `1.010572562` | `1.006097983` |
| `0.08` | `3` | `1.024638894` | `17` | `21` | `0.8015275343` | `0.7809201568` | `0.9854714934` | `0.9714945122` |
| `0.08` | `4` | `0.9324474164` | `25` | `29` | `0.454182431` | `0.4056984614` | `0.9432530678` | `0.9199687311` |
| `0.08` | `5` | `0.7510357123` | `32.72945956` | `36.32242022` | `0.4237891456` | `0.3397996803` | `0.9386167838` | `0.9145293843` |
| `0.08` | `6` | `0.6729946919` | `40` | `44` | `0.4329756125` | `0.2974970895` | `0.9478628727` | `0.9287051962` |
| `0.08` | `7` | `0.5524705311` | `48` | `52` | `-0.02147926689` | `-0.2345657713` | `0.9097257068` | `0.914877135` |
| `0.08` | `8` | `0.7876075632` | `61.53712506` | `57.77149465` | `0.9520572363` | `0.7498255252` | `1.004828507` | `0.9524142297` |
| `0.16` | `2` | `0.979733977` | `9` | `13` | `0.6878994908` | `0.6525171608` | `0.9417014445` | `0.9156214113` |
| `0.16` | `3` | `0.7411163962` | `16.44996914` | `20` | `0.5823376804` | `0.4734339064` | `0.9427454591` | `0.9033188418` |
| `0.16` | `4` | `0.585557269` | `29.43575646` | `26` | `1.032111956` | `0.8715925623` | `1.050031783` | `0.9834000159` |
| `0.16` | `5` | `1.312846269` | `37` | `33.13495449` | `0.8972988816` | `0.3793364063` | `0.9989024999` | `0.7950107398` |
| `0.16` | `6` | `1.41163028` | `44.8022702` | `41` | `0.3709415635` | `-0.7045255301` | `0.8990848351` | `0.7960488893` |
| `0.16` | `7` | `1.042048842` | `52` | `48.1655353` | `0.3126075153` | `-0.8267252703` | `0.8800433583` | `0.8894551969` |
| `0.16` | `8` | `0.8119552422` | `63.89108513` | `61` | `0.9582502999` | `0.4885468197` | `0.9595421942` | `0.7818741917` |

**Table 28 (Package 483 — Contact-by-Contact Actual Force vs. Matched Free-Profile Control at $`\varepsilon = 0.08, N = 4096`$ (`paths` contacts `3–10`)).**
*Accumulated shape deformation alters individual kick magnitudes by `-38.59%` (contact 7) to `+19.10%` (contact 10) relative to a solo profile placed at the identical `(q, p)` immediately before each contact.*

| Contact `meet` | Actual `force` | Matched `free` | Rel. Change `percent` (%) |
|---:|---:|---:|---:|
| `3` | `-0.004911639745` | `-0.005967370497` | `-17.69172456` |
| `4` | `0.01182346138` | `0.01255006394` | `-5.789632377` |
| `5` | `-0.01258839078` | `-0.01238725347` | `1.623744182` |
| `6` | `0.006820251878` | `0.006096154584` | `11.87793525` |
| `7` | `0.003623342684` | `0.005900059651` | `-38.58803303` |
| `8` | `-0.01066934257` | `-0.0126044026` | `-15.35225501` |
| `9` | `0.01213101437` | `0.01228539445` | `-1.256614715` |
| `10` | `-0.007323857109` | `-0.006149426064` | `19.09822207` |

**Table 29 (Package 483 — Seventh-Cycle Window-Start Shift Test at $`\varepsilon = 0.08, N = 4096`$ (`shifted`)).**
*Starting the 8-contact window at `46, 47, 48` traps the same pair `(48, 52)` with `g = -0.02147926689`, whereas advancing the window start by a single contact to `49` switches extrema to `(54, 57)` (correcting a typographical `54, 52` slip in primary `packet_483/TEST.md`, matching Table 29 row `49` and `packet_483/raw/data.json`) and jumps sensitivity to `+0.9717753299`, proving the apparent cycle-7 cancellation is a window-selection effect.*

| Start $`j`$ | High $`u`$ | Low $`u`$ | Full `g` | Rigid `ctrl` |
|---:|---:|---:|---:|---:|
| `46` | `48` | `52` | `-0.02147926689` | `-0.2345657713` |
| `47` | `48` | `52` | `-0.02147926689` | `-0.2345657713` |
| `48` | `48` | `52` | `-0.02147926689` | `-0.2345657713` |
| `49` | `54` | `57` | `0.9717753299` | `0.9260412654` |
| `50` | `54` | `57.77149465` | `0.9759875986` | `0.8233898484` |

**Table 30 (Package 483 — Consecutive Local Turning Points Around Cycle 7 at $`\varepsilon = 0.08, N = 4096`$ (`turns`)).**
*Documents `6` distinct turning points inside `[48, 56)` (`48, 50, 51, 52, 54, 55`), showing why extrema `48` (`gain = 0.09620602775`) and `52` (`0.1391645615`) nearly cancel in difference while intermediate turns (`50`, `54`, `57.77149465`) retain full sensitivity (`-1.035196605`, `+0.9904618519`, `-0.9615133452`).*

| Turn Time $`t`$ | Norm. $`x/(\varepsilon\delta)`$ | Full `gain` | Rigid `control` |
|---:|---:|---:|---:|
| `47` | `-0.07212707475` | `0.8373845179` | `0.695401586` |
| `48` | `0.5972047251` | `0.09620602775` | `-0.09892265465` |
| `50` | `-0.340295251` | `-1.035196605` | `-0.9802523737` |
| `51` | `0.08347416254` | `-0.6676065936` | `-0.4597359` |
| `52` | `-0.5077363372` | `0.1391645615` | `0.3702088879` |
| `54` | `0.5092907007` | `0.9904618519` | `0.8605600261` |
| `55` | `-0.08073809954` | `0.4633028385` | `0.1802249011` |
| `56` | `0.3916888368` | `-0.3681119533` | `-0.6218324305` |
| `57.77149465` | `-0.6864693992` | `-0.9615133452` | `-0.7862196706` |

---

<a id="p484"></a>
## 8. Package 484: Impulse-Clock Turn Transitions and Counterfactual Profile Controls

### 8.1 Analytic Results and Finite-Grid Tests (Package 484 `CLOCK.md`, `TURNS.md`, `CONTROL.md`, `REJECTED.md`)

Use $`G\psi=(G_3-G_5)/\sqrt{2}`$, launch $`G e^{i\delta\psi}`$ half a step before the first kick, and take $`h=\pi/4,\ \theta_j=(j+1/2)h`$. In the radial measure $`dX/\sqrt{\pi}`$, splitting the kick-map profile before each contact into even and odd parts $`z = b + \delta d + O(\delta^2)`$ yields the exact tangent evolution $`b^+ = e^{i\epsilon\lvert b\rvert^2} b`$, $`d^+ = e^{i\epsilon\lvert b\rvert^2}(d - 2i\epsilon b\,\mathrm{Re}(\bar b d))`$ and leading force $`F = 4\delta\int\mathrm{Re}(\bar b d)\partial_X\lvert b\rvert^2 + O(\delta^3)`$ (exact finite-$`\delta`$ parity identity $`F = 2\int I_o I'_e`$).

**Theorem 8.1 (Slow-Averaged Third-Harmonic Force Law, Three-Mode Clock, Contact-Turn Criterion, and Weak Fixed-Block Non-Return; `CLOCK.md`, `TURNS.md`).**
1. *Single third harmonic across arbitrarily many higher allowed modes:* Removing $`U_{\theta_j}`$ and averaging over `8` contacts in slow time $`\tau = \epsilon j`$ produces
```math
i B' = -\mathrm{avg}_j\, U_{\theta_j}^{-1}\bigl(\lvert U_{\theta_j} B\rvert^2 U_{\theta_j} B\bigr), \qquad i D' = \mathrm{avg}_j\, U_{\theta_j}^{-1}\bigl((U_{\theta_j} B)^2 \overline{U_{\theta_j} D}\bigr),
```
which for $`B(0)=G,\ D(0)=iG\psi`$ on bounded smooth slow intervals restricts $`B`$ strictly to $`0 \pmod 8`$ and $`D`$ to $`3, 5 \pmod 8`$. Consequently, at frozen $`\tau`$, **even infinitely many excited higher allowed modes generate only a single third harmonic over 8 contacts**:
```math
F_j / \delta = L(\tau)\sin(3\theta_j) + M(\tau)\cos(3\theta_j) + O(\epsilon + \delta^2).
```
A separate parameter-free three-mode projection onto $`B = e^{ir\tau} G`$ ($`r = 1/\sqrt{2}`$) and $`D = e^{ir\tau} a(G_3 - G_5)`$ solves $`i a' = r a + C\bar a`$ ($`a(0)=i/\sqrt{2},\ C = R_{35} < 0`$), giving oscillation frequency $`\omega = \sqrt{r^2 - C^2} = 0.6856331187`$, reversal clock $`\pi/\omega = 4.582031655`$, and repeat clock $`2\pi/\omega = 9.16406331`$.
2. *Exact contact-turn criterion and six-turn mechanism:* From $`q_{j+1} - 2c q_j + q_{j-1} = s\epsilon F_j`$ ($`s = \sin(\pi/4), c = \cos(\pi/4)`$), for nonzero one-sided velocities a velocity reversal occurs directly at contact $`j`$ if and only if
```math
p_j^- p_j^+ < 0 \iff \lvert\epsilon F_j\rvert > \frac{\lvert q_{j+1} - q_{j-1}\rvert}{s}.
```
For a pure third-harmonic block $`F_j^{(3)}`$, the particular solution $`q_j^{(3)} = -\epsilon F_j^{(3)}/4`$ for $`M=0,L>0`$ alone exhibits `6` turns per `8` contacts (`4` kick reversals + `2` free extrema); the count also depends on the homogeneous solution and the force phase. The prepared trajectory in Table 32 exhibits two turns in early blocks and six contact reversals in the block starting at $`j=48`$.
3. *Weak fixed-block non-return obstruction:* Because `8` contacts at $`\delta = 0`$ generate the first-order correction $`8i\epsilon\sum_{k\ge 0}(-1)^k r_{8k} G_{8k}`$ with $`r_8 = \sqrt{8!}/(\sqrt{2}\,4^4 4!) = 0.02310968665 > 0`$ (unaffected by global phase, shift, or tilt), phase-minimized profile distance after any fixed $`l`$ blocks has right derivative at zero strength at least $`8l r_8`$ at $`\delta = 0`$ (the derivative remains positive for sufficiently small $`\lvert\delta\rvert`$). This excludes exact returns for sufficiently small positive strength at fixed $`l`$, without asserting monotonicity on the slow time scale.

**Numerical Result 8.2 (Counterfactual Causal Separation and Monotone Block-Distance Drift Through $`\tau \le 14.08`$; `CONTROL.md`, `TEST.md`).**
In the verified kick-map window $`\tau \le 14.08`$ (capped strictly before the `N = 4096` edge weight breaches $`10^{-7}`$ at $`\tau = 14.64`$), independent 8-contact counterfactual releases fixing $`(q, p)`$ and part norms distinguish two profile sensitivities on the tested grids: (i) the `6`-turn regime at cycle 7 ($`j = 48`$, $`\epsilon = 0.08`$) is sensitive to the rotated **odd** asymmetry relative to the even core (replacing `odd` drops turns `6 -> 2` and flips cosine to `-0.9846`; replacing `even` keeps `6` turns and cosine `+0.9963`; conjugating internal phase at identical intensity changes turns to `5` and drops cosine to `+0.4829`), whereas (ii) the roughly `49%–53%` **impulse amplification** near the repeat clock $`2\pi/\omega`$ (`j = 112, 224, 456`) is sensitive to the deformed **even** core (replacing `even` reduces the force norm to approximately `67.1%–68.6%` while leaving cosine `> 0.993`, whereas replacing `odd` leaves approximately `103.2%–105.5%` of the unmodified block norm). For $`\epsilon=0.08,0.04,0.02`$ with $`\delta=0.01`$, on the sampled `8`-contact slices through $`\tau = 14.08`$, full profile distance `minD` increases monotonically past `0.48` with no exact return detected. This is a finite-grid observation.

### 8.2 Tier II — Verified Numerical Certificates (Tables 31–34)

*Preserved resolution and cutoff record (`packet_484/CONTROL.md`, `packet_484/TEST.md`):* All `15` error groups pass across `N = 4096` and `8192` through $`\tau = 14.08`$ (`two grids` $`\le 3.681 \times 10^{-8}`$, exact turn-count match on every block), while `N = 2048` (`coarse diagnostic` $`\le 3.099 \times 10^{-6}`$) is retained purely diagnostically. Points beyond $`\tau = 14.08`$ are archived in `raw/data.json` for boundary verification only and excluded from all scientific claims. At cycle 7 (`ε = 0.08`, $`j \in \{48, 50, 51, 52, 54, 55\}`$), all six turns occur directly on contacts (`p_before -> F -> p_after`: `+0.699 -> -1.365 -> -0.666`, `-0.271 -> +0.730 -> +0.458`, `+0.565 -> -1.366 -> -0.802`, `-0.626 -> +1.567 -> +0.941`, `+0.076 -> -0.700 -> -0.623`, `-0.801 -> +1.436 -> +0.635`).

**Table 31 (Package 484 — Impulse-Clock Reversal and Repeat Blocks Across $`\varepsilon \in \{0.08, 0.04, 0.02\}`$ at `N = 8192` (`centers`)).**
*Parameter-free 3-mode target clocks `4.582031655`, `9.16406331`, `13.74609497` align cleanly with measured sign reversals (`cosine <= -0.9865`) and repeats (`cosine >= 0.9970`), while norm `scale` amplifies to `1.529241524`, `1.49407116`, `1.506628629` (3-mode `model` error `~33%` vs. full tangent `linear` about `4.2%–4.7%` on those three blocks) and profile distance `minD` climbs monotonically (`~0.12 -> ~0.25 -> ~0.48–0.51`). Audit maxima (`packet_484/raw/data.json`, nine runs including the coarse diagnostic, with `linear` aggregated over each accepted trajectory): `edge 4096` $`\le 7.533 \times 10^{-9}`$, `edge 8192` $`\le 1.086 \times 10^{-12}`$, `two grids` $`\le 3.681 \times 10^{-8}`$, `linear` $`\le 4.421 \times 10^{-2}`$, `coarse diagnostic` $`\le 3.099 \times 10^{-6}`$.*

| $`\varepsilon`$ | Target $`\tau`$ | Mid $`\tau`$ | Start $`j`$ | Cosine | Norm `scale` | Min `minD` | Turns | 3rd `drift` | 3-Mode `model` | Tangent `linear` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.08` | `4.582031655` | `4.76` | `56` | `-0.998160098` | `1.308600848` | `0.125551711` | `6` | `0.07407417711` | `0.2298195244` | `0.02932227228` |
| `0.08` | `9.16406331` | `9.24` | `112` | `0.997046968` | `1.529241524` | `0.2617256509` | `6` | `0.08627061069` | `0.3388569273` | `0.04700215928` |
| `0.08` | `13.74609497` | `13.72` | `168` | `-0.986598344` | `1.379811568` | `0.5095183427` | `10` | `0.1843377582` | `0.3147563736` | `0.07395327619` |
| `0.04` | `4.582031655` | `4.62` | `112` | `-0.9993754952` | `1.280000328` | `0.1211460915` | `6` | `0.03302281706` | `0.2133910563` | `0.02696144415` |
| `0.04` | `9.16406331` | `9.1` | `224` | `0.9990640329` | `1.49407116` | `0.2535672065` | `6` | `0.03918822182` | `0.3281980446` | `0.04329638009` |
| `0.04` | `13.74609497` | `13.9` | `344` | `-0.996212343` | `1.495782664` | `0.5096055646` | `8` | `0.08590335877` | `0.3364277991` | `0.06339211561` |
| `0.02` | `4.582031655` | `4.55` | `224` | `-0.9996624312` | `1.263791405` | `0.1191483165` | `6` | `0.02034988037` | `0.2056398329` | `0.02577704472` |
| `0.02` | `9.16406331` | `9.19` | `456` | `0.9995246782` | `1.506628629` | `0.2548736943` | `6` | `0.02995336863` | `0.3340438172` | `0.04184839294` |
| `0.02` | `13.74609497` | `13.67` | `680` | `-0.9990580492` | `1.423343078` | `0.4828376526` | `4` | `0.03675157067` | `0.3006332936` | `0.05675018436` |

**Table 32 (Package 484 — Block-by-Block Third-Harmonic Projection, Turn Counts, and Profile Distance at $`\varepsilon = 0.08, N = 8192`$ (`blocks`, $`j = 0 \dots 168`$)).**
*Tracks the transition from free turning (`j = 8..32`, `turns = 2`) to kick-dominated reversal (`j = 40..56`, `turns = 6, jump = 6, 6, 4`), back to `2` turns (`j = 72..80`), and up to `10` turns at `j = 168` (`distance = 0.5099219583`). Audit maxima (`packet_484/raw/data.json`): `position` $`\le 3.724 \times 10^{-8}`$, `drift law` $`\le 2.986 \times 10^{-8}`$, `second difference` $`\le 2.879 \times 10^{-8}`$.*

| $`j`$ | $`\tau`$ | $`L`$ | $`M`$ | Turns | Kick `jump` | `third` | `rest` | `alone` | `drift` | `model` | `linear` | Profile `distance` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0.28` | `1.30273487` | `0.1235422987` | `4` | `1` | `5` | `3` | `6` | `0.06101963689` | `0.06741606489` | `0.01136340214` | `0` |
| `8` | `0.92` | `1.078589476` | `0.3422762019` | `2` | `1` | `2` | `2` | `6` | `0.09881078405` | `0.1098029988` | `0.0120324333` | `0.01692648898` |
| `16` | `1.56` | `0.6538161794` | `0.4833169419` | `2` | `2` | `2` | `2` | `6` | `0.1784158545` | `0.1898664923` | `0.01237739917` | `0.0340856693` |
| `24` | `2.2` | `0.08038548829` | `0.5172364966` | `2` | `2` | `2` | `2` | `6` | `0.3056866424` | `0.3099781154` | `0.009670396676` | `0.0516749099` |
| `32` | `2.84` | `-0.5571393714` | `0.4412760665` | `2` | `0` | `2` | `2` | `6` | `0.2276178621` | `0.2432321636` | `0.0172444678` | `0.06981787709` |
| `40` | `3.48` | `-1.146100054` | `0.2785277886` | `6` | `6` | `6` | `4` | `6` | `0.1200374254` | `0.1888636721` | `0.02286751117` | `0.08852972866` |
| `48` | `4.12` | `-1.563599435` | `0.07024202026` | `6` | `6` | `6` | `4` | `6` | `0.07413129439` | `0.20056549` | `0.02641026002` | `0.1077020397` |
| `56` | `4.76` | `-1.705490738` | `-0.1358435769` | `6` | `4` | `6` | `4` | `6` | `0.07407417711` | `0.2298195244` | `0.02932227228` | `0.1271229977` |
| `64` | `5.4` | `-1.517306979` | `-0.297229957` | `3` | `1` | `6` | `3` | `6` | `0.1120995725` | `0.2662459281` | `0.03169542327` | `0.146536365` |
| `72` | `6.04` | `-1.015055901` | `-0.3851056893` | `2` | `0` | `2` | `2` | `6` | `0.1973298744` | `0.3253390084` | `0.0328068639` | `0.1657262975` |
| `80` | `6.68` | `-0.2868621322` | `-0.3880271995` | `2` | `0` | `2` | `2` | `6` | `0.4366991801` | `0.5148299507` | `0.02567695247` | `0.1846030732` |
| `88` | `7.32` | `0.5261661033` | `-0.3113619642` | `4` | `1` | `2` | `2` | `6` | `0.3305790721` | `0.4482563359` | `0.03506304595` | `0.2032626527` |
| `96` | `7.96` | `1.263625297` | `-0.1741478709` | `4` | `1` | `2` | `2` | `6` | `0.1316719391` | `0.3337669406` | `0.04204661183` | `0.2220022336` |
| `104` | `8.6` | `1.783179084` | `-0.00488172454` | `6` | `5` | `6` | `2` | `6` | `0.07834617071` | `0.3240006062` | `0.04476998238` | `0.241292245` |
| `112` | `9.24` | `1.990724148` | `0.1631162217` | `6` | `5` | `6` | `2` | `6` | `0.08627061069` | `0.3388569273` | `0.04700215928` | `0.2617256509` |
| `120` | `9.88` | `1.856327204` | `0.2968133486` | `5` | `3` | `6` | `3` | `6` | `0.1249154562` | `0.3744466282` | `0.04909758089` | `0.2839772456` |
| `128` | `10.52` | `1.414335058` | `0.3690980966` | `2` | `0` | `2` | `2` | `6` | `0.1909820826` | `0.4503196977` | `0.05091854416` | `0.3088001707` |
| `136` | `11.16` | `0.7506740961` | `0.3643749423` | `2` | `2` | `2` | `2` | `6` | `0.3308711369` | `0.64849257` | `0.05095919826` | `0.3370662019` |
| `144` | `11.8` | `-0.01738078263` | `0.2828373456` | `2` | `1` | `2` | `4` | `6` | `0.6683913572` | `1.149358496` | `0.04056046246` | `0.3698342458` |
| `152` | `12.44` | `-0.7638251776` | `0.1417833693` | `2` | `0` | `2` | `2` | `6` | `0.2401869217` | `0.3978427738` | `0.06252937678` | `0.4084221939` |
| `160` | `13.08` | `-1.375195482` | `-0.02733931269` | `4` | `1` | `2` | `2` | `6` | `0.1442962525` | `0.2556015082` | `0.06859350314` | `0.454462001` |
| `168` | `13.72` | `-1.768169337` | `-0.1863683899` | `10` | `6` | `6` | `2` | `6` | `0.1843377582` | `0.3147563736` | `0.07395327619` | `0.5099219583` |

**Table 33 (Package 484 — Even-Sector Modal Composition $`G`$, $`G_8`$, and Higher Modes Across $`\varepsilon \in \{0.08, 0.04, 0.02\}`$ at `N = 8192` (`modes`)).**
*Confirms that $`G_8`$ initially captures `95.71%–98.14%` of non-$`G`$ even weight (`j = 8`), drops to `~50%` near the repeat clock, and falls to approximately `17.26%–19.54%` by $`\tau = 14.08`$ with `other` weights between `0.207` and `0.253`. Audit maximum (`packet_484/raw/data.json`): `parity` $`\le 9.460 \times 10^{-14}`$.*

| $`\varepsilon`$ | Contact $`j`$ | Weight $`G`$ | Weight $`G_8`$ | Remainder `other` | $`G_8`$ Share `fraction` |
|---:|---:|---:|---:|---:|---:|
| `0.08` | `8` | `0.9996296903` | `0.0002483785388` | `1.112358791e-05` | `0.9571348873` |
| `0.08` | `56` | `0.9840874623` | `0.01399443844` | `0.001817709991` | `0.8850434525` |
| `0.08` | `112` | `0.932386274` | `0.03314628922` | `0.03436087503` | `0.4910040229` |
| `0.08` | `168` | `0.7569365837` | `0.04720207784` | `0.1957481789` | `0.1942870053` |
| `0.08` | `176` | `0.694745509` | `0.05267213153` | `0.2524670584` | `0.1726167378` |
| `0.04` | `8` | `0.9998381314` | `5.854581991e-05` | `1.109723067e-06` | `0.9813978214` |
| `0.04` | `112` | `0.9851731547` | `0.01330275128` | `0.001423523636` | `0.9033344383` |
| `0.04` | `224` | `0.936458854` | `0.03228432468` | `0.03114960956` | `0.5089440702` |
| `0.04` | `344` | `0.7568662468` | `0.04836346585` | `0.1946578273` | `0.19900917` |
| `0.04` | `352` | `0.7288006493` | `0.05121631144` | `0.2198686809` | `0.1889308257` |
| `0.02` | `8` | `0.9998853034` | `1.437928163e-05` | `3.956170258e-07` | `0.9732237063` |
| `0.02` | `224` | `0.985653304` | `0.01294592362` | `0.001300086905` | `0.9087402818` |
| `0.02` | `456` | `0.9358192291` | `0.03205777569` | `0.03201705063` | `0.500317793` |
| `0.02` | `680` | `0.7801639528` | `0.04626273643` | `0.1734604212` | `0.2105501165` |
| `0.02` | `704` | `0.7421588742` | `0.05036923323` | `0.2073579857` | `0.1954362191` |

**Table 34 (Package 484 — Independent Counterfactual Free-Release Controls Across All Four Tested Blocks at `N = 8192` (`trials`)).**
*Each row launches an independent 8-contact kick-map run from the specified replacement at exact matched `(q, p)` (`match` $`\le 1.562 \times 10^{-16}`$). At `j = 48`, `odd` restores `2` turns (`-0.9845582`) while `even` preserves `6` turns (`+0.9963021`); at repeat blocks (`j = 112, 224, 456`), `even` removes the amplification (`scale = 0.6705767, 0.6855054, 0.6771478`) while `odd` preserves it (`1.0321948, 1.0553097, 1.0458797`); `phase` preserves intensity and initial kick identically (`same intensity` $`\le 4.518 \times 10^{-16}`$, `same force` $`\le 6.551 \times 10^{-14}`$) yet diverges on subsequent kicks (`cosine = 0.4828703..0.7271366`). Audit maxima (`packet_484/raw/data.json`): `match` $`\le 1.562 \times 10^{-16}`$, `check trajectory` $`\le 7.211 \times 10^{-13}`$, `trial edge` $`\le 6.484 \times 10^{-14}`$, `copies` $`\le 4.767 \times 10^{-12}`$, `same intensity` $`\le 4.518 \times 10^{-16}`$, `same force` $`\le 6.551 \times 10^{-14}`$.*

| $`\varepsilon`$ | Start $`j`$ | Release Case | Turns | First Kick $`F/\delta`$ | Cosine | Norm `scale` |
|---:|---:|---|---:|---:|---:|---:|
| `0.08` | `48` | `same` | `6` | `-1.3654443` | `1.0000000` | `1.0000000` |
| `0.08` | `48` | `free` | `2` | `1.1802082` | `-0.9827033` | `0.8440027` |
| `0.08` | `48` | `phase` | `5` | `-1.3654443` | `0.4828703` | `0.8422017` |
| `0.08` | `48` | `even` | `6` | `-1.0986425` | `0.9963021` | `0.8223769` |
| `0.08` | `48` | `odd` | `2` | `1.6238105` | `-0.9845582` | `1.1316098` |
| `0.08` | `112` | `same` | `6` | `1.9935278` | `1.0000000` | `1.0000000` |
| `0.08` | `112` | `free` | `4` | `1.3204424` | `0.9936184` | `0.6499394` |
| `0.08` | `112` | `phase` | `4` | `1.9935278` | `0.6768644` | `1.0447199` |
| `0.08` | `112` | `even` | `4` | `1.3438767` | `0.9939897` | `0.6705767` |
| `0.08` | `112` | `odd` | `7` | `2.3259237` | `0.9872807` | `1.0321948` |
| `0.04` | `224` | `same` | `6` | `1.9086907` | `1.0000000` | `1.0000000` |
| `0.04` | `224` | `free` | `8` | `1.2809881` | `0.9985926` | `0.6682884` |
| `0.04` | `224` | `phase` | `4` | `1.9086907` | `0.7024744` | `0.9936245` |
| `0.04` | `224` | `even` | `8` | `1.2913796` | `0.9986318` | `0.6855054` |
| `0.04` | `224` | `odd` | `6` | `2.1378986` | `0.9975071` | `1.0553097` |
| `0.02` | `456` | `same` | `6` | `1.9290912` | `1.0000000` | `1.0000000` |
| `0.02` | `456` | `free` | `10` | `1.2617276` | `0.9997792` | `0.6635515` |
| `0.02` | `456` | `phase` | `6` | `1.9290912` | `0.7271366` | `0.9945337` |
| `0.02` | `456` | `even` | `10` | `1.2918566` | `0.9997858` | `0.6771478` |
| `0.02` | `456` | `odd` | `6` | `2.0478227` | `0.9994915` | `1.0458797` |

---

<a id="p485"></a>
## 9. Package 485: Two-Mode Averaged Cycles, Countable-Strength Closure Obstruction, and Higher-Mode Partial Return

### 9.1 Analytic Results and Finite-Grid Tests (Package 485 `MID.md`, `TWO.md`, `EXTEND.md`, `FLOW.md`, `REJECTED.md`)

Let $`P f(X) = f(-X)`$, $`C f = \bar f`$, $`R = PC`$, $`V = U_{h/2}`$, $`K f = f e^{i\epsilon\lvert Pf\rvert^2}`$, and $`M = VKV`$, starting from the Package 484 profile $`f = G e^{i\delta\psi}`$ with $`G\psi=(G_3-G_5)/\sqrt2`$, satisfying $`Rf = f`$ and exact reversibility $`R M R = M^{-1}`$.

**Theorem 9.1 (Exact Half-Period Closure Test, Countable-Strength Exact Return Obstruction, and Exact Two-Mode Averaged Period; `MID.md`, `TWO.md`).**
1. *Necessary and sufficient half-period symmetry test:* Setting $`A_{2j} = M^j`$, $`A_{2j+1} = K^{1/2} V M^j`$, and $`y = A_m f`$, exact factorization $`M^m = R A_m^{-1} R A_m`$ gives, for every integer $`m \ge 1`$ and $`S \in \{I, P\}`$,
```math
M^m f = e^{i\beta} S f \iff y = e^{i\beta} S R y, \qquad d_m^2 = 2 - 2\max_{T\in\{I,P\}}\left\lvert\int y(X)(Ty)(X)\,\frac{dX}{\sqrt{\pi}}\right\rvert.
```
Zero defect $`d_m = 0`$ is exact for full state closure (up to global phase and partner exchange); small nonzero $`d_m`$ does not bound end-of-cycle distance uniformly because Lipschitz factors multiply across $`m/2`$ kicks.
2. *Countable-strength exact closure obstruction:* In the oscillator Sobolev algebra $`(\|Xf\|_2^2 + \|\partial_X f\|_2^2)^{1/2}`$, $`1 - \lvert\langle Sf, M^m f\rangle\rvert^2`$ is real-analytic in $`\epsilon \in \mathbb{R}`$ for every $`m \ge 1, S \in \{I, P\}`$. For every fixed $`\lvert\delta\rvert \le 0.01`$, write $`U_{\theta_j} f=a+b`$ with even $`a`$ and odd $`b`$. The exponential remainder obeys $`\eta = \delta^2\|G\psi^2\|_2/2 \le 33\delta^2`$, $`\|a\|_\infty, \|f\|_\infty \le 1.34`$, and $`\|b\|_\infty \le 0.135`$, with $`\|a-G\|_2\le\eta,\ \|b\|_2\le\lvert\delta\rvert`$. After undoing free propagation, the strength derivative at zero divided by $`im`$ is the mean of $`U_{-\theta_j}(\lvert P U_{\theta_j}f\rvert^2 U_{\theta_j}f)`$ over the first $`m`$ kicks. At zero asymmetry each term has eighth projection $`-r_8`$. For general small asymmetry the even part before back-rotation is $`\lvert a\rvert^2a-\bar a b^2`$. If the mean were proportional to $`f`$, the scalar would have modulus at most $`1.34^2`$. Comparing eighth projections would bound $`r_8`$ above by the rightmost expression below, contradicting
```math
r_8 = \frac{\sqrt{8!}}{\sqrt{2}\,4^4 4!} \approx 0.02311 > 0.022 > (1 + 1.34 + 2\cdot 1.34^2)\eta + 1.34\cdot 0.135\lvert\delta\rvert.
```
Hence at every $`\epsilon = 0`$ return ($`m = 4l, S = P^l`$ for nonzero $`\delta`$ by the nonzero projections on modes 0, 3 and 5, but all positive $`m`$ and both exchanges for $`\delta=0`$), the $`\epsilon`$-derivative is strictly transverse to global phase, so no analytic return function vanishes identically. Taking the countable union over all $`(m, S)`$ proves that the set of real $`\epsilon`$ admitting ANY exact positive integer-contact closure is **at most countable** (without excluding exceptional $`\epsilon`$ or approximate late returns).
3. *Exact two-mode averaged cycle vs. higher-mode escape:* In contact axes let $`\mathcal P`$ retain only indices divisible by eight and $`A_j=\int G^{4-j}G_8^j\,dX/\sqrt\pi`$. In the symmetric slow-averaged ODE $`B' = i\mathcal{P}(\lvert B\rvert^2 B)`$ ($`B(0) = G`$, conserving $`\|B\|_2^2 = 1`$ and $`W = \int\lvert B\rvert^4`$), truncating to $`\{G, G_8\}`$ ($`B=bG+cG_8`$, $`c/b = t e^{i\phi}, s = \cos\phi`$) yields exact Gaussian moments ($`r = 1/\sqrt{2}, L = 2^8 8!`$)
```math
\frac{(A_1, A_2, A_3, A_4)}{r} = \left(\frac{105}{\sqrt{L}}, \frac{6435}{32768}, \frac{3675}{32768\sqrt{L}}, \frac{454689481}{1073741824}\right)
```
and $`W - r = t D(t, s)/(1 + t^2)^2`$ with $`D=4A_1s+[2A_2(1+2s^2)-2r]t+4A_3st^2+(A_4-r)t^3`$. We have $`D(1/4,s)<0`$ and $`D_t < -0.58`$ throughout $`[0, 1/4] \times [-1, 1]`$. Thus for $`s>0`$ there is exactly one positive root $`t(s)`$ there, tending to zero as $`s\downarrow0`$. Along this branch $`\dot\phi=D_t/4`$, so the relative phase goes from $`+\pi/2`$ to $`-\pi/2`$. The first return up to common phase has period
```math
T = 8\int_0^{\pi/2} \frac{d\phi}{-D_t(t(\cos\phi), \cos\phi)} = 15.1598755892\dots
```
(with $`G`$ weight never dropping more than `2.39%` points). Yet in the untruncated ODE, $`\langle G_{16}, B'(0)\rangle = i\sqrt{16!}/(\sqrt{2}\,4^8 8!) \neq 0`$ immediately takes the solution outside the two-mode subspace. This does not exclude a later full return.

**Theorem 9.2 (Exact Per-Kick Mode-Transfer Balance and Higher-Mode Partial Return; `EXTEND.md`, `FLOW.md`, `TEST.md`).**
Decomposing $`u(s) = e^{isI} z = b G + c G_8 + w`$ ($`0 \le s \le \epsilon`$, $`I = \lvert Pz\rvert^2`$) inside each kick yields the exact transfer identity
```math
\frac{d\lvert b\rvert^2}{ds} = J - 2\,\mathrm{Im}\bigl(\bar b\langle G, I w\rangle\bigr), \qquad J = -2\langle G, I G_8\rangle\,\mathrm{Im}(\bar b c),
```
where $`-J`$ enters $`d\lvert c\rvert^2/ds`$ identically and free rotation preserves both weights. Consequently, the integral of $`J`$ isolates direct $`G_8 \to G`$ transfer while the exact remainder $`\Delta\lvert b\rvert^2 - \int J`$ measures return from the orthogonal complement $`w`$. On matched ultra-fine grids `N = 65536, 131072`, the numerical decomposition shows that the verified `j = 232 -> 256` partial rebound of $`G`$ at $`\epsilon = 0.08`$ (both with and without oscillation $`\delta`$) receives the following shares from the complement of the pair, which can include indices below 8 (`96.73%` at $`\delta = 0.01`$, `97.40%` at $`\delta = 0`$). The weights measure squared profile norms, not fractions of the full field energy.

### 9.2 Tier II — Verified Numerical Certificates (Tables 35–39)

*Preserved grid-extension and verification record (`packet_485/EXTEND.md`, `packet_485/TEST.md`):* When the initial `N = 32768` run revealed a candidate rebound of $`G`$ at $`\tau \approx 19.36`$ after `N = 16384` had already hit the `1e-07` edge cutoff, the single-grid observation was explicitly withheld until matched `N = 65536` and `131072` grids were added (confirming `weights` agreement to `3.399e-09` and `distance` agreement to `3.105e-07` through `j = 266`, $`\tau = 21.28`$, plus `n = 48` ODE truncation check). All `15` error groups pass; `ε = 0.04` and `0.02` terminate at shorter slow horizons ($`\tau = 18.16–19.48`$) before reaching the rebound window, so the absence of same-phase rebound there does not refute a later rebound.

**Table 35 (Package 485 — Symmetric Slow-Averaged Projections Across $`n \in \{2, 3, 6, 12, 24, 48\}`$ Modes vs. Exact Two-Mode Period $`T = 15.15987559`$ (`proj`)).**
*The `n = 2` truncation closes up to common phase at the rounded period `T = 15.15987559` (`outside = 6.669838126e-14`, `half period = 7.579937795`); unlocking `G_16` (`n = 3`) gives at that time `outside = 0.1369565529`, growing to `0.5983814736` (`35.8%` weight outside $`G`$) at `n = 48` (absolute weight difference `< 0.0005` in $`G(T)`$ from `n = 24 -> 48`). Audit maxima (`packet_485/raw/data.json`): `norm ODE` $`\le 1.443 \times 10^{-10}`$, `quartic` $`\le 2.490 \times 10^{-10}`$, `period` $`\le 8.641 \times 10^{-12}`$, `closure metric` $`\le 6.912 \times 10^{-12}`$, `two modes` $`\le 6.670 \times 10^{-14}`$, `half period` $`\le 8.641 \times 10^{-12}`$.*

| Modes $`n`$ | First `turn` | Two-Mode $`T`$ | Weight $`G(T)`$ | Weight $`G_8(T)`$ | Outside Norm `outside` |
|---:|---:|---:|---:|---:|---:|
| `2` | `7.579937795` | `15.15987559` | `1` | `4.448674063e-27` | `6.669838126e-14` |
| `3` | `9.847408385` | `15.15987559` | `0.9812429026` | `0.01582589521` | `0.1369565529` |
| `6` | `18.78701767` | `15.15987559` | `0.8352482123` | `0.05638211757` | `0.405896277` |
| `12` | `20.11424718` | `15.15987559` | `0.6881106635` | `0.06520600122` | `0.5584705333` |
| `24` | `19.2828673` | `15.15987559` | `0.6424260031` | `0.06123872838` | `0.5979749133` |
| `48` | `19.13197971` | `15.15987559` | `0.641939612` | `0.06078103977` | `0.5983814736` |

**Table 36 (Package 485 — Accepted Matched-Grid Horizons and Direct / Midpoint Closure Minima Across $`\varepsilon \in \{0.08, 0.04, 0.02\}`$ and $`\delta \in \{0, 0.01\}`$ (`runs` summary)).**
*Across up to `266` direct contacts ($`\tau = 21.28`$) and `533` midpoint candidates (`m = 1..533`) at $`\epsilon = 0.08, \delta = 0.01`$, no full closure was detected. Rounded minima are `direct = 0.2032626527`, `mid = 0.127922909` for $`\epsilon m \ge 7`$, `allmid = 0.008476830029`. Audit maxima (`packet_485/raw/data.json`, all `23` runs plus `free` and `rev`): `reverse` $`\le 1.079 \times 10^{-14}`$, `free` $`\le 6.829 \times 10^{-8}`$, `edge` $`\le 9.543 \times 10^{-8}`$, `mass` $`\le 8.150 \times 10^{-14}`$, `weights` $`\le 3.399 \times 10^{-9}`$, `distance` $`\le 3.105 \times 10^{-7}`$.*

| $`\varepsilon`$ | $`\delta`$ | Fine Grid $`N`$ | Last $`j`$ | End $`\tau`$ | Max $`m`$ | Min `direct` | Min `mid` | Min `allmid` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.08` | `0` | `131072` | `262` | `20.96` | `525` | `0.2033827583` | `0.1276014698` | `0.00804958405` |
| `0.08` | `0.01` | `131072` | `266` | `21.28` | `533` | `0.2032626527` | `0.127922909` | `0.008476830029` |
| `0.04` | `0` | `32768` | `454` | `18.16` | `909` | `0.1962843974` | `0.122082145` | `0.003844672338` |
| `0.04` | `0.01` | `65536` | `487` | `19.48` | `975` | `0.1962587018` | `0.1225084588` | `0.00406928468` |
| `0.02` | `0` | `32768` | `918` | `18.36` | `1837` | `0.1932061334` | `0.1205046672` | `0.001884410327` |
| `0.02` | `0.01` | `32768` | `915` | `18.3` | `1831` | `0.1932318521` | `0.120949519` | `0.001999114758` |

**Table 37 (Package 485 — Maximum Fundamental and Pair Weight Recovery Gains From Prior Minima (`runs` gain summary)).**
*At $`\epsilon = 0.08`$, same-phase (`8`-step) fundamental weight rebounds by `0.08453178426` ($`\delta = 0`$) and `0.07808374016` ($`\delta = 0.01`$) and joint `G + G_8` pair weight rebounds by `0.05999418396` and `0.05582915251`, whereas `ε = 0.04, 0.02` reach their edge cutoffs before any 8-step rebound (`G8step = pair8step = 0`).*

| $`\varepsilon`$ | $`\delta`$ | Max Gain $`G`$ | Max Gain `pair` | 8-Step `G8step` | 8-Step `pair8step` |
|---:|---:|---:|---:|---:|---:|
| `0.08` | `0` | `0.08740896853` | `0.07200022661` | `0.08453178426` | `0.05999418396` |
| `0.08` | `0.01` | `0.08175090736` | `0.06481329073` | `0.07808374016` | `0.05582915251` |
| `0.04` | `0` | `0.0002855001769` | `0.0009716929809` | `0` | `0` |
| `0.04` | `0.01` | `0.002190275011` | `0.001406053937` | `0` | `0` |
| `0.02` | `0` | `4.955942448e-05` | `5.220647201e-05` | `0` | `0` |
| `0.02` | `0.01` | `4.648192904e-05` | `4.913560402e-05` | `0` | `0` |

**Table 38 (Package 485 — Exact Per-Kick Mode-Transfer Balance Across `j = 232 -> 240 -> 248 -> 256` at $`\varepsilon = 0.08, N = 131072`$ (`transfer`)).**
*Over `232 -> 256`, direct $`G_8 \to G`$ flow `J` accounts for only `2.60%` (`0.002198895546` of `0.08453178426`) at $`\delta = 0`$ and `3.27%` (`0.002549928447` of `0.07808374016`) at $`\delta = 0.01`$, while all modes outside the pair together supply `97.40%` (`0.08233288871`) and `96.73%` (`0.07553381172`); on `248 -> 256`, direct flow reverses sign (`J = -0.0006572367765` and `-0.0004613364099`) out of $`G`$ into $`G_8`$ while BOTH weights gain from that complement. Audit maxima (`packet_485/raw/data.json`): `flux grid` $`\le 4.907 \times 10^{-11}`$, `flux quadrature` $`\le 4.259 \times 10^{-15}`$, `flux balance` $`\le 2.238 \times 10^{-16}`$.*

| $`\delta`$ | Start $`i`$ | End $`k`$ | $`\Delta G`$ | $`\Delta G_8`$ | Direct $`J`$ | Higher `rest` | Pair `both` | Direct `share` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `232` | `240` | `0.01674827185` | `-0.01850125725` | `0.001361876136` | `0.01538639571` | `-0.0017529854` | `0.08131442745` |
| `0` | `240` | `248` | `0.03988058681` | `-0.009733768435` | `0.001494256186` | `0.03838633062` | `0.03014681837` | `0.03746825976` |
| `0` | `248` | `256` | `0.0279029256` | `0.001944439991` | `-0.0006572367765` | `0.02856016238` | `0.02984736559` | `-0.02355440379` |
| `0` | `232` | `256` | `0.08453178426` | `-0.0262905857` | `0.002198895546` | `0.08233288871` | `0.05824119856` | `0.02601264797` |
| `0.01` | `232` | `240` | `0.01569472797` | `-0.01844042669` | `0.001410070084` | `0.01428465789` | `-0.002745698719` | `0.08984355044` |
| `0.01` | `240` | `248` | `0.0376220242` | `-0.009947496501` | `0.001601194773` | `0.03602082942` | `0.0276745277` | `0.04256003783` |
| `0.01` | `248` | `256` | `0.02476698799` | `0.00123429573` | `-0.0004613364099` | `0.0252283244` | `0.02600128372` | `-0.01862706963` |
| `0.01` | `232` | `256` | `0.07808374016` | `-0.02715362746` | `0.002549928447` | `0.07553381172` | `0.0509301127` | `0.03265633078` |

**Table 39 (Package 485 — Same-Phase Profile Weight and Distance Slices at $`\varepsilon = 0.08, N = 131072`$ (`runs` slices)).**
*Documents the near-total depletion of $`G`$ at $`j = 232`$ (`0.001780267038` at $`\delta = 0`$, `0.002045361892` at $`\delta = 0.01`$), the partial rebound through $`j = 256`$ (`0.0863120513` and `0.08012910206`; peaking at `0.08370269427` at $`j = 258`$ for $`\delta = 0.01`$ before easing to `0.0736187454` at $`j = 264`$ and `0.07204974025` at $`j = 266`$), and persistently large full-profile distance (`>= 1.188` across the rebound).*

| $`\delta`$ | Contact $`j`$ | Slow Time $`\tau`$ | Weight $`G`$ | Weight $`G_8`$ | Profile `distance` |
|---:|---:|---:|---:|---:|---:|
| `0` | `0` | `0` | `1` | `8.544120705e-34` | `0` |
| `0` | `190` | `15.2` | `0.5307140849` | `0.06298685934` | `0.7368836281` |
| `0` | `224` | `17.92` | `0.03634107998` | `0.04890303672` | `1.27229449` |
| `0` | `232` | `18.56` | `0.001780267038` | `0.0290052434` | `1.384056927` |
| `0` | `240` | `19.2` | `0.01852853889` | `0.01050398615` | `1.314443171` |
| `0` | `248` | `19.84` | `0.0584091257` | `0.0007702177159` | `1.231519549` |
| `0` | `256` | `20.48` | `0.0863120513` | `0.002714657707` | `1.18845351` |
| `0` | `262` | `20.96` | `0.08602103149` | `0.009024892462` | `1.188870538` |
| `0.01` | `0` | `0` | `0.9999002726` | `2.713148834e-07` | `0` |
| `0.01` | `190` | `15.2` | `0.5318746611` | `0.06315180068` | `0.7356898204` |
| `0.01` | `224` | `17.92` | `0.0368951889` | `0.0491414368` | `1.270985822` |
| `0.01` | `232` | `18.56` | `0.002045361892` | `0.02938372425` | `1.381742885` |
| `0.01` | `240` | `19.2` | `0.01774008986` | `0.01094329756` | `1.31659003` |
| `0.01` | `248` | `19.84` | `0.05536211406` | `0.0009958010624` | `1.236636121` |
| `0.01` | `256` | `20.48` | `0.08012910206` | `0.002230096792` | `1.197400884` |
| `0.01` | `266` | `21.28` | `0.07204974025` | `0.01242729606` | `1.209596324` |

---

## 10. Structural Synthesis Across Packages 478–485

Uniting Packages `478–485` resolves the nonlinear fate of counter-orbiting high-frequency wavepackets on the stable cross-colour orbital circle of Paper CX (`Packages 476–477`) across four interlocking regimes of the unmodified pure-root action $`\mathcal{L}_0 = 1 - \sqrt{D}`$:

1. **Higher-order feedback, polarization shear, and mirror obstructions against autonomous locking (§§2–4):** Beyond the cubic common delay of Paper CX (`Package 477`), fifth-order radial-mode memory (§2) near $`B=1/4`$ reverses sign between $`M = 2`$ (destabilizing) and every fixed $`M \ge 3`$ (restoring relative to $`B - 1/4`$ via universal bounds $`0 < P < Q < 5P`$), yet shifts both circular components identically and remains subdominant to the $`O(\epsilon)`$ delay; in the separate slow-envelope equation, $`W - 1/\sqrt{2} = 4\pi k I`$ keeps overlap constant at $`k = 0`$ even as modal transfer proceeds. At first width order $`O(m^{-1/2})`$ (§3), at $`\nu=1/4`$ normal-bundle curvature $`K = -11\sqrt{2}/16`$ produces a cycle-accumulating odd polarization shear without any direct contact torque, while exact weighted conservation $`\epsilon_+\Delta C_+ - \epsilon_-\Delta C_- = 0`$ forbids mean relative angle shifts at equal works. Exact full-PDE reflection symmetry $`S`$ (§4) then proves that common detuning alone cannot break equal-work/equal-center symmetry, while at $`\Omega=1/2`$ the pure opposite cubic phase of §4 produces, at the indicated Taylor orders after $`M=4l>0`$ contacts, constant-modulus centre/momentum splitting ($`M\sqrt{6}/2`$) and strictly positive full-cycle mismatch growth for EVERY launch time $`d_0 \in (0, \pi)`$ (backed in the slow-tangent ODE by the exact invariant $`\|d_{[3]}\|_p^2 - \|d_{[1]}\|_p^2 = 1`$).
2. **Zero-imbalance transverse pendulum vs. amplitude drift and synchronized-return obstructions (§§5–6):** Zeroing the sector imbalance ($`J = 0`$) removes the monotone floor and — on the radially stable $`B = 1/8, \nu = 5/16`$ circle — for the specified input yields at leading order an exact `8`-interval transverse radial pendulum with synchronized peak compression at its free turning points ($`u = 1.5 + 4b`$) and quiet pauses (§5), alongside a phase-selective exponentially decaying ray on the filled-ring averaged model (via $`\rho = R_{22} < 2\lvert R_{35}\rvert`$, though polarized $`J`$ rules out any open contracting basin). Pushing beyond linearized perturbations (§6) exposes two sharp obstructions: exact $`\mathbb{Q}[\sqrt{5}]`$ cubic drift $`v_3 \neq 0`$ increases squared free-arc amplitude as $`8(b+1)V^2`$ behind an apparently stationary fixed-clock height, and second-order selection $`H_j = \alpha_*\cos(3\theta_j)`$ with certified $`V_H \neq 0`$ obstructs synchronized 8-contact center-and-momentum return for the stated preparation along every small-parameter path with $`\epsilon\delta\ne0`$, matching `64`-contact finite-strength swings and non-contracting `±10%` perturbations.
3. **Shape-memory symplectic transfer and causal decomposition of multi-turn dynamics (§§7–8):** Exact symplectic conservation $`1 = \det M + 2\,\mathrm{Im}\langle v_{1,\mathrm{int}}, v_{2,\mathrm{int}}\rangle`$ (§7) together with the weak-kick expansion for each fixed contact count shows that internal shape memory contracts center Jacobian area after `2` contacts yet expands it after every full `8`-contact cycle (modes `3, 5` cancel; higher pairs $`a_{8j-1}^2 - a_{8j+1}^2 > 0`$ drive $`\det M_8 > 1`$) and, for $`\delta^2=o(\epsilon)`$, degrades vertex-height stability relative to rigid shifts, while revealing that cycle 7's apparent cancellation is a `6`-turn window artifact. Slow tangent averaging (§8) then explains why arbitrarily many allowed higher modes at frozen slow time produce a single third harmonic over `8` contacts. A separate three-mode truncation predicts the clock $`\omega = \sqrt{1/2 - R_{35}^2}`$. Counterfactual profile-replacement launches distinguish the effects of **odd**-asymmetry phase rotation (which changes the observed count to `6` contact-driven turns at $`j = 48`$) and **even**-core deformation (which contributes to the roughly `49%–53%` impulse amplification near $`2\pi/\omega`$).
4. **Countable-strength exact closure obstruction vs. genuine higher-mode partial return (§9):** Exact time-reversibility ($`R M R = M^{-1}`$) yields a sharp half-period closure test, and real-analyticity in $`\epsilon`$ with $`r_8 > 0.022`$ proves at most countably many real kick strengths admit exact integer-contact closure for any fixed $`\lvert\delta\rvert \le 0.01`$. Whereas the `2`-mode $`\{G, G_8\}`$ slow truncation closes up to common phase with period $`T \approx 15.15987559`$, unlocking $`G_{16}`$ and higher modes takes the averaged orbit beyond that subspace — yet on matched `65536 / 131072` kick-map grids, for $`\epsilon=0.08,\delta=0.01`$, after depleting to `0.20%`, the fundamental weight $`G`$ genuinely rebounds to `8.01%` (`8.37%` peak at $`j = 258`$) via a collective return in which `96.73%` (`97.40%` at $`\delta = 0`$) flows back from the orthogonal complement of $`\{G,G_8\}`$. The calculation does not resolve its individual mode contributions.

---

## 11. Tier III — Unified Exclusion & `OPEN` Ledger (Packages 478–485)

All `28` open mathematical problems sealed verbatim in `packet_478..485/OPEN.md` (`4 + 4 + 4 + 4 + 3 + 3 + 3 + 3 = 28`) are preserved without overclaiming closure, alongside the explicit exclusion boundaries recorded in `packet_478..485/REJECTED.md` (no single-mode $`n = 4`$ sign validity at $`M = 2`$, no dominance at fixed encounter count and sufficiently small strength over the $`O(\epsilon)`$ delay, no uniform detuning interval across $`M`$, and no full-PDE slow-horizon theorem in §2; no inference of identical local polarization from mean-angle cancellation, no autonomous sign selection in offset pairs, and no inference of infinite-contact growth from fixed-$`M`$ slope growth in §3; no spontaneous symmetry breaking from common detuning, no sufficiency of center coincidence without momentum tilt, and no proof of exponential instability or slow-time full-PDE transfer in §4; no phase determination from $`J = 0`$ alone, no equivalence of compression and turnaround, and no proof of an open nonlinear contracting basin on the filled ring in §5; no state return from fixed-clock height repetition, no ban on alternative periods or profiles, and no inference of total-energy conservation from oscillator action $`I`$ in §6; no inference of swing stabilization from single-kick force reduction, no loss of state information from transient Jacobian contraction, and no literal transfer of discrete kick corners to smooth finite-duration contacts in §7; no quantitative amplification forecast from the 3-mode clock, no independent-body splitting from even/odd counterfactuals, and no proof of irreversibility or decay from $`\tau \le 14.08`$ drift in §8; and no proof of exact periodicity, irreversibility, or absence of late approximate recurrence beyond the verified `131072`-grid horizon in §9).

**Table 40 (Unified `28`-Item `OPEN` Ledger Across Packages `478–485`).**
*Each English summary refers to its bundled `packet_<NNN>/OPEN.md` source inside `PAPER_CXI_PRIMARY_INPUTS.zip` and carries status `OPEN`.*

| Open ID | Pkg | Unresolved Pure-PDE Problem | Archive Source | Status |
|---|---:|---|---|---|
| `OPEN-478.1` | 478 | Establish a quantitative approximation bound from the exact $`\alpha = 0`$ solution to the reduced envelope equation on $`M\epsilon = O(1)`$, jointly controlling slow background reconfiguration, higher variations, longitudinal spreading, and free-time margin in the outer chart. | `packet_478/OPEN.md` | OPEN |
| `OPEN-478.2` | 478 | Determine whether a higher order incorporating sphere curvature and finite radial width alters the polarization phase difference (a common shift cannot restore both circular readouts simultaneously; initiated at $`O(m^{-1/2})`$ in Package `479`). | `packet_478/OPEN.md` | OPEN |
| `OPEN-478.3` | 478 | At $`k = 0`$, determine whether the weighted excitation $`I`$ in the slow-averaged equation remains bounded for all time or whether constant overlap permits drift into arbitrarily high radial modes (boundedness for $`k \neq 0`$ does not imply return or recovery after perturbation). | `packet_478/OPEN.md` | OPEN |
| `OPEN-478.4` | 478 | Determine whether the fundamental projection returns together with the full radial profile on a repeated slow-averaged cycle, separating agreement of the overlap integral $`W`$ from label-by-label return and simple accumulation of a global phase. | `packet_478/OPEN.md` | OPEN |
| `OPEN-479.1` | 479 | At equal works, determine whether a genuine mean polarization rotation beyond the radial-center contribution arises at the next width order, requiring radial derivatives in the quartic action, both quadratic-variation channels, finite envelope-speed corrections, and background deformation. | `packet_479/OPEN.md` | OPEN |
| `OPEN-479.2` | 479 | Determine whether the odd spatial polarization shear coupled to asymmetric intensity can feed back into the mean angle during long-time accumulation, transferring the first width order into the Package `478` slow regime and establishing its full-root validity horizon. | `packet_479/OPEN.md` | OPEN |
| `OPEN-479.3` | 479 | Under longitudinal work transport along $`z`$, establish the separate window-boundary balance distinguishing compensation across two full waves from angle readouts on a single axial cross-section. | `packet_479/OPEN.md` | OPEN |
| `OPEN-479.4` | 479 | Determine whether the dynamics can autonomously select the sign of radial offset $`b`$ and work difference from the sign of an initial angular error without hand-prepared asymmetry. | `packet_479/OPEN.md` | OPEN |
| `OPEN-480.1` | 480 | For a mirror-symmetric pair (which still permits symmetric corrections), determine whether identical radial-center motion in the full unmodified root action can alter the mean relative angle beyond the first width order of Package `479`. | `packet_480/OPEN.md` | OPEN |
| `OPEN-480.2` | 480 | In the slow-averaged equation when initial weights in sectors `1` and `3` mod `4` are equal (zero difference invariant), determine whether a zero-center-motion perturbation admits a return robust against launch-timing error (initiated in Package `481`). | `packet_480/OPEN.md` | OPEN |
| `OPEN-480.3` | 480 | Beyond the envelope description, determine whether a work imbalance arises across separated zones for inputs without exchange symmetry and quantify what a third exterior region carries away. | `packet_480/OPEN.md` | OPEN |
| `OPEN-480.4` | 480 | Establish joint quantitative bounds on amplitude, width, and encounter count allowing the mismatch growth to be read directly from a single finite-amplitude launch without Taylor-derivative extrapolation. | `packet_480/OPEN.md` | OPEN |
| `OPEN-481.1` | 481 | Determine whether the mid-radius pause persists at the next order in $`\epsilon`$ or reveals a new directed impulse, and track the joint phase of compression and turnaround across many encounters near $`B = 1/8`$ (initiated in Package `482`). | `packet_481/OPEN.md` | OPEN |
| `OPEN-481.2` | 481 | Determine whether the transverse pendulum can be realized with swing amplitude comparable to the radial packet width while controlling the remainder of the full $`S^2`$ PDE (the leading shift is small relative to width). | `packet_481/OPEN.md` | OPEN |
| `OPEN-481.3` | 481 | For separated angular spots, resolve launch-timing stability inside concrete one-parameter $`J = 0`$ families (the polarized bound excludes simultaneous decay of an open neighborhood on $`J = 0`$ but does not decide every narrow family). | `packet_481/OPEN.md` | OPEN |
| `OPEN-481.4` | 481 | Determine the full-PDE validity horizon of the exponentially decaying filled-ring branch and the required initial-data correction for finite-width angular spots. | `packet_481/OPEN.md` | OPEN |
| `OPEN-482.1` | 482 | Determine whether a modified profile, including an altered initial even part, can restore both the pause and the turning point simultaneously (varying strength alone for the Package `481` profile cannot overcome the $`V_H`$ obstruction). | `packet_482/OPEN.md` | OPEN |
| `OPEN-482.2` | 482 | Determine whether a nearby periodic pair exists in the kick map with a different contact period or varying return time, and measure its response to independent velocity and phase perturbations. | `packet_482/OPEN.md` | OPEN |
| `OPEN-482.3` | 482 | Determine how far the short-contact kick map tracks a single finite-amplitude launch of the full $`S^2`$ PDE at nonzero angular spot width, and whether width-scale swing can be reached without losing localization. | `packet_482/OPEN.md` | OPEN |
| `OPEN-483.1` | 483 | Determine how the sign of the full-cycle determinant shift depends on the common initial profile while keeping separate centering and free intensity return, and whether both error directions can be suppressed simultaneously over multiple cycles. | `packet_483/OPEN.md` | OPEN |
| `OPEN-483.2` | 483 | Identify which initial-profile family preserves exactly two principal turning points under stronger coupling, separating turning-point proliferation from slow period drift without locking measurement windows to the unperturbed frequency. | `packet_483/OPEN.md` | OPEN |
| `OPEN-483.3` | 483 | Determine how finite contact duration alters the local turning-point count when a window edge crosses a turning point, and establish long-time agreement with the full $`S^2`$ PDE. | `packet_483/OPEN.md` | OPEN |
| `OPEN-484.1` | 484 | Determine the long-time fate of the symmetric slow-averaged profile starting from $`G`$ without asymmetry (separating drift to higher modes from reversible exchange across $`G, G_8`$ and higher modes, tracking relative phases and tails, and probing tangent asymmetry post hoc; initiated in Package `485`). | `packet_484/OPEN.md` | OPEN |
| `OPEN-484.2` | 484 | Whenever reverse transfer occurs, determine whether it coincides in time with return of the eight-kick force norm and radial centers under independent shifts of the observation start time. | `packet_484/OPEN.md` | OPEN |
| `OPEN-484.3` | 484 | Determine how many turning points survive finite contact duration, especially near boundary regimes where identical force signs yield different turning-point counts. | `packet_484/OPEN.md` | OPEN |
| `OPEN-485.1` | 485 | Decompose the higher-mode return remainder into free-rotation mode groups, test whether their contributions focus at a common time, and alter inter-group relative phases at fixed weights (comparing against first-kick intensity preservation) to distinguish phase coherence from coincidental summation. | `packet_485/OPEN.md` | OPEN |
| `OPEN-485.2` | 485 | Determine whether the partial rebound of $`G`$ induces partial returns of center swing amplitude, impulses, and velocities under shifted observation clocks, with dedicated frequency-tail control for derivatives. | `packet_485/OPEN.md` | OPEN |
| `OPEN-485.3` | 485 | Determine whether isolated exceptional kick strengths $`\epsilon`$ or alternative initial profiles admit exact closure, whether near-complete late recurrence occurs beyond the verified horizon, and establish the full-$`S^2`$ approximation error of the kick map at growing contact counts. | `packet_485/OPEN.md` | OPEN |

---
