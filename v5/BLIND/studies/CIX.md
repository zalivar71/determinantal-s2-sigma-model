# Study CIX

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action and Exact Conserved Currents

We study smooth classical maps $`N : \mathcal{M} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on flat Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta)`$ — on cylindrical columns and compactly supported 3D releases in §§2, 4–5, on slow-transverse planar-to-3D collision strips in §3, on flat square 2-tori $`T^2 = \mathbb{R}^2/\mathbb{Z}^2`$ in §6, and on open three-dimensional space $`\mathbb{R}^{1,3}`$ asymptotic to a uniformly rotating equatorial rotor $`N_{\mathrm{bg}}(t) = (\cos a t, \sin a t, 0)`$ ($`0 < a < 1, c = \sqrt{1 - a^2}`$) in §§7–9 — using signature $`(-, +, +, +)`$ and the unmodified, potential-free determinantal root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

Writing $`V = N_t`$, spatial gradient $`G = d_x N`$, $`M = I_2 + G G^\top`$, target matrix $`M_V = M - V V^\top > 0`$, $`d = \sqrt{\det M_V} = \sqrt{D} > 0`$, canonical momentum $`\Pi = d M_V^{-1} V`$, and $`Q = d M_V^{-1}`$ ($`\det Q = 1`$), the Euler–Lagrange equation, Hamiltonian density, work density, momentum flux, spatial stress, stress-energy tensor, oriented area-form $`F_{\mu\nu}`$, and internal $`SO(3)`$ Noether current (density $`N\times\Pi`$, spatial flux $`-N\times QG_i`$) are specified by

```math
g^{\mu\nu}\nabla_\mu \partial_\nu N = 0, \qquad h = 1 + e = \sqrt{\det M + \Pi^\top M \Pi}, \qquad V = \frac{M\Pi}{h}, \qquad D = \left(\frac{\det M}{h}\right)^2,
```

```math
p_i = j_i = -G_i^\top \Pi, \qquad \Sigma_{ij} = G_i^\top Q G_j + (1 - d)\delta_{ij}, \qquad T^{\mu\nu} = \eta^{\mu\nu} - \sqrt{D}\,g^{\mu\nu}, \qquad F_{\mu\nu} = N\cdot(\partial_\mu N \times \partial_\nu N).
```

In §§7–9 the infimum fixes only the longitudinal impulse. Admissible slices are smooth and agree off a compact set of unrestricted size with $`N=e_1,\ \Pi=(a/c)e_2`$ after a common phase rotation. On the rotating equatorial background $`0 < a < 1`$ (§§7–9), writing $`K = e_3 \times N`$, $`n = N_3`$, $`G = (X_1, X_2, Z) = (N_x, N_y, N_z)`$, and $`c = \sqrt{1 - a^2}`$, the positive reduced free-energy density, total reduced free energy, and conserved longitudinal impulse are

```math
w = h - a K\cdot\Pi - c \ge 0, \qquad p = -\Pi\cdot Z, \qquad W = \int_{\mathbb{R}^3} w\,d^3x = \Delta E - a\Delta Q_3, \qquad P = \int_{\mathbb{R}^3} p\,d^3x, \qquad I(P) = \inf_{P} W.
```

**Normalization and symbol-disambiguation notice across §§2–9:** Because Packages `462–469` span cylindrical ray return (§2), planar-to-3D scattering (§3), rest-slice colour/work slip (§4), collective Hopf deadlines (§5), degree-4 torus anti-concentration (§6), and rotating-equator impulse/localization/drift (§§7–9), notation is local to each section. Symbols reused across sections ($`a, b, c, d, e, f, g, h, j, k, l, m, n, p, q, r, s, t, u, v, w, x, y, z, A, B, C, D, E, F, G, H, I, J, K, L, M, N, P, Q, R, S, T, U, V, W, X, Y, Z, \alpha, \beta, \gamma, \delta, \epsilon, \varepsilon, \eta, \theta, \kappa, \lambda, \mu, \nu, \rho, \sigma, \tau, \phi, \Phi, \chi, \psi, \omega, \Omega`$) follow each section's explicit local definitions.

### 1.2 Sealed Provenance, Curated Archive, and Two-Tier Verification Scope

Source citations refer to the full sealed packages. The curated ZIP omits the nine setup files whose headers carry an internal repository cross-link: `462/RING.md`, `463/MOTION.md`, `464/SLIP.md`, `465/TIME.md`, `466/PRICE.md`, `467/BOUND.md`, `468/PRICE.md`, `468/TIME.md`, and `469/SPEED.md`, together with `467/EXTRA.md` (an auxiliary stage plan file), workflow-linked plan/freeze/readme/repro/tables files, `INPUTS.sha256`, `source table`, and `science/*` scripts. The package numbers stand for the corresponding `packet_` directories; all hashes remain in the verbatim package seals and exclusion lists in `manifest.json`.

This monograph is the series' thirteenth **eight-package** consolidation, uniting eight consecutive sealed preregistered primary packages:

- **Package 462** (`packet_462/`, sealed commit `ddf4ef70ff4c782fd55b616057ca9d676105be71`, preregistration `c466ee0b21c38655985a08cdd00baa7d8ff01a1f`, stages `8b1590b6c`, `63ffd2ae1`, scientific parent `5eba41b560c69019245d3eb95aebda49edbd8814`),
- **Package 463** (`packet_463/`, sealed commit `0e84ccb2f09169bedc7ac7ad9282c4e742e4320b`, preregistration `2950c66b6e998424edc3e6589d86d4c5a8559c1f`, stages `4e758f713`, `12aef6be8`, scientific parent `ddf4ef70ff4c782fd55b616057ca9d676105be71`),
- **Package 464** (`packet_464/`, sealed commit `cf45569ec795c2fcf941b6d9d71fcbfef1c8e854`, preregistration `28ca91712933033f6c562da06150fd4c934f226c`, stages `e251d5883`, `b44dced78`, scientific parent `0e84ccb2f09169bedc7ac7ad9282c4e742e4320b`),
- **Package 465** (`packet_465/`, sealed commit `407ec1ebfc63bafaf9a58b6b30fe40ceb5747c94`, preregistration `4751bc3bbb19feeb2a30212871dcc7827307e5f2`, stages `1a60d6e74`, `0fc6e6901`, scientific parent `cf45569ec795c2fcf941b6d9d71fcbfef1c8e854`),
- **Package 466** (`packet_466/`, sealed commit `e5b85014f92601bc7314f12565b0cb2b4e118b2c`, preregistration `67e94fce5cbf51fb2b9ff643bf0030cfa764b3b0`, stages `e9d9dff1c`, `201e1afa0`, scientific parent `407ec1ebfc63bafaf9a58b6b30fe40ceb5747c94`),
- **Package 467** (`packet_467/`, sealed commit `cc5395dbb4c56d01a07c262dd52a212de98f8463`, preregistration `f0fd0088e203bc44fd6d0f0387aa6f56d98ea304`, stages `2645b278a`, `a53135930`, `b0e37a9c4`, `8db82740a`, scientific parent `e5b85014f92601bc7314f12565b0cb2b4e118b2c`),
- **Package 468** (`packet_468/`, sealed commit `ba5ac2be064697021931b4c73f29918022b2278f`, preregistration `4815946a73360375c4af817ad575c76fc0e124ce`, stages `5ed05771d`, `e5f3a217a`, scientific parent `cc5395dbb4c56d01a07c262dd52a212de98f8463`),
- **Package 469** (`packet_469/`, sealed commit `693aeb2f2665b35f5cb28af31abfe55990f39828`, preregistration `eae49f601eafe6c12d57702d02cde3d3bcf1bffd`, stages `7eb9db115`, `7e896a7a3`, scientific parent `ba5ac2be064697021931b4c73f29918022b2278f`).

The accompanying archive `PAPER_CIX_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **53 of 151** source `SHA256SUMS` entries (`45` clean verbatim pure-PDE `.md` derivations, open ledgers, exclusion records, and test summaries — including all `8` `packet_462..469/OPEN.md`, `8` `packet_462..469/REJECTED.md`, and `8` `packet_462..469/TEST.md` files — plus all `8` clean verbatim primary numerical certificates `packet_462..469/raw/data.json`), together with all `8` clean verbatim package `SHA256SUMS` manifests and root `manifest.json` (`62` ZIP members total, fixed UTC timestamp `2026-12-19 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders). All `98` omitted entries — the `9` setup files carrying an internal repository cross-link, `41` workflow-linked plan/extra/freeze/readme/repro/tables files, `8` `INPUTS.sha256`, `8` `source table`, and `32` `science/*` scripts — are itemized by exact SHA-256 and concise neutral reason in `manifest.json`. All pure-PDE setups, theorems, proof sketches, and preserved diagnostic/refinement records are reproduced cleanly in Sections 2–11.

**Honest scope of independent recomputation vs. primary-archive audit (`verify_paper_cix.py`):**

- **Recomputed independently from scratch in pure Python stdlib:**
  - *Package 462:* **100% of the entire package** — all `3` exact rational Taylor-interval `cert` rows, all `6` `profiles` rows and `3` `compare` rows (pure-stdlib RK4 shooting and root-finding for $`M'(R) = 0`$ and $`\nu = 2 - 1/512`$), all `3` `maps` rows (exact `4x4` matrix exponential vs. analytic flow), all `8` `rays` rows (direct RK4 null-geodesic integration and central differences), and all `4` `close` rows (exact neighboring circular helices).
  - *Package 463:* **100% of the entire package** — all `16` `field` rows (pure-stdlib discrete Goursat solver on $`n = 96, 192`$ grids) and all `18` `response` rows (pure-stdlib Gauss–Legendre quadrature).
  - *Package 464:* **100% of the entire package** — all `15` exact `Fraction` `ring` rows, all `9` exact `Fraction` `turn` rows, and all `8` `hopf` rows (pure-stdlib 2D Gauss–Legendre quadrature and 4th-order Cartesian divergence).
  - *Package 465:* **100%** of `deadline` (`4` rows), **100%** of `length` (`14` rows via Richardson-extrapolated 3D Cartesian finite differences on `128` Hopf points), `region` rows at $`n = 16, 32`$ (`4` rows via bisection-resolved Gauss–Legendre quadrature), plus `12` deterministic pure-stdlib `jets` checks.
  - *Package 466:* **100%** of `disk` (`18` rows across $`\mathrm{scale} = 1 \dots 2^{-12}`$), `cell` at $`n = 128`$ (exact theta-product spherical triangulation and quadrature), deterministic theta-product `sym` checks at `scale = 1, 0.5`, plus `12` deterministic `jets` checks.
  - *Package 467:* **100%** of `pulse` (`12` rows at $`m = 48, 96`$, $`H = 1, 1024`$, $`\lambda = 0.08, 0.04, 0.02`$ via pure-stdlib 2D Gauss–Legendre quadrature), plus `12` deterministic `jets` and single-rate-lift checks.
  - *Package 468:* **100%** of `ring` (`16` rows at $`m = 64, 128`$, $`a = 0.15, 0.6`$, $`R = 8, 32, 128, 512`$ via pure-stdlib 2D Gauss–Legendre quadrature), plus `12` deterministic `jets` and Hessian-eigenvalue checks.
  - *Package 469:* **100%** of `pulse` (`18` rows at $`m = 48, 96`$, $`B = \pm 0.6, 0.3`$, $`dx = 10^{-5}, 10^{-6}, 10^{-7}`$ via pure-stdlib 2D Gauss–Legendre quadrature and restored-impulse finite differences), plus `12` deterministic `jets` and longitudinal-shear checks.
- **Audited directly against archived `raw/data.json`:** all `32` PCG64 `jets` rows of Package `465` plus the finest $`n = 64`$ `region` rows (`res = 64, 128`); all `32` PCG64 `jets` rows, PCG64 `sym` point samples, and the finest $`n = 256`$ `cell` row of Package `466`; and all `64` PCG64 `jets` rows each of Packages `467`, `468`, and `469`.

> [Line omitted in this extract.]

---

<a id="p462"></a>
## 2. Package 462: Bounded Null-Ray Return vs. Quadratic Helical Drift on Cylindrical Columns

### 2.1 Tier I — Exact Continuum Theorems (Package 462 `RING.md`, `FOLD.md`, `RETURN.md`, `RELEASE.md`, `REJECTED.md`)

Distinguish two operations on a smooth solution $`N : \mathbb{R}^{1,3} \to S^2`$: (i) traversing a compact regular constant-$`N`$ curve at fixed time $`t`$ (which always induces the identity on a sufficiently small normal disk by the implicit function theorem, with zero elapsed time and zero dynamical transport), versus (ii) launching a high-frequency principal-metric null geodesic (bicharacteristic of $`\mathcal{H} = \frac{1}{2}g^{\mu\nu}p_\mu p_\nu = 0`$, $`g = \eta + dN^\top dN`$, common to both tangent polarizations by Paper CVIII, Package `456`) whose central ray follows the spatial circle while $`N`$ evolves in $`t`$. Note that any null geodesic along which $`N`$ is constant has zero $`\lvert dN/d\lambda\rvert^2`$ variation and therefore follows a straight spatial line, ruling out a circular ray on a stationary constant-$`N`$ ring.

Consider the exact free cylindrical column in cylindrical coordinates $`(t, r, \varphi, z)`$:

```math
N = (\sin f(r)\cos\psi, \sin f(r)\sin\psi, \cos f(r)), \qquad \psi = \Omega t + k z, \qquad b = \Omega^2 - k^2 \in (0, 1).
```

For $`\Omega>0`$, writing $`S = \sin^2 f`$, $`W^2 = 1 - b S`$, $`A = 1 + f'^2`$, boost coordinates $`\tau = \gamma(t + q z)`$, $`Z = \gamma(z + q t)`$ ($`q = k/\Omega, \gamma = (1 - q^2)^{-1/2}, \psi = \sqrt{b}\,\tau`$) diagonalize the principal metric to $`g = -W^2 d\tau^2 + A\,dr^2 + r^2 d\varphi^2 + dZ^2`$ ($`D = A W^2 > 0`$). The azimuth equation holds identically, while the latitude Euler–Lagrange ODE and monotone energy invariant read

```math
\frac{f''}{1 + f'^2} = -\frac{b\sin f\cos f}{W^2} - \frac{f'}{r}, \qquad f(0) = \epsilon > 0, \quad f'(0) = 0, \qquad \left(\log\frac{W}{\sqrt{A}}\right)' = \frac{f'^2}{r}.
```

**Theorem 2.1 (Interior Ring Maximum, Linear Drift Cancellation, and Commensurate Linear Identity; `RING.md`, `FOLD.md`, `RETURN.md`).**
Define $`M(r) = S(r) - \frac{1}{2} r S'(r)`$ and $`U(r) = \sqrt{1 - b M(r)}`$.
1. *Exact circular helices and ring closure:* At every radius $`r > 0`$ with $`S'(r) < 0`$ and $`1-bM(r)\ge0`$, the principal metric admits an exact constant-$`r`$ null helix obeying $`d\varphi/d\tau = \sqrt{-b S'/(2r)}`$, $`dZ/d\tau = U(r)`$, and laboratory axial velocity $`dz/dt = v(r) = (U(r) - q)/(1 - q U(r))`$. For $`0<bM(R)<1`$, choosing $`q = U(R)`$, $`\Omega = M(R)^{-1/2}`$, $`k = q\Omega`$ sets $`v(R) = 0`$ and $`C^2 = 1 - \Omega^2 S(R) = -\frac{1}{2}\Omega^2 R S'(R) > 0`$, closing the central null ray at fixed $`(r, z) = (R, z_0)`$ with circuit period $`T = 2\pi R / C`$.
2. *Certified interior maximum of $`M`$:* As $`\epsilon \downarrow 0`$, $`f(r) = \epsilon y(\sqrt{b}\,r) + O_b(\epsilon^3)`$ on compact radial intervals, where $`y(x) = J_0(x) = \sum_{j \ge 0}(-x^2/4)^j/(j!)^2`$ and $`M/\epsilon^2 = m(x) + O_b(\epsilon^2)`$ with $`m = y^2 - x y y'`$, $`m' = (y^2/x)(x^2 - 2Q - Q^2)`$ ($`Q = -x y'/y`$). Rational Taylor-series enclosures at $`x = 4, 4.57, 7`$ certify $`m'(4) > 0 > m'(4.57)`$ and $`y, y'`$ signs, proving for every sufficiently small $`\epsilon > 0`$ a smooth root $`R(\epsilon) \in (4/\sqrt{b}, 4.57/\sqrt{b})`$ satisfying $`M'(R) = 0`$, $`M''(R) < 0`$, and $`S'(R) < 0`$.
3. *Four-variable linearized return map and exact drift cancellation:* Fix the central normalization $`\dot t=1`$, $`E=C^2,\ L=RC,\ P=k\Omega S(R),\ p=0`$. At fixed $`E`$ the linear null constraint gives $`\delta L=0`$. Linearizing the reduced null-geodesic Hamiltonian $`2\mathcal{H} = p^2/A + L^2/r^2 - E^2 + P^2 - (S/W^2)(\Omega E + k P)^2`$ in the four transverse perturbations $`(x, y, u, v) = (\delta r, \delta z, \delta p_r, \delta P)`$ yields $`\dot{x} = u/A`$, $`\dot{u} = -K x - B v`$, $`\dot{y} = B x + H v`$, $`\dot{v} = 0`$, with $`H = C^2/W^2`$, $`B = -k\Omega S'/W^2`$, and $`K = 3C^2/R^2 - \Omega^2(S''/2 + b S'^2/W^2)`$. The secular axial shear coefficient satisfies the exact algebraic identity

```math
K - \frac{B^2}{H} = \frac{\Omega^2}{2}\left(\frac{S'}{R} - S''\right) = \frac{\Omega^2}{R} M'(R),
```

so for $`K\ne 0`$ the linear axial drift $`H - B^2/K`$ vanishes **if and only if** $`M'(R) = 0`$. At this ring, all four linear modes remain uniformly bounded for all time, with radial tune $`\nu = R\omega/C = 2k/(\Omega W\sqrt{A}) \in (0, 2)`$ strictly below `2` ($`\nu^2/4 = (1 - b M)/[(1 - b S)(1 + f'^2)] < 1`$). Because $`\nu(\epsilon) = 2 - O(\epsilon^2)`$ varies analytically and non-constantly with $`\epsilon`$, rational values $`\nu = 2 - 1/m`$ for sufficiently large integers $`m`$ make the exact $`m`$-circuit linear return map equal to the `4x4` identity $`I_4`$.

**Theorem 2.2 (Strict Quadratic Helical Drift and Finite-Work Compact Release; `FOLD.md`, `RELEASE.md`, `REJECTED.md`).**
1. *Nonlinear escape despite bounded/identity linear return:* At the very same cancellation radius $`M'(R) = 0, M''(R) < 0`$, $`U'(R) = 0`$ and every exact nonlinear neighboring circular helix at $`r = R + \delta`$ ($`0 < \lvert\delta\rvert \ll 1`$) carries strictly positive uniform axial velocity

```math
v(R + \delta) = c_2\,\delta^2 + O(\delta^3), \qquad c_2 = -\frac{b M''(R)}{4q(1 - q^2)} > 0,
```

independently of the sign of $`\delta`$. Thus linear return boundedness — and even exact $`m`$-circuit linear identity — does **not** imply nonlinear localization of neighboring rays on a single free solution.
2. *Compact finite-work release:* Fix a finite horizon and bounded observation cylinder on the small-amplitude branch. Cut each profile $`f_c`$ off radially over $`[L,L+1]`$ for large $`L`$, then taper its parameter as $`c(z)=\epsilon\chi(z/B)`$ with $`\chi=1`$ on $`[-1,1]`$ and zero outside $`[-2,2]`$. Choose $`B`$ last so that on each domain of dependence the initial data are close in high local norms to a frozen column. By continuous dependence and finite propagation, smoothly cutting off the initial Cauchy slice $`(N, N_t)|_{t=0}`$ to vacuum outside a sufficiently large cylinder $`r \le R_{\mathrm{cut}}, \lvert z\rvert \le Z_{\mathrm{cut}}`$ (preserving $`D > 0`$) produces a finite-work compact-support free 3D solution matching the exact column identically throughout the causal domain of dependence over any prescribed finite time horizon $`[0, T_*]`$, realizing both the closed central ring and the quadratic neighboring-helix drift on finite total work (while global eternal existence at fixed total work remains `OPEN-462.2`).

### 2.2 Tier II — Verified Numerical Certificates (Tables 1–6)

*Preserved diagnostic and scope record (`packet_462/TEST.md`):* An initial implementation double-squared `W²` in $`B`$ and the last term of $`K`$, producing a trial mismatch of `-0.000181` in the shear identity at $`\epsilon = 0.16`$; after fixing the denominator prior to generating `raw/data.json`, `identity 9` dropped below $`7.373 \times 10^{-17}`$. Here `m = 512` is a concrete test choice: direct nonlinear ray integration covers `1` and `2` circuits while `512` circuits are checked at the matrix-exponential level, exact existence of the commensurate family is proved analytically for large denominators without strict interval certification of the exact root at `512`, and no separate 3D Cauchy time-evolution simulation was run in Package `462`.

**Table 1 (Package 462 — Exact Rational Taylor-Series Interval Certificates for $`J_0(x)`$ at $`x = 4, 4.57, 7`$ (`cert`)).**
*Strict `Fraction` bounds (`26` series terms) certifying $`y, y'`$ boxes, $`m'(4) > 0 > m'(4.57)`$, and the tail margin at $`x = 7`$ (`width` $`< 10^{-22}`$).*

| $`x`$ | $`y_{\mathrm{lo}}`$ | $`y'_{\mathrm{lo}}`$ | Sign/Tail `margin` | Interval `width` | Box Clearance |
|---:|---:|---:|---:|---:|---:|
| `4` | `-0.3971498099` | `0.06604332802` | `14.22719903` | `5.849495868e-35` | `0.0008501901362` |
| `4.57` | `-0.3037249075` | `0.2492090877` | `0.6750079672` | `4.000116748e-32` | `0.001209087721` |
| `7` | `0.3000792705` | `0.004682823482` | `0.001134502569` | `4.742232299e-23` | `0.0006828234823` |

**Table 2 (Package 462 — Ring Profiles Across $`\epsilon \in \{0.04, 0.0982098148, 0.16\}`$ and ODE Step Doubling (`profiles`)).**
*Selected commensurate profile $`\nu = 2 - 1/512`$ at $`\epsilon = 0.09820981478`$, $`R = 6.449251817`$, $`T = 45.71102513`$ (`shift` vanishes to machine precision). Audit maxima (`packet_462/raw/data.json`): `profile R` $`\le 3.553 \times 10^{-15}`$, `profile nu` $`\le 1.111 \times 10^{-15}`$, `profile K` $`\le 1.250 \times 10^{-16}`$, `profile T` $`\le 2.132 \times 10^{-14}`$, `boost` $`\le 2.274 \times 10^{-13}`$, `period` `0` (exact), `identity 9` $`\le 7.373 \times 10^{-17}`$, `shear` $`\le 7.026 \times 10^{-17}`$, `stationary` $`\le 7.373 \times 10^{-18}`$, `cancel` $`\le 1.333 \times 10^{-15}`$, `phase` $`\le 1.333 \times 10^{-15}`$, `selected` $`\le 2.221 \times 10^{-16}`$.*

| $`\epsilon`$ | Step | $`R`$ | $`M'(R)`$ | $`M''(R)`$ | $`W^2`$ | $`A`$ | $`C`$ | $`K`$ | $`T`$ | $`\nu`$ | Drift `shift` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.04` | `0.12` | `6.447886412` | `-6.776263578e-20` | `-0.00100445409` | `0.9999249076` | `1.000048605` | `0.8864361453` | `0.07557888931` | `45.70353475` | `1.999675935` | `-2.220446049e-16` |
| `0.04` | `0.06` | `6.447886412` | `1.084202172e-19` | `-0.00100445409` | `0.9999249076` | `1.000048605` | `0.8864361453` | `0.07557888931` | `45.70353475` | `1.999675935` | `4.440892099e-16` |
| `0.09820981478` | `0.12` | `6.449251817` | `2.059984128e-18` | `-0.006048210427` | `0.9995478947` | `1.000292993` | `0.8864785714` | `0.07544950358` | `45.71102513` | `1.998046875` | `5.551115123e-16` |
| `0.09820981478` | `0.06` | `6.449251817` | `-7.589415207e-19` | `-0.006048210427` | `0.9995478947` | `1.000292993` | `0.8864785714` | `0.07544950358` | `45.71102513` | `1.998046875` | `2.220446049e-16` |
| `0.16` | `0.12` | `6.451999081` | `7.372574773e-18` | `-0.01601733639` | `0.9988030066` | `1.000777614` | `0.8865634099` | `0.07519261869` | `45.72612108` | `1.994818134` | `1.33226763e-15` |
| `0.16` | `0.06` | `6.451999081` | `3.686287386e-18` | `-0.01601733639` | `0.9988030066` | `1.000777614` | `0.8865634099` | `0.07519261869` | `45.72612108` | `1.994818134` | `9.992007222e-16` |

**Table 3 (Package 462 — Off-Maximum Comparison at $`\Delta r = \pm 0.03`$ vs. Cancellation Ring $`\Delta r = 0`$ (`compare`)).**
*Moving off $`M'(R) = 0`$ reverses the secular axial drift `shift` from `+0.06345728375` at $`\Delta r = -0.03`$ to `-0.07657254911` at $`\Delta r = +0.03`$, confirming exact cancellation at $`\Delta r = 0`$ ($`c_2 = 0.3584973437`$).*

| $`\Delta r`$ | $`\Omega`$ | $`k`$ | $`R`$ | $`B`$ | $`H`$ | $`K`$ | Drift `shift` | Id. `err` | Coeff. $`c_2`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `-0.03` | `15.39465647` | `15.3784085` | `6.419251817` | `0.2423807762` | `0.7787735597` | `0.0821293219` | `0.06345728375` | `3.295974604e-17` | `0.3579079085` |
| `0.03` | `15.39466122` | `15.37841325` | `6.479251817` | `0.2446411779` | `0.7933832579` | `0.06879580026` | `-0.07657254911` | `7.372574773e-17` | `0.3589378562` |
| `0` | `15.38969695` | `15.37344373` | `6.449251817` | `0.2435536435` | `0.7861997025` | `0.07544950358` | `2.220446049e-16` | `4.174920898e-17` | `0.3584973437` |

**Table 4 (Package 462 — Linear Return Map Powers at $`m = 1, 2, 512`$ (`maps`)).**
*Non-identity at $`m = 1, 2`$ (`norm > 0.04`) followed by `512`-circuit identity return. Audit maxima (`packet_462/raw/data.json`): `powers` $`\le 5.915 \times 10^{-12}`$, `return` $`\le 3.318 \times 10^{-12}`$.*

| Circuits $`m`$ | $`\lVert M^m - I \rVert_\infty`$ | Expm `err` |
|---:|---:|---:|
| `1` | `0.04466909976` | `1.142835826e-14` |
| `2` | `0.08933147252` | `2.278732758e-14` |
| `512` | `3.317429641e-12` | `5.914863506e-12` |

**Table 5 (Package 462 — Direct Nonlinear Ray Integration of All Four Differential Columns Over `1` and `2` Circuits (`rays`)).**
*Central-difference columns of the full nonlinear null-geodesic flow match the analytic linear return map to `2.316e-6`. Audit maxima (`packet_462/raw/data.json`): `direct ray map` $`\le 2.316 \times 10^{-6}`$, `null` $`\le 3.609 \times 10^{-16}`$, `momentum` `0` (exact).*

| Basis $`i`$ | Circuits $`m`$ | $`x`$ | $`y`$ | $`u`$ | $`v`$ | Null `null` | Map `err` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `1` | `0.9999247017` | `-0.01088251165` | `0.00337124916` | `0` | `2.220446049e-16` | `2.080504078e-09` |
| `0` | `2` | `0.9996988184` | `-0.02176338416` | `0.006741990644` | `0` | `2.220446049e-16` | `3.892562522e-09` |
| `1` | `1` | `0` | `1` | `0` | `0` | `1.387778781e-16` | `0` |
| `1` | `2` | `0` | `1` | `0` | `0` | `1.387778781e-16` | `0` |
| `2` | `1` | `-0.04466914296` | `0.0002430658379` | `0.9999247018` | `0` | `1.942890293e-16` | `4.320001522e-08` |
| `2` | `2` | `-0.08933155935` | `0.0009722258248` | `0.9996988182` | `0` | `1.942890293e-16` | `8.682729612e-08` |
| `3` | `1` | `-0.0002436441715` | `-0.03512985805` | `0.01088257525` | `1` | `3.330669074e-16` | `7.355251591e-07` |
| `3` | `2` | `-0.000974538894` | `-0.070254388` | `0.02176349994` | `1` | `3.330669074e-16` | `2.31508314e-06` |

**Table 6 (Package 462 — Exact Nonlinear Neighboring Circular Helices at $`\delta = \pm 0.01, \pm 0.005`$ (`close`)).**
*Both signs of $`\delta`$ drift strictly toward $`+z`$ (`first` `0.001638515553`, `0.001639038222` at $`\delta = \mp 0.01`$; `second` `0.003277031107`, `0.003278076443`), with even-averaged ratio converging quadratically to $`c_2 = 0.3584973437`$. Audit maxima (`packet_462/raw/data.json`): `constant radius` $`\le 7.319 \times 10^{-15}`$, `two circuits` $`\le 5.018 \times 10^{-15}`$, `helix` $`\le 2.242 \times 10^{-12}`$, `coefficient` `0` (exact), `quadratic` $`\le 2.001 \times 10^{-5}`$.*

| Offset $`\delta`$ | Period | Speed $`v`$ | Ratio $`v/\delta^2`$ | 1-Circuit $`\Delta z`$ | 2-Circuit $`\Delta z`$ | Radial `radial` | Null `null` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `-0.01` | `45.71147555` | `3.584473118e-05` | `0.3584473118` | `0.001638515553` | `0.003277031107` | `7.318798345e-15` | `2.498001805e-16` |
| `0.01` | `45.71146708` | `3.585617188e-05` | `0.3585617188` | `0.001639038222` | `0.003278076443` | `6.00387795e-15` | `3.60822483e-16` |
| `-0.005` | `45.7111372` | `8.96176335e-06` | `0.358470534` | `0.0004096523963` | `0.0008193047925` | `1.883042333e-15` | `2.498001805e-16` |
| `0.005` | `45.71113614` | `8.963193447e-06` | `0.3585277379` | `0.0004097177551` | `0.0008194355103` | `6.323934432e-15` | `2.775557562e-16` |

---

<a id="p463"></a>
## 3. Package 463: Transverse Impulse Memory and Sign-Reversing Orientation Coupling in Planar-to-3D Encounters

### 3.1 Tier I — Exact Continuum Theorems (Package 463 `MOTION.md`, `TURN.md`, `REPEAT.md`, `REJECTED.md`)

On flat $`\mathbb{R}^{1,3}`$ with slow transverse coordinates $`(Y, Z) = (y/R, z/R)`$ ($`R \to \infty`$) and fast longitudinal encounter coordinates $`(t, x)`$ (Paper XCIX, Package `388`), define per-packet scaled energies, centers, transverse momenta, separation, and relative transverse velocity

```math
E_i = R^{-2}\int_i e, \qquad Z_i = \frac{\int_i Z e}{\int_i e}, \qquad P_i = R^{-1}\int_i p_z, \qquad d_{\mathrm{obs}} = Z_B - Z_A, \qquad V = \frac{P_B}{E_B} - \frac{P_A}{E_A},
```

so that between contacts, with fixed cuts in quiet gaps, $`R^2 \partial_t d_{\mathrm{obs}} = V + O_T(R^{-2})`$. At each fixed transverse point $`(Y, Z)`$, two initially separated counter-propagating packets $`A(\xi)`$ and $`B(\beta)`$ (with initial centers $`Z_A = 0, Z_B = d`$, $`P_i = 0`$, and Jacobian positivity margin $`\sup f g_1 < 1`$) interact through the conformal Goursat system (with $`f = \lvert A'\rvert^2, g_1 = \lvert B'\rvert^2`$, $`t - x = \xi + \int_{-\infty}^\beta g_1`$, $`t + x = \beta + \int_{-\infty}^\xi f`$):

```math
M_{\xi\beta} = -(M_\xi\cdot M_\beta) M, \qquad M(\xi, \beta_-) = A(\xi), \qquad M(\xi_-, \beta) = B(\beta).
```

**Theorem 3.1 (Leading Transverse Impulse Law and $`O(\lambda^3)`$ Zero-Area Orientation Coupling; `MOTION.md`, `TURN.md`).**
Let $`C(\beta; Y, Z)`$ denote the outgoing $`B`$-profile after passing through $`A`$, $`e_B = \int g_1\,d\beta`$, and $`\Theta(C) = \int C_\beta\cdot C_Z\,d\beta`$.
1. *Exact leading transverse impulse:* Integrating the transverse momentum balance across the encounter gives

```math
\Delta P_B = \int [e_B\,\partial_Z e_A - \Theta(C) + \Theta(B)]\,dY\,dZ + O_T(R^{-2}).
```

2. *Zero-signed-area figure-eight vs. full $`2\pi`$ great-circle loop:* Take $`A(\xi) = n\cos h(\xi) + e_\theta\sin h(\xi)`$ traversing a full closed great circle ($`h(-) = 0, h(+) = 2\pi`$, $`D_A = 2\pi e_\theta`$, uniform $`e_A`$ on the footprint of $`B`$ so $`\partial_Z e_A = 0`$) and a weak loop $`B_\perp = \lambda b(Y, Z - d)\,a(\beta)`$ ($`B_n = \sqrt{1 - \lvert B_\perp\rvert^2}`$, $`a(\pm) = 0`$) with zero signed tangent-plane area ($`\int [a, a']\,d\beta = 0`$) yet nonzero first moment $`m = \int a[a, a']\,d\beta \neq 0`$. Expanding the covariant parallel transport $`D_\xi D_\lambda E = (E\cdot\partial_\lambda M) M_\xi - (E\cdot M_\xi)\partial_\lambda M`$ gives $`C_\perp = \lambda b a + \lambda^2 b^2 c + O(\lambda^3)`$ with $`c' = [a, D_A] J a'`$, $`c(-) = 0`$, and hence

```math
\Theta(C) - \Theta(B) = \lambda^3\{b^2 b_Z L(D_A) + b^3 L(\partial_Z D_A)\} + O(\lambda^4), \qquad \Delta P_B = -\frac{2}{3}\lambda^3 \int b^3 [m, \partial_Z D_A]\,dY\,dZ + O(\lambda^4) + O_T(R^{-2}),
```

where $`L(D) = [m, D]`$. For the chiral twist $`\theta(Z) = \alpha + \kappa Z^2/2`$ ($`\partial_Z D_A = 2\pi\kappa Z(-\sin\theta, \cos\theta)`$), a unit-moment loop ($`m = e_1`$) has prefactor $`-\frac{4\pi}{3}`$, whereas the explicit two-circle figure-eight $`a(\beta)`$ traversing $`(1 - \cos s, -\sin s)`$ then $`(\cos s - 1, -\sin s)`$ ($`s \in [0, 2\pi]`$, signed areas $`+\pi, -\pi`$) has first moment $`m = 6\pi e_1`$, yielding the exact prefactor $`-\frac{2}{3}\cdot 6\pi \cdot 2\pi = -8\pi^2`$:

```math
\Delta P_B = -8\pi^2 \lambda^3 \kappa \int b^3(Y, Z - d)\,Z\cos(\alpha + \kappa Z^2/2)\,dY\,dZ + O(\lambda^4) + O_T(R^{-2}).
```

3. *Pre-contact invisibility and retraced-arc contrast:* Rotating the initially separated input $`A`$ by $`\alpha \mapsto \alpha + \pi`$ reverses the sign of the cubic term of $`\Delta P_B`$ (hence the sign of the impulse for nonzero coefficient, taking $`R\to\infty`$ before $`\lambda\downarrow0`$) while keeping the pre-contact stress-energy tensor $`T^{\mu\nu}`$ and area 2-form $`F_{\mu\nu}`$ identical (whereas a retraced arc with $`m = 0`$ cancels the $`O(\lambda^3)`$ impulse identically despite sharing the same length, speed, and zero signed area).

**Theorem 3.2 (Repeated Periodic Encounters and Opposite Restorative-Delay Regime; `REPEAT.md`, `REJECTED.md`).**
1. *Identical leading-order impulse accumulation over fixed finite step counts:* On a periodic longitudinal direction $`x`$ (which schedules subsequent contacts without creating any transverse kick of this order when $`\partial_Z e_A = 0`$ and $`m = 0`$), feeding the exact outgoing profiles directly into each next collision without manual reshaping gives $`A_j = A + O_j(\lambda^2)`$, $`(B_j)_\perp = \lambda b a + j \lambda^2 b^2 c + O_j(\lambda^3)`$, and therefore

```math
P_{B,j} = j\lambda^3 K(d, \alpha) + O_{j, L}(\lambda^4) + O_{j, L, \lambda}(R^{-2}), \qquad P_{A,j} = -P_{B,j} + O_{j, L, \lambda}(R^{-2}),
```

for every fixed finite integer $`j \ge 1`$ (uniformly valid only for fixed $`j`$, not for $`j`$ growing with $`R`$ or $`\lambda^{-1}`$; global finite-work confinement is not established).
2. *Restorative-delay contrast:* In the opposite regime where $`\Theta(C) - \Theta(B)`$ integrates to zero, $`e_A(Z) = e_0 - \frac{1}{2}\mu Z^2`$ has a quadratic transverse peak over the footprint, and the profile $`b(Y, Z - d)`$ is even around $`Z = d`$, the delay-gradient term alone yields an orientation-independent restorative impulse $`\Delta P_B = -\mu d \int e_B\,dY\,dZ + O_T(R^{-2})`$.

### 3.2 Tier II — Verified Numerical Certificates (Tables 7–8)

*Note on sign convention (`packet_463/TEST.md`):* Table 7 reports normalized discrete Goursat response coefficients (where physical transverse impulse carries a minus sign and transverse patch integration as in Theorem 3.1). Both `j = 1` and `j = 2` contacts reuse the unreshaped output of contact `1` as input to contact `2`.

**Table 7 (Package 463 — Discrete Two-Contact Goursat Encounters on $`S^2`$: Figure-Eight vs. Retraced-Arc Control (`field`)).**
*At $`n = 192, \lambda = 0.002`$, normalized responses match $`+1/+2`$ at $`\theta = 0`$ (`+0.9999289088`, `+1.999936675`), $`-1/-2`$ at $`\theta = \pi`$ (`-0.9999289722`, `-1.999936953`), and $`+1/+2`$ for amplitude sensitivity at $`\theta = \pi/2`$ (`+0.9999222116`, `+1.999844359`), while exact retracing (`back = 1`) stays below `4.332e-11`. Audit maxima (`packet_463/raw/data.json`): `unit` $`\le 2.598 \times 10^{-14}`$, `chord` $`\le 7.043 \times 10^{-15}`$, `gap` `0` (exact), `n96 pos` $`\le 5.987 \times 10^{-4}`$, `n96 neg` $`\le 5.987 \times 10^{-4}`$, `n96 amp` $`\le 6.911 \times 10^{-4}`$, `retraced` $`\le 4.332 \times 10^{-11}`$, `n192 pos` $`\le 2.828 \times 10^{-4}`$, `n192 neg` $`\le 2.827 \times 10^{-4}`$, `n192 amp` $`\le 1.557 \times 10^{-4}`$.*

| $`n`$ | $`\lambda`$ | Retrace `back` | Step $`j`$ | Norm. `pos` | Norm. `neg` | Norm. `amp` | Unit `unit` | Chord `chord` | Gap `gap` | Raw `peak` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `96` | `0.004` | `0` | `1` | `0.9997157579` | `-0.9997157533` | `0.999689494` | `1.598721155e-14` | `3.469446952e-15` | `0` | `0.001894375647` |
| `96` | `0.004` | `0` | `2` | `1.999747582` | `-1.999747638` | `1.999378991` | `1.687538997e-14` | `4.329869796e-15` | `0` | `0.003788751299` |
| `96` | `0.004` | `1` | `1` | `1.16376756e-08` | `-6.754762481e-08` | `8.486707854e-09` | `1.421085472e-14` | `3.524958103e-15` | `0` | `1.608200624e-11` |
| `96` | `0.004` | `1` | `2` | `-2.555758963e-08` | `-7.204797722e-08` | `7.896068957e-09` | `1.409983241e-14` | `3.913536162e-15` | `0` | `1.496276677e-11` |
| `96` | `0.002` | `0` | `1` | `0.9996610481` | `-0.9996612457` | `0.9996544574` | `1.34336986e-14` | `5.218048216e-15` | `0` | `0.0004735773135` |
| `96` | `0.002` | `0` | `2` | `1.999401317` | `-1.999401355` | `1.999308977` | `1.476596623e-14` | `3.92741395e-15` | `0` | `0.0009471546567` |
| `96` | `0.002` | `1` | `1` | `-2.157727706e-07` | `1.741423663e-08` | `-2.788057863e-08` | `1.421085472e-14` | `4.704570067e-15` | `0` | `1.320817351e-11` |
| `96` | `0.002` | `1` | `2` | `-2.132369951e-08` | `-1.392451753e-07` | `-1.975208884e-08` | `1.487698853e-14` | `3.719247132e-15` | `0` | `9.357374543e-12` |
| `192` | `0.004` | `0` | `1` | `0.9999833916` | `-0.9999833415` | `0.9999571725` | `2.042810365e-14` | `5.814793091e-15` | `0` | `0.001894882888` |
| `192` | `0.004` | `0` | `2` | `2.000282712` | `-2.000282699` | `1.999914359` | `2.375877273e-14` | `5.551115123e-15` | `0` | `0.003789765804` |
| `192` | `0.004` | `1` | `1` | `7.68448194e-08` | `-6.12627302e-09` | `-1.469701361e-09` | `1.976196984e-14` | `7.042977312e-15` | `0` | `2.785031236e-12` |
| `192` | `0.004` | `1` | `2` | `4.916053787e-08` | `-1.409976493e-07` | `2.285916184e-08` | `2.597921878e-14` | `7.001343949e-15` | `0` | `4.331728978e-11` |
| `192` | `0.002` | `0` | `1` | `0.9999289088` | `-0.9999289722` | `0.9999222116` | `2.076117056e-14` | `5.752343046e-15` | `0` | `0.0004737041597` |
| `192` | `0.002` | `0` | `2` | `1.999936675` | `-1.999936953` | `1.999844359` | `2.453592884e-14` | `6.356026816e-15` | `0` | `0.000947408289` |
| `192` | `0.002` | `1` | `1` | `3.861254926e-07` | `-5.187421951e-09` | `9.81951099e-09` | `1.731947918e-14` | `5.523359548e-15` | `0` | `4.651905066e-12` |
| `192` | `0.002` | `1` | `2` | `1.469705833e-07` | `8.575700296e-08` | `4.021161897e-08` | `2.375877273e-14` | `6.085409954e-15` | `0` | `1.904989303e-11` |

**Table 8 (Package 463 — Transverse Integration-by-Parts Identity, Sign Reversal Under $`\alpha \mapsto \alpha + \pi`$, and Delay Control (`response`)).**
*Full integrand matches integration-by-parts `parts` to `5.774e-15`; flipping $`\alpha = 0 \to \pi`$ reverses `+3.237925034` to `-3.237925034` at $`d = -0.12`$ (`opposite` $`\le 3.553 \times 10^{-15}`$); `delay` tracks $`-d`$ identically. Audit maxima (`packet_463/raw/data.json`): `integration by parts` $`\le 5.774 \times 10^{-15}`$, `delay` $`\le 1.388 \times 10^{-17}`$, `center` $`\le 5.855 \times 10^{-16}`$, `quadrature` $`\le 1.226 \times 10^{-13}`$, `opposite` $`\le 3.553 \times 10^{-15}`$.*

| $`n`$ | $`\alpha`$ | $`d`$ | Full $`K`$ | IBP `parts` | Delay Ratio |
|---:|---:|---:|---:|---:|---:|
| `96` | `0` | `-0.12` | `3.237925034` | `3.237925034` | `0.12` |
| `192` | `0` | `-0.12` | `3.237925034` | `3.237925034` | `0.12` |
| `96` | `0` | `0` | `-7.774688497e-18` | `-7.799350143e-17` | `-2.580005977e-19` |
| `192` | `0` | `0` | `-1.110278616e-17` | `5.928036088e-17` | `4.688915034e-19` |
| `96` | `0` | `0.12` | `-3.237925034` | `-3.237925034` | `-0.12` |
| `192` | `0` | `0.12` | `-3.237925034` | `-3.237925034` | `-0.12` |
| `96` | `1.570796327` | `-0.12` | `-0.09448772069` | `-0.09448772069` | `0.12` |
| `192` | `1.570796327` | `-0.12` | `-0.09448772069` | `-0.09448772069` | `0.12` |
| `96` | `1.570796327` | `0` | `5.854089642e-16` | `-3.699246946e-19` | `-2.580005977e-19` |
| `192` | `1.570796327` | `0` | `1.909430578e-16` | `-5.245758433e-19` | `4.688915034e-19` |
| `96` | `1.570796327` | `0.12` | `0.09448772069` | `0.09448772069` | `-0.12` |
| `192` | `1.570796327` | `0.12` | `0.09448772069` | `0.09448772069` | `-0.12` |
| `96` | `3.141592654` | `-0.12` | `-3.237925034` | `-3.237925034` | `0.12` |
| `192` | `3.141592654` | `-0.12` | `-3.237925034` | `-3.237925034` | `0.12` |
| `96` | `3.141592654` | `0` | `5.392122667e-18` | `7.827355741e-17` | `-2.580005977e-19` |
| `192` | `3.141592654` | `0` | `-1.163411205e-18` | `-5.861052548e-17` | `4.688915034e-19` |
| `96` | `3.141592654` | `0.12` | `3.237925034` | `3.237925034` | `-0.12` |
| `192` | `3.141592654` | `0.12` | `3.237925034` | `3.237925034` | `-0.12` |

---

<a id="p464"></a>
## 4. Package 464: Colour-vs.-Work Flow Slip, Neighbor Pressure Decomposition, and Short-Time Hopf/Ring Reversal

### 4.1 Tier I — Exact Continuum Theorems (Package 464 `SLIP.md`, `FEEDBACK.md`, `CASES.md`, `REJECTED.md`)

Consider a smooth rest-slice Cauchy datum ($`V = N_t = 0`$) on an open region $`U \subset \mathbb{R}^3`$ that is locally isotropic in the target tangent plane:

```math
G = d_x N, \qquad V = 0, \qquad G G^\top = \lambda I_2, \qquad \lambda > 0.
```

Define the colour-level velocity $`v = -G^\top (G G^\top)^{-1} V`$, work-flow velocity $`b = p/e`$ ($`p = -G^\top \Pi`$, $`e = \sqrt{D} - 1 + V\cdot\Pi`$, $`\Pi = \sqrt{D}(I + M)^{-1} V`$, $`M = G G^\top - V V^\top`$), and coupling weight $`B = \lambda/(1 + \lambda) \in (0, 1)`$. Let $`\tau`$ be the unit tangent to each regular colour fibre ($`G\tau = 0`$), $`\kappa = \nabla_\tau \tau`$ its curvature vector, $`P = I - \tau\tau^\top`$, and $`S = 2\kappa\kappa^\top - \lvert\kappa\rvert^2 P`$.

**Theorem 4.1 (Fourth-Order Colour-vs.-Work Length Slip and Neighbor Pressure Elimination; `SLIP.md`, `FEEDBACK.md`).**
1. *Pointwise cubic velocity slip and positive fourth-order length lag:* Because $`M`$ develops trace-free anisotropy $`\mathrm{tf}\,M = -\lambda t^2 U_0 S U_0^\top + O(t^4)`$, with $`U_0=G(0)/\sqrt{\lambda}`$ restricted to the normal plane, the work-flow and colour-level velocities share identical $`O(t)`$ curvature acceleration yet separate strictly where $`\kappa\ne 0`$ at $`O(t^3)`$:

```math
b - v = -\frac{t^3}{1 + \lambda}\lvert\kappa\rvert^2 \kappa + O(t^5), \qquad L_b(t) - L_v(t) = \frac{t^4}{4}\oint \frac{\lvert\kappa\rvert^4}{1 + \lambda}\,d\ell + O(t^6) > 0,
```

on every non-straight closed colour loop ($`L_v, L_b = L(0) - \frac{1}{2} t^2 \oint\lvert\kappa\rvert^2\,d\ell + O(t^4)`$).
2. *Neighbor pressure decomposition and global elimination laws:* Comparing against the independent free midpoint evolution $`X_*(t, s) = \frac{1}{2}(X(s + t) + X(s - t))`$ (stress $`\Sigma_* = e_* v_* v_*^\top - d_* \tau_* \tau_*^\top`$) yields $`\Sigma - \Sigma_* = -t^2 B S + O(t^4)`$, $`p - p_* = \frac{1}{3} t^3\,\mathrm{div}(B S) + O(t^5)`$, and

```math
b - v_* = \frac{t^3}{3\lambda}\,\mathrm{div}(B S) + O(t^5), \qquad v - v_* = \frac{t^3}{3\lambda}\,\mathrm{div}(B S) + \frac{t^3}{1 + \lambda}\lvert\kappa\rvert^2\kappa + O(t^5).
```

On any compact regular colour tube $`U`$ over a disk $`\Omega \subset S^2`$ of regular values consisting of closed colour loops with smooth lateral boundary $`\partial U`$ tangent to $`\tau`$ ($`\nu \perp \tau`$), write the positive interior integral $`I = \int_U B\lvert\kappa\rvert^4\,d^3x > 0`$ and boundary flux $`F = \int_{\partial U} B\lvert\kappa\rvert^2\kappa\cdot\nu\,dS`$. Then the identity $`\int_U \kappa\cdot\mathrm{div}(B S) = F - I`$ and the work change $`\Delta\mathcal{E} = \mathcal{E}(t) - \mathcal{E}(0) = \frac{1}{4} t^4 F + O(t^6)`$ inside the **moving colour-level volume $`U_v(t)`$** (whereas a fixed Eulerian volume has $`O(t)`$ instantaneous flux and $`O(t^2)`$ cumulative transfer) force exact fourth-order weighted-length laws and boundary-free eliminations:

```math
\mathcal{L}_b - \mathcal{L}_* = \frac{t^4}{12}(I - F) + O(t^6), \qquad \mathcal{L}_v - \mathcal{L}_* = -\frac{t^4}{12}(2I + F) + O(t^6),
```

```math
3(\mathcal{L}_v - \mathcal{L}_*) + \Delta\mathcal{E} = -\frac{t^4}{2} I + O(t^6) < 0, \qquad 3(\mathcal{L}_b - \mathcal{L}_*) + \Delta\mathcal{E} = +\frac{t^4}{4} I + O(t^6) > 0.
```

**Theorem 4.2 (Three Free Tests: Conformal Rings, Linked Hopf Shell, and Short-Time Anisotropic Turnaround; `CASES.md`, `REJECTED.md`).**
1. *Identical central ring, varying isotropic neighbor shear:* For $`w = \frac{\sqrt{\lambda_0}}{2}(\zeta + \frac{a}{2}\zeta^2)`$ ($`\zeta = r - R + i z`$, $`V = 0`$, $`\sigma = R B_r/B = 2 a R/(1 + \lambda_0)`$), all rings share identical central values, first derivatives, work, and stress on $`r = R, z=0`$, while $`R_*(t) = R\cos(t/R)`$ separates cleanly at $`O(t^4)`$:

```math
R_b - R_* = \frac{t^4(\sigma - 1)}{12 R^3(1 + \lambda_0)} + O(t^6), \qquad R_v - R_* = \frac{t^4(\sigma - 4)}{12 R^3(1 + \lambda_0)} + O(t^6).
```

2. *Linked Hopf-fibration shell with explicit negative boundary flux:* For the standard Hopf map $`N = (2 z_1 \bar{z}_2, \lvert z_1\rvert^2 - \lvert z_2\rvert^2)`$ at rest on the colour tube $`c \in [a, 1]`$ ($`D_0 = 1 - q\sin\theta`$, $`q = \sqrt{1 - c^2}`$), one has $`I > 0`$ and $`F < 0`$ for every $`a \in (0, 1)`$. While $`F/I \to -8/5 < -1`$ as $`a \to 1^-`$, in the proved cap regime $`a = 1/4`$ (and tested $`a \in \{0.25, 0.5\}`$ of Table 11) the strict bracket $`-I < F < 0`$ holds, yielding simultaneous opposite-sign fourth-order relative deviations $`\mathcal{L}_v - \mathcal{L}_* < 0 < \mathcal{L}_b - \mathcal{L}_*`$ (coefficients $`L_v < 0 < L_b`$; a joint consequence of stretch distribution, fibre geometry, and boundary flux — not topology alone).
3. *Genuine short-time reversal upon breaking normal isotropy:* Relaxing conformality to $`w = \frac{\sqrt{\lambda_0}}{2}((r - R) + i z + \frac{h}{2}(r - R)^2)`$ at rest gives $`\ddot{R}_v(0) = \ddot{R}_b(0) = -1/R - h/(1 + \lambda_0)`$, which becomes strictly positive whenever $`h < -(1 + \lambda_0)/R`$ (returning positions with reversed velocities between $`-t_0`$ and $`t_0`$ by time symmetry about rest, without implying periodicity or orbital attraction).

### 4.2 Tier II — Verified Numerical Certificates (Tables 9–11)

*Preserved diagnostic record (`packet_464/TEST.md`):* An initial Cartesian Hopf test wrote $`\nabla_\tau D_0 = -D_0 z`$ instead of $`-D_0^2 z`$, yielding curvature error `13.20` and $`J \approx -120.16`$; fixing that factor prior to sealing reduced `curvature` below $`1.333 \times 10^{-15}`$ and matched $`J = F - I = -10.79518674`$ to `2.781e-10`.

**Table 9 (Package 464 — Exact Rational Fourth-Order Conformal-Ring Jet Certificates (`ring`)).**
*All `15` rows are exact `Fraction` rational numbers verifying $`r_{v,2} = r_{b,2} = -1/(2R)`$, $`r_{b,4} - r_{v,4} = 1/(4 R^3(1 + \lambda_0))`$, and both $`\sigma - 1`$ and $`\sigma - 4`$ sign flips. Audit maxima (`packet_464/raw/data.json`): `rb2` `0` (exact), `rv2` `0` (exact), `work` `0` (exact), `colour` `0` (exact), `slip` `0` (exact).*

| $`R`$ | $`\lambda_0`$ | $`\sigma`$ | $`w^{(4)}`$ | $`r_{v,2}`$ | $`r_{b,2}`$ | $`r_{v,4}`$ | $`r_{b,4}`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `1` | `-1` | `-5/2` | `-1/2` | `-1/2` | `-1/6` | `-1/24` |
| `1` | `1` | `1` | `-1/2` | `-1/2` | `-1/2` | `-1/12` | `1/24` |
| `1` | `1` | `2` | `1/2` | `-1/2` | `-1/2` | `-1/24` | `1/12` |
| `1` | `1` | `4` | `5/2` | `-1/2` | `-1/2` | `1/24` | `1/6` |
| `1` | `1` | `6` | `9/2` | `-1/2` | `-1/2` | `1/8` | `1/4` |
| `2` | `4` | `-1` | `-25/16` | `-1/4` | `-1/4` | `-1/192` | `1/960` |
| `2` | `4` | `1` | `17/80` | `-1/4` | `-1/4` | `-1/960` | `1/192` |
| `2` | `4` | `2` | `11/10` | `-1/4` | `-1/4` | `1/960` | `7/960` |
| `2` | `4` | `4` | `23/8` | `-1/4` | `-1/4` | `1/192` | `11/960` |
| `2` | `4` | `6` | `93/20` | `-1/4` | `-1/4` | `3/320` | `1/64` |
| `3` | `9` | `-1` | `-7/6` | `-1/6` | `-1/6` | `0` | `1/1080` |
| `3` | `9` | `1` | `43/90` | `-1/6` | `-1/6` | `1/1620` | `1/648` |
| `3` | `9` | `2` | `13/10` | `-1/6` | `-1/6` | `1/1080` | `1/540` |
| `3` | `9` | `4` | `53/18` | `-1/6` | `-1/6` | `1/648` | `1/405` |
| `3` | `9` | `6` | `413/90` | `-1/6` | `-1/6` | `7/3240` | `1/324` |

**Table 10 (Package 464 — Exact Rational Short-Time Turnaround Accelerations (`turn`)).**
*All `9` rows are exact `Fraction` values confirming $`\ddot{R}_v(0) = \ddot{R}_b(0) = -1/R - h/(1 + \lambda_0)`$, turning strictly positive for $`h = -2, -9`$ at $`R = 1, 2, 3`$. Audit maxima (`packet_464/raw/data.json`): `turn v` `0` (exact), `turn b` `0` (exact).*

| $`R`$ | $`\lambda_0`$ | $`h`$ | $`\ddot{R}_v(0)`$ | $`\ddot{R}_b(0)`$ |
|---:|---:|---:|---:|---:|
| `1` | `1` | `0` | `-1` | `-1` |
| `1` | `1` | `-2` | `0` | `0` |
| `1` | `1` | `-9` | `7/2` | `7/2` |
| `2` | `4` | `0` | `-1/2` | `-1/2` |
| `2` | `4` | `-2` | `-1/10` | `-1/10` |
| `2` | `4` | `-9` | `13/10` | `13/10` |
| `3` | `9` | `0` | `-1/3` | `-1/3` |
| `3` | `9` | `-2` | `-2/15` | `-2/15` |
| `3` | `9` | `-9` | `17/30` | `17/30` |

**Table 11 (Package 464 — Linked Hopf-Fibration Shell Fourth-Order Coefficients and Elimination Identities (`hopf`)).**
*Across $`a \in \{0.25, 0.5\}`$, $`n \in \{48, 96\}`$, $`\epsilon \in \{0.002, 0.001\}`$, $`I > 0 > F > -I`$ and $`L_v < 0 < L_b`$ ($`I = 10.6575307`$, $`F = -0.137656043`$, $`J = -10.79518674`$, $`L_v = -1.764783779`$, $`L_b = +0.899598895`$, $`E = -0.03441401075`$ at $`a = 0.25, n = 96, \epsilon = 0.001`$; $`I = 9.97848339`$, $`F = -1.74471605`$ at $`a = 0.5`$). Audit maxima (`packet_464/raw/data.json`): `curvature` $`\le 1.333 \times 10^{-15}`$, `divergence` $`\le 2.781 \times 10^{-10}`$, `boundary` `0` (exact), `length v` $`\le 2.318 \times 10^{-11}`$, `length b` $`\le 2.318 \times 10^{-11}`$, `transfer v` $`\le 6.953 \times 10^{-11}`$, `transfer b` $`\le 6.953 \times 10^{-11}`$, `difference step` $`\le 2.616 \times 10^{-10}`$, `quadrature` $`\le 2.434 \times 10^{-13}`$.*

| $`a`$ | $`n`$ | $`\epsilon`$ | $`I`$ | $`F`$ | $`J`$ | $`L_v`$ | $`L_b`$ | $`E`$ | Curv. `geom` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.25` | `48` | `0.002` | `10.6575307` | `-0.137656043` | `-10.79518674` | `-1.764783779` | `0.899598895` | `-0.03441401075` | `1.221245327e-15` |
| `0.25` | `48` | `0.001` | `10.6575307` | `-0.137656043` | `-10.79518674` | `-1.764783779` | `0.899598895` | `-0.03441401075` | `1.221245327e-15` |
| `0.25` | `96` | `0.002` | `10.6575307` | `-0.137656043` | `-10.79518674` | `-1.764783779` | `0.899598895` | `-0.03441401075` | `1.33226763e-15` |
| `0.25` | `96` | `0.001` | `10.6575307` | `-0.137656043` | `-10.79518674` | `-1.764783779` | `0.899598895` | `-0.03441401075` | `1.33226763e-15` |
| `0.5` | `48` | `0.002` | `9.97848339` | `-1.74471605` | `-11.72319944` | `-1.517687561` | `0.9769332867` | `-0.4361790125` | `1.33226763e-15` |
| `0.5` | `48` | `0.001` | `9.97848339` | `-1.74471605` | `-11.72319944` | `-1.517687561` | `0.9769332867` | `-0.4361790125` | `1.33226763e-15` |
| `0.5` | `96` | `0.002` | `9.97848339` | `-1.74471605` | `-11.72319944` | `-1.517687561` | `0.9769332867` | `-0.4361790125` | `1.221245327e-15` |
| `0.5` | `96` | `0.001` | `9.97848339` | `-1.74471605` | `-11.72319944` | `-1.517687561` | `0.9769332867` | `-0.4361790125` | `1.221245327e-15` |

---

<a id="p465"></a>
## 5. Package 465: Collective Reversal Deadlines vs. Almost-All-Loop Expansion and Mandatory Central-Loop Contraction

### 5.1 Tier I — Exact Continuum Theorems (Package 465 `TIME.md`, `LINK.md`, `MOST.md`, `REJECTED.md`)

On open $`\mathbb{R}^3`$, write the area-weighted total fibre length $`\mathcal{L}(t) = \int_{\mathbb{R}^3} J(t, x)\,d^3x = \int_{S^2} L(t, a)\,d\Omega(a)`$ (where $`J = \sqrt{\det(G G^\top)}`$ is the 2D coarea Jacobian) and length deficit $`\Delta(t) = E - \mathcal{L}(t) \ge 0`$ (since $`e \ge \sqrt{J^2 + \lvert p\rvert^2} \ge J`$ by Paper CIII, Package `419`).

**Theorem 5.1 (Pointwise Stress-Trace Bound and Second-Moment-Free Collective Turnaround Deadline; `TIME.md`).**
1. *Pointwise canonical inequalities:* On every smooth $`D > 0`$ jet, writing $`K = (\lvert\Pi\rvert^2 + \lvert p\rvert^2)/h = \Pi\cdot V`$,

```math
e^2 \ge J^2 + \lvert p\rvert^2, \qquad K \le \frac{h^2 - (1 + J)^2}{h} \le 2(e - J), \qquad \mathrm{tr}\,\Sigma = -e + 2K - (\mathrm{tr}\,Q - 2) \le -e + 4(e - J), \qquad \Sigma \ge -e I_3.
```

2. *Collective turnaround deadline without second moments:* For smooth evolution from rest with $`0<E<\infty`$, using the truncated radial virial $`P_R = \int X_R\cdot p`$ ($`P_R(0) = 0`$ at rest), $`\lvert P_R\rvert \le R\sqrt{2 E \Delta(t)}`$ and $`P_R' \le -E + 4\Delta(t) + 3 E_{\mathrm{out}}(0, R - t)`$. Choosing $`R = R_0 + T`$ with initial exterior work $`E_{\mathrm{out}}(0, R_0) \le \eta E`$ yields

```math
(1 - 3\eta) T \le 4\int_0^T \frac{\Delta(t)}{E}\,dt + (R_0 + T)\sqrt{\frac{2\Delta(T)}{E}}.
```

Consequently, if $`\Delta(t) \le \delta E`$ throughout $`[0, T]`$ with $`1 - 3\eta - 4\delta - \sqrt{2\delta} > 0`$, the smooth collective hold duration is bounded above by

```math
T \le R_0\,\frac{\sqrt{2\delta}}{1 - 3\eta - 4\delta - \sqrt{2\delta}}.
```

**Theorem 5.2 (Hopf-Reparametrization Accelerations, Mandatory Central-Loop Contraction, and Almost-All-Loop Expansion; `LINK.md`, `MOST.md`, `REJECTED.md`).**
Consider any smooth rest-slice colour reparametrization $`N = \Phi \circ H`$ of the standard Hopf map $`H = (\sin s\,e^{i\beta}, -\cos s)`$ (Paper CIV, Package `427`) by a smooth diffeomorphism $`\Phi : S^2 \to S^2`$ (with $`c=\sin(s/2),\ q=\cos(s/2)`$, principal stretches $`l_1, l_2 > 0`$, $`W = 1 - q\sin\theta`$, $`w_i = (1 + 4 W^2 l_i^2)^{-1}`$, $`d = (w_1 w_2)^{-1/2}`$, $`C_m=(d\Phi)^{-1}(\nabla d\Phi)(e_m,e_m)`$ for orthonormal right principal directions $`e_m`$, and curvature vector in spherical axes $`k = c(\sin\theta, \cos\theta)`$).
1. *Exact normal acceleration formulas and mandatory central-loop contraction (general diffeomorphism $`\Phi : S^2 \to S^2`$):* The instantaneous normal accelerations of colour-level and work-flow fibres obey

```math
a_i = (1 - w_i + w_j) k_i - 2W\Big(\sum_m w_m C_m\Big)_i, \qquad a_i^{\,b} = \frac{d(1 - w_i)}{d - 1}\,a_i \qquad (j \neq i).
```

On the central polar fibre ($`s = \pi`$, $`c = 1, q = 0`$), opposite points cancel the second-derivative $`C_m`$ terms identically, forcing strictly negative initial length acceleration on **every** smooth diffeomorphism $`\Phi : S^2 \to S^2`$:

```math
L_v''(0) = -2\pi, \qquad L_b''(0) = -\pi\sum_i \frac{d(1 - w_i)}{d - 1}(1 - w_i + w_j) < 0.
```

2. *Simultaneous expansion of any prescribed fraction $`< 1`$ of loops (latitude-only $`\Phi(s, \beta) = (f(s), \beta), f' > 0`$):* Restricting to $`\Phi(s, \beta) = (f(s), \beta)`$ ($`l_1 = f', l_2 = \sin f / \sin s`$, $`f = s`$ near endpoints $`s = 0, \pi`$) yields $`L_i'' = \mathcal{B}_i(s, f, f') + \mathcal{A}_i(s, f, f') f''`$, where $`\mathcal{A}_i = \frac{2c}{f'}\int_0^{2\pi}\sin\theta\,w_1 m_i\,d\theta`$ ($`m_v = 1, m_b = d(1 - w_1)/(d - 1)`$). At the unperturbed baseline $`f(s) = s, f'(s) = 1`$ ($`l_1 = l_2 = 1`$), $`\mathcal{A}_v = \mathcal{A}_b > 0`$ identically on $`(0, \pi)`$ (for general $`l_1 \neq l_2`$, $`m_b \neq 1`$ and the two coefficients may differ). Choosing the high-frequency profile $`f_n(s) = s + (h/n^2)\chi(s) U(ns)`$ ($`U'' = 1 - \rho`$) makes both $`L_v''(0) > 0`$ and $`L_b''(0) > 0`$ simultaneously on an open union of bands carrying any prescribed fraction $`< 1`$ of spherical area and total fibre length — while the global integral remains strictly negative and converges to the exact unperturbed value $`\int L_i''\,d\Omega_\Phi \to -16\pi^2/3`$ via thin boundary layers of intense contraction (for each target fraction a separate smooth datum is constructed; an open neighborhood of the central loop always contracts).

### 5.2 Tier II — Verified Numerical Certificates (Tables 12–15)

*Preserved diagnostic record (`packet_465/TEST.md`):* In Table 15 (`region`), raw grid-indicator sums `fv, fl` shifted by `0.00734168926` (`> 1e-4`) when doubling grid resolution due to discrete sign-crossing quantization; these raw columns are preserved transparently alongside the bisection-resolved Gauss–Legendre integrals `area, length`, which agree across grid doubling to `2.811e-10`.

**Table 12 (Package 465 — Pointwise Stress-Trace and Hamiltonian Defect Ensemble Summary Across `32` PCG64 Jets (`jets`)).**
*All `32` archived jets satisfy $`e^2 \ge J^2 + \lvert p\rvert^2`$, $`K \le 2(e - J)`$, $`\mathrm{defect} = \mathrm{tr}\,Q - 2 \ge 0`$, and $`\lambda_{\min}(\Sigma) \ge -e`$, sampling both negative and nonnegative stress traces. Audit maxima (`packet_465/raw/data.json`): `hamiltonian` $`\le 1.555 \times 10^{-15}`$, `trace` $`\le 2.221 \times 10^{-15}`$, `local` `0` (exact).*

| Regime | Count | Min $`e`$ | Max $`e`$ | Min `defect` | Min `tr` | Max `tr` | Min $`\lambda_{\min}+e`$ | Max $`\lvert\mathrm{err}\rvert`$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Negative trace ($`\mathrm{tr}\,\Sigma < 0`$) | `16` | `1.053349096` | `5.194575539` | `0.08491817563` | `-5.625182181` | `-0.3416529636` | `0.01407976016` | `1.554312234e-15` |
| Nonnegative trace ($`\mathrm{tr}\,\Sigma \ge 0`$) | `16` | `1.611794276` | `7.905497262` | `0.02058840601` | `0.05706899557` | `6.691282581` | `0.9062945843` | `8.881784197e-16` |
| All jets | `32` | `1.053349096` | `7.905497262` | `0.02058840601` | `-5.625182181` | `6.691282581` | `0.01407976016` | `1.554312234e-15` |

**Table 13 (Package 465 — Collective Turnaround Deadline Formula at $`R_0 = 16`$ (`deadline`)).**
*Exterior tail fraction `0.0793709644 < 0.08`; deadline drops strictly from `14.268893` at $`\delta = 0.04`$ to `0.3035371693` at $`\delta = 0.0001`$. Audit maximum (`packet_465/raw/data.json`): `bound` $`\le 4.441 \times 10^{-16}`$.*

| Deficit $`\delta`$ | Radius $`R_0`$ | Exterior Tail | Deadline `bound` |
|---:|---:|---:|---:|
| `0.04` | `16` | `0.0793709644` | `14.268893` |
| `0.01` | `16` | `0.0793709644` | `3.910862809` |
| `0.001` | `16` | `0.0793709644` | `1.00599359` |
| `0.0001` | `16` | `0.0793709644` | `0.3035371693` |

**Table 14 (Package 465 — 3D Cartesian Finite-Difference Check of Hopf Fibre Accelerations and Opposite-Site Cancellation (`length`)).**
*At $`s = \pi`$, $`L_v'' = -2\pi`$ (`-6.283185307`) and $`L_b'' < 0`$ across all stretch pairs $`(l, h)`$; at $`s = 1.4, 2.0`$, increasing $`h`$ flips both $`L_v''`$ and $`L_b''`$ from strictly negative (`-4.04773912` at $`s = 1.4, h = 0`$) to strictly positive (`+18.30320384` at $`s = 1.4, h = 16`$) while opposite-site sums `pairv, pairb` remain strictly negative. Audit maxima (`packet_465/raw/data.json`): `cartesian` $`\le 4.018 \times 10^{-8}`$, `core` $`\le 3.540 \times 10^{-9}`$, `refine field` $`\le 3.080 \times 10^{-8}`$.*

| $`s`$ | $`l`$ | $`h`$ | $`dx`$ | $`L_v''`$ | $`L_b''`$ | Pair $`v`$ | Pair $`b`$ | Max `err` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `3.141592654` | `1` | `1` | `0.001` | `-6.28318531` | `-6.28318531` | `-2.000000002` | `-2.000000002` | `2.749795058e-09` |
| `3.141592654` | `1` | `1` | `0.0005` | `-6.283185308` | `-6.283185308` | `-1.999999992` | `-1.999999992` | `5.474918296e-10` |
| `3.141592654` | `0.6` | `2` | `0.001` | `-6.28318531` | `-6.153336018` | `-2.702025075` | `-3.010518116` | `3.045030894e-09` |
| `3.141592654` | `0.6` | `2` | `0.0005` | `-6.283185306` | `-6.153336013` | `-2.70202506` | `-3.010518099` | `2.231551832e-09` |
| `3.141592654` | `2` | `0.4` | `0.001` | `-6.283185311` | `-6.336374119` | `-0.8981348653` | `-0.4323793295` | `3.539105009e-09` |
| `3.141592654` | `2` | `0.4` | `0.0005` | `-6.283185306` | `-6.336374118` | `-0.8981348623` | `-0.432379328` | `1.172963948e-09` |
| `1.4` | `1` | `0` | `0.001` | `-4.047739095` | `-4.047739095` | `-0.8300328569` | `-0.8300328569` | `1.220922563e-08` |
| `1.4` | `1` | `0` | `0.0005` | `-4.04773912` | `-4.04773912` | `-0.8300328564` | `-0.8300328564` | `1.284405382e-08` |
| `1.4` | `1` | `16` | `0.001` | `18.30320387` | `18.30320387` | `-0.8300328569` | `-0.8300328571` | `1.45482133e-08` |
| `1.4` | `1` | `16` | `0.0005` | `18.30320384` | `18.30320384` | `-0.8300328565` | `-0.8300328565` | `1.205839695e-08` |
| `2` | `0.8` | `-4` | `0.001` | `-11.59781341` | `-10.51777842` | `-1.530711525` | `-1.604987817` | `9.380132227e-09` |
| `2` | `0.8` | `-4` | `0.0005` | `-11.59781338` | `-10.5177784` | `-1.530711519` | `-1.60498781` | `4.017658384e-08` |
| `2` | `1.2` | `32` | `0.001` | `19.49079034` | `21.60070721` | `-1.342406646` | `-1.297019443` | `1.159695273e-08` |
| `2` | `1.2` | `32` | `0.0005` | `19.49079035` | `21.60070722` | `-1.342406641` | `-1.297019438` | `2.04633821e-08` |

**Table 15 (Package 465 — High-Frequency Band Expansion Fractions vs. Preserved Global Integral $`-16\pi^2/3`$ (`region`)).**
*Bisection-resolved GL expanding `area` (`0.6775407541` to `0.6929973131`) and `length` (`0.5469173666` to `0.5562767261`) converge to `2.811e-10` while raw indicators `fv, fl` retain the `0.00734168926` discrete step shift; total integrals $`L_v'', L_b''`$ converge monotonically toward $`-16\pi^2/3 \approx -52.63789014`$. Audit maxima (`packet_465/raw/data.json`): `integral` $`\le 3.118 \times 10^{-8}`$, `fraction` $`\le 2.811 \times 10^{-10}`$.*

| $`n`$ | Res. | Min `slope` | Total $`L_v''`$ | Total $`L_b''`$ | Raw `fv` | Raw `fl` | Edges | GL `area` | GL `length` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `16` | `64` | `0.6005018282` | `-52.82572122` | `-52.99689838` | `0.6736669873` | `0.543400575` | `70` | `0.677540754` | `0.5469173667` |
| `16` | `128` | `0.600729289` | `-52.82572119` | `-52.99689834` | `0.6788152538` | `0.5480781471` | `70` | `0.6775407541` | `0.5469173666` |
| `32` | `64` | `0.8002509141` | `-52.68656645` | `-52.72243829` | `0.6848560038` | `0.5495312765` | `136` | `0.6898580052` | `0.5539570758` |
| `32` | `128` | `0.8003646445` | `-52.68656642` | `-52.72243826` | `0.6911096707` | `0.5552119312` | `136` | `0.6898580055` | `0.553957076` |
| `64` | `64` | `0.900125396` | `-52.65016356` | `-52.65867756` | `0.6872424263` | `0.5510471122` | `264` | `0.6929973131` | `0.5562767261` |
| `64` | `128` | `0.9001822571` | `-52.65016353` | `-52.65867753` | `0.6945841156` | `0.5578466291` | `264` | `0.6929973131` | `0.5562767261` |

---

<a id="p466"></a>
## 6. Package 466: Exact $`SO(3)`$-Charge Excess Bound, Four-Disk Concentration Counterexample, and Degree-Four Anti-Concentration

### 6.1 Tier I — Exact Continuum Theorems (Package 466 `PRICE.md`, `EIGHT.md`, `SETS.md`, `REJECTED.md`)

On the flat unit 2-torus $`T^2 = \mathbb{R}^2/\mathbb{Z}^2`$ (area `1`), consider smooth maps $`N : T^2 \to S^2`$ of topological degree `4` ($`\int_{T^2} J = 16\pi`$, $`J = \det G`$), total work $`E = \int_{T^2} e = 16\pi + \varepsilon`$ ($`\varepsilon \ge 0`$), and internal $`SO(3)`$ charge $`Q = \int_{T^2} (N \times \Pi)`$ with magnitude $`q = \lvert Q\rvert`$ and unit direction $`u = Q/q`$ for positive charge magnitude (otherwise take any unit direction).

**Theorem 6.1 (Dual Charge Lower Bound, Four-Disk Concentration Counterexample, and Eight-Copy Symmetry Cap; `PRICE.md`, `EIGHT.md`).**
1. *Exact pointwise dual bound and global excess:* For every $`b \in [0, 1)`$ and $`C = I_2 - b^2 K K^\top`$ ($`K = u \times N`$),

```math
h - b K\cdot\Pi \ge \sqrt{\det(C + G G^\top)} \ge \sqrt{\det C} + \lvert J\rvert = \sqrt{1 - b^2 + b^2(u\cdot N)^2} + \lvert J\rvert.
```

Optimizing $`b`$ globally over $`T^2`$ (area $`S = 1`$) yields

```math
\varepsilon \ge f(q) + \frac{b^2}{2}\int_{T^2} (u\cdot N)^2 + \int_{T^2} (\lvert J\rvert - J), \qquad f(q) = \sqrt{S^2 + q^2} - S, \qquad b = \frac{q}{\sqrt{S^2 + q^2}}.
```

For $`q>0`$ and $`0<c\le1`$, on the cap $`U_c = \{\lvert u\cdot N\rvert \ge c\}`$, $`\lvert U_c\rvert \le 2(\varepsilon - f(q))/(b^2 c^2)`$ while $`\int_{U_c} J = B(1 - c)`$ ($`B = 16\pi`$).
2. *Counterexamples refuting concentration prevention by charge alone or by $`T`$-symmetry alone:* (a) In `PRICE.md`, for every $`q > 0`$, a smooth four-disk shrinking-radius construction ($`w = \lambda\chi(\lvert z\rvert/r)/z`$ with $`r \to 0, \lambda/r \to 0`$ on four disjoint disks and $`\Pi`$ supported on the complement) concentrates all four degree units (`4 × 4π`) into vanishing area with excess $`\varepsilon`$ arbitrarily close to $`f(q)`$; (b) in `EIGHT.md`, even among exact static ($`\Pi = 0, \varepsilon = 0`$) degree-4 holomorphic maps retaining the 4-element translation symmetry $`T`$, the stereographic amplitude rescaling $`w \mapsto a w`$ ($`a \to 0`$) concentrates a full $`4\pi`$ unit inside the fixed disk $`\lvert z\rvert \le 1/16`$ around each of the four poles with quadratic deficit $`4\pi - \mathrm{area} = O(a^2)`$ (tested in Table 19).
3. *Two distinct 8-element crystallographic symmetry caps ($`\langle T, H\rangle`$ at $`Q = 0`$ vs. $`\langle T, A\rangle`$ at arbitrary $`q > 0`$):* On $`T^2 = \mathbb{C}/(\mathbb{Z} + i\mathbb{Z})`$, consider the three torus transformations

```math
T z = z + \frac{i}{4}, \qquad H z = z + \frac{1}{2}, \qquad A z = \bar{z} + \frac{1}{2},
```

acting on $`S^2`$ by $`N(Tz) = (-N_1, -N_2, N_3)`$, $`N(Hz) = (-N_1, N_2, -N_3)`$, and the orientation-reversing antipodal glide reflection $`N(Az) = -N(z)`$. For charge statements impose the same target transformations on $`\Pi`$. Together $`\langle T, H, A\rangle`$ has `16` elements, while its two distinct **8-element** free-orbit subgroups behave oppositely with respect to internal charge: (i) $`\langle T, H\rangle`$ uses proper $`SO(3)`$ rotations only, where $`H`$ flips $`Q_3 \mapsto -Q_3`$ and forces $`Q = 0`$ identically; (ii) the non-abelian dihedral-type 8-element group $`\langle T, A\rangle`$ ($`A T A = T^{-1}`$, $`A^2 = 1`$) reverses both domain and target orientations via $`A`$, preserving the PDE, $`e`$, $`\lvert J\rvert`$, and $`Q_3`$ for **arbitrary** $`Q = (0, 0, q)`$. Because every small ball $`B_r`$ ($`r < 1/8`$) has `8` disjoint images under $`\langle T, A\rangle`$,

```math
\int_{B_r} \lvert J\rvert \le \int_{B_r} e \le \frac{16\pi + \varepsilon}{8} < 4\pi \qquad (\varepsilon < 16\pi).
```

This charged symmetry class is nonempty at every $`q > 0`$: the explicit static degree-4 theta product $`W(z) = \prod_{j=0}^3 \vartheta(z - 1/2 - i j/4)/\vartheta(z - i j/4)`$, $`w(z) = W(z)/W(1/4)`$ satisfies all three static symmetries $`(T, H, A)`$, and pairing it with $`\Pi = q K/I_0`$ ($`I_0 = \int \lvert K\rvert^2 > 0`$) produces a $`\langle T, A\rangle`$-invariant datum with $`Q = (0, 0, q)`$ and $`0 \le \varepsilon \le q^2/(2 I_0)`$.

**Theorem 6.2 (Small-Set Energy Anti-Concentration via Bubble-Tree Quantization; `SETS.md`, `REJECTED.md`).**
Suppose a family of smooth degree-4 torus maps satisfies a uniform ball cap $`\sup_x \int_{B_{r_0}(x)} \lvert J\rvert \le 4\pi - \kappa`$ ($`\kappa > 0`$). Then for every $`\eta > 0`$ there exist $`\varepsilon_0, s_0 > 0`$ such that

```math
\varepsilon \le \varepsilon_0 \quad\text{and}\quad \lvert U\rvert \le s_0 \quad\Longrightarrow\quad \int_U e < \eta
```

uniformly over **all** measurable subsets $`U \subset T^2`$ (even disconnected sets that intersect all their symmetry translates). The proof uses $`\lvert G\rvert^2 = 2\lvert J\rvert + d(2 + 2\lvert J\rvert + d)`$ ($`h_0=\sqrt{\det M}`$, $`d = h_0 - 1 - \lvert J\rvert \ge 0`$) to extract truncated gradients $`F_n`$ with $`\limsup \int \lvert F_n\rvert^2 \le 2B`$ and $`\int \lvert G_n - F_n\rvert \to 0`$, applies bubble quantization along a subsequence as $`\varepsilon_n\to0`$ for each fixed center and almost every small radius $`\mu(B_r) - \int_{B_r} J_* \in 4\pi\mathbb{Z}`$ to exclude every unit bubble under the ball cap $`4\pi - \kappa`$, and closes $`2B \le \int \lvert d_x N_*\rvert^2 \le \liminf \int \lvert F_n\rvert^2 \le 2B`$ to force strong $`L^1`$ energy convergence (excluding whole-unit concentration without bounding $`\sup e`$ or higher derivatives, and requiring small absolute excess $`\varepsilon \le \varepsilon_0`$).

### 6.2 Tier II — Verified Numerical Certificates (Tables 16–19)

*Preserved refinement record (`packet_466/TEST.md`):* In Table 19 (`disk`), four finer amplitude multipliers $`a = 2^{-6}, 2^{-8}, 2^{-10}, 2^{-12}`$ for the exact static ($`\Pi = 0, \varepsilon = 0`$) holomorphic rescaling $`w \mapsto a w`$ on the fixed disk $`\lvert z\rvert \le 1/16`$ were appended after the initial $`1 \dots 2^{-4}`$ run had not yet reached the quadratic asymptotic regime; at $`2^{-10} \to 2^{-12}`$, `ratio` settles to `2697.882253` within `0.02%`.

**Table 16 (Package 466 — Pointwise Dual Charge Inequality and Gradient-Identity Ensemble Summary Across `32` PCG64 Jets (`jets`)).**
*All `32` archived jets satisfy $`D > 0`$, $`h \ge 1 + \lvert J\rvert`$, `slack >= 0`, `gap >= 0`, and exact gradient-defect identity. Audit maxima (`packet_466/raw/data.json`): `dual` $`\le 3.553 \times 10^{-15}`$, `err` $`\le 2.665 \times 10^{-15}`$, `grad` $`\le 5.330 \times 10^{-14}`$, `dual bound` `0` (exact).*

| Regime | Count | Min $`D`$ | Max $`h`$ | Min `slack` | Min `gap` | Max $`\lvert\mathrm{dual}\rvert`$ | Max $`\lvert\mathrm{err}\rvert`$ | Max $`\lvert\mathrm{grad}\rvert`$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Negative Jacobian ($`J < 0`$) | `17` | `2.093034728` | `11.5312552` | `0.1773367065` | `0.163635308` | `3.552713679e-15` | `2.664535259e-15` | `5.329070518e-14` |
| Nonnegative Jacobian ($`J \ge 0`$) | `15` | `1.460296162` | `10.7012253` | `0.03295122205` | `0.01227007462` | `1.776356839e-15` | `1.887379142e-15` | `3.197442311e-14` |
| All jets | `32` | `1.460296162` | `11.5312552` | `0.03295122205` | `0.01227007462` | `3.552713679e-15` | `2.664535259e-15` | `5.329070518e-14` |

**Table 17 (Package 466 — Crystallographic Symmetry Verification of the Degree-Four Theta Product (`sym`)).**
*At `scale = 1`, all four symmetries (`period`, `T`, `H`, `A`) hold to `1.555e-15`; rescaling to `scale = 0.5` preserves `period` and `T` while breaking `H` and `A` to `1.19796292` (`> 0.1`). Audit maxima (`packet_466/raw/data.json`): `T` $`\le 1.222 \times 10^{-15}`$, `period` $`\le 1.555 \times 10^{-15}`$, `H` $`\le 1.444 \times 10^{-15}`$, `A` $`\le 1.263 \times 10^{-15}`$.*

| Scale | Period `period` | Shift `T` | Half-Shift `H` | Glide `A` |
|---:|---:|---:|---:|---:|
| `1` | `1.443289932e-15` | `9.992007222e-16` | `1.443289932e-15` | `1.262878691e-15` |
| `0.5` | `1.554312234e-15` | `1.221245327e-15` | `1.19796292` | `1.19796292` |

**Table 18 (Package 466 — Degree, $`SO(3)`$ Charge, Excess Brackets, and Octant Equality of the Eight-Copy Datum (`cell`)).**
*Exact degree `4`, $`I_0 = 0.3182249281`$, $`Q = (0, 0, 0.075)`$, sharp excess brackets $`0.004715322833 < 0.008837311071 < 0.008838088256`$, and zero octant `spread`. Audit maxima (`packet_466/raw/data.json`): `deg` $`\le 8.882 \times 10^{-16}`$, `tri` `0` (exact), `x` $`\le 1.195 \times 10^{-19}`$, `y` $`\le 2.515 \times 10^{-19}`$, `spread` $`\le 1.777 \times 10^{-15}`$, `q` $`\le 8.050 \times 10^{-16}`$, `low` `0` (exact), `high` `0` (exact), `refine cell` $`\le 1.777 \times 10^{-15}`$.*

| $`n`$ | Tri. `tri` | Int. `deg` | $`I_0`$ | $`Q_x`$ | $`Q_y`$ | $`q`$ | Lower `low` | Excess $`\varepsilon`$ | Upper `high` | Octant `spread` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `128` | `4` | `4` | `0.3182249281` | `1.194316456e-19` | `-4.94455483e-20` | `0.075` | `0.004715322833` | `0.008837311071` | `0.008838088256` | `0` |
| `256` | `4` | `4` | `0.3182249281` | `-1.913434193e-20` | `2.514695237e-19` | `0.075` | `0.004715322833` | `0.008837311071` | `0.008838088256` | `1.776356839e-15` |

**Table 19 (Package 466 — Exact Static ($`\Pi = 0, \varepsilon = 0`$) $`T`$-Only Holomorphic Rescaling $`w \mapsto a w`$ on Fixed Disk $`\lvert z\rvert \le 1/16`$ Across $`a = 1 \dots 2^{-12}`$ (`disk`)).**
*Breaking $`H`$ and $`A`$ via amplitude rescaling $`w \mapsto a w`$ concentrates a full $`4\pi`$ unit inside the fixed disk $`\lvert z\rvert \le 1/16`$ (`12.56620981` at $`a = 2^{-12}`$) with quadratic deficit $`(4\pi - \mathrm{area})/a^2 \to 2697.882253`$, demonstrating that $`T`$-symmetry alone does not block 4-pole concentration (distinct from `PRICE.md`'s shrinking-radius $`q > 0`$ construction). Audit maxima (`packet_466/raw/data.json`): `unit` `0` (exact), `ratio` `0` (exact), `refine disk` $`\le 1.777 \times 10^{-15}`$.*

| $`n`$ | Scale $`a`$ | Disk Area | Deficit $`4\pi - \mathrm{area}`$ | Ratio $`\mathrm{deficit}/a^2`$ |
|---:|---:|---:|---:|---:|
| `64` | `1` | `0.05945433614` | `12.50691628` | `12.50691628` |
| `64` | `0.5` | `0.2344261296` | `12.33194448` | `49.32777794` |
| `64` | `0.25` | `0.8871623567` | `11.67920826` | `186.8673321` |
| `64` | `0.125` | `2.921190181` | `9.645180434` | `617.2915478` |
| `64` | `0.0625` | `6.864117753` | `5.702252862` | `1459.776733` |
| `64` | `0.015625` | `11.94112927` | `0.6252413405` | `2560.988531` |
| `64` | `0.00390625` | `12.52534091` | `0.04102970863` | `2688.922985` |
| `64` | `0.0009765625` | `12.56379822` | `0.002572396803` | `2697.35355` |
| `64` | `0.000244140625` | `12.56620981` | `0.0001608063133` | `2697.882253` |
| `128` | `1` | `0.05945433614` | `12.50691628` | `12.50691628` |
| `128` | `0.5` | `0.2344261296` | `12.33194448` | `49.32777794` |
| `128` | `0.25` | `0.8871623567` | `11.67920826` | `186.8673321` |
| `128` | `0.125` | `2.921190181` | `9.645180434` | `617.2915478` |
| `128` | `0.0625` | `6.864117753` | `5.702252862` | `1459.776733` |
| `128` | `0.015625` | `11.94112927` | `0.6252413405` | `2560.988531` |
| `128` | `0.00390625` | `12.52534091` | `0.04102970863` | `2688.922985` |
| `128` | `0.0009765625` | `12.56379822` | `0.002572396803` | `2697.35355` |
| `128` | `0.000244140625` | `12.56620981` | `0.0001608063133` | `2697.882253` |

---

<a id="p467"></a>
## 7. Package 467: Cubic Rotor-Impulse Savings, Exact Slope-Cap Threshold, and Single-Rate Momentum Reduction

### 7.1 Tier I — Exact Continuum Theorems (Package 467 `BOUND.md`, `PULSE.md`, `CAP.md`, `NEAR.md`, `LIFT.md`, `REJECTED.md`)

On open $`\mathbb{R}^3`$ asymptotic to the rotating equatorial background ($`0 < a < 1, c = \sqrt{1 - a^2}`$, $`K = e_3 \times N`$, $`n = N_3`$, $`G = (X_1, X_2, Z)`$), define $`L = a K - c Z`$, $`\chi = c + a K\cdot Z`$, $`r = w - c p - a K\cdot Z = h - L\cdot\Pi - \chi`$, $`R = \int r`$, $`u = h - h_0 \ge 0`$ ($`h_0 = \sqrt{\det M_0 + \Pi^\top M_0 \Pi}`$, $`M_0 = I_2 + Z Z^\top`$), $`U = \int u`$, and the gauge-free integrated transverse flux $`F(s) = \int_{\mathbb{R}} K\cdot Z\,dz`$.

**Theorem 7.1 (Two-Sided Cubic Infimum Law, Strict Subadditivity, and Quantitative Localization Scaling; `BOUND.md`, `PULSE.md`, `NEAR.md`).**
1. *Exact gauge-free balance and cubic lower bound:* On every finite-work slice,

```math
h_0 - L\cdot\Pi \ge d = \sqrt{\chi^2 + a^2 n^2(1 + \lvert Z\rvert^2)}, \qquad W - c P = R + a\int_{\mathbb{R}^2} F(s)\,d^2s, \qquad \partial_i F = 2\int_{\mathbb{R}} n\,N\cdot(X_i \times Z)\,dz.
```

Combining $`0 \le U \le R`$, $`n^2 h \lesssim r`$, $`\lVert F\rVert_2 \lesssim \sqrt{R U} \lesssim R`$, and, on lines with $`\lvert F\rvert\le\pi`$, $`\lvert F\rvert \lesssim (m l)^{3/4}`$ ($`m = \int w\,dz`$, $`l = \int r\,dz`$) with $`\int_{\lvert F\rvert>\pi}\lvert F\rvert\le\lVert F\rVert_2^2/\pi\lesssim WR`$ yields $`\int \lvert F\rvert \lesssim W R + W^{3/10} R^{7/10}`$ and hence, for small $`P > 0`$ under $`W\le cP`$ (so $`R\le-a\int F`$ and the $`WR`$ term can be absorbed), the following bounds. Only the second bound extends trivially to $`W>cP`$.

```math
R + \int_{\mathbb{R}^2} \lvert F\rvert \lesssim P^3, \qquad W \ge c P - C_a P^3.
```

2. *Matching cubic upper bound via slender rotor profiles:* Pure equatorial phase waves approach $`W = c P`$, whereas finite-height slender profiles $`\phi = \lambda f(s, \xi), n = \lambda b(s, \xi)`$ ($`g = f_\xi, j = b_\xi, C = c + a g > 0`$) for fixed smooth compactly supported $`f,b`$, $`s=(x,y),\ \xi=z/\lambda`$, $`A=\int(g^2+c^2j^2)/(cC)\,d^2s\,d\xi`$, $`D_*=\det(M-LL^\top)`$, with optimal momentum $`\Pi = (\det M) M^{-1} L / \sqrt{D_*}`$ ($`V = L`$) satisfy

```math
P = \lambda A + O(\lambda^3), \qquad W - c P = \lambda^3 B + O(\lambda^5), \qquad 2B = \int \frac{\lvert\nabla_s f\rvert^2 + \lvert C\nabla_s b - a j\nabla_s f\rvert^2 + b^2(1 - C^2 + a^2 j^2)}{C}\,d^2s\,d\xi.
```

Choosing $`C > 1`$ on the core and stretching the transverse scale $`H`$ large makes $`B < 0`$, proving for all sufficiently small $`P > 0`$:

```math
c P - C_a P^3 \le I(P) \le c P - \gamma P^3 \qquad \left(\gamma = -\frac{B}{2 A^3} > 0\right).
```

3. *Strict subadditivity and near-optimal scaling:* For $`0<p_0<P`$ and sufficiently small $`P`$, transverse stretching proves $`I(P)/P \le I(p_0)/p_0 - c_1(1 - p_0/P) p_0^2`$ and strict subadditivity $`I(P) < I(p_0) + I(P - p_0)`$. Every slice with $`W\le cP-\gamma P^3/2`$ (in particular, with gap $`o(P^3)`$ as $`P\downarrow0`$) satisfies $`\int\lvert F\rvert \asymp -\int F \asymp \lVert F\rVert_2 \asymp R \asymp U \asymp P^3`$ and carries a set of longitudinal lines of transverse area comparable to one with $`m \asymp P`$, $`l \asymp P^3`$, $`-F \asymp P^3`$, $`\sup_z \lvert n\rvert \asymp P`$, and points on each such line where the lifted phase obeys $`C=c+a\phi_z > \sqrt{1 + a^2 n_z^2/(1 - n^2)} \ge 1`$.

**Theorem 7.2 (Exact Slope-Cap Threshold and Single-Scalar-Rate Momentum Reduction; `CAP.md`, `LIFT.md`, `REJECTED.md`).**
1. *Sharp longitudinal slope threshold $`g_* = (1 - c)/a = a/(1 + c)`$:* For every $`M_* > g_*`$, for all sufficiently small $`P>0`$, smooth profiles with $`\sup\lvert G\rvert < M_*`$ achieve $`W \le c P - \gamma P^3`$ for some $`\gamma>0`$ depending also on the cap (`PULSE.md`). Conversely, under the uniform longitudinal slope cap $`\sup\lvert Z\rvert \le g_*`$ (including equality at $`g_*`$), after splitting $`\{\lvert Z\rvert \le g_*\}`$ at the internal proof threshold $`B_0 = \{\lvert Z\rvert > g_*/2\}`$, introducing cutoff $`t(n)`$, $`F_t(s) = \int t(n) K\cdot Z\,dz`$, and $`Y = r - a(t - 1) K\cdot Z + C_0 \mathbf{1}_{B_0} n^4`$, and writing $`Y_0=\int Y`$, Sobolev/coarea control absorbs the quartic term ($`\int_{B_0} n^4 \lesssim W^{1/3} Y_0`$) and yields

```math
W - c P = Y_0 - C_0\int_{B_0} n^4 + a\int F_t \ge \bigl[1 - C_3(W^{1/3} + \sqrt{W})\bigr] Y_0 \ge 0
```

for sufficiently small $`W`$ whenever $`\sup\lvert Z\rvert \le g_*`$ (and strictly $`W > c P`$ for $`P > 0`$; thus cubic savings strictly require longitudinal slope exceeding $`g_*`$, even when winding and poles are allowed).
2. *Single-scalar-rate momentum reduction:* For sufficiently small fixed $`P > 0`$ choose $`I(P)/P<\beta<c`$ and set $`L_v = aK - vZ`$, $`d_v = \sqrt{\det(M - L_v L_v^\top)}`$, $`\Pi_v = (\det M) M^{-1} L_v / d_v`$ ($`0 \le v \le \beta`$). Choose the rate separately on each map to match $`P`$ by the impulse $`P^\prime=p(v)`$ of $`\Pi_v`$, clipping to zero if $`p(0)>P`$ and to $`\beta`$ if $`p(\beta)<P`$. With primes denoting the replacement, convexity gives $`W \ge W' + v(P - P')`$. Only if $`P'>P`$ shrink transversely by $`t=\sqrt{P/P'}`$, giving $`I(P)\le W_t \le t^2 W' + (1 - t^2) U' \le W'`$. If $`P'<P`$, stretching for positive $`P'`$ and positivity otherwise give $`W-I(P)\ge(\beta-I(P)/P)(P-P')`$. In the shrinking case $`W_t-U_t=t^2(W'-U')\ge cP-O(P^3)>0`$ by the cubic estimate (eventually $`W_t\le W<cP`$). Since $`W'-W_t\ge(1-t^2)(W'-U')`$ tends to zero, $`t\to1`$. Thus $`P'\to P`$ and $`W'\to I(P)`$ along minimizing sequences, forcing the single-slice variational residual

```math
\int_{\mathbb{R}^3} \bigl[h - (a K - v Z)\cdot\Pi - d_v\bigr]\,d^3x \longrightarrow 0
```

along every minimizing sequence (slice-dependent rate, with separate small-gap transport estimates in §9).

### 7.2 Tier II — Verified Numerical Certificates (Tables 20–22)

**Table 20 (Package 467 — Pointwise Residual, Slope-Cap, and Transverse-Decomposition Summary Across `64` PCG64 Jets (`jets`, part 1)).**
*Row `i = 0` hits exact null saturation $`d = 0`$; `31` unconstrained jets and `32` capped-slope jets verify all pointwise inequalities (`bounds`, `cap`, `stretch >= 0`) and algebraic identities (`inv`, `d2`, `phase`, `trans`) across both signs of $`\chi`$. Audit maxima (`packet_467/raw/data.json`): `null` `0` (exact), `inv` $`\le 2.843 \times 10^{-14}`$, `d2` $`\le 7.106 \times 10^{-15}`$, `phase` $`\le 6.662 \times 10^{-15}`$, `trans` $`\le 2.843 \times 10^{-14}`$, `bounds` `0` (exact), `cap` `0` (exact), `stretch` `0` (exact).*

| Regime | Count | Min $`D`$ | Min `bounds` | Min `cap` | Min `stretch` | Max $`\lvert\mathrm{inv}\rvert`$ | Max $`\lvert d_2\rvert`$ | Max $`\lvert\mathrm{phase}\rvert`$ | Max $`\lvert\mathrm{trans}\rvert`$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Null saturation ($`d = 0`$) | `1` | `0.8038668039` | `1.152150405` | `0` | `0.3160866859` | `2.220446049e-16` | `1.232595164e-32` | `1.232595164e-32` | `1.33226763e-15` |
| Unconstrained slope ($`d > 0, \mathrm{cap} = 0`$) | `31` | `0.4105868844` | `0.01012048517` | `0` | `0.1212395395` | `2.842170943e-14` | `7.105427358e-15` | `6.661338148e-15` | `2.842170943e-14` |
| Capped slope ($`d > 0, \mathrm{cap} > 0`$) | `32` | `0.0806577471` | `0.0535020181` | `0.06657918415` | `0.07308740801` | `7.105427358e-15` | `4.770489559e-16` | `4.822531263e-16` | `7.105427358e-15` |
| All jets | `64` | `0.0806577471` | `0.01012048517` | `0` | `0.07308740801` | `2.842170943e-14` | `7.105427358e-15` | `6.661338148e-15` | `2.842170943e-14` |

**Table 21 (Package 467 — Single-Scalar-Rate Momentum Lift and Transverse-Shrink Bounds Across `64` PCG64 Jets (`jets`, part 2)).**
*All `64` jets verify exact $`\Pi_v`$ optimality (`lift`), strict impulse increment (`step > 0`), positive discriminant margin (`margin >= 0`), and transverse-shrink monotonicity (`shrink >= 0`). Audit maxima (`packet_467/raw/data.json`): `lift` $`\le 7.106 \times 10^{-15}`$, `margin` `0` (exact), `shrink` `0` (exact).*

| Regime | Count | Max $`\lvert\mathrm{lift}\rvert`$ | Min `step` | Max `step` | Min `margin` | Min `shrink` |
|---|---:|---:|---:|---:|---:|---:|
| Null saturation ($`d = 0`$) | `1` | `1.998401444e-15` | `0.5384143588` | `0.5384143588` | `0.2378007415` | `0.08410532957` |
| Unconstrained slope ($`d > 0, \mathrm{cap} = 0`$) | `31` | `7.105427358e-15` | `0.1174570153` | `5.150597666` | `0.04387177434` | `0.002940469935` |
| Capped slope ($`d > 0, \mathrm{cap} > 0`$) | `32` | `3.552713679e-15` | `9.045564167e-05` | `0.1067263093` | `0.1598335537` | `0.01146972285` |
| All jets | `64` | `7.105427358e-15` | `9.045564167e-05` | `5.150597666` | `0.04387177434` | `0.002940469935` |

**Table 22 (Package 467 — Slender Rotor Profile Comparison at $`H = 1`$ (Positive Cost) vs. $`H = 1024`$ (Cubic Savings $`B < 0`$) (`pulse`)).**
*Normalization (`REPRO.md`/`TEST.md`): $`A, B`$ are divided by $`H^2`$, $`P`$ by $`\lambda H^2`$, and `cost`, $`U, R, F`$ by $`\lambda^3 H^2`$ (unnormalized $`P`$ is large at $`H = 1024`$; small $`P`$ is reached by taking $`\lambda \to 0`$ at fixed $`H`$). At $`a = 0.6, m = 96, \lambda = 0.02`$, stretching from $`H = 1`$ ($`B = 160.620132`$, `cost` `160.4456512`) to $`H = 1024`$ flips $`B`$ to `-0.01628217085` and `cost` to `-0.01628217744` ($`< 0`$, beating $`c P`$ at $`O(\lambda^3)`$) with exact quadratic $`\lambda^2`$ convergence ratio `~4` as $`\lambda = 0.08 \to 0.04 \to 0.02`$. Audit maxima (`packet_467/raw/data.json`): `total cost` $`\le 5.790 \times 10^{-8}`$, `total P` $`\le 6.183 \times 10^{-13}`$, `balance` $`\le 3.153 \times 10^{-13}`$, `area` $`\le 3.153 \times 10^{-13}`$, `refine A` $`\le 1.284 \times 10^{-13}`$, `refine B` $`\le 5.415 \times 10^{-14}`$, `refine cost` $`\le 4.488 \times 10^{-13}`$, `refine P` $`\le 1.290 \times 10^{-13}`$, `refine rawcost` $`\le 5.759 \times 10^{-8}`$, `refine rawP` $`\le 4.861 \times 10^{-13}`$, `refine U` $`\le 1.616 \times 10^{-12}`$, `refine R` $`\le 4.699 \times 10^{-13}`$, `refine F` $`\le 4.164 \times 10^{-17}`$.*

| $`m`$ | $`H`$ | $`\lambda`$ | Min $`C`$ | Min $`D_*`$ | $`A`$ | $`B`$ | $`P/\lambda`$ | $`\mathrm{cost}`$ | $`U`$ | $`R`$ | $`F`$ | Bal. `err` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `48` | `1` | `0.08` | `0.3454172085` | `0.1193130479` | `47.12091718` | `160.620132` | `46.82444349` | `157.9382212` | `156.8126954` | `157.991057` | `-0.08805961889` | `-2.574329638e-15` |
| `48` | `1` | `0.04` | `0.3454172085` | `0.1193130479` | `47.12091718` | `160.620132` | `47.04362767` | `159.9279456` | `159.6343775` | `159.9807814` | `-0.08805961889` | `-2.574329638e-15` |
| `48` | `1` | `0.02` | `0.3454172085` | `0.1193130479` | `47.12091718` | `160.620132` | `47.10138226` | `160.4456512` | `160.3829029` | `160.498487` | `-0.08805961889` | `-3.152131334e-13` |
| `48` | `1024` | `0.08` | `0.3454172085` | `0.1193130479` | `47.12091718` | `-0.01628217085` | `47.12102211` | `-0.01628227606` | `0.0001531950233` | `0.03655349528` | `-0.08805961889` | `-1.756234047e-14` |
| `48` | `1024` | `0.04` | `0.3454172085` | `0.1193130479` | `47.12091718` | `-0.01628217085` | `47.12094341` | `-0.01628219715` | `0.0001531949824` | `0.03655357418` | `-0.08805961889` | `-1.508515535e-14` |
| `48` | `1024` | `0.02` | `0.3454172085` | `0.1193130479` | `47.12091718` | `-0.01628217085` | `47.12092374` | `-0.01628217744` | `0.000153194973` | `0.03655359389` | `-0.08805961889` | `-2.78548018e-13` |
| `96` | `1` | `0.08` | `0.345450399` | `0.1193359782` | `47.12091718` | `160.620132` | `46.82444349` | `157.9382212` | `156.8126954` | `157.991057` | `-0.08805961889` | `-5.938999292e-14` |
| `96` | `1` | `0.04` | `0.345450399` | `0.1193359782` | `47.12091718` | `160.620132` | `47.04362767` | `159.9279456` | `159.6343775` | `159.9807814` | `-0.08805961889` | `-2.546574063e-15` |
| `96` | `1` | `0.02` | `0.345450399` | `0.1193359782` | `47.12091718` | `160.620132` | `47.10138226` | `160.4456512` | `160.3829029` | `160.498487` | `-0.08805961889` | `-2.299202495e-13` |
| `96` | `1024` | `0.08` | `0.345450399` | `0.1193359782` | `47.12091718` | `-0.01628217085` | `47.12102211` | `-0.01628227606` | `0.0001531950235` | `0.03655349528` | `-0.08805961889` | `-2.075423167e-14` |
| `96` | `1024` | `0.04` | `0.345450399` | `0.1193359782` | `47.12091718` | `-0.01628217085` | `47.12094341` | `-0.01628219715` | `0.000153194983` | `0.03655357418` | `-0.08805961889` | `1.097039126e-14` |
| `96` | `1024` | `0.02` | `0.345450399` | `0.1193359782` | `47.12091718` | `-0.01628217085` | `47.12092374` | `-0.01628217744` | `0.0001531949746` | `0.03655359389` | `-0.08805961889` | `-2.573982694e-13` |

---

<a id="p468"></a>
## 8. Package 468: All-Impulse Localization, Two-Cap Gradient Obstruction, Hopf Independence, and $`\sqrt{P}`$ Scaling

### 8.1 Tier I — Exact Continuum Theorems (Package 468 `PRICE.md`, `CUT.md`, `POLAR.md`, `SCALE.md`, `TIME.md`, `REJECTED.md`)

On open $`\mathbb{R}^3`$ around the same rotating equatorial background ($`0 < a < 1, c = \sqrt{1 - a^2}`$), drop all small-$`P`$ assumptions and consider arbitrary finite nonzero longitudinal impulse $`P \neq 0`$.

**Theorem 8.1 (All-Finite-$`P`$ Strict Subadditivity, Concentration-Compactness Localization, and No Point Collapse; `PRICE.md`, `CUT.md`, `SCALE.md`).**
1. *Strict subadditivity for all $`P \neq 0`$:* For every $`P \neq 0`$, transverse scaling $`b \mapsto b[h(G_b, \Pi) - aK\cdot\Pi - c]`$ is concave (with $`h - h_t \ge (1 - t^{-2})u/2`$ and $`\liminf U > 0`$ along minimizing sequences supplying strictness), proving

```math
I(P) < c\lvert P\rvert, \qquad I(t^2 P) < t^2 I(P) \quad(t > 1), \qquad I(P) < I(p_1) + I(P - p_1) \quad(p_1 \neq 0, P).
```

2. *Single-ball localization without symmetry or derivative assumptions:* Locally write $`d=\lvert N-e_1\rvert`$, $`b(G)=\min(\lvert G\rvert^2,\lvert G\rvert)`$, $`J=\lvert\wedge^2G\rvert`$ and $`\alpha=K\cdot dN-d\Phi(N)`$ with $`\Phi`$ a smooth cutoff of the phase near $`e_1`$. Set $`\mu_i=\int_{C_i}(w+d^6)`$ on fixed-size lattice cubes of bounded overlap. Using the local domination $`b(G) + n^2 + J \lesssim w`$ and corrected impulse $`\widehat{p} = p + (a/c)\partial_z\Phi(N)`$ ($`\int \widehat{p} = P`$, $`\lvert\widehat{p}\rvert + \lvert\alpha\rvert \lesssim w + d^6`$), vanishing is ruled out via localized $`\int \lvert F\rvert \lesssim \delta W + C_\delta \sum_i \mu_i^{3/2}`$ and splitting is ruled out by cutting across a low-cost dyadic shell where $`\int(w + d^6) \to 0`$. Hence for every $`P \neq 0`$ and $`\eta > 0`$, there exist $`L < \infty`$ and $`\epsilon > 0`$ (depending only on $`a, P, \eta`$) such that every slice with $`W \le I(P) + \epsilon`$ puts all reduced work except at most $`\eta`$ inside a single ball of radius $`L`$ (with zero symmetry, Hopf, polar-filament, or derivative bounds).
3. *No point collapse and Hopf-class independence:* If shrinking balls on a minimizing sequence at fixed $`P\ne0`$ carry positive limiting work, pass to a subsequence and enlarge to a dyadic shell of vanishing work. The enclosed limits $`E_0>0,p_0`$ satisfy $`E_0\ge c\lvert p_0\rvert`$ since $`w+c\ge c\lvert p\rvert`$. Rescaling the interior by fixed $`0<t<1`$ with interpolation on the shell yields $`\limsup W_{\mathrm{ball}, t} \le (t + a t^3) E_0/(1 - a)`$. The interior impulse scales by $`t^2`$. Passing to the sequence limit and then $`t\downarrow0`$ gives $`I(P-p_0)\le I(P)-E_0`$ by continuity, contradicting subadditivity since $`I(p_0)<E_0`$ even for $`p_0=0`$. This excludes concentration of positive work at a single point (surface/curve concentration is not ruled out). Moreover, tiny low-cost Hopf insertions prove that every Hopf class $`H \in \mathbb{Z}`$ has the **exact same** infimum $`\inf_{P, H} W = I(P)`$ (this is an infimum equality among admissible slices, not a homotopy between distinct Hopf sectors on a single smooth evolution).

**Theorem 8.2 (Two-Opposite-Cap Gradient-Cap Obstruction and Large-$`P`$ $`\sqrt{P}`$ Scaling; `POLAR.md`, `SCALE.md`, `TIME.md`, `REJECTED.md`).**
1. *Two-polar-cap gap under uniform gradient bound:* Fix $`0 < a < 1, P \neq 0, 0 < d_0 \le 1, M_* < \infty`$. Every admissible preparation obeying

```math
\sup_{\mathbb{R}^3} \lvert\nabla N\rvert \le M_*, \qquad \max_{\mathbb{R}^3} n \ge d_0, \qquad \min_{\mathbb{R}^3} n \le -d_0
```

has reduced free energy strictly bounded away from the global infimum: $`\inf W > I(P)`$. Indeed, reducing $`\Pi`$ to $`\Pi_v`$ ($`0 \le v \le \beta`$) and testing the folding variation of $`\mathcal{A}_v = \sqrt{\det(I + G G^\top - L_v L_v^\top)} - c`$ (whose $`u`$-gradient quadratic form $`A(1 + y^\top T y) - (B\cdot y)^2`$ is strictly uniformly elliptic under $`\sup\lvert\nabla N\rvert \le M_*`$) produces the uniform log-barrier bound $`\limsup_j \int_{\mathrm{ball}} \lvert\nabla \log(\delta + \min(u, h_*))\rvert^2 \le C_{\mathrm{ball}}`$, which contradicts simultaneous persistence of both $`n \ge d_0`$ and $`n \le -d_0`$ (single-hemisphere gradient-cap tightness remains `OPEN-468.2`).
2. *Large-$`P`$ scaling law:* For all large $`P`$, matching isoperimetric lower bounds against capped ring closures of radius $`R`$ ($`P = (2\pi^2 a/c) R^2 + O_a(R)`$, $`W \lesssim_a R(1 + \log R)`$) proves

```math
C_1(a)\sqrt{P} \le I(P) \le C_2(a)\sqrt{P}(1 + \log P).
```

3. *Exact reduced-work conservation, subluminal flux, causal center bound, and cap-weight non-conservation (`TIME.md`):* Along smooth free evolution, $`\partial_t w + \mathrm{div}\,j = 0`$ with $`j = -G^\top Q(V - aK)`$ obeys the exact pointwise subluminal identity $`l^2 - \lvert Q A\rvert^2 = \det B + (V \wedge Z)^2 + \lvert G^\top Q A\rvert^2 \ge 1`$ ($`Z`$ the derivative in any unit direction, $`X`$ the other two columns, $`B=I_2+XX^\top`$, $`A = V + Z, l = h + Z\cdot\Pi`$), forcing $`\lvert j\rvert \le w`$ everywhere and hence bounding the localization ball center $`x(t)`$ of Theorem 8.1 by $`\lvert x(t) - x(s)\rvert \le 2L + \lvert t - s\rvert`$ over the smooth lifetime for $`0<\eta<I(P)/3`$ and sufficiently small gap. By contrast, a weighted polar-cap budget $`\int f(n) w`$ has nonvanishing source $`\int f'(n)(w n_t + j\cdot\nabla n)`$ and is not conserved (preserving $`W - I(P)`$ globally without turning two polar caps into separately conserved bodies).

### 8.2 Tier II — Verified Numerical Certificates (Tables 23–24)

*Preserved refinement record (`packet_468/TEST.md`):* Initial ring evaluations at $`R = 8, 32, 128`$ still left $`W/P = 1.074170993 > c \approx 0.9887`$ for $`a = 0.15, R = 128`$; appending $`R = 512`$ for both spin values lowered $`W/P`$ cleanly below $`c`$ to `0.3668045916` ($`a = 0.15`$) and `0.09055131388` ($`a = 0.6`$).

**Table 23 (Package 468 — Pointwise Subadditivity, Flux-Split, Folding-Symmetry, and Elliptic-Hessian Summary Across `64` PCG64 Jets (`jets`)).**
*All `64` archived jets satisfy exact reflection-fold invariance (`fold = 0`), strict concavity (`conc >= 0`), scale monotonicity (`scale >= 0`), subluminal flux (`speed >= 0`), and strictly positive minimum Hessian eigenvalue (`0.1784460025 > 0.178`). Audit maxima (`packet_468/raw/data.json`): `null` $`\le 4.548 \times 10^{-13}`$, `law` $`\le 2.043 \times 10^{-14}`$, `fold` `0` (exact), `mincost` $`\le 7.106 \times 10^{-15}`$, `red` $`\le 7.106 \times 10^{-14}`$, `bound` $`\le 2.998 \times 10^{-15}`$, `conc` `0` (exact), `scale` `0` (exact), `speed` `0` (exact), `flux` $`\le 2.043 \times 10^{-14}`$, `derivative` $`\le 2.620 \times 10^{-10}`$.*

| Regime | Count | Min $`w`$ | Min `conc` | Min `eigen` | Max $`\lvert\mathrm{null}\rvert`$ | Max $`\lvert\mathrm{law}\rvert`$ | Max $`\lvert\mathrm{mincost}\rvert`$ | Max $`\lvert\mathrm{red}\rvert`$ | Max `err` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Low spin ($`a < 0.5`$) | `33` | `1.724850481` | `0.008633946164` | `0.7173259382` | `3.410605132e-13` | `3.552713679e-15` | `7.105427358e-15` | `7.105427358e-14` | `1.190498795e-10` |
| High spin ($`a \ge 0.5`$) | `31` | `3.393291862` | `0.0005813333316` | `0.1784460025` | `4.547473509e-13` | `2.042810365e-14` | `2.664535259e-15` | `5.684341886e-14` | `2.619493967e-10` |
| All jets | `64` | `1.724850481` | `0.0005813333316` | `0.1784460025` | `4.547473509e-13` | `2.042810365e-14` | `7.105427358e-15` | `7.105427358e-14` | `2.619493967e-10` |

**Table 24 (Package 468 — Large-$`P`$ Capped Ring Closure Profiles Across $`R = 8, 32, 128, 512`$, $`a \in \{0.15, 0.6\}`$, $`m \in \{64, 128\}`$ (`ring`)).**
*As $`R`$ increases from `8` to `512` (`m = 128`), $`W/P`$ drops strictly from `5.921230991` through `1.074170993` ($`R = 128`$) to `0.3668045916` ($`a = 0.15`$) and from `1.402017434` through `0.2639305906` to `0.09055131388` ($`a = 0.6`$) while the linear impulse offset `slope` stays constant to `3.297e-11` (`-3.199397923` and `-15.81599962`). Audit maxima (`packet_468/raw/data.json`): `norm` $`\le 6.662 \times 10^{-16}`$, `step` $`\le 2.487 \times 10^{-14}`$, `price` `0` (exact), `ring` `0` (exact), `refine W` $`\le 1.182 \times 10^{-11}`$, `refine P` $`\le 9.417 \times 10^{-15}`$, `refine ratio` $`\le 1.183 \times 10^{-11}`$, `refine slope` $`\le 3.336 \times 10^{-12}`$, `offset` $`\le 3.297 \times 10^{-11}`$.*

| $`m`$ | $`a`$ | $`R`$ | $`W`$ | $`P`$ | Offset `slope` | Ratio $`W/P`$ | Log Ratio `upper` | Max `cap` | Norm `norm` | Step `step` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `64` | `0.15` | `8` | `983.3371636` | `166.0697185` | `-3.199397923` | `5.921230991` | `39.91540147` | `0.983742627` | `6.661338148e-16` | `4.773959006e-15` |
| `64` | `0.15` | `32` | `8239.602375` | `2964.257696` | `-3.199397923` | `2.779651171` | `57.65848671` | `0.983742627` | `6.661338148e-16` | `4.773959006e-15` |
| `64` | `0.15` | `128` | `52265.60708` | `48656.69194` | `-3.199397923` | `1.074170993` | `69.7749391` | `0.983742627` | `6.661338148e-16` | `4.773959006e-15` |
| `64` | `0.15` | `512` | `287362.547` | `783421.3462` | `-3.199397923` | `0.3668045916` | `77.53934835` | `0.983742627` | `6.661338148e-16` | `4.773959006e-15` |
| `64` | `0.6` | `8` | `1150.991856` | `820.9540255` | `-15.81599962` | `1.402017434` | `46.72080314` | `0.983742627` | `6.661338148e-16` | `2.398081733e-14` |
| `64` | `0.6` | `32` | `9909.565893` | `14653.60037` | `-15.81599962` | `0.6762546842` | `69.34443525` | `0.983742627` | `6.661338148e-16` | `2.398081733e-14` |
| `64` | `0.6` | `128` | `63483.47564` | `240530.9498` | `-15.81599962` | `0.2639305906` | `84.75086954` | `0.983742627` | `6.661338148e-16` | `2.309263891e-14` |
| `64` | `0.6` | `512` | `350686.0936` | `3872788.572` | `-15.81599962` | `0.09055131388` | `94.62600976` | `0.983742627` | `6.661338148e-16` | `2.309263891e-14` |
| `128` | `0.15` | `8` | `983.3371636` | `166.0697185` | `-3.199397923` | `5.921230991` | `39.91540147` | `0.9958674209` | `6.661338148e-16` | `5.218048216e-15` |
| `128` | `0.15` | `32` | `8239.602375` | `2964.257696` | `-3.199397923` | `2.779651171` | `57.65848671` | `0.9958674209` | `6.661338148e-16` | `5.218048216e-15` |
| `128` | `0.15` | `128` | `52265.60708` | `48656.69194` | `-3.199397923` | `1.074170993` | `69.7749391` | `0.9958674209` | `6.661338148e-16` | `5.218048216e-15` |
| `128` | `0.15` | `512` | `287362.547` | `783421.3462` | `-3.199397923` | `0.3668045916` | `77.53934835` | `0.9958674209` | `6.661338148e-16` | `5.218048216e-15` |
| `128` | `0.6` | `8` | `1150.991857` | `820.9540255` | `-15.81599962` | `1.402017434` | `46.72080314` | `0.9958674209` | `6.661338148e-16` | `2.486899575e-14` |
| `128` | `0.6` | `32` | `9909.565893` | `14653.60037` | `-15.81599962` | `0.6762546842` | `69.34443525` | `0.9958674209` | `6.661338148e-16` | `2.486899575e-14` |
| `128` | `0.6` | `128` | `63483.47564` | `240530.9498` | `-15.81599962` | `0.2639305906` | `84.75086954` | `0.9958674209` | `6.661338148e-16` | `2.486899575e-14` |
| `128` | `0.6` | `512` | `350686.0936` | `3872788.572` | `-15.81599962` | `0.09055131388` | `94.62600976` | `0.9958674209` | `6.661338148e-16` | `2.486899575e-14` |

---

<a id="p469"></a>
## 9. Package 469: Comoving Drift Velocity, Quadratic-Gap Rigidity, Weak Work/Area Transport, and Moving-Limit Dichotomy

### 9.1 Tier I — Exact Continuum Theorems (Package 469 `SPEED.md`, `WORK.md`, `AREA.md`, `LIMIT.md`, `REJECTED.md`)

On any smooth finite-work slice around the rotating equatorial background ($`0 < a < 1, c = \sqrt{1 - a^2}`$) with $`P > 0`$ and energy gap $`\delta = W - I(P) \ge 0`$, define the single transverse-stress velocity functional

```math
v = \frac{W - \frac{1}{2}\int_{\mathbb{R}^3}\sum_{i=1,2} X_i\cdot Q X_i}{P}.
```

**Theorem 9.1 (Supporting-Line Bound, Quadratic Velocity Defect, and Weak Work/Ball Transport; `SPEED.md`, `WORK.md`).**
1. *Exact supporting-line inequality and velocity brackets:* Transverse scaling proves $`I(p') \le W + v(p' - P)`$ for every $`p' > 0`$. On small-gap slices ($`\delta \le \delta_0(a, P)`$), $`v`$ stays uniformly strictly between `0` and $`c`$: $`0 < \nu(a, P) \le v \le \beta(a, P) < c`$.
2. *Quadratic local velocity defect:* For small gap, put $`b_0=M^{-1/2}V`$. Testing momentum variations $`\Pi_\tau = \Pi - \tau h M^{-1/2} e`$ ($`e = M^{-1/2}(V - aK + vZ)`$) with $`M^{1/2} Q M^{1/2} = h[(1 - \lvert b_0\rvert^2)I + b_0 b_0^\top]`$ gives $`W_\tau - v P_\tau = W - v P - \tau S + O(\tau^2 S)`$ and forces the quadratic defect bound

```math
S = \int_{\mathbb{R}^3} h\,\lvert M^{-1/2}(V - aK + vZ)\rvert^2\,d^3x \lesssim \delta.
```

3. *Longitudinal shear variation, weak work transport, and ball-center tracking:* Combining $`\int\lvert j - v G^\top Q Z\rvert \lesssim \sqrt{\delta}`$ with the $`P`$-preserving longitudinal diffeomorphism $`x' = x + \tau\psi(x) e_z`$ ($`W_\tau = W + \tau\int (w e_z - G^\top Q Z)\cdot\nabla\psi + O(\tau^2 W)`$) yields

```math
\left\lvert\int_{\mathbb{R}^3} (j - v w e_z)\cdot\nabla\psi\right\rvert \lesssim \sqrt{\delta}\,\lVert\nabla\psi\rVert_\infty,
```

so along any smooth free evolution on $`[t_0, t]`$ with comoving shift $`b(t) = \int_{t_0}^t v(s)\,ds`$,

```math
\left\lvert\int \psi(x - b(t) e_z) w(t, x)\,dx - \int \psi(x) w(t_0, x)\,dx\right\rvert \lesssim \lvert t - t_0\rvert\sqrt{\delta}\,\lVert\nabla\psi\rVert_\infty,
```

and, for $`0<\eta<I(P)/3`$ and sufficiently small gap, the localization ball center $`x(t)`$ of Theorem 8.1 tracks $`b(t)e_z`$ up to $`\lvert x(t) - x(t_0) - b(t)e_z\rvert \le 2L + C\lvert t - t_0\rvert\sqrt{\delta}/(W - 2\eta)`$.

**Theorem 9.2 (Independent Oriented-Area Transport, Non-Vanishing 3D Dipole Test, and Moving-Limit Dichotomy; `AREA.md`, `LIMIT.md`, `REJECTED.md`).**
1. *Comoving oriented-area transport and $`L^1`$ transverse profile stability:* Define the corotated map $`U = R_3(-a t) N`$ and take a smooth weight $`f:S^2\to\mathbb R`$ ($`\lvert f\rvert \le 1`$). In **comoving coordinates $`x' = x - b(t) e_z`$** (where $`\dot{U} = R_3(-a t)(V - aK + vZ)`$ and $`E^f_i = f(U)\,U\cdot(\dot{U} \times \partial_i U)`$), the corotated oriented area density $`B^f_{ij} = f(U)\,U\cdot(\partial_i U \times \partial_j U)`$ obeys the independent comoving conservation/transport law

```math
\dot{B}^f_{ij} = (\partial_t + v(t)\partial_z) B^f_{ij} = \partial_i E^f_j - \partial_j E^f_i, \qquad \int_{\mathbb{R}^3}\lvert E^f\rvert \lesssim \sqrt{\delta}, \qquad \lVert F(t) - F(t_0)\rVert_{L^1(\mathbb{R}^2)} \lesssim \lvert t - t_0\rvert\sqrt{\delta}.
```

Choose $`\eta`$ sufficiently small in terms of $`a,P`$, then $`L`$ and a sufficiently small gap as in Theorem 8.1. Use a smooth radial cutoff $`\chi`$ about the localization center $`x_0`$, one up to $`L`$ and zero beyond $`2L`$, with $`\lvert\nabla\chi\rvert\lesssim 1/L`$. Because $`-\int F \ge (\Gamma - \delta)/a`$ ($`\Gamma = c P - I(P) > 0`$) and the exterior integral of $`\lvert\alpha\rvert`$ is bounded by a constant times $`\eta + \sqrt{\eta}`$, for any fixed unit transverse direction $`i`$ in the $`xy`$-plane (no summation over $`i`$) the compactly supported 3D dipole test $`\psi_i = (x - x_0)_i \chi`$ guarantees a strictly non-vanishing finite-size geometric signal:

```math
2\int_{\mathbb{R}^3} \psi_i B^n_{iz}\,d^3x \ge \frac{\Gamma}{2a} > 0
```

(measuring the coarse transverse lever arm without recovering filament thickness, individual pole signs, or linking).
2. *Moving-limit dichotomy and quadratic separation cost:* Along any minimizing sequence ($`\delta_j \to 0`$), after translating each initial slice's localization center to the origin and passing to a subsequence, weak limits $`w_j\,dx \rightharpoonup \mu`$ ($`\mu(\mathbb{R}^3) = I(P)`$, atom-free by Theorem 8.1) and $`B^n_{j,ik}\,dx \rightharpoonup \lambda_{ik}`$ (the tensor measure $`\lambda`$ is nonzero) satisfy the first-order transport equations $`\langle\partial_t w, \psi\rangle \to v_*\int\partial_z\psi\,d\mu`$ and $`\langle\partial_t B^n_{ik}, \psi\rangle \to v_*\int\partial_z\psi\,d\lambda_{ik}`$ on the initial slices **without** assuming a common smooth interval (with $`v_* = I'(P)`$ where $`I`$ is differentiable, or a subsequential limit $`v_* \in [I'_+(P), I'_-(P)]`$ at corners). Conditionally, if a common smooth interval $`[0, T]`$ exists and $`I`$ is differentiable at $`P`$, the limit measures translate as $`\mu_t = (x \mapsto x + v_* t e_z)_\# \mu`$, $`\lambda_t = (x \mapsto x + v_* t e_z)_\# \lambda`$. At a corner take a further subsequence and replace $`v_*t`$ in both shifts by a Lipschitz limit $`b(t)`$ with derivative in the one-sided slope interval a.e. Linearity is not proved there. Separately, on a smooth evolution, for any test with $`\lVert\nabla\psi\rVert_\infty \le 1`$ and sufficiently small $`\delta`$, any observed deviation $`A`$ of the comoving work, dipole, or $`L^1`$ transverse profile over duration $`T`$ costs at least $`\delta \ge C(a, P) A^2 / T^2`$ (an energetic drift obstruction, not a restoring force; common smoothness and exact traveling-wave existence remain `OPEN-469.1` and `OPEN-469.2`).

### 9.2 Tier II — Verified Numerical Certificates (Tables 25–26)

*Preserved diagnostic and physical-scope record (`packet_469/TEST.md`):* In Table 26 (`pulse`), the initial finite-difference steps `dx = 1e-5` and `dx = 1e-6` gave relative restored-derivative errors `0.0001734141492` and `1.733826433e-06` (`> 1e-6` threshold) on $`B = 0.3`$; step `dx = 1e-7` was appended while preserving both earlier rows in full, bringing the entire sample error down to `1.735e-8`. Furthermore, these test profiles are deliberately far from the global infimum ($`W/P > c`$): the values $`v = 11.06367014`$ ($`B = \pm 0.6`$) and $`v = 28.38972915`$ ($`B = 0.3`$) are exact transverse-scaling derivatives verifying the variational identities, **not** subluminal transport speeds.

**Table 25 (Package 469 — Pointwise Correlation, Flux-Bound, Area-Bound, and Longitudinal-Shear Summary Across `64` PCG64 Jets (`jets`)).**
*All four sign quadrants of $`(\delta p, \mathrm{shear})`$ are populated (`17` negative $`\delta p`$, `47` nonnegative $`\delta p`$; `28` negative shear, `36` nonnegative shear), verifying exact $`P`$-invariance (`inv`), flux bound (`bound - flux >= 0`), and longitudinal finite-difference shear (`shear`). Audit maxima (`packet_469/raw/data.json`): `corr` $`\le 3.632 \times 10^{-15}`$, `control` `0` (exact), `area` `0` (exact), `inv` $`\le 1.422 \times 10^{-14}`$, `dp` $`\le 5.685 \times 10^{-14}`$, `flux` `0` (exact), `shear` $`\le 6.176 \times 10^{-9}`$.*

| Sign Quadrant | Count | Min $`w`$ | Max $`T`$ | Min `bound-flux` | Max $`\lvert\mathrm{corr}\rvert`$ | Max $`\lvert\mathrm{inv}\rvert`$ | Max $`\lvert\mathrm{dp}\rvert`$ | Max Rel. `shear` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Negative $`\delta p`$, negative shear | `9` | `0.4536111086` | `1.949661932` | `0.02123796656` | `3.631316172e-15` | `1.776356839e-15` | `4.440892099e-16` | `3.859426827e-10` |
| Negative $`\delta p`$, nonnegative shear | `8` | `0.5186562896` | `1.948197401` | `0.01576825255` | `2.527815335e-15` | `1.776356839e-15` | `8.881784197e-16` | `5.789432823e-11` |
| Nonnegative $`\delta p`$, negative shear | `19` | `0.07800290688` | `1.9990205` | `0.04719227315` | `2.338286603e-15` | `1.776356839e-15` | `5.684341886e-14` | `9.325451605e-10` |
| Nonnegative $`\delta p`$, nonnegative shear | `28` | `0.04831559253` | `1.999371491` | `0.0190023046` | `1.025221574e-15` | `1.421085472e-14` | `5.684341886e-14` | `6.175351275e-09` |
| All jets | `64` | `0.04831559253` | `1.999371491` | `0.01576825255` | `3.631316172e-15` | `1.421085472e-14` | `5.684341886e-14` | `6.175351275e-09` |

**Table 26 (Package 469 — Integral Dipole Parity, Scaling Derivative, and Preserved `dx = 1e-5, 1e-6 -> 1e-7` Restored-Impulse Test (`pulse`)).**
*Under reflection $`B = +0.6 \to -0.6`$, weighted dipole `dip` stays invariant at `0.1180293372` (shrinking fourfold to `0.02950733431` at $`B = 0.3`$) while unweighted `plain` reverses sign from `+0.4260649889` to `-0.4260649889` (`reflected weighted` and `reflected plain` `0` exact). Restored-impulse finite differences converge by $`> 20\times`$ per decade (`1e-5 -> 1e-6 -> 1e-7`) to $`-S`$ (`restored` $`\le 1.735 \times 10^{-8}`$ at `dx = 1e-7`). Audit maxima (`packet_469/raw/data.json`): `gap` $`\le 1.388 \times 10^{-17}`$, `F` $`\le 1.274 \times 10^{-9}`$, `dip` $`\le 1.366 \times 10^{-14}`$, `impulse` $`\le 1.274 \times 10^{-9}`$, `slope` $`\le 1.640 \times 10^{-9}`$, `restored` $`\le 1.735 \times 10^{-8}`$, `refine W` $`\le 2.093 \times 10^{-9}`$, `refine P` $`\le 9.549 \times 10^{-10}`$, `refine v` $`\le 4.291 \times 10^{-8}`$, `refine S` $`\le 7.289 \times 10^{-8}`$, `refine dip` $`\le 1.276 \times 10^{-14}`$, `refine plain` $`\le 1.734 \times 10^{-12}`$, `refine slope` $`\le 3.331 \times 10^{-9}`$, `refine move` $`\le 7.292 \times 10^{-8}`$, `reflected weighted` `0` (exact), `reflected plain` `0` (exact).*

| $`m`$ | $`B`$ | $`dx`$ | $`P`$ | $`W`$ | $`v`$ | Analytic `base` | $`F`$ | Weighted `dip` | Plain `plain` | $`S`$ | $`dW/d\beta`$ | Restored `move` | Gap `gap` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `48` | `0.6` | `1e-05` | `0.08852200388` | `1.902183421` | `11.06367002` | `0.1180293372` | `0.1180293385` | `0.1180293372` | `0.4260649889` | `178.6344743` | `0.9793782402` | `-178.6350306` | `0` |
| `48` | `0.6` | `1e-06` | `0.08852200388` | `1.902183421` | `11.06367002` | `0.1180293372` | `0.1180293385` | `0.1180293372` | `0.4260649889` | `178.6344743` | `0.9793782401` | `-178.6344799` | `1.387778781e-17` |
| `48` | `0.6` | `1e-07` | `0.08852200388` | `1.902183421` | `11.06367002` | `0.1180293372` | `0.1180293385` | `0.1180293372` | `0.4260649889` | `178.6344743` | `0.9793782385` | `-178.6344744` | `1.387778781e-17` |
| `48` | `-0.6` | `1e-05` | `0.08852200388` | `1.902183421` | `11.06367002` | `0.1180293372` | `0.1180293385` | `0.1180293372` | `-0.4260649889` | `178.6344743` | `0.9793782402` | `-178.6350306` | `0` |
| `48` | `-0.6` | `1e-06` | `0.08852200388` | `1.902183421` | `11.06367002` | `0.1180293372` | `0.1180293385` | `0.1180293372` | `-0.4260649889` | `178.6344743` | `0.9793782401` | `-178.6344799` | `1.387778781e-17` |
| `48` | `-0.6` | `1e-07` | `0.08852200388` | `1.902183421` | `11.06367002` | `0.1180293372` | `0.1180293385` | `0.1180293372` | `-0.4260649889` | `178.6344743` | `0.9793782385` | `-178.6344744` | `1.387778781e-17` |
| `48` | `0.3` | `1e-05` | `0.02213050169` | `1.10687684` | `28.38972793` | `0.02950733431` | `0.02950733558` | `0.02950733431` | `0.2130324945` | `845.8835891` | `0.6282789218` | `-846.0302772` | `3.469446952e-18` |
| `48` | `0.3` | `1e-06` | `0.02213050169` | `1.10687684` | `28.38972793` | `0.02950733431` | `0.02950733558` | `0.02950733431` | `0.2130324945` | `845.8835891` | `0.6282789217` | `-845.8850557` | `3.469446952e-18` |
| `48` | `0.3` | `1e-07` | `0.02213050169` | `1.10687684` | `28.38972793` | `0.02950733431` | `0.02950733558` | `0.02950733431` | `0.2130324945` | `845.8835891` | `0.6282789211` | `-845.8836037` | `0` |
| `96` | `0.6` | `1e-05` | `0.08852200293` | `1.902183417` | `11.06367014` | `0.1180293372` | `0.1180293372` | `0.1180293372` | `0.4260649889` | `178.6344746` | `0.9793782404` | `-178.6350309` | `1.387778781e-17` |
| `96` | `0.6` | `1e-06` | `0.08852200293` | `1.902183417` | `11.06367014` | `0.1180293372` | `0.1180293372` | `0.1180293372` | `0.4260649889` | `178.6344746` | `0.9793782404` | `-178.6344802` | `0` |
| `96` | `0.6` | `1e-07` | `0.08852200293` | `1.902183417` | `11.06367014` | `0.1180293372` | `0.1180293372` | `0.1180293372` | `0.4260649889` | `178.6344746` | `0.9793782418` | `-178.6344747` | `0` |
| `96` | `-0.6` | `1e-05` | `0.08852200293` | `1.902183417` | `11.06367014` | `0.1180293372` | `0.1180293372` | `0.1180293372` | `-0.4260649889` | `178.6344746` | `0.9793782404` | `-178.6350309` | `1.387778781e-17` |
| `96` | `-0.6` | `1e-06` | `0.08852200293` | `1.902183417` | `11.06367014` | `0.1180293372` | `0.1180293372` | `0.1180293372` | `-0.4260649889` | `178.6344746` | `0.9793782404` | `-178.6344802` | `0` |
| `96` | `-0.6` | `1e-07` | `0.08852200293` | `1.902183417` | `11.06367014` | `0.1180293372` | `0.1180293372` | `0.1180293372` | `-0.4260649889` | `178.6344746` | `0.9793782418` | `-178.6344747` | `0` |
| `96` | `0.3` | `1e-05` | `0.02213050073` | `1.106876838` | `28.38972915` | `0.02950733431` | `0.02950733431` | `0.02950733431` | `0.2130324945` | `845.8836507` | `0.6282789216` | `-846.0303389` | `3.469446952e-18` |
| `96` | `0.3` | `1e-06` | `0.02213050073` | `1.106876838` | `28.38972915` | `0.02950733431` | `0.02950733431` | `0.02950733431` | `0.2130324945` | `845.8836507` | `0.6282789216` | `-845.8851173` | `0` |
| `96` | `0.3` | `1e-07` | `0.02213050073` | `1.106876838` | `28.38972915` | `0.02950733431` | `0.02950733431` | `0.02950733431` | `0.2130324945` | `845.8836507` | `0.6282789211` | `-845.8836654` | `3.469446952e-18` |

---

## 10. Structural Synthesis Across Packages 462–469

Uniting Packages `462–469` establishes three coupled structural pillars inside the unmodified pure-root action $`\mathcal{L}_0 = 1 - \sqrt{D}`$:

1. **Linear-vs.-nonlinear return, orientation-hidden impulses, and rest-slice collective deadlines (§§2–5):** Across four distinct geometries, linearized or single-observable indicators fail to control full nonlinear localization. On a free cylindrical column, exact cancellation of linear axial drift and linear identity for sufficiently large denominators (numerically tested at `512`) coexist with strict quadratic axial escape $`v(R + \delta) \approx c_2 \delta^2 > 0`$ of exact neighboring helices (§2). In slow-transverse planar-to-3D collisions, a zero-signed-area figure-eight reads an $`O(\lambda^3)`$ sign-reversing orientation memory invisible to pre-contact $`(T^{\mu\nu}, F_{\mu\nu})`$ and accumulates the same leading cubic term over any fixed finite sequence of periodic contacts (§3). From rest on locally isotropic tubes of regular closed loops, colour-level flow lags work flow strictly at fourth order ($`L_b - L_v > 0`$) while neighbor pressure eliminates cleanly against boundary work (§4); globally, canonical stress-trace bounds bound the collective hold from rest for fixed $`\eta<1/3`$ and small $`\delta`$ by $`O(R_0\sqrt{\delta})`$, and even when high-frequency Hopf reparametrizations make almost all loops expand simultaneously, opposite-point cancellation pins the central loop strictly to $`L_v''(0) = -2\pi`$ (§5).
2. **Topological anti-concentration vs. multi-disk collapse on compact tori (§6):** On degree-4 maps of a flat 2-torus, fixed nonzero internal $`SO(3)`$ charge produces an exact dual excess bound $`\varepsilon \ge f(q) + \frac{b^2}{2}\int (u\cdot N)^2 + \int(\lvert J\rvert - J)`$, yet still allows a smooth shrinking-radius 4-disk family (`PRICE.md`) to collapse every degree unit into vanishing area at bounded excess (and $`T`$-symmetry alone allows static holomorphic amplitude rescaling $`w \mapsto a w`$ to concentrate a full unit on the fixed disk $`\lvert z\rvert \le 1/16`$). Requiring equivariance of both $`N`$ and $`\Pi`$ under the non-abelian 8-element crystallographic group $`\langle T, A\rangle`$ with orientation-reversing antipodal glide reflection $`A`$ caps every ball of radius $`r<1/8`$ at $`\varepsilon<16\pi`$ below one topological unit ($`< 4\pi`$) and — via bubble-tree quantization — forbids energy concentration on **every** measurable set of small area as area and excess tend jointly to zero.
3. **Rotating-equator variational architecture: cubic savings, all-impulse localization, two-cap blowup, and comoving drift rigidity (§§7–9):** Packages `467–469` relate variational bounds to conditional transport estimates around a uniformly rotating equatorial background ($`0 < a < 1`$). First, at small positive impulse, slender finite-height profiles strictly beat the linear phase-wave price $`c P`$ by at least $`\gamma P^3`$ (requiring longitudinal slopes strictly above the sharp threshold $`g_* = (1 - c)/a`$), whereas at fixed sufficiently small positive impulse every minimizing sequence has vanishing integrated dual residual for a slice-dependent rate defining $`\Pi_v`$ (§7). Second, for **all** finite nonzero $`P`$, strict subadditivity and localization estimates place all but at most $`\eta>0`$ of the reduced work of sufficiently close near-minimizers into a single ball of radius $`L(a, P, \eta)`$ without symmetry or derivative bounds. The same package excludes point collapse along minimizing sequences, equalizes infima across all Hopf classes $`H \in \mathbb{Z}`$, imposes a strict gap whenever two opposite polar caps coexist under a uniform gradient bound, and drives large-$`P`$ scaling as $`\sqrt{P}`$ up to $`\log P`$ (§8). Third, the transverse-stress velocity functional $`v`$ at fixed positive impulse converts sufficiently small energy gap $`\delta = W - I(P)`$ into quadratic local-velocity rigidity $`S \lesssim \delta`$, $`O(\lvert t - t_0\rvert\sqrt{\delta})`$ weak transport of both reduced work and oriented area (with a strictly non-vanishing 3D dipole observable), and a quadratic lower bound on cost $`\delta \ge C(a, P) A^2 / T^2`$ for the tested comoving changes (§9).

---

## 11. Tier III — Unified Exclusion & `OPEN` Ledger (Packages 462–469)

All `30` open mathematical problems sealed verbatim in `packet_462..469/OPEN.md` (`4 + 4 + 4 + 4 + 3 + 3 + 4 + 4 = 30`) are preserved without overclaiming closure, alongside the explicit exclusion boundaries recorded in `packet_462..469/REJECTED.md` (no nonlinear localization from linear return or eternal finite-work column existence in §2; no unbounded-step confinement or pre-contact stress/area visibility in §3; no periodicity from short-time turnaround or topology-only sign law in §4; no single datum with zero-measure exceptional set or indefinite collective hold in §5; no concentration prevention by nonzero charge alone, no proper-rotation-only 8-copy charge class, and no uniform $`L^\infty`$ or higher-derivative cap in §6; no uniform slope cap at fixed small $`P`$ or exact compactness of minimizing sequences in §7; no homotopy between distinct Hopf classes, no exclusion of surface/curve concentration, and no separate-component budget control in §8; and no restoring force, common smoothness guarantee, exact traveling-wave existence, or transport-speed reading of far-from-infimum $`v`$ in §9).

**Table 27 (Unified `30`-Item `OPEN` Ledger Across Packages `462–469`).**
*Every row binds verbatim to its bundled `packet_<NNN>/OPEN.md` source inside `PAPER_CIX_PRIMARY_INPUTS.zip` and carries status `OPEN`.*

| Open ID | Pkg | Unresolved Pure-PDE Problem | Archive Source | Status |
|---|---:|---|---|---|
| `OPEN-462.1` | 462 | Determine whether an open set of bounded neighboring null rays can exist without longitudinal column symmetry (where exact constant-speed helical neighbors exclude it even at the drift-cancellation radius). | `packet_462/OPEN.md` | OPEN |
| `OPEN-462.2` | 462 | Determine whether a finite-total-work smooth map carrying this closed null-ray ring exists for all time (the compact release grows in prepared domain size with the required horizon). | `packet_462/OPEN.md` | OPEN |
| `OPEN-462.3` | 462 | Lift the principal-metric ray law to finite-frequency perturbations, including across focusing, by controlling amplitude transport of both tangent polarizations and their back-reaction. | `packet_462/OPEN.md` | OPEN |
| `OPEN-462.4` | 462 | Separate the motion of the normal plane from deformation of the ray bundle when the spatial ring itself moves (here the ring is stationary in laboratory axes while the arrow rotates). | `packet_462/OPEN.md` | OPEN |
| `OPEN-463.1` | 463 | Determine the collision dynamics on time scales of order $`R`$, when transverse coordinates shift substantially and delay and internal rotation must be recomputed with back-reaction. | `packet_463/OPEN.md` | OPEN |
| `OPEN-463.2` | 463 | Determine whether position-velocity return can be achieved without a prescribed periodic $`x`$-direction (an open encounter transfers transverse impulse, but re-contact requires a separate mechanism). | `packet_463/OPEN.md` | OPEN |
| `OPEN-463.3` | 463 | Determine the fate of successive kicks under nontrivial parallel transport along $`A`$ with zero mean orientation correction, and whether multi-contact cancellation can be shape-stable. | `packet_463/OPEN.md` | OPEN |
| `OPEN-463.4` | 463 | When the cubic coefficient vanishes without exact path retracing, identify the next nonvanishing order determining the impulse sign and whether it remains independent of the full internal vector. | `packet_463/OPEN.md` | OPEN |
| `OPEN-464.1` | 464 | Determine whether an analogue of the fourth-order length-slip sign holds for spacetime-isotropic moving releases without a common rest slice, where the relative direction of the two sheet bends enters. | `packet_464/OPEN.md` | OPEN |
| `OPEN-464.2` | 464 | At the boundary-flux cancellation threshold $`F = -2I`$, determine what governs the next-order length sign and whether it survives boundary perturbations. | `packet_464/OPEN.md` | OPEN |
| `OPEN-464.3` | 464 | Determine whether sufficient boundary outflow to weaken colour contraction can develop later in free evolution from initial $`F = 0`$ and trigger a genuine turnaround before rank loss. | `packet_464/OPEN.md` | OPEN |
| `OPEN-464.4` | 464 | Determine whether a finite-time control replaces the initial integral $`I`$ by accumulated history expenditure without introducing independent work dynamics. | `packet_464/OPEN.md` | OPEN |
| `OPEN-465.1` | 465 | Determine whether a mandatory contracting loop exists for general smooth linked rest-slice configurations without curve-shape assumptions or smallness of work excess over total fibre length. | `packet_465/OPEN.md` | OPEN |
| `OPEN-465.2` | 465 | Determine whether simultaneous recovery of a large fraction of loops can approach the $`R_0\sqrt{\delta}`$ deadline scale or whether preparation itself forces a strictly shorter horizon. | `packet_465/OPEN.md` | OPEN |
| `OPEN-465.3` | 465 | Determine how small the excluded contracting fraction can be made under uniform bounds not only on first derivatives but also on second or third derivatives of the map. | `packet_465/OPEN.md` | OPEN |
| `OPEN-465.4` | 465 | Determine how the mandatory central-loop contraction obstruction changes at zero initial total length rate when pointwise internal velocities are nonzero. | `packet_465/OPEN.md` | OPEN |
| `OPEN-466.1` | 466 | Obtain explicit anti-concentration thresholds in terms of $`L`$ and the ball-cap margin $`\kappa`$, determine the exact minimal excess at fixed $`q`$ in the $`(T, A)`$ symmetry class, and decide minimizer existence. | `packet_466/OPEN.md` | OPEN |
| `OPEN-466.2` | 466 | Determine whether a small violation of both symmetries preserves the ball-cap margin on time scales growing as the perturbation shrinks without a priori uniform higher-derivative bounds. | `packet_466/OPEN.md` | OPEN |
| `OPEN-466.3` | 466 | Determine whether a single smooth free solution without these crystallographic symmetries can dynamically approach the four-disk concentrated states (initial-slice sequences do not settle this). | `packet_466/OPEN.md` | OPEN |
| `OPEN-467.1` | 467 | At fixed small $`P > 0`$, determine whether a finite slope cap $`M`$ exists such that $`\sup\lvert G\rvert \le M`$ does not raise $`I(P)`$ (controlling losses on steep regions while retaining single-rate momentum). | `packet_467/OPEN.md` | OPEN |
| `OPEN-467.2` | 467 | Determine whether the cubic savings limit $`\lim_{P\to 0}(c P - I(P))/P^3`$ exists (since longitudinal fragmentation is unconstrained, single smooth profiles may miss part of the admissible class). | `packet_467/OPEN.md` | OPEN |
| `OPEN-467.3` | 467 | Determine whether spatial translation of minimizing sequences yields strong convergence on the negative-contribution region and, if a limit exists, whether its regularity suffices for free relative motion. | `packet_467/OPEN.md` | OPEN |
| `OPEN-468.1` | 468 | Quantify the two-cap gradient-bound energy gap as the allowed slope cap increases, and decide whether shrinking a cheap topological insertion can be distinguished from scale loss in the main budget via flux and small-set work. | `packet_468/OPEN.md` | OPEN |
| `OPEN-468.2` | 468 | Within a single hemisphere (where the sign-change obstruction of Theorem 8.2 does not apply), resolve whether $`I(P)`$ is approachable under uniformly bounded first derivatives. | `packet_468/OPEN.md` | OPEN |
| `OPEN-468.3` | 468 | For large $`P`$, determine whether the $`\log P`$ factor between lower and upper $`\sqrt{P}`$ bounds is necessary and whether a unique limiting closure shape exists. | `packet_468/OPEN.md` | OPEN |
| `OPEN-468.4` | 468 | Determine whether a free smooth history with two distinguishable polar regions and persistent positive work in each exists for arbitrarily long times (total-work conservation does not separately control inter-region exchange). | `packet_468/OPEN.md` | OPEN |
| `OPEN-469.1` | 469 | Determine whether a common smooth existence interval holds for near-minimal two-polarity sequences (at least where the 3D dipole test is read), or whether a small steep patch ends smoothness before finite divergence accumulates. | `packet_469/OPEN.md` | OPEN |
| `OPEN-469.2` | 469 | Determine whether corners of $`I(P)`$ can be ruled out by additional variations so that a unique limiting drift speed $`v_*`$ exists at every $`P`$ (otherwise multiple limiting speeds remain possible at exceptional points). | `packet_469/OPEN.md` | OPEN |
| `OPEN-469.3` | 469 | Determine how much of the oriented-area transport law passes to weak limits without losing map information, and whether a nonzero transported signal can concentrate on zero-thickness layers. | `packet_469/OPEN.md` | OPEN |
| `OPEN-469.4` | 469 | Independent future test prediction: align equal-$`(a, P)`$ decreasing-gap evolutions strictly by the transverse-stress velocity integral $`b(t)`$ without position fitting and measure $`L^1`$ drift of $`F`$, windowed $`w`$, and the 3D dipole test over a common smooth interval; any finite drift yields a positive gap lower bound under full-budget regularity control (whereas a drop of $`W`$ in a bounded window alone does not). | `packet_469/OPEN.md` | OPEN |

---
