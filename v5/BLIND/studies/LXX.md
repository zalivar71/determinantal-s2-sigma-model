# Study LXX

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Action, Provenance, and Three-Tier Epistemic Architecture

Throughout this monograph, the field is a smooth unit-vector map $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ (or on spatially periodic tori $`T^3`$, $`X \times S^1_L`$) with Minkowski metric $`\eta = \mathrm{diag}(-1, 1, 1, 1)`$. Writing the tangent derivative matrix $`X = (N_t, N_1, N_2, N_3) \in \mathbb{R}^{2 \times 4}`$ in a local orthonormal frame of $`T_N S^2`$, the induced Gram determinant and unmodified potential-free action density are

```math
G = I_2 + X \eta X^t, \qquad D = \det G = -\det(\eta + dN^t dN) > 0,
```

```math
F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha} = l\sqrt{D} + \beta D, \qquad
\mathcal{L}_\alpha(N, \partial N) = F_\alpha(1) - F_\alpha(D), \qquad \alpha \ge 0,
```

where $`d = 1 + 2\alpha`$, $`\beta = \alpha / (1 + 2\alpha) \in [0, 1/2)`$, $`l = 1 - 2\beta = 1 / (1 + 2\alpha) \in (0, 1]`$, $`r = \sqrt{D}`$, and $`f = 2 F'_\alpha(D) = (1/r + 2\alpha)/d`$. All results are derived strictly inside this single action with zero ad-hoc potentials, auxiliary fields, or external parameters.

### 1.1 Curated Primary Archive Provenance (`PAPER_LXX_PRIMARY_INPUTS.zip`)

`PAPER_LXX_PRIMARY_INPUTS.zip` is a deterministic curated primary-evidence subset (fixed UTC timestamp `2026-12-13 00:00:00`, sorted unique members, zero macOS resource forks, zero staging placeholders anywhere inside the ZIP) bundling **55 of 120** source `SHA256SUMS` entries across Packages 258–261 (**41** clean verbatim top-level `.md` derivations, preregistrations, and plans plus **14** self-contained verbatim primary `raw/*.json` certificates) together with all **4** clean verbatim package `SHA256SUMS` manifests and root `manifest.json` (**60** deterministic ZIP members total). All **65** omitted source entries (internal comparison notes, external-comparison JSONs `258/raw/column.json` and `261/raw/compared.json` together with their summary tables/overviews, local-path reproduction logs, auxiliary `.sha256` digests, `science/*.py` generators, and `source table` bundles) are itemized by exact SHA-256 digest under `manifest.json` `packages[*].excluded_paths` strictly for internal-path, nickname, and external-import hygiene, while every continuum theorem of Packages 258–261 is derived self-containedly in Sections 2–5 and independently re-verified against the 14 bundled primary JSON certificates by `verify_paper_lxx.py`.

| Package | Archive Prefix | Sealed Commit (40-char) | Preregistration & Parent Commit | Included (`SHA256SUMS` / Total) | Omitted (`65` total, itemized in `manifest.json`) |
|---|---|---|---|---|---|
| **258** | `packet_258/` | `b1c866c65b82ecd8a886dccb1a57fd8a0cde4366` | Prereg `fcb8545bdcf1806647056189ac1b76247b55f20e` (+1 prereg, indep `7143a24d2`, +3 after; parent `8e185c88a`) | `15/34` (`+SHA256SUMS = 16`) | `19` (`8 internal/hygiene .md`, `1 external raw/column.json`, `6 science/*`, `3 .sha256`, `1 source table`) |
| **259** | `packet_259/` | `7a561f312c1d90006909e53b550673d3614e233c` | Prereg `185f86436d367df440576bf478bced5d463deb73` (+2 prereg, indep `de18fd3a4`, +1 after; parent `b1c866c65`) | `16/32` (`+SHA256SUMS = 17`) | `16` (`6 internal/hygiene .md`, `6 science/*`, `3 .sha256`, `1 source table`) |
| **260** | `packet_260/` | `4b1b43badef0ce9594fd4bb03d3a8c49c86c35e5` | Prereg `52288b352fc2638ae9d0364a9addecfbc011c3d9` (+2 prereg; parent `7a561f312`) | `16/27` (`+SHA256SUMS = 17`) | `11` (`2 internal/hygiene .md`, `6 science/*`, `2 .sha256`, `1 source table`) |
| **261** | `packet_261/` | `f8f3969c89c5e36a4c405b864c3f97fcdbdf2b58` | Prereg `9df1ec2478055d9d9eb5bb7f0cf77923fd51c1c3` (+1 prereg, indep `22192def3`, +1 after; parent `4b1b43bad`) | `8/27` (`+SHA256SUMS = 9`) | `19` (`8 internal/hygiene .md`, `1 external raw/compared.json`, `6 science/*`, `3 .sha256`, `1 source table`) |

### 1.2 Three-Tier Epistemic Separation

- **Tier I (Exact Continuum Theorems & Obstructions):** Theorems 2.1, 2.2, 3.1, 3.2, 4.1, 4.2, 5.1, and 5.2 carry explicit hypotheses, limit orders, domain restrictions, and conditional boundaries.
- **Tier II (Primary-JSON Bound Numerical Certificates):** Tables 1–16 report exact FP64 values bound 100% token-for-token to the 14 primary `raw/*.json` certificates inside `PAPER_LXX_PRIMARY_INPUTS.zip`, with strict outward rounding (`ceil` on upper error/residual caps, `floor` on lower bounds) across all text, captions, and metadata.
- **Tier III (Explicit Exclusions & `OPEN` Ledger):** Section 6 and Table 17 record every negative/rejected interpretation and every unresolved continuum question directly indexed to `packet_258..261/OPEN.md`.

---

<a id="p258"></a>
## 2. Directional Energy-Flow Thresholds, Exact Counterflow Return, Finite-Time Steepening, and Single-Direction Cone-Width Separation (Package 258)

### 2.1 Tier I · Exact Continuum Theorems

**Theorem 2.1 (Principal Symbol Factorization, Stress-Controlled Return Thresholds, Visibility Anisotropy, and Boosted-Column Flux Floor).** *Let $`X = (u, V) = (N_t, N_1, N_2, N_3)`$ be an admissible jet ($`D = r^2 > 0`$) at $`\alpha \ge 0`$, with $`H = \eta X^t G^{-1} X \eta`$, stress-energy tensor $`T^{\mu\nu} = \mathcal{L}_\alpha \eta^{\mu\nu} + f D H^{\mu\nu}`$, canonical momentum $`\Pi = f D G^{-1} u`$, energy density $`e = T^{00} = \Pi \cdot u - \mathcal{L}_\alpha`$, energy flux / spatial momentum $`P_i = T^{0i} = -\Pi \cdot V_i`$, spatial stress $`\Sigma_{ij} = T^{ij} = \mathcal{L}_\alpha \delta_{ij} - \mathcal{L}_{V_i} \cdot V_j`$, and Noether spin current $`J^0 = N \times \Pi`$, $`J^i = N \times \mathcal{L}_{V_i}`$.*

1. **Principal-symbol factorization and nested acoustic cones.** *For any covector $`k = (-\omega, n)`$ and tangent variation $`\delta X = b k^t`$ with $`z = X \eta k`$, the second variation of $`-\mathcal{L}_\alpha`$ factorizes identically as*

```math
-\frac{\mathcal{L}''_\alpha}{f D} = (b^t G^{-1} b)\, g_1[k, k] + (1 - \xi)(b^t G^{-1} z)^2, \qquad
g_i = \eta - \xi_i H, \qquad \xi_1 = 1, \quad \xi_2 = \xi = (1 + 2\alpha r)^{-1}.
```

*Both inverse metrics $`g_i^{-1} = \eta + \xi_i X^t [(1 - \xi_i) G + \xi_i I_2]^{-1} X`$ are Lorentzian with $`g_i^{00} < 0`$, and the ray cones are nested from branch $`1`$ inside branch $`2`$ inside the unit Minkowski cone (coinciding at $`\alpha = 0`$ or $`z = 0`$). For every unit spatial normal $`n`$ ($`p_n = n^t \Sigma n`$, $`P_n = P \cdot n`$), the identity $`(f D / \xi_i) g_i = \tau_i \eta - T`$ with $`\tau_1 = (1 + \alpha + \alpha D)/d`$, $`\tau_2 = \tau_1 + 2\alpha r f D`$ yields the exact minimal and maximal normal front speeds*

```math
v_i^\pm = \frac{P_n \pm \sqrt{P_n^2 + (e + \tau_i)(\tau_i - p_n)}}{e + \tau_i}.
```

*At $`P_n > 0`$, counterflow ($`v_i^- < 0`$) is open on both polarizations if and only if $`p_n < \tau_1`$, on branch $`2`$ alone if and only if $`\tau_1 \le p_n < \tau_2`$, and closed on both if and only if $`p_n \ge \tau_2`$. Globally across all $`n`$, branch $`1`$ is bidirectional everywhere in the frame if and only if $`\lvert u\rvert^2 < 1`$, and branch $`2`$ if and only if $`u^t [I_2 + (1 - \xi) V V^t]^{-1} u < 1`$. Whenever $`p_n > \tau_i`$, the instantaneous principal spatial quadratic energy at $`\omega = 0`$ acquires a negative high-frequency direction without losing real characteristic speeds (strict hyperbolicity of the principal symbol is preserved).*
2. **One-branch visibility anisotropy and pressure-equalization floor.** *From signed extreme normal speeds of a single tracked branch along six spatial directions (axes and pairwise bisectors), the symmetric tensor $`n^t S n = -v^+ v^- = (\tau_i - p_n)/(e + \tau_i)`$ has exact maximum eigenvalue $`\lambda_{\max}(S) = (\tau_i - \mathcal{L}_\alpha)/(e + \tau_i) > 0`$ (since $`V \in \mathbb{R}^{2 \times 3}`$ has a non-trivial spatial kernel) and satisfies*

```math
I_3 - \frac{S}{\lambda_{\max}(S)} = \xi_i V^t G^{-1} V, \qquad
\mathcal{A}_i = 1 - \frac{\mathrm{tr}\,S}{3\lambda_{\max}(S)} \ge 0, \qquad
\frac{1}{3}\mathrm{tr}\,\Sigma - \mathcal{L}_\alpha = (\tau_i - \mathcal{L}_\alpha)\mathcal{A}_i.
```

*Equality $`\mathcal{A}_i = 0`$ holds if and only if $`V = 0`$, independent of $`\alpha`$, target phase, or energy zero-point; with any positive weight on an open spacetime domain, $`\overline{\mathcal{A}_i} = 0`$ forces spatial homogeneity ($`V \equiv 0`$) on each connected spatial component, and for a solution of the Euler–Lagrange equation (since $`f\,N \times N_t`$ is constant and $`v \mapsto v f(\sqrt{1 - v^2})`$ is strictly increasing) this is a spatially homogeneous constant-speed geodesic (including rest), whereas an arbitrary admissible history without the PDE need not have constant speed (e.g. $`N(t) = (\cos t^2, \sin t^2, 0)`$ on $`\lvert t\rvert < 1/2`$). Moreover, with the convention $`P P^t / (e + \mathcal{L}_\alpha) := 0`$ at points where $`u = 0`$ (where $`e + \mathcal{L}_\alpha = 0`$ and $`P = 0`$), the inequality $`\Sigma - \mathcal{L}_\alpha I_3 \succeq P P^t / (e + \mathcal{L}_\alpha)`$ implies that any single-history distribution with isotropic mean stress $`\overline{\Sigma} = p I_3`$ pays the exact floor*

```math
p - \overline{\mathcal{L}_\alpha} = \overline{(\tau_i - \mathcal{L}_\alpha)\mathcal{A}_i}
\ge \lambda_{\max}\!\left(\overline{\frac{P P^t}{e + \mathcal{L}_\alpha}}\right).
```

*Flux cancellation in $`\overline{P}`$ does not reduce this floor; in particular, if $`V`$ annihilates one common non-zero spatial vector everywhere, exact pressure isotropy forces $`V \equiv 0`$ (and approximate isotropy $`\|\overline{\Sigma} - p I_3\|_{\mathrm{op}} \le d_0`$ forces $`\overline{(\tau_i - \mathcal{L}_\alpha)\mathcal{A}_i} \le 2 d_0`$). Whenever $`p > \overline{\tau_i}`$ under isotropy, every direction $`n`$ loses local counterflow on branch $`i`$ on a non-empty subset.*
3. **Boosted twisted column: mandatory equalization flux, polar null geodesics, irrational sub-unit causal ceiling, and polar-ray instability.** *Consider any smooth boosted periodic column $`N = R_3(\Omega t - kz) n(x, y)`$ on $`T^2 \times \mathbb{R}_z`$ with $`\deg n = m \neq 0`$, $`\lvert a\rvert, \lvert v\rvert < 1`$, $`\Omega = a\gamma`$, $`k = v\Omega`$, isotropic mean rest transverse stress ($`\bar{p}_x = \bar{p}_y = \bar{L} + S`$, zero mean shear and transverse energy flux), and transverse cell area $`\mathscr{A}`$. Then the rest-frame transverse stress excess $`S`$ and laboratory pressure-equalization boost $`v_{\mathrm{eq}}`$ satisfy*

```math
S = \frac{1}{2}\overline{f D\,\mathrm{tr}[G^{-1}(C_\perp - I_2)]}
\ge \frac{1 + 2\alpha\sqrt{1 - a^2}}{1 + 2\alpha}\frac{4\pi\lvert m\rvert}{\mathscr{A}}, \qquad
v_{\mathrm{eq}}^2 = \frac{S}{S + a\bar{q}}, \qquad
\lvert\bar{P}'_z\rvert_{\mathrm{eq}} = \sqrt{S(S + a\bar{q})} \ge S \quad (a \neq 0),
```

*with no finite-boost equalization at $`a = 0`$. Even when local axial counterflow closes at some points (with $`A = \det C_\perp \ge 1`$, $`c_1^2 = D/A \le D`$ and $`c_2^2 = D/[D + \xi(A - D)]`$, boosted by $`(v \pm c_i)/(1 \pm v c_i)`$; hence at any point with $`D = D_* < 1`$, $`c_1^2 \le D_*`$ and $`c_2^2 \le D_*/[D_* + \xi_*(1 - D_*)]`$), every smooth non-zero-degree column hits both poles of $`S^2`$: through any pole preimage $`(x_*, y_*)`$, both lines $`z = z_0 + \sigma t`$ ($`\sigma = \pm 1`$) are exact unit-speed null geodesics of both cones, yielding the universal causal-time bound $`R \le t_{\mathrm{causal}} \le R + O(1)`$ across axial distance $`R`$ between arbitrary transverse points. Conversely, unfolding $`T^2 \to \mathbb{R}^2`$, for every unit direction $`l`$ whose transverse projection $`l_\perp`$ defines an irrational (dense) flow on $`T^2`$, the asymptotic causal speed limit along $`l`$ is strictly less than $`1`$ on both cones (reaching $`1`$ forces a uniform invariant measure and $`(\Omega - k l_z) e_3 \times n + l_\perp \cdot \nabla n = 0`$ everywhere, making $`n_3`$ constant on $`T^2`$ and contradicting $`\deg n \neq 0`$). Finally, around any regular pole preimage ($`B = (n_x, n_y)`$ invertible, $`\kappa = \Omega - \sigma k \neq 0`$), the second-order delay functional for transverse deviations $`y(t)`$,*

```math
\frac{1}{2}\int \left[\lvert\dot{y}\rvert^2 + (B\dot{y} + \kappa J B y)^t H_i (B\dot{y} + \kappa J B y)\right] dt, \qquad
H_i = \xi_i [I_2 + (1 - \xi_i) B B^t]^{-1},
```

*admits no purely imaginary characteristic exponents (including $`0`$), with symmetric quartic spectrum containing strictly growing and decaying modes — minimal causal time does not imply stable ray confinement under initial-angle perturbations.*

*Proof sketch.* Parts 1–2 follow by direct differentiation of $`D = \det(I_2 + X \eta X^t)`$, the rank-one update formula for $`g_i^{-1}`$, the Cauchy–Schwarz inequality $`T - \mathcal{L}_\alpha \eta \succeq 0`$ in $`G^{-1}`$, and the spatial rank bound $`\mathrm{rank}(V) \le 2 < 3`$. Part 3 follows from the AM–GM lower bound $`\mathrm{tr}[G^{-1}(C_\perp - I_2)] \ge 2\lvert n_x \times n_y\rvert / \sqrt{D}`$ with $`D \ge 1 - a^2`$, Lorentz transformation of $`(\bar{p}_z, \bar{P}_z)`$ using $`e + p_z = a q`$, vanishing of $`X(1, 0, 0, \sigma)^t`$ at poles, unique ergodicity of irrational flows on $`T^2`$, and strict positivity of the Hermitian symbol of the delay functional at every $`\omega \in \mathbb{R}`$. $`\square`$

---

**Theorem 2.2 (Exact Pure-Root Counterflow Return, Iso-Budget Ambiguity, Genuine-Nonlinearity Steepening on $`0 < \alpha \le 1/250`$, and Single-Direction Cone-Width Rotor Separation).** *Consider smooth $`x`$-periodic transversely homogeneous histories on $`S^1_\ell`$ (all integrals per unit transverse area).*

1. **Exact pure-root energy-flux coordinate, global return, and rotor deficit.** *At $`\alpha = 0`$, with $`\rho = 1 + e = (1 + \lvert v\rvert^2)/r`$, $`P = -u \cdot v / r`$, and $`v^\pm = (P \pm 1)/\rho`$, the exact conservation differential $`d\sigma = \rho\,dx - P\,dt`$ ($`x_\sigma = 1/\rho`$, $`x_t\rvert_\sigma = P/\rho`$, period $`S_0 = \ell(1 + \bar{e})`$) transforms the full PDE into*

```math
x_{tt} = x_{\sigma\sigma}, \qquad N_{tt} - N_{\sigma\sigma} + (\lvert N_t\rvert^2 - \lvert N_\sigma\rvert^2) N = 0, \qquad
c_\pm^2 + \lvert n_\pm\rvert^2 = 1,
```

*where $`c_\pm = x_\sigma \pm x_t`$ and $`n_\pm = N_\sigma \pm N_t`$. Over each full period $`S_0`$, characteristics advance by exact net displacements $`(U \pm C) S_0`$ ($`C = 1/(1 + \bar{e})`$, $`U = \bar{P}/(1 + \bar{e})`$), so long-range bidirectional transmission holds if and only if $`\lvert\bar{P}\rvert < 1`$, regardless of transient local regions with $`\lvert P\rvert > 1`$. At $`U = 0`$, every slice obeys the exact saturation-deficit identity and spacetime pressure-anisotropy identity*

```math
1 - C^2 - C^2 \lvert\bar{J}\rvert^2 = \mathrm{Var}_\sigma x_\sigma + \langle x_t^2 + \lvert N_\sigma\rvert^2\rangle + \mathrm{Var}_\sigma(N \times N_t), \qquad
\overline{p_x - p_\perp} = \frac{(\mathrm{Var}_* c_+ + \mathrm{Var}_* c_-)/2 + 2\langle\lvert N_\sigma\rvert^2\rangle_*}{2 C}.
```

*For any $`\alpha \ge 0`$, the conserved coordinate $`d\sigma_0 = (e + F_\alpha(1))\,dx - P\,dt`$ obeys $`(e + F_\alpha(1)) v_1^\pm - P = [\pm(1 + 2\alpha r) - \alpha r^2 v_1^\pm]/d`$; whenever $`r \le 2`$ and $`\bar{P} = 0`$ on a smooth interval, both characteristics travel at least $`t / [d(\bar{e} + F_\alpha(1))] - 2\ell`$ in opposite directions over time $`t > 0`$ (sufficient condition; does not establish global existence).*
2. **Explicit iso-budget ambiguity and exact lifted axial latitude dispersion.** *On the great circle $`N = (\cos\phi, \sin\phi, 0)`$ at $`\alpha = 0`$, setting $`(x, \phi) = \frac{1}{2}[\int^\xi (\cos A, \sin A) + \int^\zeta (\cos B, \sin B)]`$ ($`\xi = \sigma + t`$, $`\zeta = \sigma - t`$) with $`A = \pi/3 + \arcsin w(\xi)`$, $`B = -\pi/3 + \arcsin w(\zeta)`$, $`\langle w\rangle = 0`$, produces globally smooth solutions with $`0 < r < 1`$, $`(C, S) = (\frac{1}{2}, \frac{\sqrt{3}}{2}) R`$ ($`R = \langle\sqrt{1 - w^2}\rangle`$), and exact budgets $`\ell = 2\pi C`$, $`\bar{P} = 0`$, $`\bar{e} = 1/C - 1`$, $`\bar{J}_3 = S/C`$, $`\overline{p_x} = 1 - C`$, $`\overline{p_\perp} = 1 - (1 + C^2 - S^2)/(2C)`$. Linear latitude perturbations $`Y`$ obey $`Y_{TT} - Y_{XX} + Y = 0`$ exactly in coordinates $`U'(\xi) = \sin A`$, $`V'(\zeta) = -\sin B`$, $`T = (U - V)/2 = \phi`$, $`X = (U + V)/2`$, conserving a positive $`H^1 \times L^2`$ energy and yielding the exact continuously lifted axial dispersion $`\omega_Y^2 = S^2 + C^2 k^2`$ ($`C^2 + S^2 = R^2 < 1`$, distinguishing both profiles from any homogeneous resting rotor which satisfies $`a^2 + (1 - a^2) = 1`$). Comparing `skew` ($`w(\xi) = 0.4\cos\xi + 0.16\cos 2\xi`$) against `round` ($`w_0(\xi) = r_0\cos\xi`$ matched to the same $`R`$, unique $`0 < r_0 < 1/2`$) gives identical macroscopic budgets and identical lifted axial dispersion, yet `skew` has open one-way regions ($`v^+ < 0`$ where $`w > 0.5`$) while `round` is strictly bidirectional everywhere.*
3. **Genuine nonlinearity and finite-time $`C^2`$ blow-up on $`0 < \alpha \le 1/250`$.** *In the equatorial invariant subspace ($`0 < m = \sqrt{u^2 - v^2} < 1`$, $`u > 0`$, $`u = m\cosh\theta`$, $`v = -m\sinh\theta`$, $`K = r^2(1 + 2\alpha r)`$, $`c^2 = K/(K + m^2)`$), the Riemann invariants $`R_\pm = \theta \pm \int_{1/2}^m db/(b c(b))`$ travel at $`\lambda_\pm = \tanh(\theta \pm \mathrm{artanh}\,c)`$ with exact genuine-nonlinearity derivative*

```math
\partial_{R_\pm} \lambda_\pm = -\frac{1 - \lambda_\pm^2}{2}\frac{3\alpha r m^2}{K + m^2}.
```

*This vanishes identically at $`\alpha = 0`$ and is strictly negative for all $`\alpha > 0`$. Whenever the full initial Riemann rectangle $`[R_+^{\min}, R_+^{\max}] \times [R_-^{\min}, R_-^{\max}]`$ stays inside a compact chart subset with $`0 < b_- \le -e^{-H_i}\partial_{R_i}\lambda_i \le b_+`$ and $`M = \max_{i,x} Y_i(0) > 0`$ ($`Y_i = e^{H_i}\partial_x R_i`$), Riccati evolution $`dY_i/dt = -e^{-H_i}(\partial_{R_i}\lambda_i) Y_i^2`$ forces classical $`C^2`$ blow-up (divergence of $`\partial_x u`$ or $`\partial_x v`$ while $`D`$ stays uniformly positive) at*

```math
\frac{1}{M b_+} \le t_* \le \frac{1}{M b_-}.
```

*For the physical $`t = 0`$ profiles of both `skew` and `round` (with exact zero-momentum speed adjustment $`u \mapsto u + \delta v`$, $`\lvert\delta\rvert \le \alpha/8`$), explicit rational bounds certify compactness of the full invariant rectangle ($`r > \tanh(0.034)`$) for every $`0 < \alpha \le 1/250`$ (specifically including $`\alpha = 0.003095`$), while `round` retains strictly bidirectional cones ($`\lambda_- < 0 < \lambda_+`$) with rapidity margin $`> 0.03`$ throughout the rectangle: global bidirectionality does not prevent $`O(\alpha^{-1})`$ steepening.*
4. **Single-direction cone-width separation from any effective homogeneous rotor.** *Fix any single unit spatial direction $`n`$ prior to measurement and let $`b_n = (v_1^+(n) - v_1^-(n))/2`$ be the signed half-width of the first acoustic cone. For any inhomogeneous distribution ($`\mathcal{E} > E_\alpha(q)`$) averaged with a common positive weight in one frame and matched in mean energy $`\mathcal{E}`$ and mean vector-charge norm $`q`$ to a resting homogeneous rotor at any finite $`\beta \ge 0`$,*

```math
\overline{b_n} \ge s_\alpha(\mathcal{E}) > s_\beta(\mathcal{E}) = b_{n,\mathrm{rotor}} \quad (0 \le \alpha \le 1), \qquad
\sqrt{\overline{b_n^2}} \ge s_\alpha(\mathcal{E}) > s_\beta(\mathcal{E}) \quad (\forall\,\alpha \ge 0),
```

*where $`s_\alpha(E) = \sqrt{1 - a^2}`$ is the homogeneous rotor speed-factor curve at energy $`E`$. This separation requires neither mean stress nor spatial flux, works even when $`V = 0`$ on the slice (breaking the silent slices of Paper LXIX), and applies strictly to local short-probe arithmetic/RMS averages rather than inverse long-path travel times.*

*Proof sketch.* Part 1 is proved by substituting $`d\sigma = \rho\,dx - P\,dt`$ into the momentum and $`S^2`$ Euler–Lagrange equations and expanding $`c_+ c_-`$ over the two-period torus. Part 2 evaluates $`r = \cos((A - B)/2)/\cos((A + B)/2)`$ and uses the exact characteristic coordinate change $`(T, X)`$ to reduce the latitude equation to $`Y_{TT} - Y_{XX} + Y = 0`$. Part 3 uses $`dK/d(r^2) = 1 + 3\alpha r`$, John–Lax Riccati integration along characteristics, and the explicit $`0 \le I_\alpha(m) - I_0(m) \le \alpha`$ and $`\lvert\delta\rvert \le \alpha/8`$ bounds on $`[0, 1/250]`$. Part 4 uses $`b_n = h\sqrt{n^t(I_3 + V^t V)^{-1}n} \ge h/\sqrt\lambda`$ ($`h = \sqrt{D/A}`$, $`\lambda = \lambda_{\max}(I_2 + V V^t)`$), proves pointwise $`e \ge e_0(b_n)`$ with $`d e_0''(s) = 2/s^3 - 2\alpha > 0`$ on $`0 \le \alpha \le 1`$ (and convexity of $`x \mapsto e_0(\sqrt{x})`$ for all $`\alpha \ge 0`$), and combines $`\mathcal{E} > E_\alpha(q)`$ with $`\partial_\beta E_\beta(q) = (1 - s)^2/(1 + 2\beta)^2 > 0`$ and $`\partial_\beta e_\beta(s) < 0`$. $`\square`$

---

### 2.2 Tier II · Primary-JSON Verified Numerical Certificates (Tables 1–4)

**Table 1.** Exact pure-root axial histories (`packet_258/raw/waves.json`, $`\alpha = 0`$, $`\theta = \pi/3`$; grid extrema on $`n \times n`$ periodic nodes, not continuum uniform-error bounds; $`J = x_\sigma`$).

| Case | Nodes $`n`$ | $`r_0`$ (`round`) | $`\min J`$ | $`\min D`$ | $`\max D`$ | $`\min v^+`$ | $`\max v^-`$ | Right Shift | Left Shift |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `flat` | 64 | 0 | 0.5 | 0.25 | 0.25 | 0.5 | -0.5 | 3.141592654 | -3.141592654 |
| `flat` | 128 | 0 | 0.5 | 0.25 | 0.25 | 0.5 | -0.5 | 3.141592654 | -3.141592654 |
| `skew` | 64 | 0 | 0.0808736225 | 0.006854050736 | 0.6920390372 | -0.07072792258 | -0.2324751676 | 2.988659307 | -2.988659307 |
| `skew` | 128 | 0 | 0.0808736225 | 0.006854050736 | 0.6920390372 | -0.07072792258 | -0.2324751676 | 2.988659307 | -2.988659307 |
| `round` | 64 | 0.4330704679 | 0.07563000651 | 0.005719897885 | 0.6818301323 | 0.07563000651 | -0.07563000651 | 2.988659307 | -2.988659307 |
| `round` | 128 | 0.4330704679 | 0.07563000651 | 0.005719897885 | 0.6818301323 | 0.07563000651 | -0.07563000651 | 2.988659307 | -2.988659307 |

**Table 2.** Iso-budget physical averages and rotor-saturation deficit for the pure-root axial histories (`packet_258/raw/waves.json`; `skew` and `round` agree to FP64 machine precision on every budget and lifted-dispersion parameter while diverging on $`\min v^+`$ in Table 1).

| Case | Nodes $`n`$ | $`\bar{e}`$ | $`\bar{P}`$ | $`q`$ | $`\bar{j}`$ | $`\overline{p_x}`$ | $`\overline{p_\perp}`$ | $`C`$ | $`S`$ | $`1 - C^2 - S^2`$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `flat` | 64 | 1 | 0 | 1.732050808 | 0 | 0.5 | 0.5 | 0.5 | 0.8660254038 | -4.440892099e-16 |
| `flat` | 128 | 1 | 0 | 1.732050808 | 0 | 0.5 | 0.5 | 0.5 | 0.8660254038 | -4.440892099e-16 |
| `skew` | 64 | 1.102342442 | 9.482155252e-17 | 1.732050808 | 1.021155181e-16 | 0.524340098 | 0.4244886808 | 0.475659902 | 0.8238671173 | 0.09499063061 |
| `skew` | 128 | 1.102342442 | 3.646982789e-17 | 1.732050808 | 4.376379347e-17 | 0.524340098 | 0.4244886808 | 0.475659902 | 0.8238671173 | 0.09499063061 |
| `round` | 64 | 1.102342442 | 7.293965578e-18 | 1.732050808 | 2.917586231e-17 | 0.524340098 | 0.4244886808 | 0.475659902 | 0.8238671173 | 0.09499063061 |
| `round` | 128 | 1.102342442 | 2.188189673e-17 | 1.732050808 | 4.376379347e-17 | 0.524340098 | 0.4244886808 | 0.475659902 | 0.8238671173 | 0.09499063061 |

**Table 3.** Principal-symbol factorization residuals across all 108 jets (`packet_258/raw/jets.json`, 36 per $`\alpha`$; outward-rounded max residual caps $`\le 9.738 \times 10^{-17}`$, $`\le 1.979 \times 10^{-16}`$, $`\le 9.049 \times 10^{-16}`$) and Richardson-extrapolated genuine-nonlinearity slopes $`\partial_{R_\pm}\lambda_\pm`$ across all 54 evaluations (`packet_258/raw/slopes.json`, 18 per $`\alpha`$, $`m \in \{0.3, 0.7, 0.95\}`$, $`\theta \in \{-0.8, 0, 0.8\}`$).

| $`\alpha`$ | Jets | $`\min D`$ | $`\max D`$ | Max Symbol Residual | $`\min \partial_{R_\pm}\lambda_\pm`$ | $`\max \partial_{R_\pm}\lambda_\pm`$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 36 | 0.0396 | 50 | 9.73730007e-17 | -2.498001805e-12 | 7.031412489e-12 |
| 0.003095 | 36 | 0.0396 | 50 | 1.978206178e-16 | -0.001605688921 | -7.434579804e-06 |
| 1 | 36 | 0.0396 | 50 | 9.04828279e-16 | -0.3428720774 | -0.0003167430731 |

**Table 4.** Single-direction first-cone half-width separation on all 12 rotor-matched slices with $`V = 0`$ (`packet_258/raw/width.json`, Gauss–Legendre $`n \in \{96, 192\}`$; $`\Delta = \overline{b_n} - b_{n,\mathrm{rotor}} > 0`$ strictly on every slice).

| $`\alpha`$ | $`\beta - \alpha`$ | Nodes $`n`$ | $`b_{n,\mathrm{rotor}}`$ | Mean $`\overline{b_n}`$ | RMS $`\sqrt{\overline{b_n^2}}`$ | Gap $`\Delta`$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.0001 | 96 | 0.199971844 | 0.2000358357 | 0.2000537683 | 6.39917067e-05 |
| 0 | 0.0001 | 192 | 0.199971844 | 0.2000358357 | 0.2000537683 | 6.39917067e-05 |
| 0 | 1e-05 | 96 | 0.199997184 | 0.200003584 | 0.2000053761 | 6.399917057e-06 |
| 0 | 1e-05 | 192 | 0.199997184 | 0.200003584 | 0.2000053761 | 6.399917057e-06 |
| 0 | 1e-06 | 96 | 0.1999997184 | 0.2000003584 | 0.2000005376 | 6.399991707e-07 |
| 0 | 1e-06 | 192 | 0.1999997184 | 0.2000003584 | 0.2000005376 | 6.399991705e-07 |
| 0.003095 | 0.0001 | 96 | 0.1999720186 | 0.200035516 | 0.2000532898 | 6.349746519e-05 |
| 0.003095 | 0.0001 | 192 | 0.1999720186 | 0.200035516 | 0.2000532898 | 6.349746519e-05 |
| 0.003095 | 1e-05 | 96 | 0.1999972015 | 0.200003552 | 0.2000053283 | 6.350484801e-06 |
| 0.003095 | 1e-05 | 192 | 0.1999972015 | 0.200003552 | 0.2000053283 | 6.350484801e-06 |
| 0.003095 | 1e-06 | 96 | 0.1999997201 | 0.2000003552 | 0.2000005328 | 6.35055864e-07 |
| 0.003095 | 1e-06 | 192 | 0.1999997201 | 0.2000003552 | 0.2000005328 | 6.35055864e-07 |

---

<a id="p259"></a>
## 3. Closed-Fibre Assembly, Stationary Transverse-Current Collinearity, Elastic Visibility Ranks, and Short-Time Contrast Loss (Package 259)

### 3.1 Tier I · Exact Continuum Theorems

**Theorem 3.1 (Fibre Assembly Obstruction on $`T^3`$, Synchronous Critical-Level Area Transport, Stationary Transverse-Current Collinearity, and Static Elastic Visibility-Rank Coupling).** *Let $`\Omega(Y, Z) = N \cdot (Y \times Z)`$, $`F = N^*\Omega`$, $`B_i = F_{jk}`$ cyclically, and $`E_i = F_{ti}`$.*

1. **Regular fibre assembly and non-existence of regular submersions $`T^3 \to S^2`$.** *In any smooth regular tube $`X(y^1, y^2, s)`$ ($`s`$ periodic, $`\Omega = \rho(y)\,dy^1 \wedge dy^2`$), consistency with a single $`S^2`$-valued map forces $`B(X) = \rho(y) X_s / \det(X_{y^1}, X_{y^2}, X_s)`$ identically; under any tangent variation $`V`$ with $`\kappa_i = \Omega(V, N_i)`$ ($`\delta F = d\kappa`$), displacement $`v`$ of fibres with closed lifts in $`\mathbb{R}^3`$ produces oriented vector-area variation*

```math
\int \kappa\,d^3x = \delta \int_{S^2} \sum_{\gamma_y} \frac{1}{2}\oint_{\gamma_y} X \times dX\,d\Omega(y),
```

*which vanishes under rigid translations of closed loops and gives $`\widehat{B}(k) = i k \times \mathcal{M} + O(\lvert k\rvert^2)`$ for compact patterns. No everywhere-regular submersion $`T^3 \to S^2`$ exists (even allowing multiple circle components per fibre): horizontal path lifting over the simply connected base $`S^2`$ reduces connected $`T^3`$ to a single circle fibre and forces $`\pi_1(T^3) = \mathbb{Z}^3`$ to be generated by the cyclic fibre image, a contradiction.*
2. **Mixed spacetime periods, liftability obstruction, synchronous saddle counterexample, and energy-period bound.** *On $`S^1_t \times T^3`$ with mixed integer periods $`m_i = \frac{1}{4\pi}\int_{S^1_t \times S^1_i} F`$ ($`\overline{E}_i = 4\pi m_i / (T_{\mathrm{per}} L_i)`$), every regular value of the 4D map $`N`$ has closed oriented preimage surface $`W`$ obeying $`\int_W dx_j \wedge dx_k = L_j L_k m_i`$. If for at least one regular value of $`N`$ every connected component of every time slice $`W_t`$ admits a neighbourhood lifting to $`\mathbb{R}^3`$, then $`m_1 = m_2 = m_3 = 0`$ (in particular, if $`t\rvert_W`$ is Morse with separated critical values, contractibility of regular fibres suffices). Dropping separated critical values allows non-zero area transport: the smooth $`D > 0`$ kinematic map $`N = m(t/T - H(x, y), z)`$ ($`H = \cos x + b\cos y`$, $`T = 20`$, smooth bump $`f' = c\exp(-1/\sin^2 s)`$ on $`(0, \pi)`$ with meridian return on $`(\pi, 2\pi)`$) achieves $`m_z = \pm 1`$ at $`b = 1`$ despite every regular spatial fibre being contractible, paid across the synchronous saddle diagonals $`y = \pi \pm x`$ (whereas $`0 < b < 1`$ opens opposing winding pairs on $`\lvert H\rvert < 1 - b`$). Pointwise, $`e \ge \lvert E\rvert`$ holds for every admissible jet ($`\alpha \ge 0`$), forcing the universal periodic bound*

```math
W T_{\mathrm{per}} \ge 4\pi\,\mathrm{Vol}\sqrt{\sum_{i=1}^3 \frac{m_i^2}{L_i^2}}
```

*for any smooth free periodic solution (with time-averaged work on the left for kinematic histories).*
3. **Stationary transverse-current collinearity and non-stationary release.** *For any smooth stationary static transverse map $`m : T^2 \to S^2`$ ($`V = (m_x, m_y)`$, $`H = I_2 + V^t V`$, $`D = r^2 = \det H`$, $`K = f\,\mathrm{adj}\,H`$, $`g = f r`$, $`\tau = (1 + \alpha + \alpha D)/d`$, $`C_i = m \times m_i`$, $`J_i = -m \times \mathcal{L}_{m_i} = (K C)_i`$), the divergence-free conditions $`\partial_i J_i = 0`$ and $`\partial_i \Sigma_{ij} = 0`$ ($`\Sigma = \tau I_2 - K`$) imply the exact torus identities*

```math
\bar{J}_x \times \bar{J}_y = \langle g^2 m F_{xy}\rangle, \qquad
\det\bar{K} - \bar{g}^2 = \mathrm{Var}\,g - \mathrm{Cov}(\tau, \mathrm{tr}\,K) + \mathrm{Var}\,\tau,
```

*with $`\langle m F_{xy}\rangle = 0`$ unconditionally. At $`\alpha = 0`$ ($`g = \tau = 1`$), $`K`$ is pointwise constant ($`H = r K^{-1}`$) and $`\bar{C}_x \times \bar{C}_y = 0`$ unconditionally; at $`\alpha > 0`$, $`\lvert\bar{J}_x \times \bar{J}_y\rvert \le \frac{1}{2}\mathrm{osc}(g^2)\langle\lvert F_{xy}\rvert\rangle`$ and, on families with uniformly bounded $`\lvert V\rvert`$, $`\|K - \bar{K}\|_{L^2_{\mathrm{av}}} = O(\alpha)`$ and $`\lvert\bar{C}_x \times \bar{C}_y\rvert = O(\alpha)`$. Dropping stationarity removes this constraint: the smooth degree-0 map $`m = R_1(x) R_3(y) R_2(\pi/4 + \delta\cos x) e_3`$ ($`0 < \delta < \pi/4`$) has orthogonal non-zero rows $`\bar{C}_x \parallel e_1`$ and $`\bar{C}_y \parallel e_3`$ (cannot be stationary at $`\alpha = 0`$).*
4. **Static elastic visibility-rank coupling.** *On any smooth static periodic stationary background ($`L(\delta n) = L_0 + \delta L_1 + \delta^2 L_2 \ge 0`$, kinetic Hessian $`M = f\,\mathrm{adj}(I_2 + V V^t)`$, kernel $`Z = \ker L_0`$ with $`L^2`$-projector $`P`$), Schur reduction yields the finite-dimensional acoustic problem $`K(n) Y = c^2 P M P Y`$ with $`K(n) = P(L_2 - L_1 L_0^+ L_1) P`$ and exact speed deficit (for $`\langle Y^* M Y\rangle = 1`$, $`b_i = \langle\Omega(Y, V_i)\rangle`$)*

```math
1 - c^2 \ge \langle f\lvert\Omega(Y, V n)\rvert^2\rangle + \langle L_1 Y, L_0^+ L_1 Y\rangle \ge \frac{\lvert n \cdot b\rvert^2}{\langle 1/f\rangle}.
```

*Whenever regular fibres have closed lifts, translations and target rotations produce $`b = 0`$. Achieving transverse projection $`P_{n^\perp} b`$ of rank $`2`$ for every unit direction $`n`$ requires $`\mathrm{rank}(Z \to \mathbb{R}^3) = 3`$ (at least three extra visible zero modes beyond translations and target rotations); if $`K(n)`$ is strictly positive on $`Z`$, every direction $`n`$ then necessarily carries an eigenwave with non-zero longitudinal $`n \cdot b \neq 0`$ ($`\overline{\delta E} \neq 0`$).*

*Proof sketch.* Part 1 uses exact pullback of $`\Omega`$ and homotopy lifting of $`T^3 \to S^2`$. Part 2 decomposes compact slices $`W_t`$ into clopen liftable covers, applies Stokes on short regular-endpoint $`t`$-slabs, and pairs $`(1 + 2\alpha) e = \sqrt{A}/h - 1 + \alpha[A(2 - h^2) - 1]`$ with $`\lvert E\rvert^2 \le (A - 1)(1 - h^2)`$. Part 3 uses Fourier representation of divergence-free $`T^2`$ fields ($`\langle\det(A, B)\rangle = \det(\bar{A}, \bar{B})`$) and polarization of $`\det\bar{K} - \bar{g}^2`$. Part 4 follows from $`Y^t(M - L_2)Y = f[\Omega(Y, Vn)^2 + (Y^t\mathrm{adj}\,G\,Vn)^2/(D(1 + 2\alpha\sqrt{D}))]`$ and finite-dimensional spectral decomposition on $`Z`$. $`\square`$

---

**Theorem 3.2 (Exact Null-Travelling Band Wave, Sharp Fibre-Closure Boundary, All-Harmonic Rank-One Weighted Visibility, Continuum Odd-Index Instability, and Short-Time Contrast Loss).**

1. **Exact null-travelling band family and sharp fibre-closure boundary.** *Let $`m(x, y) = (\cos u(x)\cos py, \cos u(x)\sin py, \sin u(x))`$ ($`p > 0`$, $`0 < U < \pi/2`$) solve the static band first integral $`\sqrt{P(u)/(1 + u'^2)} + \alpha P(u)(1 - u'^2) = \sqrt{P(U)} + \alpha P(U)`$ ($`P(u) = 1 + p^2\cos^2 u`$). For any smooth path $`R(\xi) \in SO(3)`$ ($`\xi = t - z`$), $`N = R(\xi) m(x, y)`$ is an exact free solution of the full $`(3+1)`$D PDE with $`e = F_\alpha(D) - F_\alpha(1) + P_z`$ and $`P_z = \Pi \cdot W \ge 0`$. All non-empty regular spatial fibre components of $`N`$ admit closed lifts in $`\mathbb{R}^3`$ if and only if the axis curve $`n(\xi) = R(\xi) e_3`$ satisfies*

```math
\mathrm{diam}\{n(\xi)\} \le 2\sin U \qquad \text{and} \qquad \max_\xi \lvert b \cdot n(\xi)\rvert \ge \sin U \quad (\forall\, b \in S^2),
```

*which forces exact equality $`\mathrm{diam}\{n(\xi)\} = 2\sin U`$ with zero open margin (by oddness of $`M(b) = \max_\xi b \cdot n + \min_\xi b \cdot n`$). In the family $`R = R_3(r) R_2(\theta)`$ ($`r = \pi(1 - \cos\xi)`$, $`0 < U < \pi/4`$, $`0 < \theta < \pi/2`$) on one fixed torus and $`\alpha`$, regular closure holds strictly at $`\theta = U`$ (with the equator consisting of critical tangencies), whereas $`\theta < U`$ creates $`z`$-winding and $`\theta > U`$ creates $`x`$-winding.*
2. **All-harmonic small-frequency visibility collapse and weighted $`N`$-signal.** *For any smooth scalar target weight $`g(N)`$, $`\overline{\delta E^g} = -i\omega b^g - i k b_t^g`$ and $`\overline{\delta B^g} = i k \times b^g`$ ($`b_\mu^g = \overline{g(N)\Omega(Y, N_\mu)}`$). On the background $`N = R(\xi) m`$ in moving coordinates ($`\lambda = -i(\omega - k_z)`$), any smooth test $`\psi(x, y, \xi)`$ orthogonal to $`\ker L_s`$ at every $`\xi`$ obeys the uniform all-harmonic estimate*

```math
\lvert\langle\psi, Y\rangle\rvert \le C_\psi(\lvert k\rvert + \lvert\omega\rvert)\|Y\|_2
```

*without truncating high $`\xi`$-harmonics. Whenever $`\ker L_s = \mathrm{span}(\text{3 target rotations}, m_x)`$, the unweighted mean area signal vanishes to $`O(\lvert k\rvert^2)`$, and for every fixed smooth weight $`g(N)`$ the $`x`$-component vanishes to $`b_x^g = O(\lvert k\rvert)`$, collapsing the first-order transverse visibility along $`k \parallel z`$ (and for $`k`$ in the $`(y, z)`$-plane) to at most one spatial line ($`y`$-direction). With target weight $`N`$, this one line is achieved explicitly on exact travelling waves via*

```math
\langle N F_{ty}\rangle = \frac{p}{2}\langle\cos^2 u\rangle n', \qquad \langle N F_{tx}\rangle = 0, \qquad
\langle J^y\rangle = -p\langle f(1 + u'^2)\cos^2 u\rangle n, \qquad \langle J^x\rangle = 0.
```
3. **Continuum kernel and odd-index instability on $`p = 1/2`$, $`0 < U \le 1/4`$, $`0 \le \alpha \le 1/250`$.** *Setting $`q = 2\pi / L_x`$, $`H_0 = 1 + p^2`$, and $`q_* = p / \sqrt{H_0}`$, for fixed $`p, \alpha`$ and sufficiently small $`U > 0`$, the condition $`1 - p^2 + 2\alpha\sqrt{1 + p^2} \neq 0`$ yields $`q^2 = q_*^2 - \frac{8 C_4}{2 F'_\alpha(H_0)\, H_0} U^2 + O(U^4)`$ ($`C_4 = \frac{p^2}{16 H_0 (1 + 2\alpha)}[(1 - p^2)/\sqrt{H_0} + 2\alpha]`$), a 4-dimensional kernel $`\ker L_s`$, and a single negative eigenvalue in the antipode-breaking sector. Without any unspecified smallness hypothesis, explicit continuum bounds on the entire rectangle $`p = 1/2`$, $`0 < U \le 1/4`$, $`0 \le \alpha \le 1/250`$ prove strict period monotonicity $`L_x'(U) > 0`$ and quadratic coercivity $`1.08 v_x^2 + 0.995 v_y^2 - 0.38 v^2`$ on all non-zero $`y`$-harmonics (leaving exactly the 4 symmetry zero modes and odd negative index $`1`$ in the antipode-breaking sector), certifying a smooth exponentially growing linear eigenmode for all parameters in the rectangle.*
4. **Short-time decay of charge-selected contrast on a toroidal tube.** *Consider a smooth toroidal tube of major radius $`R = 2`$ ($`\rho = R + s\cos\theta`$, $`z = s\sin\theta`$, $`0 < s < 1`$) with initial profile $`f(s) = \pi[1 - \tanh(s/(1 - s^2))]`$, longitude $`\theta`$, constant exterior, and small initial azimuthal rotation velocity $`N_t = h\sin\varphi\, e_3 \times N`$ ($`h \neq 0`$). From the unmodified action at $`h = 0`$, the spin current $`\mathbf{J}_3 = -\mu\nabla\theta`$ ($`\mu = 2 F'_\alpha(D_0)(1 + f'^2)\sin^2 f > 0`$) has non-vanishing divergence*

```math
\left.q_t\right\rvert_{h=t=0} = \mathrm{div}(\mu\nabla\theta) = -\mu\frac{\sin\theta}{s\rho}.
```

*Along free local hyperbolic evolution in the scaling limit $`t = \lvert h\rvert\tau`$ ($`h \to 0`$, fixed $`\tau \ge 0`$), the normalized contrast between $`q > 0`$-selected fluxes through the identically oriented disks $`\varphi = \pm\pi/2`$ converges to the $`\alpha`$-independent strictly decreasing function $`\mathrm{sgn}(h) A(\tau)`$,*

```math
A(\tau) = \frac{1}{4\pi}\int_0^1 \int_0^{2\pi} (-f'\sin f)\,\mathbf{1}\{\tau\lvert\sin\theta\rvert < s(R + s\cos\theta)\}\,d\theta\,ds,
```

*with exact asymptotics $`A(\tau) = 1 - \frac{\pi^2\tau^2}{8 R^2} + O(\tau^3)`$ ($`\tau \downarrow 0`$) and $`A(\tau) \sim \frac{R}{\pi\tau}\int_0^1 s(-f'\sin f)\,ds`$ ($`\tau \to \infty`$). Hence the survival time above any fixed threshold in $`(0, 1)`$ scales linearly as $`\lvert h\rvert A^{-1}(\text{level}) \to 0`$ while total unsigned tube flux stays near $`4\pi`$ and total charge remains identically zero.*

*Proof sketch.* Part 1 tracks interval endpoints of $`\lvert n(\xi)\cdot b\rvert \le \sin U`$ between turning points $`u = \pm U`$. Part 2 inverts $`L_s`$ on $`(\ker L_s)^\perp`$ and integrates by parts across all $`\xi`$-harmonics. Part 3 combines explicit bounds on $`H, z, b`$ ($`1.234 \le H \le 1.25`$) for $`L_x'(U) > 0`$ with the quadratic minorization (giving $`1.08 q^2 + 0.995 p^2 > 0.38`$) and odd-index determinant continuation in $`\lambda > 0`$. Part 4 uses $`q(\lvert h\rvert\tau)/\lvert h\rvert \to \mu[\mathrm{sgn}(h)\sin\varphi - \tau\sin\theta/(s\rho)]`$ and dominated convergence across the zero-measure cutoff boundary. $`\square`$

---

### 3.2 Tier II · Primary-JSON Verified Numerical Certificates (Tables 5–9)

**Table 5.** Stationary band invariants ($`p = 1/2`$, $`U = 1/4`$; `packet_259/raw/band.json`, $`J`$ sign as in $`J = K C`$; outward-rounded max first-integral error $`\le 2.221 \times 10^{-16}`$ at $`\alpha = 0`$, $`\le 3.388 \times 10^{-16}`$ at $`\alpha = 0.003095`$).

| $`\alpha`$ | Nodes $`n`$ | $`L_x`$ | $`\min D`$ | $`C_4`$ | Rest Energy | $`\bar{C}_{y3}`$ | $`\bar{J}_{y3}`$ | First-Integral Max Err |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 64 | 14.18472341 | 1.23469782 | 0.008385254916 | 0.1180008308 | 0.4845770118 | 0.436096365 | 2.220446049e-16 |
| 0 | 128 | 14.18472341 | 1.23469782 | 0.008385254916 | 0.1180008308 | 0.4845770118 | 0.436096365 | 2.220446049e-16 |
| 0.003095 | 64 | 14.185024 | 1.23469782 | 0.008410568497 | 0.1180435891 | 0.4845771757 | 0.4364132933 | 1.166601538e-16 |
| 0.003095 | 128 | 14.185024 | 1.23469782 | 0.008410568497 | 0.1180435891 | 0.4845771757 | 0.4364132933 | 3.387047587e-16 |

**Table 6.** Exact null-travelling band waves (`packet_259/raw/band.json`; $`Q_{\max} = \max_a \lvert\bar{Q}_a\rvert \le 3.607 \times 10^{-16}`$, ordinary $`\langle F_{ty}\rangle`$ RMS $`\le 1.250 \times 10^{-16}`$; $`S`$ is the $`e_2`$-projection of the $`-i k_z`$ modulation coefficient for $`b = e_3\cos r`$).

| $`\alpha`$ | Nodes $`n`$ | Mode | $`P_z`$ | $`e`$ | $`Q_{\max}`$ | Weighted RMS | $`S`$ | Ordinary RMS |
|---:|---:|---|---:|---:|---:|---:|---:|---:|
| 0 | 64 | `sweep` | 14.77955998 | 14.89756081 | 3.027092466e-16 | 1.143316664 | -5.082197684e-18 | 1.249688961e-16 |
| 0 | 64 | `low` | 4.280877695 | 4.398878526 | 2.203098814e-16 | 0.06710364864 | 0.0184306078 | 1.605587412e-18 |
| 0 | 64 | `match` | 4.212658732 | 4.330659562 | 1.630640067e-16 | 0.1331601673 | 0.03657361212 | 3.186120169e-18 |
| 0 | 64 | `high` | 4.103683239 | 4.22168407 | 1.788933585e-17 | 0.1971387661 | 0.05414589746 | 4.716934587e-18 |
| 0 | 128 | `sweep` | 14.77955998 | 14.89756081 | 2.753873518e-16 | 1.143316664 | 1.039987053e-17 | 1.238689545e-16 |
| 0 | 128 | `low` | 4.280877695 | 4.398878526 | 1.938553484e-16 | 0.06710364864 | 0.0184306078 | 1.879515224e-18 |
| 0 | 128 | `match` | 4.212658732 | 4.330659562 | 1.823628054e-16 | 0.1331601673 | 0.03657361212 | 3.729701242e-18 |
| 0 | 128 | `high` | 4.103683239 | 4.22168407 | 2.023121254e-16 | 0.1971387661 | 0.05414589746 | 5.52168652e-18 |
| 0.003095 | 64 | `sweep` | 14.79028323 | 14.90832681 | 2.628106066e-16 | 1.143317051 | -6.112189747e-18 | 1.249688784e-16 |
| 0.003095 | 64 | `low` | 4.283988715 | 4.402032304 | 1.98625838e-16 | 0.06710367134 | 0.01843061403 | 1.605580912e-18 |
| 0.003095 | 64 | `match` | 4.215719996 | 4.333763585 | 1.960237528e-16 | 0.1331602123 | 0.03657362449 | 3.18610727e-18 |
| 0.003095 | 64 | `high` | 4.106665021 | 4.224708611 | 1.405126016e-16 | 0.1971388328 | 0.05414591578 | 4.71691549e-18 |
| 0.003095 | 128 | `sweep` | 14.79028323 | 14.90832681 | 3.606056426e-16 | 1.143317051 | 1.614275391e-17 | 1.238688937e-16 |
| 0.003095 | 128 | `low` | 4.283988715 | 4.402032304 | 1.695692198e-16 | 0.06710367134 | 0.01843061403 | 1.879518747e-18 |
| 0.003095 | 128 | `match` | 4.215719996 | 4.333763585 | 1.161451577e-17 | 0.1331602123 | 0.03657362449 | 3.729708233e-18 |
| 0.003095 | 128 | `high` | 4.106665021 | 4.224708611 | 2.519685849e-16 | 0.1971388328 | 0.05414591578 | 5.521696869e-18 |

**Table 7.** Spatial fibre-lift classification across tilt regimes (`packet_259/raw/geometry.json`, $`U = 1/4`$; `sweep` tests $`b = e_3`$, `low`/`match`/`high` test $`\theta = U/2, U, 3U/2`$ with $`b = e_2`$, `tilted` tests $`\theta = U`$ with regular $`b = (0, \cos(U/4), \sin(U/4))`$; tangencies at `match` invalidate regular winding counts, denoted `—`).

| Mode | Nodes $`n`$ | $`\min(n \cdot b)`$ | $`\max(n \cdot b)`$ | Crossings | Tangencies | $`x`$-Winding Count | $`z`$-Winding Count |
|---|---:|---:|---:|---:|---:|---:|---:|
| `sweep` | 64 | -1 | 1 | 16 | 0 | 8 | 0 |
| `low` | 64 | -0.1246747334 | 0.1246747334 | 0 | 0 | 0 | 2 |
| `match` | 64 | -0.2474039593 | 0.2474039593 | 0 | 4 | — | — |
| `tilted` | 64 | -0.1864032968 | 0.3074385146 | 4 | 0 | 0 | 0 |
| `high` | 64 | -0.3662725291 | 0.3662725291 | 8 | 0 | 2 | 0 |
| `sweep` | 128 | -1 | 1 | 16 | 0 | 8 | 0 |
| `low` | 128 | -0.1246747334 | 0.1246747334 | 0 | 0 | 0 | 2 |
| `match` | 128 | -0.2474039593 | 0.2474039593 | 0 | 4 | — | — |
| `tilted` | 128 | -0.1864032968 | 0.3074385146 | 4 | 0 | 0 | 0 |
| `high` | 128 | -0.3662725291 | 0.3662725291 | 8 | 0 | 2 | 0 |

**Table 8.** Kinematic mixed-period pump ($`T = 20`$) and non-stationary orthogonal-current control ($`\delta = 1/4`$) (`packet_259/raw/assembly.json`; reversal of $`z`$ flips $`m_z`$ from $`+1`$ to $`-1`$ cleanly).

| Nodes $`n`$ | Bump Norm $`c`$ | Lower Bound $`D \ge`$ | $`m_z`$ | Reversed $`m_z`$ | Control $`(\bar{C}_x)_1`$ | Control $`(\bar{C}_y)_3`$ |
|---:|---:|---:|---:|---:|---:|---:|
| 128 | 6.357311132 | 0.9863259244 | 1 | -1 | 0.75 | 0.1211342288 |
| 256 | 6.357311132 | 0.9863259244 | 1 | -1 | 0.75 | 0.1211342288 |

**Table 9.** Short-time scaling limit $`\mathrm{sgn}(h) A(\tau)`$ of $`q > 0`$-selected toroidal ring contrast at $`t = \lvert h\rvert\tau`$ ($`R = 2`$; `packet_259/raw/edge.json`, max $`n = 64`$ vs $`n = 128`$ difference $`\le 3.553 \times 10^{-15}`$).

| Nodes $`n`$ | $`\tau`$ | $`h > 0`$ Contrast $`+A(\tau)`$ | $`h < 0`$ Contrast $`-A(\tau)`$ |
|---:|---:|---:|---:|
| 64 | 0 | 1 | -1 |
| 64 | 0.125 | 0.9951707445 | -0.9951707445 |
| 64 | 0.5 | 0.920492583 | -0.920492583 |
| 64 | 1 | 0.6696866105 | -0.6696866105 |
| 64 | 2 | 0.2848969122 | -0.2848969122 |
| 64 | 4 | 0.1382570363 | -0.1382570363 |
| 64 | 16 | 0.03428846129 | -0.03428846129 |
| 64 | 64 | 0.008567966427 | -0.008567966427 |
| 128 | 0 | 1 | -1 |
| 128 | 0.125 | 0.9951707445 | -0.9951707445 |
| 128 | 0.5 | 0.920492583 | -0.920492583 |
| 128 | 1 | 0.6696866105 | -0.6696866105 |
| 128 | 2 | 0.2848969122 | -0.2848969122 |
| 128 | 4 | 0.1382570363 | -0.1382570363 |
| 128 | 16 | 0.03428846129 | -0.03428846129 |
| 128 | 64 | 0.008567966427 | -0.008567966427 |

---

<a id="p260"></a>
## 4. Quantitative Pairing Laws, Degree-Two Covering Gaps, Non-Commuting Half-Turn Order, and the Principal-Chiral Encounter Limit (Package 260)

### 4.1 Tier I · Exact Continuum Theorems

**Theorem 4.1 (Exact Torus Preimage-Sum Identity, Quantitative Pairing, Degree-One vs Degree-Two Scaling Gap, In-Torus Splitting Lower Bound, and Center-of-Mass D'Alembert Estimate).** *Let $`X = \mathbb{C}/\Lambda`$ be a fixed flat transverse torus of area $`A`$ ($`\zeta = x + i y`$) and $`m : X \to S^2`$ a smooth map of degree $`d > 0`$, with $`a = m_x`$, $`b = m_y`$, $`J v = m \times v`$, $`j = \Omega(a, b)`$, $`U = a + J b`$, and exact static energy decomposition $`W_X - 4\pi d = l e_* + \beta\int_X(\lvert U\rvert^2 + j^2)`$ ($`e_* = \int_X(r - 1 - j) \ge 0`$, $`\int_X \lvert U\rvert \le \sqrt{e_*(2A + 8\pi d + e_*)}`$).*

1. **Regular-value-independent torus sum and quantitative degree-2 pairing.** *For every regular value $`p \in S^2`$, let $`Z_m(p) = \sum_{m(\zeta) = p} \mathrm{sgn}\,j(\zeta)\,\zeta \pmod\Lambda`$ and $`\eta_p = dw / [2\pi i\, w(1 + \lvert w\rvert^2)]`$ ($`d\eta_p = \delta_p - \Omega/(4\pi)`$ in stereographic coordinate $`w`$ centered at $`p`$). Then*

```math
C(m) = Z_m(p) + I_m(p) \pmod\Lambda, \qquad I_m(p) = \int_X d\zeta \wedge m^*\eta_p,
```

*is strictly independent of the regular value $`p`$, shifts by $`C \mapsto C + d s`$ under translation by $`s`$, is invariant under global $`SO(3)`$ target rotations, and satisfies the exact $`L^1(S^2)`$ pairing inequality*

```math
\int_{S^2} \mathrm{dist}_X(Z_m(p), C(m))\,d\Omega_p \le \int_{S^2} \lvert I_m(p)\rvert\,d\Omega_p \le \frac{\pi}{2}\sqrt{e_*(2A + 8\pi d + e_*)}.
```

*At $`d = 2`$, outside a target set of area at most $`e_*/2 + \frac{\pi}{2}\sqrt{e_*(2A + 16\pi + e_*)}/s`$, every point has exactly two positive preimages whose torus sum lies within $`s`$ of $`C(m)`$ (recovering exact involution $`\zeta_2 = C - \zeta_1`$ at $`e_* = 0`$ without assuming holomorphicity).*
2. **Degree-one vs degree-two scaling separation and crossing-turn conformal assembly.** *Let $`w_d = \inf_{\deg m = d} W_X(m)`$ over smooth maps on a fixed square (or any fixed complex torus admitting a smooth degree-2 meromorphic cover). At $`d = 1`$, $`e_* = 0`$ is impossible and concentration around $`C(m)`$ enforces $`\int_X j^2 \ge c_X / e_*`$, whereas a cut-off stereographic disk $`w = \lambda \chi(\lvert\zeta\rvert)/\zeta`$ with $`\lambda = \beta^{1/4}`$ achieves the matching upper order. At $`d = 2`$, combining two individually unstable great-circle turns ($`v_{tt} = q^2 v/(1 + q^2)`$ independent of $`\alpha`$) via*

```math
H(t) = \sqrt{1 - \frac{1}{2}\sin^2 t}, \qquad m(u, v) = (\sin u\,H(v), \sin v\,H(u), \cos u\cos v), \qquad
u' = b H(u), \quad v' = b H(v),
```

*($`b = \ell^{-1}\int_0^{2\pi} ds/H(s)`$) produces a smooth conformal degree-2 global minimizer at $`\alpha = 0`$ ($`W_X = 8\pi`$, zero unstable modes, exact 8-dimensional flat kernel: 2 translations + 3 rotations + 3 Möbius target-conformal modes) and a bounded-$`\int j^2`$ competitor at $`\alpha > 0`$. Thus on a fixed square (or triangular) torus as $`\beta \downarrow 0`$,*

```math
w_1 = 4\pi + \Theta_X(\sqrt\beta), \qquad w_2 = 8\pi + \Theta_X(\beta), \qquad 2 w_1 - w_2 = \Theta_X(\sqrt\beta) > 0.
```

*No everywhere-continuous pointwise map $`S^2 \times S^2 \to S^2`$ applied to two contractible single-circle maps can generate degree $`2`$ (since both inputs are null-homotopic).*
3. **In-torus splitting lower bound.** *On the same fixed torus $`X`$ at total degree $`2`$, if any subdomain $`G \subset X`$ with smooth boundary of total length $`P`$ maps $`\partial G`$ into a spherical cap of small radius $`\varepsilon`$ and has restricted degree $`1`$ outside that cap, then*

```math
W_X - 8\pi \ge l e_* + \frac{c_X \beta}{e_* + (P\varepsilon)^2}.
```

*Consequently, a split with $`P\varepsilon = O(\beta^{1/4})`$ costs at least $`c\sqrt\beta`$ above $`8\pi`$, while $`O(\beta)`$ excess keeps $`P\varepsilon`$ uniformly bounded away from zero.*
4. **Full $`(3+1)`$D center-of-mass D'Alembert estimate and unidirectional protection.** *On $`X \times S^1_L`$, the continuous lift of $`C(t, z)`$ satisfies $`4\pi C_s = \int_X (-F_{sy}, F_{sx})`$ ($`s = t, z`$). Writing $`v = (-F_{ty}, F_{tx})`$, $`g = (F_{zy}, -F_{zx})`$, and $`\delta = e - j = l\delta_0 + \beta(j^2 + B_* + u^t H u) \ge 0`$, exact algebraic cancellation yields for every fixed $`\beta_0 < 1/2`$ a constant $`C_{\beta_0}`$ (uniform on $`0 \le \beta \le \beta_0`$) such that*

```math
\lvert p_\perp - v\rvert + \lvert T_{z\perp} - g\rvert \le C_{\beta_0}\delta \qquad \text{pointwise},
```

*and hence on every smooth solution with total energy excess $`\Delta = E - 4\pi d L`$ and linear D'Alembert solution $`C_{\mathrm{lin}}(t, z) = \frac{1}{2}[C(0, z - t) + C(0, z + t)] + \frac{1}{8\pi}\int_{z-t}^{z+t} \mathcal{P}(0, s)\,ds`$,*

```math
\int_0^L \lvert C(t, z) - C_{\mathrm{lin}}(t, z)\rvert\,dz \le \frac{C_{\beta_0}}{4\pi}\lvert t\rvert\,\Delta.
```

*Independently, Legendre convexity along $`u_* = \mp N_z`$ yields $`e \mp p_z \ge F_\alpha(1 + \lvert a\rvert^2 + \lvert b\rvert^2 + j^2) - F_\alpha(1)`$ (with exact non-negative residual), enforcing $`E - \lvert P_z\rvert \ge L w_d`$ and restricting separated slices ($`P\varepsilon \le K\beta^{1/4}`$) to axial measure $`O(\sqrt\beta) L`$ whenever $`\Delta - \lvert P_z\rvert = O(\beta L)`$.*

*Proof sketch.* Part 1 applies Stokes' theorem on a slit torus to $`d(\zeta\, m^*(\eta_p - \eta_q))`$ and integrates the bound $`\lvert\eta_p(U)\rvert \le \lvert U\rvert\cot(\mathrm{dist}(p, m)/2)/(4\pi)`$ over $`p \in S^2`$. Part 2 uses Cauchy–Schwarz on a $`K_X\sqrt{e_*}`$-ball carrying area $`\ge 2\pi`$ and explicit computation of $`m_u \cdot m_v = 0`$. Part 3 extends $`\phi_{pq} \circ m`$ ($`\eta_p - \eta_q = d\phi_{pq}`$ on the cap) across a collar into $`G`$ to preserve integer periods. Part 4 verifies the exact $`\alpha = 0`$ identities $`h(p_\perp^0 - v) = \delta_0 p_\perp^0 + (-\Pi_0 \cdot U, \Pi_0 \cdot J U) - p_z^0 g`$ and $`h(T_{z\perp}^0 - g) = p_z^0 p_\perp^0 + (c \cdot U, -c \cdot J U) - \delta_0 g`$, scales by $`1 + 2\beta(\sqrt{D} - 1)`$, and integrates $`4\pi(C_{tt} - C_{zz}) = -\partial_t R - \partial_z S`$ over the backward characteristic triangle. $`\square`$

---

**Theorem 4.2 (Discrete Homotopy Obstruction of Half-Turn Commutators, Conditional SO(3) Principal-Chiral Encounter Limit, Exact $`\pi`$-Rotation Remnant, and Third-Axis Noether Charge Transfer).**

1. **Iso-budget half-turn words and off-orbit homotopy obstruction.** *On a degree-2 map $`M : X \to S^2`$ admitting two orthogonal half-shift symmetries $`M(x - a_i) = G_i M(x)`$ ($`a_i = \lambda_i/2`$, $`G_i = R_{e_i}(\pi)`$, $`e_1 \perp e_2`$; realized on the $`\alpha = 0`$ square conformal map and the small-$`\beta`$ primitive triangular minimizer), the closed paths $`M_i(\theta, x) = R_{e_i}(\pi\theta) M(x - \theta a_i)`$ ($`0 \le \theta \le 1`$) evaluated on $`\theta(z - \sigma t)`$ ($`\sigma = \pm 1`$) are exact travelling solutions with $`\mathcal{P} = B_0 s_t`$, $`\mathbf{q} = I_R \omega_t`$, and $`\mathcal{E} - w_2 = \sigma \mathcal{P}_z = s_t^t B_0 s_t + \omega_t^t I_R \omega_t`$. Placing four separated pulses along a long period in the two words $`A^{-1} B A B^{-1}`$ vs $`B A^{-1} A B^{-1}`$ (both $`A`$ right-moving, both $`B`$ left-moving, equal shapes/lengths) gives identical total budgets ($`E`$, $`P = 0`$, $`Q = 0`$) and zero mixed spacetime periods, yet $`A^{-1} B A B^{-1}`$ is non-contractible even off the symmetry orbit: any null-homotopy builds a map $`X \times T^2_{s,t} \to S^2`$ whose pullback periods $`m_{ij} = \frac{1}{4\pi}\int F`$ must satisfy $`F \wedge F = 0 \implies d m_{st} - m_{xs} m_{yt} + m_{xt} m_{ys} = 0`$, impossible at $`d = 2`$ since the shift minor has magnitude $`1`$ (quaternion lift $`-1`$ vs $`+1`$, relative twist $`2 \pmod 4`$; double repetition is contractible). Hence smooth collision of $`A^{-1}`$ and $`B`$ cannot restore four unchanged permuted pulses; any proposed snapshot in the trivial class differs from the true evolution by at least one antipodal point.*
2. **Conditional SO(3) principal-chiral encounter limit.** *Fix a primitive triangular cell $`X`$ and a fixed sufficiently small $`\beta > 0`$ for which the triangular minimizer $`M`$ obeys the orbital coercivity inequality*

```math
W_X(m) - w_2 \ge c_\beta \left(\|m - m_*\|_{H^1}^2 + \|j_m - j_*\|_2^2\right), \qquad c_\beta > 0,
```

*(non-uniform as $`\beta \downarrow 0`$, and absent on the $`\alpha = 0`$ square). Assuming smooth existence with $`D > 0`$ on $`0 \le T \le T_*`$ along rescaled preparations $`(T, Z) = (t/L, z/L)`$ as $`L \to \infty`$ (existence hypothesis, not proved here), the full $`(3+1)`$D field converges uniformly on $`[0, T_*] \times S^1_Z`$ in $`L^2(X)`$ to $`R(T, Z) M(x - s(T, Z))`$, where the unique limit $`(s, R)`$ solves*

```math
s_{TT} - s_{ZZ} = 0, \qquad \partial_T(R_T R^{-1}) - \partial_Z(R_Z R^{-1}) = 0.
```

3. **Exact $`\pi`$-rotation remnant and schedule-independent third-axis charge transfer.** *In the limiting principal-chiral system above for two colliding orthogonal half-turns $`A^{-1}, B`$ ($`\xi, \eta \in [0, \pi]`$, orthogonal axes $`X, Y`$, $`Z_0 = X \times Y`$), unit-quaternion evolution $`q_{\xi\eta} = -(q_\xi \cdot q_\eta) q`$ with $`q(\xi, 0) = \cos(\xi/2) + X\sin(\xi/2)`$, $`q(0, \eta) = \cos(\eta/2) + Y\sin(\eta/2)`$ preserves $`q \cdot Z_0 \equiv 0`$, confining $`q`$ to the equatorial 2-sphere $`\mathrm{span}(1, X, Y)`$ and reducing along $`\rho = \sqrt{\xi\eta}`$ to the exact scalar ODE*

```math
\chi'' + \frac{\chi'}{\rho} = -\sin\chi, \qquad \chi(0) = \frac{\pi}{2}, \quad \chi'(0) = 0.
```

*After both fronts separate ($`s = a_1 + a_2`$), restoring the spatial shift multiplies $`R`$ by the stabilizer quaternion $`\pm Z_0 \perp q(\pi, \pi)`$, forcing an exact $`\pi`$-rotation remnant between the departing fronts ($`\mathrm{angle}(R_{\mathrm{mid}}) = \pi`$, zero internal velocity/current in the middle region, and mean target overlap $`\langle N_{\mathrm{mid}} \cdot M\rangle_X = -1/3`$ independent of external frames). Simultaneously, the outgoing front angular-momentum windows ($`Q_R + Q_L = \pi I_0(X + Y)`$) acquire strictly opposite third-axis Noether charges along $`Z_0`$ — where both incoming fronts had zero charge — obeying the schedule- and width-independent lower bound*

```math
-\frac{Q_R \cdot Z_0}{I_0} = \frac{Q_L \cdot Z_0}{I_0} \ge \frac{4}{\pi}\sin\!\left(\frac{\pi^2}{4}\right) > 0.
```

*Proof sketch.* Part 1 integrates $`F \wedge F = 0`$ in cohomology and multiplies orthogonal pure-imaginary unit quaternions ($`X Y X^{-1} Y^{-1} = -1`$). Part 2 bounds all deviations and $`K_{\mathrm{kin}}`$ by $`O(L^{-2})`$ via coercivity, passes to the weak limit of Noether currents $`L(\mathcal{P}, \mathcal{S}, \mathbf{q}, \mathbf{J}_z)`$ with $`O(L^{-1})`$ $`L^1`$ truncation error, and establishes weak-strong uniqueness via $`D_{\mathrm{rel}}(T) \le \int_0^T \|\widehat{B}\|_\infty D_{\mathrm{rel}}(T')\,dT'`$. Part 3 uses $`\partial_\eta U = -\frac{1}{2} U \times V`$, $`\partial_\xi V = +\frac{1}{2} U \times V`$, $`U(0, \pi) = -Z_0`$, and $`\lvert U_\xi(\xi, \pi)\rvert \le \pi/4`$ to bound $`-U(\xi, \pi) \cdot Z_0 \ge \cos(\pi\xi/4)`$ and integrate over $`[0, \pi]`$. $`\square`$

---

### 4.2 Tier II · Primary-JSON Verified Numerical Certificates (Tables 10–14)

**Table 10.** Crossing great-circle degree-2 assembly on the $`2\pi`$ square (`packet_260/raw/cross.json`; static work $`W_X = \text{Base} + \beta \cdot \text{Slope}`$; conformal reparametrization reaches $`8\pi = 25.132741229`$ with defect $`\le 1.748 \times 10^{-29}`$, pairing involution residual $`\le 7.994 \times 10^{-15}`$, and orthogonality residual $`\le 1.111 \times 10^{-16}`$).

| Reparametrization | Nodes $`n`$ | Degree | Triang. Deg. | $`\min D`$ | Base $`W_X(\beta=0)`$ | Slope $`\int (r-1)^2`$ | Defect $`\int\lvert U\rvert^2`$ | Pairing Error |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| uniform | 64 | 2 | 2 | 1 | 25.36337538 | 18.65101408 | 0.7758959527 | 7.771561172e-16 |
| uniform | 128 | 2 | 2 | 1 | 25.36337538 | 18.65101408 | 0.7758959527 | 8.326672685e-16 |
| uniform | 64 | -2 | -2 | 1 | 25.36337538 | 18.65101408 | 0.7758959527 | 7.771561172e-16 |
| uniform | 128 | -2 | -2 | 1 | 25.36337538 | 18.65101408 | 0.7758959527 | 8.326672685e-16 |
| conformal | 64 | 2 | 2 | 1 | 25.13274123 | 20.7713812 | 1.747299581e-29 | 3.330669074e-15 |
| conformal | 128 | 2 | 2 | 1 | 25.13274123 | 20.7713812 | 1.347976493e-29 | 7.993605777e-15 |
| conformal | 64 | -2 | -2 | 1 | 25.13274123 | 20.7713812 | 1.747299581e-29 | 3.330669074e-15 |
| conformal | 128 | -2 | -2 | 1 | 25.13274123 | 20.7713812 | 1.347976493e-29 | 7.993605777e-15 |

**Table 11.** Iso-budget four-pulse words on the conformal square at $`\alpha = 0`$ (`packet_260/raw/cross.json`, unit transition length; max residual caps: $`\lvert P\rvert \le 1.840 \times 10^{-17}`$, $`\lvert Q\rvert \le 2.709 \times 10^{-16}`$, mixed periods $`\le 3.907 \times 10^{-18}`$; identical budgets with opposite quaternion lifts $`-1`$ vs $`+1`$).

| Nodes $`n`$ | Word | Energy Excess | $`\max\lvert P\rvert`$ | $`\max\lvert Q\rvert`$ | Max Mixed Period | Quaternion Lift |
|---:|---|---:|---:|---:|---:|---:|
| 64 | `[-1, 2, 1, -2]` | 3556.796797 | 1.839173623e-17 | 2.708601154e-16 | 3.906395687e-18 | -1 |
| 64 | `[2, -1, 1, -2]` | 3556.796797 | 1.839173623e-17 | 2.708601154e-16 | 3.906395687e-18 | 1 |
| 128 | `[-1, 2, 1, -2]` | 3556.796797 | 1.45378315e-17 | 1.769953816e-16 | 6.34489933e-19 | -1 |
| 128 | `[2, -1, 1, -2]` | 3556.796797 | 1.45378315e-17 | 1.769953816e-16 | 6.34489933e-19 | 1 |

**Table 12.** Degree-1 stereographic disk upper competitor (`packet_260/raw/disk.json`, $`\beta = 2^{-4k}`$, $`\lambda = \beta^{1/4}`$, Gauss–Legendre $`n \in \{96, 192\}`$; upper bound only, confirming $`O(\sqrt\beta)`$ scaling ratio).

| $`k`$ | Nodes $`n`$ | $`\beta`$ | Degree | Root Excess $`e_*`$ | $`\int j^2`$ | Total Excess | Ratio $`\text{Excess}/\sqrt\beta`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 96 | 0.00390625 | 1 | 1.219896125 | 271.1646182 | 2.29447389 | 36.71158223 |
| 2 | 192 | 0.00390625 | 1 | 1.219896125 | 271.1646182 | 2.29447389 | 36.71158223 |
| 3 | 96 | 0.000244140625 | 1 | 0.5380834218 | 1072.581054 | 0.800094538 | 51.20605043 |
| 3 | 192 | 0.000244140625 | 1 | 0.5380834218 | 1072.581054 | 0.800094538 | 51.20605043 |
| 4 | 96 | 1.525878906e-05 | 1 | 0.1831364132 | 4289.338011 | 0.2485874924 | 63.63839805 |
| 4 | 192 | 1.525878906e-05 | 1 | 0.1831364132 | 4289.338011 | 0.2485874924 | 63.63839805 |
| 5 | 96 | 9.536743164e-07 | 1 | 0.05156292233 | 17157.28575 | 0.06792538973 | 69.55559909 |
| 5 | 192 | 9.536743164e-07 | 1 | 0.05156292233 | 17157.28575 | 0.06792538973 | 69.55559909 |
| 6 | 96 | 5.960464478e-08 | 1 | 0.01335254642 | 68629.13878 | 0.01744316188 | 71.44719104 |
| 6 | 192 | 5.960464478e-08 | 1 | 0.01335254642 | 68629.13878 | 0.01744316188 | 71.44719104 |

**Table 13.** Pointwise transport-defect and unidirectional-excess jet summary (`packet_260/raw/jets.json`, 60 jets total = 20 per $`\alpha`$, including near-degenerate $`D \approx 1.1 \times 10^{-4}`$; exact identities verified independently in `verify_paper_lxx.py`).

| $`\alpha`$ | Jets | $`\min D`$ | $`\max D`$ | $`\max e`$ |
|---:|---:|---:|---:|---:|
| 0 | 20 | 0.0001097438759 | 137.9939632 | 713.9936999 |
| 0.003095 | 20 | 0.0001097438759 | 137.9939632 | 709.9126723 |
| 0.04 | 20 | 0.0001097438759 | 137.9939632 | 664.8548364 |

**Table 14.** Orthogonal half-turn encounter in the limiting principal-chiral system (`packet_260/raw/meeting.json`; outgoing charges in units of $`I_0`$; Richardson extrapolation $`(4 \cdot n_{128} - n_{64})/3`$; max chord error $`\le 2.337 \times 10^{-15}`$, max unit-norm error $`\le 5.996 \times 10^{-15}`$; strictly above the analytical lower bound $`\frac{4}{\pi}\sin(\pi^2/4) \approx 0.7948400973`$).

| Steps $`n`$ | $`(Q_R)_X / I_0`$ | $`(Q_R)_Y / I_0`$ | $`(Q_R)_{Z_0} / I_0`$ | $`(Q_L)_{Z_0} / I_0`$ | Chord Error | Unit-Norm Error |
|---|---:|---:|---:|---:|---:|---:|
| `32` | 1.166383473 | 1.97520918 | -1.465988813 | 1.465988813 | 7.979727989e-16 | 2.220446049e-15 |
| `64` | 1.166958798 | 1.974633855 | -1.466295157 | 1.466295157 | 1.419003803e-15 | 3.108624469e-15 |
| `128` | 1.167102583 | 1.97449007 | -1.466371677 | 1.466371677 | 2.336672522e-15 | 5.995204333e-15 |
| `extrap` | 1.167150511 | 1.974442142 | -1.466397184 | 1.466397184 | — | — |

---

<a id="p261"></a>
## 5. Neighbour-Gradient Comparison Laws, Global Helical Budget Minimizers, Characteristic Energy-Slope Cusps, and Moving Degree-Two Concentration (Package 261)

### 5.1 Tier I · Exact Continuum Theorems

**Theorem 5.1 (Local Neighbour-Gradient Comparison Dichotomy, Global Helical Minimizers under $`(Q, P)`$ Budgets, and Integral Orbital Stability).**

1. **Local ensemble-dependent angular preference and exact Legendre dual.** *Holding $`N_x, N_y`$ fixed ($`C = I_2 + N_x N_x^t + N_y N_y^t`$, $`S = \det C`$) and varying $`w = N_z`$ via $`y = C^{-1/2} w`$, $`v = C^{-1/2} N_t`$, $`p = C^{1/2}\Pi`$, we have $`D = S[1 + \lvert y\rvert^2 - v^t B v]`$ ($`B = (1 + \lvert y\rvert^2) I_2 - y y^t`$) and $`e + F_\alpha(1) = l A/\sqrt{D} + \beta(2A - D)`$ ($`A = S(1 + \lvert y\rvert^2)`$). All three local comparisons are even in $`y`$ and yield opposite angular preferences depending on what is held fixed:*
   - *At fixed velocity $`v`$ and $`\lvert y\rvert`$: canonical energy $`e`$ decreases with $`D`$, so $`y \parallel v`$ ($`w \parallel N_t`$) minimizes $`e`$ (and $`\partial_{\lvert y\rvert^2} e\rvert_0 = \frac{l\sqrt{S}(1 - 2\lvert v\rvert^2)}{2(1 - \lvert v\rvert^2)^{3/2}} + \beta S`$ turns negative as $`\lvert v\rvert \to 1`$, at the expense of changing $`\Pi`$), whereas the fixed-rate Routhian cost $`R = e - \Pi \cdot N_t = F_\alpha(D) - F_\alpha(1)`$ is minimized at $`y \perp v`$ for $`\lvert v\rvert < 1`$.*
   - *At fixed conjugate momentum $`p`$: exact scalar Legendre duality gives*

```math
e + F_\alpha(1) = \min_{h > 2\beta S} \frac{1}{2}\left[h(1 + \lvert y\rvert^2) + \frac{l^2 S}{h - 2\beta S} + \frac{\lvert p\rvert^2 + (p \cdot y)^2}{h(1 + \lvert y\rvert^2)}\right],
```

*which is strictly minimized in angle at $`y \perp p`$ ($`\Pi \cdot w = 0`$) and strictly increasing in $`\lvert y\rvert^2`$ along every direction (selecting zero optimal non-zero gradient magnitude). Moreover, arbitrary pointwise flips of columns must obey the Cartan structure equations $`da = \omega \wedge b`$, $`db = -\omega \wedge a`$, $`d\omega = -a \wedge b`$ to integrate to a single smooth $`S^2`$ field.*
2. **Global helical budget minimizers and integral orbital stability.** *On a fixed flat $`T^3`$ with prescribed volume-averaged Noether charge $`\langle N \times \Pi\rangle = q e_3`$ ($`q > 0`$) and momentum $`\langle -\Pi \cdot \nabla N\rangle = p e_z`$ ($`K = e_3 \times N`$), every $`(v, a)`$ with $`v^2 + a^2 < 1`$ obeys the supporting inequality $`e - v p_z - a q_3 \ge F_\alpha(D_*) - F_\alpha(1) \ge F_\alpha(1 - a^2/(1 - v^2)) - F_\alpha(1)`$ ($`u_* = -v N_z + a K`$). Inside $`\lvert p\rvert < q^2`$, setting $`k = p/q`$ uniquely determines $`\omega \in (\lvert k\rvert, \sqrt{1 + k^2})`$ by $`2 F'_\alpha(b)\omega = q`$ ($`b = 1 + k^2 - \omega^2 > 0`$, $`v = k/\omega`$, $`a = \omega - v k`$). Whenever $`k L_z \in 2\pi\mathbb{Z}`$, the exact equatorial helix*

```math
N = (\cos(\omega t - kz + \phi), \sin(\omega t - kz + \phi), 0), \qquad e_{\mathrm{hel}} = \omega q + F_\alpha(b) - F_\alpha(1),
```

*is the unique (up to global phase) global energy minimizer across all smooth fields (including out-of-plane and transverse variations), with coercive excess density $`G \ge c \min(H^2, H)`$ ($`H = \lvert N_3\rvert + \lvert N_x\rvert + \lvert N_y\rvert + \lvert N_z + k K\rvert + \lvert N_t - \omega K\rvert`$) providing integral orbital stability along smooth evolution (and $`L^2`$ gradient control at $`\beta > 0`$). For incommensurate $`\mathrm{dist}(k L_z, 2\pi\mathbb{Z}) > 0`$, $`2\lvert\sin(k L_z/2)\rvert\langle\lvert K\rvert\rangle \le L_z\langle\lvert N_z + k K\rvert\rangle`$ forces a strictly positive gap above $`e_{\mathrm{hel}}`$. On $`\lvert p\rvert = q^2 > 0`$ and $`\lvert p\rvert > q^2`$, the null bound $`E = \lvert P_z\rvert`$ is attained (on great or constant-latitude small circles when commensurate, subject to the periodic Poincaré bound $`\lvert q\rvert \le L_z \lvert p\rvert / (2\pi)`$).*

*Proof sketch.* Part 1 differentiates $`D = S[1 + \lvert y\rvert^2 - v^t B v]`$ and justifies the scalar dual by strict convexity and endpoint growth in $`h > 2\beta S`$ ($`D = l^2 S^2 / (h - 2\beta S)^2 > 0`$). Part 2 completes the square in $`D_*`$ ($`1 - \frac{a^2}{1 - v^2} K K^t + N_x N_x^t + N_y N_y^t + (1 - v^2)(N_z + \frac{a v}{1 - v^2} K)(N_z + \frac{a v}{1 - v^2} K)^t`$) and bounds the non-negative excess $`G`$ near and away from the helical locus. $`\square`$

---

**Theorem 5.2 (Exact One-Sided Characteristic Energy-Slope Cusp and Moving Degree-Two Concentration Scaling).**

1. **Exact one-sided characteristic cusp slopes.** *At any fixed commensurate helix $`(k, \omega, q, p_0 = k q)`$ ($`\omega > \lvert k\rvert`$, $`b = 1 + k^2 - \omega^2 > 0`$) on a fixed $`T^3`$, the infimum $`\mathcal{E}(p, q)`$ of mean energy over all smooth fields with budgets $`(q e_3, p e_z)`$ (without planar or derivative restrictions) has exact one-sided derivatives at $`p_0`$:*

```math
\mathcal{E}(p_0 + \delta, q) = e_{\mathrm{hel}} + v_\pm \delta + o(\lvert\delta\rvert), \qquad
v_\pm = \frac{k\omega \pm \sqrt{b}}{1 + k^2}, \qquad \pm\delta > 0.
```

*Both at $`\alpha = 0`$ and $`\alpha > 0`$, the cusp slopes $`v_\pm`$ strictly bracket the smooth continuous-envelope slope $`k/\omega`$ (and can share the same sign, so a slope cusp does not imply a local minimum in $`p`$) and coincide identically with the two characteristic speeds of the linearized latitude cone around the helix — strictly narrower than the longitudinal phase cone $`c_\psi^2 = (l/\sqrt{b} + 2\beta)/(l/b^{3/2} + 2\beta) > b`$ in the resting rotor frame (before boosting both pairs by $`k/\omega`$) at $`\beta > 0`$. Upper attainment is realized by axial latitude waves $`d = \varepsilon_1 \cos(n z)`$, $`d_t = -v_\pm d_z`$ with exact $`q`$-compensated frequency $`\Omega = \omega + O_n(\varepsilon_1^2)`$ and exact finite-$`n`$ slope*

```math
\frac{\langle e\rangle - e_{\mathrm{hel}}}{\delta} = v_\pm \pm \frac{\omega^2 - k^2}{2\sqrt{b}\,n^2} + O_n(\varepsilon_1^2)
```

*(taking $`\varepsilon_1 \to 0`$ first, then $`n \to \infty`$; does not assert that finite-$`\delta`$ minimizers are single-$`n`$ waves).*
2. **Moving degree-two concentration scaling.** *Keep the commensurate helical parameters $`k`$ and $`\omega > \lvert k\rvert`$ fixed as $`\beta \downarrow 0`$ ($`q = 2 F'_\alpha(b)\omega`$, $`p = k q`$) on a fixed torus of transverse area $`A`$, and restrict to smooth maps of transverse degree $`d = 2`$. Then*

```math
\inf_{d = 2,\; \mathbf{q} = q e_3,\; \mathbf{p} = p e_z} \langle e\rangle - e_{\mathrm{hel}} - \frac{8\pi}{A} = \Theta(\sqrt\beta) \qquad (\beta \downarrow 0),
```

*(with zero infimum unattained smoothly at $`\beta = 0`$), shifting the small-$`\beta`$ excess from the static $`\Theta(\beta)`$ order of Theorem 4.1 to $`\Theta(\sqrt\beta)`$. Any near-optimal family concentrates out-of-equator excursions ($`\lvert N_3\rvert > 1/2`$) into volume fraction $`\Theta(\sqrt\beta)`$ with $`\langle N_3^2\rangle = O(\sqrt\beta)`$ and $`\langle j^2\rangle = O(\beta^{-1/2})`$.*

*Proof sketch.* Part 1 (lower bound without derivative restrictions): for any $`v \in (v_-, v_+)`$ ($`a = \omega - k v`$, $`1 - v^2 - a^2 > 0`$), periodic divergence inversion and the 3D Sobolev inequality $`W^{1,1} \to L^{3/2}`$ bound $`\langle\rho^2\rangle \le C\varepsilon`$ and $`\|\rho^2\|_{3/2} \le C\varepsilon`$ ($`\rho = \lvert m - e_1\rvert`$, $`\varepsilon = \langle G\rangle`$ at $`v_0 = k/\omega`$). Subtracting the global $`\gamma`$-Lipschitz McShane extension $`\Phi(m) = \inf_{p \in B}[B_v p_2 + \gamma\,\mathrm{dist}_v(m, p)]`$ ($`\gamma < 1`$) in the determinant-induced sphere metric $`A = (1 - v^2) I_2 - a^2 (J K_m)(J K_m)^t`$ controls large gradients even at $`\beta = 0`$, yielding $`\langle e\rangle - e_{\mathrm{hel}} - v\delta \ge -o(\varepsilon)`$ before letting $`v \to v_\pm`$. Part 2 (lower bound): with $`C_{\mathrm{hel}} = I_2 - (\omega^2 - k^2) K K^{\mathsf{T}}`$ and $`c = \sqrt{\det C_{\mathrm{hel}}} = \sqrt{b + (\omega^2 - k^2) N_3^2}`$, $`D_* \ge (c + \lvert j\rvert)^2`$ combined with $`\int_X \lvert N_3 j\rvert \ge 4\pi`$ and Young/Cauchy–Schwarz gives $`c_1\langle N_3^2\rangle + \frac{1}{2}\beta\langle j^2\rangle \ge c'\sqrt\beta`$. Part 2 (upper bound): pulling back a fixed-disk stereographic degree-2 map $`m_\lambda`$ by the target-conformal diffeomorphism $`\Psi`$ adapted to $`C_{\mathrm{hel}}`$, namely $`d\theta^2 + \frac{\cos^2\theta}{1 - (\omega^2 - k^2)\cos^2\theta}\,d\phi^2`$, achieves $`\sqrt{D} = j_{\mathrm{new}} + c`$ on the core, eliminates the cut-off tail defect, matches $`q`$ exactly by $`\Omega - \omega = O(\lambda^2 + \beta)`$, and optimizes at $`\lambda = \beta^{1/4}`$. $`\square`$

---

### 5.2 Tier II · Primary-JSON Verified Numerical Certificates (Tables 15–16)

**Table 15.** Local neighbour-gradient comparison across fixed velocity $`e`$, fixed conjugate momentum $`H`$, and fixed-rate cost $`R = e - \Pi \cdot N_t`$ (`packet_261/raw/local.json`, ambient columns $`Z = ((0.3, -0.4), (0.6, 0.1))`$, $`\lvert y\rvert = 0.4`$; confirms $`e_\parallel < e_\perp`$, $`H_\perp < H_\parallel`$, $`R_\perp < R_\parallel`$, and $`e_\parallel < e_0`$ at $`v = 0.9`$).

| $`\alpha`$ | $`v`$ | $`e_0`$ | $`e_\parallel`$ | $`e_\perp`$ | $`H_\parallel`$ | $`H_\perp`$ | $`R_\parallel`$ | $`R_\perp`$ | $`\min D`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.6 | 0.6263936332 | 0.687441199 | 0.7516795512 | 0.7516795512 | 0.7076358658 | 0.163752551 | 0.1210749128 | 1.25680896 |
| 0 | 0.9 | 1.984962311 | 1.551171294 | 2.214902798 | 2.214902798 | 2.029994059 | -0.2302500406 | -0.3891684684 | 0.37311516 |
| 0.003095 | 0.6 | 0.6265460677 | 0.6880512406 | 0.7521943436 | 0.7518833286 | 0.7078454338 | 0.1638350326 | 0.1211200037 | 1.25680896 |
| 0.003095 | 0.9 | 1.979100222 | 1.548811019 | 2.209134165 | 2.208434289 | 2.024032283 | -0.2300869683 | -0.3887026078 | 0.37311516 |
| 0.04 | 0.6 | 0.6282290677 | 0.6947865916 | 0.7578780674 | 0.7541398893 | 0.7101707169 | 0.1647456954 | 0.1216178437 | 1.25680896 |
| 0.04 | 0.9 | 1.914378029 | 1.52275168 | 2.145443807 | 2.137019293 | 1.95821853 | -0.2282865191 | -0.3835591315 | 0.37311516 |

**Table 16.** One-sided characteristic cusp slopes and finite-$`n`$ convergence at $`k = 1`$, $`b = 0.64`$ (`packet_261/raw/cusp.json`; amplitude-extrapolated $`t \in \{0.02, 0.01\}`$ on $`N = 32`$ points/harmonic; all 144 rows across $`k = \pm 1`$ verified in `verify_paper_lxx.py`, with symmetric $`k = -1`$ slopes $`-v_\mp`$ and max inter-grid slope difference $`\le 1.328 \times 10^{-11}`$, max analytical deviation $`\le 2.746 \times 10^{-10}`$).

| $`\alpha`$ | Sign | $`n`$ | $`\min D`$ | Edge $`v_\pm`$ | Formula $`v_\pm \pm \frac{\omega^2 - k^2}{2\sqrt{b}\,n^2}`$ | Extrapolated Slope | Max Grid Diff |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | -1 | 4 | 0.6400332039 | 0.1830951895 | 0.1690326895 | 0.1690326897 | 3.690436845e-12 |
| 0 | -1 | 16 | 0.6400364712 | 0.1830951895 | 0.1822162832 | 0.1822162834 | 7.058520435e-13 |
| 0 | -1 | 64 | 0.6400366754 | 0.1830951895 | 0.1830402578 | 0.183040258 | 0 |
| 0 | 1 | 4 | 0.6400033478 | 0.9830951895 | 0.9971576895 | 0.9971576895 | 3.321232178e-12 |
| 0 | 1 | 16 | 0.6400066149 | 0.9830951895 | 0.9839740957 | 0.9839740958 | 4.440892099e-12 |
| 0 | 1 | 64 | 0.6400068191 | 0.9830951895 | 0.9831501211 | 0.9831501212 | 1.496580637e-13 |
| 0.003095 | -1 | 4 | 0.6400333193 | 0.1830951895 | 0.1690326895 | 0.1690326897 | 1.327679633e-11 |
| 0.003095 | -1 | 16 | 0.640036594 | 0.1830951895 | 0.1822162832 | 0.1822162834 | 1.252953297e-11 |
| 0.003095 | -1 | 64 | 0.6400367987 | 0.1830951895 | 0.1830402578 | 0.183040258 | 2.81885626e-12 |
| 0.003095 | 1 | 4 | 0.6400033628 | 0.9830951895 | 0.9971576895 | 0.9971576895 | 3.108624469e-15 |
| 0.003095 | 1 | 16 | 0.6400066374 | 0.9830951895 | 0.9839740957 | 0.9839740958 | 9.177769655e-12 |
| 0.003095 | 1 | 64 | 0.6400068421 | 0.9830951895 | 0.9831501211 | 0.9831501212 | 8.892775405e-12 |
| 0.04 | -1 | 4 | 0.6400346679 | 0.1830951895 | 0.1690326895 | 0.1690326898 | 3.745947996e-12 |
| 0.04 | -1 | 16 | 0.6400380296 | 0.1830951895 | 0.1822162832 | 0.1822162834 | 7.373046618e-12 |
| 0.04 | -1 | 64 | 0.6400382397 | 0.1830951895 | 0.1830402578 | 0.183040258 | 7.365608123e-12 |
| 0.04 | 1 | 4 | 0.6400035385 | 0.9830951895 | 0.9971576895 | 0.9971576895 | 4.546141241e-12 |
| 0.04 | 1 | 16 | 0.6400069 | 0.9830951895 | 0.9839740957 | 0.9839740958 | 9.159895065e-12 |
| 0.04 | 1 | 64 | 0.6400071101 | 0.9830951895 | 0.9831501211 | 0.9831501212 | 4.203859483e-12 |

---

## 6. Explicit Exclusions and Consolidated `OPEN` Ledger (Tier III)

### 6.1 Explicit Exclusions and Rejected Interpretations

1. **No velocity averaging from mean stresses, and no equivalence between local energy sign and blow-up (Package 258):** Mean budgets do not determine local acoustic speeds (`skew` vs `round` differ in local flow sign at identical budgets). Loss of positivity of the instantaneous principal quadratic energy does not imply instability or loss of hyperbolicity (pure-root counterexample), and everywhere-bidirectional cones do not protect against $`O(\alpha^{-1})`$ steepening at $`\alpha > 0`$. Opposing boosted domains with zero average flux do not construct a smooth domain junction, and single-direction half-width inequalities cannot be replaced by inverse long-path travel times.
2. **No equivalence between regular-fibre closure and zero period transfer, and no conflation of internal vs spatial polarizations (Package 259):** Regular-fibre closure does not exclude mixed spacetime period transfer across synchronous critical saddle layers, nor does zero total flux imply closed individual fibres. Two internal target components of one spatial weighted signal are not two independent spatial polarizations, and two equal geometric singular values are not two equal eigenwave speeds. Short-time decay of $`q > 0`$-selected ring contrast is not leakage of a quantized charge unit and does not destroy the underlying $`4\pi`$ tube flux.
3. **No pointwise continuous generation of degree 2, and no unconditional smooth encounter existence (Package 260):** No continuous pointwise map $`S^2 \times S^2 \to S^2`$ can build degree $`2`$ from two contractible circles. Instability of individual great-circle turns does not imply instability of degree-1 covers; stability of the $`\alpha = 0`$ conformal square does not select a rigid shape and does not persist unconditionally to $`\alpha > 0`$ across all covers. The homotopy obstruction of $`A^{-1} B A B^{-1}`$ alone does not fix the $`\pi`$-rotation remnant (which relies on the conditional triangular-cell principal-chiral limit and orthogonal axes), and the quaternion lift sign is a path invariant rather than an extra microscopic degree of freedom.
4. **No self-assembly from fixed-velocity energy dips, and no spontaneous volume/force selection (Package 261):** Decreasing canonical energy upon adding $`N_z \parallel N_t`$ at fixed high velocity $`\lvert v\rvert \to 1`$ changes $`\Pi`$ and $`Q`$ and does not prove spontaneous self-assembly; fixing $`\Pi`$ locally is distinct from fixing global $`(Q, P)`$. A mutual angle between neighbouring spins does not encode charge sign (refuted by time reversal). A naive circular degree-2 cut-off fails to attain the moving $`\Theta(\sqrt\beta)`$ upper bound without target-conformal adaptation. None of the variational bounds prove spontaneous relaxation to minima, volume selection, or long-range forces between free objects.

### 6.2 Consolidated `OPEN` Ledger (Table 17)

**Table 17.** Complete ledger of unresolved continuum questions across Packages 258–261, bound directly to primary files inside `PAPER_LXX_PRIMARY_INPUTS.zip`.

| ID | Package | Status | Primary Archive Reference | Unresolved Mathematical Question & Exact Scope |
|---|---|---|---|---|
| `O-258-1` | 258 | `open` | `packet_258/OPEN.md` | Order of transverse-differential vanishing at pole preimages of boosted columns, transverse beam growth around regular poles, and finite-bandwidth backward energy transmission across multiple periods (splitting soft shift, advected phase, and high-frequency parts). |
| `O-258-2` | 258 | `open` | `packet_258/OPEN.md`, `packet_258/READ.md` | Existence and nonlinear stability of a smooth junction between opposing pressure-equalized boosted domains; small-$`k`$ effective spectrum without a common axis; universal long-path travel-time analogue of the single-direction width bound. |
| `O-258-3` | 258 | `open` | `packet_258/OPEN.md`, `packet_258/ROOT.md`, `packet_258/STEEPEN.md` | Transverse-wavenumber ($`k_\perp \neq 0`$) stability and finite-bandwidth intra-cell distinction of `skew` vs `round`; post-steepening weak/regular fate at $`\alpha > 0`$, off-equator coupling, and behaviour outside the certified $`\alpha \le 1/250`$ rectangle. |
| `O-258-4` | 258 | `open` | `packet_258/OPEN.md`, `packet_258/ONE.md` | Short-probe dynamical emission on matched slices and finite-probe-width / fixed-noise resolvability of the local half-width gap. |
| `O-259-1` | 259 | `open` | `packet_259/OPEN.md`, `packet_259/ELASTIC.md` | Existence of a free stable periodic map with three extra visible area zero modes on the exact kernel (e.g., post-loop-contact kernel), whether longitudinal stiffness vanishes for every $`n`$, and independent equality of two transverse speeds. |
| `O-259-2` | 259 | `open` | `packet_259/OPEN.md`, `packet_259/CYCLE.md` | Whether a free periodic solution of the full PDE can realize synchronous critical saddle levels carrying non-zero mixed spacetime periods while all regular spatial fibres remain liftable. |
| `O-259-3` | 259 | `open` | `packet_259/OPEN.md`, `packet_259/CURRENTS.md` | Exact non-collinearity of mean transverse currents $`\bar{J}_x \times \bar{J}_y \neq 0`$ for a smooth stationary $`T^2`$ map at $`\alpha > 0`$ (or a stronger vanishing obstruction without uniform gradient bounds). |
| `O-259-4` | 259 | `open` | `packet_259/OPEN.md`, `packet_259/WAVES.md` | Late nonlinear fate of the exponentially growing band instability, radiation from finite reconstructed fragments, and finite-time $`q`$-boundary evolution on the toroidal ring beyond the $`t = \lvert h\rvert\tau`$ short-time scaling limit. |
| `O-260-1` | 260 | `open` | `packet_260/OPEN.md`, `packet_260/LIMIT.md` | Global smooth existence ($`D > 0`$) of the full $`(3+1)`$D PDE on $`O(L)`$ encounter times through slow-wave contact without small high-gradient blow-up pockets, and simultaneous dynamical measurement of $`D`$, peak gradients, mid-overlap, and window charges. |
| `O-260-2` | 260 | `open` | `packet_260/OPEN.md`, `packet_260/LIMIT.md` | Explicit numerical upper threshold on $`\beta > 0`$ for primitive triangular-cell coercivity at fixed period, and uniformity across multiple transverse cells. |
| `O-260-3` | 260 | `open` | `packet_260/OPEN.md`, `packet_260/PAIR.md` | Energy cost of degree-2 splitting under free transverse cell sizes, very long or non-cap separating boundaries, and min-max mountain-pass energy barriers along dynamical splitting paths. |
| `O-260-4` | 260 | `open` | `packet_260/OPEN.md`, `packet_260/MEETING.md` | Dynamical assembly from degree-2 initial data, late-time fate of the $`\pi`$-rotated middle domain under finite size and subsequent collisions, fixed-length localization, and recurrent cycles. |
| `O-261-1` | 261 | `open` | `packet_261/OPEN.md`, `packet_261/CUSP.md` | Exact energy infimum and minimizer existence at finite incommensurate momentum shifts $`\delta \neq 0`$ (beyond the $`\varepsilon_1 \to 0`$, $`n \to \infty`$ first-order cusp sequence). |
| `O-261-2` | 261 | `open` | `packet_261/OPEN.md`, `packet_261/ORDER.md` | Complete attainability classification of the null boundary $`E = \lvert P_z\rvert`$ for incommensurate periods in the regime $`\lvert p\rvert \ge q^2`$. |
| `O-261-3` | 261 | `open` | `packet_261/OPEN.md`, `packet_261/PAIR.md` | Sharp leading $`\sqrt\beta`$ constant for the moving degree-2 budget excess, comparison between one merged degree-2 region and two separated degree-1 units under rotation, and joint small-rotation / small-$`\beta`$ limits. |
| `O-261-4` | 261 | `open` | `packet_261/OPEN.md`, `packet_261/ORDER.md` | Whether free conservative evolution can shed excess energy into distant regions to dynamically assemble helical minimizers, global regularity beyond integral orbital control, and semi-axis degeneracy / multi-channel resonance effects. |
