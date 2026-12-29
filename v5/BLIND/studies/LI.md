# Study LI

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, and Verification Architecture

All dynamical, static, and variational statements belonging directly to the $`S^2`$ sigma model in this monograph refer strictly to the unmodified, potential-free determinantal Lagrangian density on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$) and its Euclidean counterpart on $`\mathbb{R}^4, S^4, T^4`$,

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(b)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad N(t, x) \in S^2 \subset \mathbb{R}^3,
```

with parameter $`\alpha \ge 0`$, $`c = 1 + 2\alpha`$, and background normalization $`b = 1 - a^2 \in (0, 1]`$ (quiet uniform vacuum $`b = 1, a = 0`$, where $`F_\alpha(1) = (1 + \alpha)/(1 + 2\alpha)`$ and $`F'_\alpha(1) = \frac{1}{2}`$; uniform co-rotating equatorial background $`N_0(t) = R_3(at) e_1`$ with $`\omega_0 = a \in [0, 1)`$). In terms of $`H_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N`$, $`u = \partial_0 N`$, and spatial columns $`J = (\partial_1 N, \partial_2 N, \partial_3 N)`$ in an orthonormal tangent frame of $`T_N S^2`$, $`M = I_2 + J J^{\mathsf{T}}`$, $`A = \det M \ge 1`$, $`v = M^{-1/2} u`$, and $`x = \lvert v\rvert < 1`$, the exact four-dimensional determinantal invariant is

```math
D = -\det H = A(1 - x^2) = 1 + \lvert \nabla N \rvert^2 - \lvert N_t \rvert^2 + \frac{1}{2}\sum_{i,j=1}^3 \lvert \partial_i N \times \partial_j N \rvert^2 - \sum_{i=1}^3 \lvert N_t \times \partial_i N \rvert^2,
```

while in 4D Euclidean signature $`D_E = \det(I_4 + dN^{\mathsf{T}} dN) = 1 + T + C`$ with $`T = \lvert dN\rvert^2`$, $`C = \sum_{\mu < \nu} \lvert \partial_\mu N \times \partial_\nu N\rvert^2 = I_4`$, and normalized conformal integral $`J[N] = \frac{1}{4}\int C`$. Across Packages **182–185**, all auxiliary constructions (lattice chord/tangent discretizations, 3D/4D Monte Carlo ensembles, fixed-cube Hessians, and 2D/3D Cauchy evolutions) use the unmodified action and open admissibility domain $`D > 0`$, with verbatim primary derivations and machine handoffs preserved in `PAPER_LI_PRIMARY_INPUTS.zip`.

Throughout this monograph:
- **Tier I (Continuum Theorems):** Analytical theorems proved from the unmodified action and the explicitly stated mathematical hypotheses, synchronized strictly with the sealed `RESULT.md`, `OPEN.md`, and `REJECTED.md` boundaries.
- **Tier II (Verified Certificates, Tables 1–8):** Every numeric token in every row and column of Tables 1–8 is sign-sensitively bound by `verify_paper_li.py` directly against `PAPER_LI_PRIMARY_INPUTS.zip`, with strict outward-only rounding (`floor` on lower bounds, `ceil` on upper bounds) for certified bounds and brackets.
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 9):** Every rejected reading, failed numerical test, and unclosed continuum or thermodynamic problem across Packages 182–185 is documented explicitly with verified `packet_182..185/` archive provenance.

---

<a id="p182"></a>
## 2. Relative Stress-Energy, Lorentzian $`\pi_4`$ Blow-Out, Lattice Sign Obstruction, and Indefinite Critical Heat-Trace (Package 182)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Canonical Stress-Energy Symmetry, Sign-Indefinite Relative Laboratory Density, Routh Non-Negativity, and Dominant-Energy Dichotomy).**
*In an orthonormal tangent frame at $`N \in S^2`$ on the open domain $`D > 0`$, let $`J = (\partial_1 N, \partial_2 N, \partial_3 N)`$, $`u = \partial_0 N`$, $`M = I_2 + J J^{\mathsf{T}}`$, $`A = \det M \ge 1`$, $`v = M^{-1/2} u`$, $`x = \lvert v\rvert < 1`$, $`c = 1 + 2\alpha`$, $`p^\mu = -2 D F'_\alpha(D)(H^{-1})^{\mu\nu}\partial_\nu N`$, and $`\Pi = p^0 = 2 A F'_\alpha(D) M^{-1} u`$:*
1. *(Exact off-shell symmetry and background-subtracted laboratory energy.) The canonical stress-energy tensor $`T^{\mu\nu} = -p^\mu \cdot \partial^\nu N + \eta^{\mu\nu}\mathcal{L}_\alpha`$ equals*

```math
T^{\mu\nu} = 2 D F'_\alpha(D)\bigl(\eta^{\mu\nu} - (H^{-1})^{\mu\nu}\bigr) + \eta^{\mu\nu}\mathcal{L}_\alpha, \qquad T^{0i} = -\Pi \cdot J_i,
```

   *which is symmetric off-shell and coincides with background-metric variation at fixed $`b`$. The background-subtracted laboratory energy density $`T_{\mathrm{sub}}^{00}`$, given by $`c\,T_{\mathrm{sub}}^{00} = A/\sqrt{D} + \alpha(2A - D) - [b^{-1/2} + \alpha(2 - b)]`$, is strictly increasing in $`x^2`$ at fixed $`J`$ from $`m(A) = (\sqrt{A} + \alpha A - b^{-1/2} - \alpha(2 - b))/c`$ to $`\infty`$. For every $`b \in (0, 1)`$, $`m(1) < 0`$, a unique threshold $`A_c > 1`$ solves $`\sqrt{A_c} + \alpha A_c = b^{-1/2} + \alpha(2 - b)`$, and for every $`A < A_c`$ a unique sphere $`x = x_c(A)`$ separates the interior region $`T_{\mathrm{sub}}^{00} < 0`$ from $`T_{\mathrm{sub}}^{00} > 0`$ (with $`T_{\mathrm{sub}}^{00} = 0`$ only at $`u = 0`$ when $`A = A_c`$, and strictly positive when $`A > A_c`$). As $`b \uparrow 1`$, $`A_c \to 1`$ and $`m(1) \uparrow 0`$ with unique zero jet $`J = 0, u = 0`$ up to $`N \in S^2`$.*
2. *(Global Routh non-negativity and exact zero locus.) Let $`k = e_3 \times N`$, $`w = \omega_0 k`$ ($`\omega_0^2 = 1 - b`$), and $`H_R = (u - w)\cdot\Pi + F_\alpha(D) - F_\alpha(b)`$. Because the velocity Hessian $`\mathcal{L}_{uu} = 2 A F'_\alpha M^{-1} - 4 A^2 F''_\alpha (M^{-1}u)(M^{-1}u)^{\mathsf{T}}`$ is strictly positive definite on the convex velocity ellipsoid $`D > 0`$ containing $`w`$,*

```math
H_R \ge F_\alpha(D(w)) - F_\alpha(b) \ge 0, \qquad D(w) = (1 - \lvert w\rvert^2)\det\!\left[I + J^{\mathsf{T}}\!\left(I + \frac{w w^{\mathsf{T}}}{1 - \lvert w\rvert^2}\right)J\right] \ge 1 - \lvert w\rvert^2 \ge b,
```

   *uniformly on all jets (including the poles $`N = \pm e_3`$ where longitude is degenerate). For every rotating background $`0 < b < 1`$ ($`\omega_0 \neq 0`$), equality $`H_R = 0`$ holds if and only if $`J = 0`$, $`N_3 = 0`$, and $`u = w`$ (the spatially uniform co-rotating equatorial orbit); on $`J = 0`$, both poles $`N = \pm e_3`$ with $`u = 0`$ are saddles, while on $`J \neq 0`$ there are no critical jets ($`\inf H_R = 0`$ unattained). On the quiet vacuum $`b = 1`$ ($`w = 0`$), every constant map ($`J = u = 0`$) achieves $`H_R = 0`$.*
3. *(Quiet-vacuum dominant-energy bound vs. $`D \downarrow 0`$ and $`b < 1`$ behavior.) At $`b = 1`$, for all $`\alpha \ge 0`$ and all admissible jets with $`E = T^{00} > 0`$, $`\lvert P\rvert \le E`$ holds identically, with supremum `1` attained if and only if $`\mathrm{rank}(J) = 1`$, $`v`$ aligns with the leading left singular vector, and $`x = \sqrt{1 - 1/A}`$ (equivalently $`u \parallel J_i`$ and $`\lvert u\rvert^2 = \sum \lvert J_i\rvert^2`$: a Minkowski-null rank-1 jet with $`D = 1`$). In the limit $`D \downarrow 0`$ at fixed $`\alpha \ge 0`$, $`\lvert P\rvert/E = \lvert J^{\mathsf{T}} M^{-1/2} v\rvert + O((1 + \alpha)\sqrt{D})`$ uniformly in $`A \ge 1`$, realizing every limit in $`[0, 1]`$ depending on the slope and velocity direction. For $`b < 1`$, choosing $`v`$ along a small rank-1 slope with $`A < A_c`$ on the zero surface $`T_{\mathrm{sub}}^{00} = 0`$ gives $`\lvert P\rvert > 0`$, so $`\lvert P\rvert / T_{\mathrm{sub}}^{00}`$ is unbounded near that surface.*

**Theorem 2.2 (Mandatory Lorentzian Homothety Blow-Out of Nontrivial $`\pi_4(S^2)`$ Maps and Tightened Two-Sided Continuum Bracket for $`j_*`$ on Round $`S^4`$).**
1. *(Exact 4D scaling polynomial and mandatory exit from $`D > 0`$.) For a scaled field $`n(y) = \tilde{N}(y)`$ with $`U = n_0`$, $`J_i = n_i`$, $`A_i = U \wedge J_i`$, $`B_i = k \wedge J_i`$, $`C_s = \sum_{i < j}(J_i \wedge J_j)^2`$, and $`T_s = \sum \lvert J_i\rvert^2`$, the Lorentzian invariant satisfies*

```math
\rho^4 D = C_s - \sum_{i=1}^3 A_i^2 - 2\rho\omega_0 \sum_{i=1}^3 A_i B_i + \rho^2\!\left(T_s - \lvert U\rvert^2 - \omega_0^2\sum_{i=1}^3 B_i^2\right) - 2\rho^3\omega_0\,U\cdot k + \rho^4(1 - \omega_0^2\lvert k\rvert^2),
```

   *whereas the formal Euclidean jet replacement $`v_\tau = \rho^{-1}U + \zeta k`$ ($`\zeta = -i\omega_0`$ or $`\zeta = \omega_E`$) has leading quartic coefficient $`C = C_s + \sum A_i^2`$ independent of the background $`b`$. For every smooth nontrivial representative of $`\pi_4(S^2)`$ on compactified $`S^4`$ (or any smooth map with a compact regular preimage surface), choosing a regular value distinct from the value at infinity produces a nonempty compact smooth 2-surface whose time coordinate attains a maximum. At that maximum, $`dt`$ lies in the 2D conormal space spanned by $`dn`$, forcing $`\mathrm{rank}(d_{\mathrm{spatial}} n) = 1`$, $`C_s = 0`$, and $`\sum A_i^2 > 0`$. Consequently, no simultaneous 4D homothety $`\rho \downarrow 0`$ of a fixed smooth nontrivial representative stays inside $`D > 0`$ for any fixed background $`\lvert\omega_0\rvert < 1`$, with necessary scale bound*

```math
\rho > \frac{\lvert U_\perp\rvert}{1 + \lvert\omega_0\rvert\lvert k_\perp\rvert}.
```

   *On the explicit suspended quaternionic generator $`q = \cos f + H\sin f`$ ($`f(1) = \pi/2, f'(1) = 1`$), at $`y_0 = y_1 = 1/\sqrt{2}, y_2 = y_3 = 0`$ on the quiet background, $`D = 1 - 64/\rho^4`$ identically.*
2. *(Improved analytical lower bound and rational Bernstein upper certificate for $`j_*`$ on round $`S^4`$.) Let $`J[N] = \frac{1}{4}\int_{S^4} C`$ and $`j_* = \inf J`$ over the nontrivial class of $`\pi_4(S^2) = \mathbb{Z}_2`$ (for the full determinant coefficient $`\int I_4 = \int C`$, both sides below multiply by `4`). Optimizing the $`SO(3)`$ Coulomb-gauge continuation barrier along $`tA`$ up to $`s \uparrow 2/\sqrt{3}`$ (with $`L = d^*G_2`$ $`L^p`$-bootstrap via $`\|L\|_{2\to 4} \le 1/\sqrt{2}`$ and $`\|L\|_{3\to 12} < \infty`$, yielding $`C^0`$ compactness and conformal-averaging contraction for every $`\varepsilon < \sqrt{2}s - s^2/\sqrt{3}`$) improves the Paper L lower bound (`4.60805`) to*

```math
j_* \ge \frac{2\pi^2}{3}\left(2\sqrt{\frac{2}{3}} - \frac{4}{3\sqrt{3}}\right)^2 > 4.90257.
```

   *Combining the 9-parameter quaternionic axis twist $`\chi = \sin f\,xw\sum_{i,j=0}^2 d_{ij} X^i Y^j`$ with a 6-parameter positive target-area stretch $`g(h) = 1 + \sum_{r=1}^6 g_r(h^r - \langle h^r\rangle)`$ (rational denominator `16384`), exact Bernstein bounds $`L = 2861/4096 \le T \le U = 1011/1024`$, the degree-8 rational majorant $`1/T \le \sum_{i=0}^7 u^i/m + u^8/L`$ ($`m = (L + U)/2, u = 1 - T/m`$), $`\pi^2 < (355/113)^2`$, and $`O(\delta^4)`$ smooth end-collar cutoffs improves the Paper L upper certificate (`781.979338`) to the two-sided continuum bracket*

```math
4.90257 < \frac{2\pi^2}{3}\left(2\sqrt{\frac{2}{3}} - \frac{4}{3\sqrt{3}}\right)^2 \le j_* \le 781.939863.
```

**Theorem 2.3 (4D Lattice Open-Line Orientation, Exact $`\beta = 0`$ Spinor Correlator, and Full-Ensemble $`\pi_4(S^2)`$ Sign Obstruction).**
*For the 4D periodic chord-star lattice model with unit Hopf lifts $`z_x \in S^3`$ and link phases $`U_{xy} = \langle z_x, z_y\rangle / \lvert\langle z_x, z_y\rangle\rvert`$:*
1. *(Gauge-invariant open-line orientation and exact $`\beta = 0`$ law.) Under local $`U(1)`$ rotations $`z_x \mapsto e^{i\chi_x}z_x`$, the naive product $`(z_x^\dagger z_y)\prod U_{x\to y}`$ carries phase $`e^{2i(\chi_y - \chi_x)}`$ and averages identically to `0` at $`x \neq y`$, whereas the gauge-invariant correlator $`C_z(r) = \mathrm{Re}[(z_x^\dagger z_y)\,\overline{\prod U_{x\to y}}]`$ along any simple path of length $`r`$ satisfies $`C_z(r) = (2/3)^r`$ exactly at $`\beta = 0`$ (correlation length $`\xi = 1/\log(3/2)`$ despite complete statistical independence of the base spins $`N_x`$). On each 3-cube with non-vanishing link overlaps, $`dF/(2\pi) \in \mathbb{Z}`$.*
2. *(Positive Gibbs measure of singular Freudenthal simplices.) For every finite coupling $`\beta \ge 0`$ and every finite torus size $`L`$, small open neighborhoods of the four vertices of a regular inscribed tetrahedron on $`S^2`$ yield a strictly positive Gibbs probability that a tetrahedral face of the Freudenthal subdivision contains the origin strictly inside its convex hull, rendering radial normalized affine interpolation singular. Consequently, without an externally added rule on singular configurations, the full-ensemble average $`\pi_4(S^2)`$ topological sign is undefined (and silently excluding singular samples biases the denominator). Per-simplex linear-to-pole contraction certifies trivial sign `+1` strictly beyond the single-spherical-cap criterion.*

**Theorem 2.4 (Exact Integral Heat-Trace $`\langle a_2\rangle`$ on Rank-2 Critical Maps, Universal Indefinite Sign for Every $`\alpha \ge 0`$, $`S^3`$-Lift $`P`$-Odd Non-Descent, and Cap Non-Criticality).**
1. *(Matrix Seeley recursion and exact $`\alpha = 0`$ critical-point expansion.) On the exact 1D periodic rank-2 Euclidean critical family $`\theta(x), \varphi = ky`$ (turning point $`\theta = \pi/2 - \varepsilon`$, $`l = \theta'`$, $`j = k\sin\theta`$, $`A = 1 + l^2`$, $`B = 1 + j^2`$, $`D = AB`$), the exact volume-averaged 4D heat-trace coefficient is given for all $`(k, \varepsilon, \alpha)`$ by the finite matrix Seeley recursion $`B_{-1} = 0`$, $`B_0 = (t + P_2)^{-1}`$, $`B_h = B_0(L_n B_{h-1} + P_0 B_{h-2})`$, $`\langle a_2\rangle = \mathrm{avg}_x\,\mathrm{avg}_{S^3}\int_0^\infty \mathrm{tr}\,B_4(x, n, t)\,dt`$. At $`\alpha = 0`$, minimal-submanifold congruence preserves the integrated critical coefficient and yields the exact 1D quadrature $`\langle a_2\rangle = \mathrm{avg}_x \sqrt{AB}[\sum(E_i + K/3)^2/2 + K^2/45 - (\Omega')^2/(3AB)]`$, whose small-amplitude expansion is*

```math
\Delta\langle a_2\rangle = \varepsilon^2\,\frac{k^4(k^2 - 4/3)}{2(1 + k^2)^{5/2}} + O(\varepsilon^4),
```

   *and at the threshold $`k^2 = 4/3`$ the exact Taylor coefficients in $`v = \sin^2\varepsilon`$ are $`(8\sqrt{21}/147,\; 0,\; -404\sqrt{21}/108045)`$, strictly negative at fourth order and shifting the local zero-response curve to $`k^2 = 4/3 + (101/630)\varepsilon^2 + O(\varepsilon^4)`$.*
2. *(Exact small-amplitude sign indefiniteness for every $`\alpha \ge 0`$.) Using the exact spherical-average logarithmic-trace expansion in $`r = \sqrt{1 - q}`$ ($`q = -2hk^2/c`$, $`r \in [1/\sqrt{B}, 1]`$), rational Bernstein enclosures of $`P_4(r)/P_3(r)`$ certify that at $`k = 3/4`$ ($`r \in [4/5, 1]`$) the $`O(\varepsilon^2)`$ coefficient is strictly negative (Bernstein numerator in $`[-43225677, -17902080]`$, denominator in $`[448000000, 637875000]`$), while at $`k = 24/7`$ ($`r \in [7/25, 1]`$) it is strictly positive (numerator in $`[1162268835840, 5160417804288]`$, denominator in $`[937890625000, 11200000000000]`$). Hence **for every $`\alpha \ge 0`$, $`\Delta\langle a_2\rangle`$ attains both signs** on exact small-amplitude inhomogeneous critical solutions (with at least one zero between $`k = 3/4`$ and $`k = 24/7`$), and also changes sign in $`\alpha`$ at fixed $`k = 2`$ (positive at $`\alpha = 0.1`$, negative at $`\alpha = 1`$, with finite-amplitude sign reversal between $`\varepsilon = 0.15`$ and $`\varepsilon = 0.45`$).*
3. *($`S^3`$-lift $`P`$-odd non-descent and geodesic-cap non-criticality.) Under $`a \mapsto a + d\chi`$, the $`S^3`$ 3-form changes by $`d\chi \wedge N^*\omega`$, shifting both $`\det G`$ and the sign of $`J^0`$ at fixed $`(N, dN)`$; thus the smooth $`P`$-odd $`SO^+`$-invariant $`\mathrm{sgn}(J^0)\exp(-1/\det G)`$ of Paper L (Theorem 3.2) is a genuine non-divergence variational term on $`S^3`$ that does not descend to $`S^2`$, where every first-order $`P`$-odd $`SO^+`$-scalar vanishes identically. Inside any geodesic cap of radius $`< \pi/2`$, radial target contraction $`(\theta, \varphi) \mapsto (t\theta, \varphi)`$ ($`0 < t < 1`$) strictly reduces both principal stretches, proving that every nonconstant smooth finite-energy map in the cap has a strict descent direction ($`\inf W = 0`$ unattained, no critical map or saddle in the 3-bump $`H = 0`$ cap family with free amplitude); spatially, dilation $`N(x/\lambda)`$ gives $`(1 + 2\alpha)W'|_{\lambda=1} = \int[(3 + 2T + C - 3\sqrt{1 + T + C})/\sqrt{1 + T + C} + \alpha(T - C)]\,dx > 0`$ for every nonconstant map when $`\alpha = 0`$ or $`C \equiv 0`$ (leaving rank-2 non-cap $`H = 0`$ critical points at $`\alpha > 0`$ open).*

### Tier II — Primary-Verified Data Tables (Package 182)

#### Table 1. Package 182: Tightened Two-Sided $`S^4`$ Bracket for $`j_*`$, Critical $`k^2 = 4/3`$ Heat-Trace, and Uniform in $`\alpha`$ Sign Certificates

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Outward Bound |
|---|---|---|---|---|
| Improved analytical $`S^4`$ lower bound | $`s \uparrow 2/\sqrt{3}`$, $`J = \frac{1}{4}\int C`$ | exact `4.9025734353` | outward floor $`j_* \ge 4.902573`$ | strict $`j_* > 4.90257`$ |
| Extended 4D V100 trial (`order 36 / 64`) | `9` twist $`d_{ij}`$, `6` stretch $`g_r`$ | `36`: `781.9397106371`, `64`: `781.9397106371` | $`\min g = 0.72303059`$ | $`T \in [2861/4096, 1011/1024]`$ |
| Degree-8 rational upper certificate | $`\pi^2 < (355/113)^2`$, $`1/T`$ majorant | exact float `781.9398628339` | outward ceil $`j_* \le 781.939863`$ | integer ceil `781939863` / `10^{6}` |
| Pure-root $`a_2`$ critical point (`k^2 = 4/3`) | $`v = \sin^2\varepsilon`$, $`\alpha = 0`$ | $`v^0 = 0.2493918746`$, $`v^1 = 0`$ | $`v^2 = -0.0171350880`$ | slope `101/630` = `0.1603174603` |
| Uniform Bernstein $`a_2`$ (`k = 3/4`, all $`\alpha \ge 0`$) | $`r \in [4/5, 1]`$, deg `4` / `3` | num `[-43225677, -17902080]` | den `[448000000, 637875000]` | strictly negative for all $`\alpha \ge 0`$ |
| Uniform Bernstein $`a_2`$ (`k = 24/7`, all $`\alpha \ge 0`$) | $`r \in [7/25, 1]`$, deg `4` / `3` | num `[1162268835840, 5160417804288]` | den `[937890625000, 11200000000000]` | strictly positive for all $`\alpha \ge 0`$ |
| Certified small $`\varepsilon`$ slope (`alpha = 0.1`) | $`k = 1, 2, 3`$ (outward) | $`k = 1`$: `[-0.04855573, -0.04855572]` | $`k = 2`$: `[0.22010864, 0.22010865]` | $`k = 3`$: `[0.61375178, 0.61375179]` |
| Certified small $`\varepsilon`$ slope (`alpha = 1.0`) | $`k = 1, 2, 3`$ (outward) | $`k = 1`$: `[-0.09096271, -0.09096270]` | $`k = 2`$: `[-0.00722365, -0.00722364]` | $`k = 3`$: `[0.25929557, 0.25929558]` |
| Finite-amplitude reversal (`k = 2, alpha = 1.0`) | $`\varepsilon = 0.15`$ vs $`0.45`$ (`96` nodes) | base `0.71554175`, $`\Delta(0.15) = -0.00010790`$ | $`\Delta(0.45) = 0.00167696`$ | sign reverses in finite $`\varepsilon`$ |

#### Table 2. Package 182: 4D Compact-Torus Susceptibility Peaks, Scaling Exponents, Loop Fits, and Per-Simplex Sign Certificates

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Status |
|---|---|---|---|---|
| 4D susceptibility peak (`L = 8`) | $`\alpha = 0`$ vs $`0.003095`$ | $`\alpha = 0`$: $`\beta = 0.39375`$, $`\chi = 8.795362 \pm 1.095990`$ | $`\alpha = 0.003095`$: $`\beta = 0.3875`$, $`\chi = 8.218610 \pm 1.051577`$ | defect/loop slope `[0.39375, 0.4]` |
| 4D susceptibility peak (`L = 12`) | $`\alpha = 0`$ vs $`0.003095`$ | $`\alpha = 0`$: $`\beta = 0.3875`$, $`\chi = 16.511235 \pm 1.841962`$ | $`\alpha = 0.003095`$: $`\beta = 0.3875`$, $`\chi = 19.188850 \pm 4.076117`$ | shift within error bands |
| 4D susceptibility peak (`L = 16`) | $`\alpha = 0`$ vs $`0.003095`$ | $`\alpha = 0`$: $`\beta = 0.39375`$, $`\chi = 19.857995 \pm 2.808966`$ | $`\alpha = 0.003095`$: $`\beta = 0.3875`$, $`\chi = 24.565643 \pm 5.011847`$ | no split window resolved |
| Effective $`\chi_{\max}`$ scaling (`alpha = 0`) | `8 -> 12` vs `12 -> 16` | `8 -> 12`: `1.553319` $`\pm`$ `0.582462` | `12 -> 16`: `0.641561` $`\pm`$ `0.879480` | asymptotic exponent open |
| Effective $`\chi_{\max}`$ scaling (`alpha = 0.003095`) | `8 -> 12` vs `12 -> 16` | `8 -> 12`: `2.091248` $`\pm`$ `0.839460` | `12 -> 16`: `0.858654` $`\pm`$ `1.447569` | asymptotic exponent open |
| Creutz ratios & loop fit (`L = 16, beta = 0.5`) | $`\alpha = 0`$, `10` rectangles | $`\chi_{22} = 0.004330 \pm 0.000086`$, $`\chi_{44} = 0.000012 \pm 0.000224`$ | 4-param $`\sigma = -0.000183 \pm 0.000135`$, RMS `0.000145` | area RMS `0.038682`, perim `0.000395` |
| Singular-simplex census (`beta = 0.1, alpha = 0`) | $`L = 4`$ and $`L = 6`$ (`detail`) | `128` / `128` singular on both starts (`L = 4`) | `128` / `128` singular on both starts (`L = 6`) | full-ensemble sign undefined |
| Per-simplex pole contraction (`L = 6, beta = 1.2`) | $`\alpha = 0`$, `16` samples/start (`prism`) | single cap certifies `0` and `1` of `16` | per-simplex certifies `16` and `16` of `16` | $`M = 0.829596, 0.830000`$, sign `+1` |

---

<a id="p183"></a>
## 3. Higher-Hopf Saddle Descents, 1+1/2+1 Breakdown and Weak Closure, Radial Excess, and Rotating Infinite Index (Package 183)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Point-Group Orientation Rule, Finite-Cube Weak Hopf Closure for $`\alpha > 0`$, and Open-Space Hessian Ceiling).**
1. *(No improper spatial symmetries at $`H \neq 0`$.) Any spatial reflection or improper orthogonal map ($`\det R = -1`$) reverses the sign of $`H`$, whereas every target isometry $`O \in O(3)`$ of degree $`\pm 1`$ multiplies $`H`$ by $`(\deg O)^2 = +1`$. Therefore no full-field symmetry of a map with $`H \neq 0`$ can have an improper spatial part. Furthermore, any joint symmetry must commute with the center-of-energy second-moment tensor; when all three eigenvalues are simple, the spatial subgroup is contained in $`D_2`$ (identity and three $`\pi`$-rotations around principal axes).*
2. *(Weak Hopf closure on a fixed cube for $`\alpha > 0`$.) On a fixed bounded cube with constant vacuum exterior and $`\alpha > 0`$, uniform boundedness of static energy controls $`\|\nabla N\|_{L^2}`$ and $`\|B\|_{L^2}`$ ($`B_i = \frac{1}{8\pi}\varepsilon_{ijk} N \cdot (\partial_j N \times \partial_k N)`$). Along any energy-bounded sequence of smooth maps, a subsequence converges strongly in $`L^2`$ and weakly in $`H^1`$, every $`2 \times 2`$ minor converges distributionally and weakly in $`L^2`$, and the Coulomb primitive $`A = \mathrm{curl}(-\Delta)^{-1}B`$ satisfies $`\|\nabla A\|_2 \le \|B\|_2`$ and converges strongly in $`L^2`$, preserving $`H = \int A \cdot B`$ in the weak limit (on expanding cubes, tightness is additionally required).*
3. *(Open-space Hessian ceiling and finite-cube Schur-complement lower bound.) For any smooth quiet stationary map on $`\mathbb{R}^3`$ with decaying derivatives, localized far-field wavepackets orthogonalized against finitely many localized zero modes give $`O(R^{-2})`$ Rayleigh quotients, so the lower edge of the full Hessian on the $`L^2`$-orthogonal complement is always $`\le 0`$. On a finite cube, if $`Z`$ is the unique unit exact target-rotation generator with residual $`\varepsilon = \|HZ\|`$ and $`\delta > \varepsilon`$ is a lower bound on the principal minor deleting the maximal coordinate of $`Z`$, then every unit $`v \perp Z`$ obeys*

```math
v^{\mathsf{T}} H v \ge \delta - \frac{\varepsilon^2}{\delta - \varepsilon} \qquad (\delta > \varepsilon).
```

**Theorem 3.2 (1+1 Characteristic Breakdown Scaling, Negative $`\alpha`$-Derivative $`T'_*(0) < 0`$, and 2+1 Weak Degree Closure for $`\alpha > 0`$).**
1. *(Exact 1+1 regularity breakdown for $`A = 1.12`$ at $`\alpha = 0`$ and $`\alpha = 0.003095`$.) For counter-propagating equatorial bump waves $`m(x) = A\exp(-z^2/(1 - z^2))`$ ($`z = (x - 2)/h_0, h_0 = 1.35, A = 1.12, e = 0.65`$), log-concavity of $`m`$ in conformal coordinate $`d\sigma = (1 + m^2)\,dx`$ fixes the unique first pure-root ($`\alpha = 0`$) zero of $`D`$ on the center line at*

```math
\xi_* = 2 - h_0\sqrt{\frac{\log A}{1 + \log A}}, \qquad T_* = \xi_* + \int_e^{\xi_*} m(x)^2\,dx = 1.8982461812\ldots
```

   *For $`\alpha > 0`$, characteristic label coordinates $`(\xi, \eta)`$ yield the linear Goursat equation $`t_{\xi\eta} = A_1 t_\xi + B_1 t_\eta`$ with $`\lvert A_1\rvert \le 12\alpha u\lvert v'\rvert`$, $`\lvert B_1\rvert \le 12\alpha v\lvert u'\rvert`$. At $`\alpha = 0.003095`$, label overlap is excluded up to $`t \le 2`$ ($`t_\xi, t_\eta > 0.30`$), the characteristic square reaches the threshold $`uv = p_c(\alpha)^2`$ before $`t < 1.99`$, and at the first contact time $`T_*`$ (both $`\alpha = 0`$ and $`\alpha = 0.003095`$):*

```math
D_{\min}(t) \asymp (T_* - t)^2, \qquad \|dN\|_\infty = O(1), \qquad \|d^2 N\|_\infty \asymp (T_* - t)^{-1},
```

   *with exact central blow-up coefficient $`\lvert\varphi_{xx}\rvert(T_{\mathrm{axis}} - t) \to 1`$. Differentiating at $`\alpha = 0`$ ($`p_c'(0) = -1/2`$, $`x_0 = m^{-1}(1)`$) gives the exact first variation*

```math
T'_*(0) = -\frac{1}{m'(x_0)} + \int_e^{x_0} \frac{2 m^2(m^3 + 3m^2 + 5m - 1)}{(1 + m)^3}\,dx = -1.11241604\ldots < 0.
```

2. *(2+1 weak degree preservation for $`\alpha > 0`$ vs. pure-root bubbling and $`D`$-blow-out.) In 2+1 quiet dynamics ($`j = \lvert\partial_1 N \times \partial_2 N\rvert`$), velocity convexity gives the exact local bound $`w \ge j + \frac{\alpha}{1 + 2\alpha} j^2`$ and, on every measurable region $`U`$ with oriented-area integral $`S_U = \lvert\int_U N \cdot (\partial_1 N \times \partial_2 N)\rvert`$,*

```math
W_U \ge S_U + \frac{\alpha}{1 + 2\alpha}\,\frac{S_U^2}{\lvert U\rvert}.
```

   *Consequently, for every $`\alpha > 0`$, any energy-bounded sequence of admissible 2D slices on $`T^2`$ (or on $`\mathbb{R}^2`$ with uniform tightness of $`j\,dx`$) preserves integer degree in the weak $`H^1_{\mathrm{loc}}`$ limit, ruling out point-bubble degree loss; by contrast, at $`\alpha = 0`$ scaled stereographic maps $`2\lambda/(r^2 + \lambda^2)`$ concentrate $`4\pi\delta_0`$ at constant energy $`4\pi`$. In 2D unit degree on $`\mathbb{R}^2`$, $`\inf W = 4\pi`$ for all $`\alpha \ge 0`$, attained at every finite $`\lambda > 0`$ for $`\alpha = 0`$ and unattained for every $`\alpha > 0`$ ($`W(\lambda) = 4\pi + 16\pi\alpha/[3(1 + 2\alpha)\lambda^2]`$). Nevertheless, weak degree preservation does not prevent loss of classical regularity: extending the 1D $`A = 1.12`$ collision by a smooth cutoff $`\chi(y) \equiv 1`$ on $`\lvert y\rvert \le 3`$ produces finite-energy degree-0 2D data with $`D \ge 1`$ initially that cannot remain smooth with $`D > 0`$ past $`T_* < 2`$ by finite propagation speed $`\le 1`$.*

**Theorem 3.3 (Exact Dirichlet Excess Identity, Radial Shell Chord-vs-Tangent Tail, and Spherical-Layer $`\mathbb{Z}/(2\lvert Q\rvert)`$ Classification).**
1. *(Pointwise comparison with Dirichlet energy.) For spatial principal squared slopes $`\lambda_1, \lambda_2 \ge 0`$ ($`T = \lambda_1 + \lambda_2`$, $`C = \lambda_1\lambda_2`$, $`A = (1 + \lambda_1)(1 + \lambda_2)`$),*

```math
1 + \frac{T}{2} - \sqrt{A} = \frac{(\lambda_1 - \lambda_2)^2}{4(1 + T/2 + \sqrt{A})} \ge 0, \qquad F_\alpha(A) - F_\alpha(1) = \frac{T}{2} + \frac{\alpha C - (\lambda_1 - \lambda_2)^2/8}{1 + 2\alpha} + O(T^3),
```

   *with equality iff $`\lambda_1 = \lambda_2`$ (so for $`\alpha > 0`$ the quartic correction changes sign with jet anisotropy).*
2. *(Radial hedgehog shell and summable chord-minus-tangent excess.) On $`a_0 \le r \le R`$, the exact continuum energy of $`N = x/r`$ is $`4\pi[R - a_0 + \frac{\alpha}{1 + 2\alpha}(a_0^{-1} - R^{-1})]`$ (linear coefficient $`4\pi`$ for all $`\alpha`$). On the unit cubic lattice, unprojected chord stars $`h_{\mathrm{ch}} = h_t + v v^{\mathsf{T}}`$ carry a strictly positive third minor (exact eigenvalues $`(4/3, 4/3, 4/3)`$ vs tangent $`(4/3, 4/3, 0)`$ at the central cell) and pointwise excess density $`(1 + \sum_i n_i^4)/(8 r^4) + O(r^{-5})`$, yielding an absolutely convergent lattice-sum difference whose exterior tail beyond radius $`R`$ is $`4\pi/(5R) + O(R^{-2})`$ independently of $`\alpha`$.*
3. *(Homotopy classification of thick spherical layers.) For maps $`S^2 \times [0, 1] \to S^2`$ with fixed degree $`Q`$ boundary maps, the evaluation-fibration sequence $`\pi_2(S^2) \xrightarrow{[\iota_2, Q\iota_2]} \pi_1(\mathrm{Map}_{*,Q}) \simeq \pi_3(S^2) \to \pi_1(\mathrm{Map}_Q) \to 0`$ has Whitehead-product image $`2Q\mathbb{Z}`$, so layer homotopy classes are classified exactly by $`H \bmod 2\lvert Q\rvert`$ (a $`\mathbb{Z}/(2\lvert Q\rvert)`$-torsor when the two boundary maps differ), whereas pinning one radial ray restores the based mapping space and classifies layers by $`\mathbb{Z}`$.*

**Theorem 3.4 (Dipole Form-Factor Non-Analyticity and Super-Algebraic Decay; Super-Threshold Rotating Infinite Static Index).**
1. *(Small $`Q`$ cubic cusp and large $`Q`$ super-algebraic decay.) For any smooth quiet stationary profile on $`\mathbb{R}^3`$ whose far field obeys the differentiated dipole decay $`\partial N = \partial(d\cdot y/\lvert y\rvert^3) + o(r^{-3})`$ ($`\bar{w} = C/r^6 + o(r^{-6})`$ with $`C = \|d\|_F^2`$), the full spherical form factor $`f(Q) = \int w\,\mathrm{sinc}(Q\lvert x - x_0\rvert)\,dx / W`$ satisfies*

```math
f(Q) = 1 - \frac{\langle r^2\rangle}{6}Q^2 + \frac{\pi^2 C}{12 W}\lvert Q\rvert^3 + o(\lvert Q\rvert^3) \qquad (Q \to 0),
```

   *ruling out even analytic continuation across $`Q = 0`$ when $`C > 0`$; moreover, scaled elliptic $`W^{2,p}`$ and Schauder estimates on nested annuli give $`\partial^k w = O(r^{-6-k}) \in L^1`$ for every fixed $`k \ge 0`$, proving super-algebraic decay $`\lvert f(Q)\rvert \le C_k \lvert Q\rvert^{-k}`$ as $`Q \to \infty`$ (excluding any nonzero algebraic power tail). Hard radial truncation at $`R`$ adds an oscillatory boundary artifact $`-4\pi R\bar{w}(R)\cos(QR)/(W_R Q^2) + O(Q^{-3})`$.*
2. *(Rotating ellipticity threshold and infinite static index at $`\lvert\omega\rvert > 1`$.) For relative equilibria $`N(t, x) = R_3(\omega t)n(x)`$ with vacuum pole $`e_3`$ at infinity, the spatial block of the first inverse metric $`g^{-1}`$ ($`g = \eta + dN^{\mathsf{T}} dN`$) is positive definite iff $`g_{00} < 0`$, guaranteeing strict ellipticity of both polarizations for $`\lvert\omega\rvert < 1`$. For $`H \neq 0`$, surjectivity onto $`S^2`$ guarantees an equatorial preimage where $`g_{00} = \omega^2 - 1`$; whenever $`\lvert\omega\rvert > 1`$, an open region has a negative spatial polarization in the regular jet, and localized high-frequency wavepackets $`\chi v\sin(K\xi\cdot x)`$ on disjoint balls inside that region prove that **every regular smooth rotating critical profile with $`H \neq 0`$ and $`\lvert\omega\rvert > 1`$ has infinite static Morse index** (without settling the full gyroscopic pencil $`K + \lambda G + \lambda^2 M`$ or existence of such a smooth super-threshold critical map).*

### Tier II — Primary-Verified Data Tables (Package 183)

#### Table 3. Package 183: Higher-Hopf ($`H = 2, 3, 4`$) Free Ratios, Saddle Descents, Layer-Factored Full-Hessian Bounds, and Isometry Equivalence

| Sector / Profile | Grid & Coupling ($`L, h, \alpha`$) | Work $`W`$ & Ratio $`W/W_1`$ | Bare Bracket / Max Residual | Layer-Factored Bound on $`v \perp Z`$ / Match |
|---|---|---|---|---|
| Free $`H = 2, 3, 4`$ (`two`) | `L = 12, h = 0.5`, $`\alpha = 0.003095`$ | $`W/W_1`$: `1.66748`, `2.32520`, `2.91206` | res `1.489e-03`, `2.865e-04`, `1.959e-06` | $`W`$: `36.97748`, `51.56285`, `64.57676` |
| Free $`H = 2, 3, 4`$ (`two`) | `L = 12, h = 0.5`, $`\alpha = 0.1`$ | $`W/W_1`$: `1.62536`, `2.26838`, `2.87811` | res `1.055e-03`, `1.712e-02`, `1.016e-06` | $`W`$: `198.77349`, `277.41200`, `351.97804` |
| Octahedral $`H = 4`$ saddle & exits | `L = 12, h = 0.6`, $`\alpha = 0.003095`$ | saddle `89.64565` (`3.92370`) | exits `2.90645`, `2.91120` (res `< 1.0e-06`) | `48`-class mismatch `0.180530` |
| Free $`H = 2`$ (dual factorization) | `L = 10, h = 1.0`, $`\alpha = 0.01`$ | $`W = 77.537346`$ | res `6.082e-07` (`term`) / `8.979e-07` (`slab`) | floor `0.00046615` (`term`) / `0.00046679` (`slab`) |
| Free $`H = 3`$ (`slab`) | `L = 10, h = 0.8`, $`\alpha = 0.003095`$ | $`W = 56.388044`$ (`2.31282`) | res `8.913e-07`, bare `[0.0, 2.44141e-07]` | outward floor `0.00062939` |
| Two-comp $`H = 4`$ saddle $`\to`$ exit | `L = 12, h = 0.8`, $`\alpha = 0.003095`$ | `72.000790` $`\to`$ `71.171436` | saddle `[-0.02008916, -0.02008889]` | exit outward floor `0.00072656` |
| Two-comp $`H = 4`$ saddle $`\to`$ exit | `L = 12, h = 0.8`, $`\alpha = 0.01`$ | `129.702662` $`\to`$ `128.224932` | saddle `[-0.01954339, -0.01954312]` | exit outward floor `0.00096508` |
| Two-comp $`H = 4`$ saddle $`\to`$ exit | `L = 12, h = 0.8`, $`\alpha = 0.1`$ | `397.942996` $`\to`$ `393.411023` | saddle `[-0.01624408, -0.01624382]` | exit outward floor `0.00083813` |
| Two-comp $`H = 4`$ saddle $`\to`$ exit | `L = 12, h = 0.6`, $`\alpha = 0.003095`$ | `66.912227` $`\to`$ `66.404281` | saddle `[-0.01080318, -0.01080291]` | exit floor `0.00066528`; pair match `5.551e-07` |
| Two-comp $`H = 4`$ exits (`h = 0.6`) | `L = 12, h = 0.6`, $`\alpha = 0.01, 0.1`$ | `119.469089` (`0.01`), `363.623605` (`0.1`) | res `1.947e-06`, `1.064e-06` | floor `0.00089648` (`0.01`), `0.00020141` (`0.1`) |

#### Table 4. Package 183: 1+1 Characteristic Breakdown, 2+1 Wide-Box Scattering, Radial Chord vs. Tangent Cost, and Rotating $`C_3`$ Level Swap

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Status |
|---|---|---|---|---|
| 1+1 exact breakdown & $`\alpha`$-slope | $`A = 1.12, h_0 = 1.35, e = 0.65`$ | $`T_*(0) = 1.8982461812`$ | $`T'_*(0) = -1.11241604`$ | $`p_c(0.003095) = 0.99845941`$ |
| 1+1 diamond Goursat convergence | $`\alpha = 0.003095`$, $`n = 256, 512, 1024`$ | `256`: `1.8948388874`, `512`: `1.8948351064` | `1024`: `1.8948341610` | 4x step error drop (`O(h^2)`) |
| 2+1 wide-box scattering (`n = 768`) | `L = 144`, $`A = 0.3, \alpha = 0.003095, t = 44`$ | back `0.024628`, fwd `0.970845` (`R = 20`) | $`P_{\mathrm{dbl}}`$: `0.123975` (`r < 5`), `0.126366` (`r < 7`) | $`W_0 = 13.387522`$, $`U_{\min} \ge 0.591530`$ |
| 2+1 wide-box scattering (`n = 960`) | `L = 144`, $`A = 0.3, \alpha = 0.003095, t = 44`$ | back `0.024567`, fwd `0.971557` (`R = 20`) | $`P_{\mathrm{dbl}}`$: `0.124254` (`r < 5`), `0.126673` (`r < 7`) | $`W_0 = 13.387546`$, $`U_{\min} \ge 0.591513`$ |
| Radial hedgehog 1-cell (`chord` vs `tan`) | central star $`(-1,-1,-1)`$ | chord: tr `4.000000`, `3rd` `2.370370`, $`F_0`$ `2.564226` | tan: tr `2.666667`, `3rd` `0.000000`, $`F_0`$ `1.333333` | chord $`\det h > 0`$ is lattice artifact |
| Radial hedgehog 8-cell (`chord` vs `tan`) | $`\{0, 1\}^3`$ exact radical sum | chord: tr `19.110681`, `3rd` `2.951798`, $`F_0`$ `10.070659` | tan: tr `13.575758`, `3rd` `0.000000`, $`F_0`$ `6.615629` | exterior diff $`4\pi/(5R) + O(R^{-2})`$ |
| Rotating $`C_3`$-invariant level swap (`n = 11`) | `L = 6`, $`\alpha = 0.003095`$, $`\omega \in [1.260625, 1.2606640625]`$ | left: `j=0` `0.18946638`, `j=2` `0.18951910` | right: `j=0` `0.18954552`, `j=2` `0.18950377` | fails on `n = 13` (`open`) |
| $`H = 1`$ form-factor sign scan (`q <= 18`) | `Q4` `24 -> 32` vs `32 -> 40`, $`\alpha = 0.1`$ | `24 -> 32`: `1` window at `q = 9.125` (margin `1.519e-06`) | `32 -> 40`: `0` resolved negative windows | `233` raw neg nodes below spread |

---

<a id="p184"></a>
## 4. Ring-Pair Annihilation, On-Shell 4-Wave Vertex, Exact Haar Helicity, and Sharp Second-Moment Bound (Package 184)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Pole-Zero Local Charge Law, Arbitrary Tube-Charge Prescription, and Smooth Ring-Pair Fold Annihilation).**
*In axisymmetric meridional evolutions ($`H = 0`$) on the rotating background $`b = 1 - a^2`$ ($`a > 0`$, $`j_0 = a(b^{-1/2} + 2\alpha)/(1 + 2\alpha)`$), where circles represent zeros of $`W = N_1 + i N_2`$ in the half-plane:*
1. *(Universal negative small-disk charge vs. arbitrary finite-tube charges.) At every pole zero, $`e_3 \times N = 0`$, so the excess axial charge density is identically $`-j_0`$ for every smooth finite canonical momentum $`\Pi`$. Integrating over a small disk of radius $`\varepsilon < \rho_0`$ around any regular zero of either winding sign gives*

```math
q_\varepsilon = -2\pi^2 \rho_0 j_0\,\varepsilon^2 + O(\varepsilon^4),
```

   *so both opposite windings carry the same negative leading charge in small apertures (and on $`z`$-even initial data, mirror pairs retain identical charges and energies with $`P_z = 0`$ throughout regular evolution). Conversely, because $`u \mapsto \Pi = 2 F'_\alpha(D) C u`$ maps the open ellipsoid $`D > 0`$ diffeomorphically onto $`T_N S^2`$, adding $`c_\pm \chi_\pm (e_3 \times N)`$ supported on two disjoint finite tubes where $`e_3 \times N \neq 0`$ prescribes any two real charges $`(q_+, q_-)`$ on the initial Cauchy slice without changing the map $`N`$, its zero count/indices, or $`D > 0`$.*
2. *(Exact local fold annihilation inside $`D > 0`$.) In stereographic coordinates $`N = (2\,\mathrm{Re}\,V, 2\,\mathrm{Im}\,V, 1 - \lvert V\rvert^2)/(1 + \lvert V\rvert^2)`$, smooth compactified initial data matching $`V = c z^2 + i k(\rho - \rho_0)`$ and $`\partial_t V = d + i a V`$ ($`c, k, d > 0`$, $`d`$ small so $`D = (1 + 4k^2)(1 - 4d^2) > 0`$) yield a local strictly hyperbolic classical solution whose zeros satisfy $`t = -(c/d)z^2 + O(z^3)`$, exhibiting two regular opposite-winding circles for small $`t < 0`$ and zero circles for small $`t > 0`$ while staying strictly inside $`D > 0`$ (time reversal with longitude reflection gives smooth pair creation on the same background).*

**Theorem 4.2 (On-Shell 4-Wave Scattering Vertex, Pure-Root Orthogonal Blow-Up, $`\alpha > 0`$ $`1/2`$-Hölder Kink Exclusion, and Equatorial Simple-Wave Shock).**
1. *(Exact on-shell 4-wave action vertex and rotating-background rate asymmetry.) Expanding $`N = (\pi_1, \pi_2, \sqrt{1 - \pi^2})`$ to quartic order in the action ($`\mathcal{L} = -T/2 - \frac{1}{2}(\pi\cdot\partial_\mu\pi)(\pi\cdot\partial^\mu\pi) + S/4 - \frac{1 + 4\alpha}{8(1 + 2\alpha)}T^2`$) yields zero cubic vertex and exact on-shell four-wave action coefficient (all four momenta incoming, $`s + t + u = 0`$)*

```math
\mathcal{V}_{1234} = \delta_{12}\delta_{34} A(s, t, u) + \delta_{13}\delta_{24} A(t, s, u) + \delta_{14}\delta_{23} A(u, t, s), \qquad A(s, t, u) = s + \frac{1}{4}\!\left(t^2 + u^2 - \frac{1 + 4\alpha}{1 + 2\alpha} s^2\right),
```

   *reducing for four identical polarizations to $`(s^2 + t^2 + u^2)/[4(1 + 2\alpha)]`$ and on the direct 1D orthogonal channel ($`t = 0`$) to $`s^2/2`$. On the rotating background $`b = 1 - a^2`$ ($`s = \sqrt{b}`$), the homogeneous rate perturbation $`h = \psi_t \in (-1 - a, 1 - a)`$ expands as $`\mathcal{L} = \frac{a(s^{-1} + 2\alpha)}{1 + 2\alpha} h + \frac{s^{-3} + 2\alpha}{2(1 + 2\alpha)} h^2 + \frac{a}{2(1 + 2\alpha)s^5} h^3 + O(h^4)`$, breaking $`h \leftrightarrow -h`$ symmetry whenever $`a \neq 0`$ (symmetric only under joint $`(a, h) \mapsto (-a, -h)`$).*
2. *(Exact pure-root 1+1 collision transformation and orthogonal $`D \to \infty`$ blow-up.) At $`b = 1, \alpha = 0`$, intrinsic null coordinates $`(\xi, \eta)`$ satisfy $`\nabla_\eta N_\xi = 0`$, $`u = \xi + \int_{-\infty}^\eta g'(y)^2\,dy`$, $`v = \eta + \int_{-\infty}^\xi f'(x)^2\,dx`$, Jacobian $`1 - f'^2 g'^2`$, and $`\sqrt{D} = (1 + f'^2 g'^2 - 2 N_\xi\cdot N_\eta)/(1 - f'^2 g'^2)`$. Whenever both incoming geodesic arcs return to the initial point by reversing back, every subcritical pair ($`\max\lvert f'g'\rvert < 1`$) passes cleanly with exact shape restoration and spatial delay $`\int g'^2`$. For orthogonal geodesic inputs with $`\lvert fg\rvert \le A^2 < \pi/2`$, the Gauss equation $`\theta_{fg} = -\sin\theta`$ bounds $`\lvert\theta - \pi/2\rvert \le \lvert fg\rvert`$, proving*

```math
D \ge \cos^2(A^2) > 0
```

   *throughout the classical graph interval. For the specified supercritical bump pair ($`A > A_c = 0.69113051\ldots`$), first contact occurs at $`\lvert f'g'\rvert = 1`$ with on-axis blow-up $`D \asymp (T - t)^{-2} \to \infty`$ for orthogonal and opposite-slope collinear inputs versus on-axis $`D \asymp (T - t)^2 \to 0`$ for same-sign collinear leading slopes (collinear inputs obey $`\sqrt{D} = (1 - \sigma f'g')/(1 + \sigma f'g')`$, and at $`A = A_c`$ tangency doubles both on-axis exponents).*
3. *($`\alpha > 0`$ uniform $`1/2`$-Hölder kink exclusion and genuine positive $`D`$ simple-wave shock.) For every $`\alpha > 0`$ on the quiet background, energy convexity $`W \ge \frac{\alpha}{1 + 2\alpha}\|N_z\|_2^2`$ forces every finite-energy slice to satisfy*

```math
\lvert N(z) - N(z')\rvert \le \left(\frac{(1 + 2\alpha)W}{\alpha}\right)^{1/2}\lvert z - z'\rvert^{1/2},
```

   *excluding the $`\lvert z - z_*\rvert^{1/3}`$ Cartesian projection cusp of the supercritical pure-root orthogonal fold. Independently, along an equatorial simple wave $`p(r)`$ ($`p' = -\lambda`$) on a rotating background $`a > 0`$, the characteristic nonlinearity factor is*

```math
F'''_\alpha - \frac{3(F''_\alpha)^2}{F'_\alpha} = \frac{3}{8(1 + 2\alpha)D^{5/2}}\,\frac{2\alpha\sqrt{D}}{1 + 2\alpha\sqrt{D}} > 0 \qquad (\alpha > 0),
```

   *vanishing identically at $`\alpha = 0`$ (linearly degenerate) and causing finite-time gradient blow-up at $`T = -1/\min[\lambda'(r_0)r'_0]`$ while keeping $`D`$ strictly bounded away from `0` and $`\infty`$ on every compressive compact data $`r_0`$ with $`\min[\lambda'(r_0)r'_0] < 0`$ (e.g., $`T = 5597.8951`$, $`D \in [0.754685, 0.846631]`$ at $`b = 0.8, \alpha = 0.003095, A = 0.16`$; see Table 5).*

**Theorem 4.3 (Zero Mean Spatial Helicity, Exact Haar Susceptibility $`45311/358318080`$, and Dobrushin Exponential Decay).**
1. *(Exact zero mean vs. nonzero contractible realizations.) Swapping two spatial coordinates preserves the 4D lattice action and measure while flipping the sign of $`q_X = B \cdot \mathrm{curl}\,B`$, forcing $`\mathbb{E}[\bar{q}_X] = 0`$ identically at every finite $`L`$. Nonetheless, $`F \wedge F = 0`$ on $`S^2`$ does not force $`\int B \cdot \mathrm{curl}\,B = 0`$: twisting a compact transverse disk by $`kz`$ produces a smooth contractible $`S^2`$ map with $`\int B \cdot \mathrm{curl}\,B = -4\pi k \int (h')^2\,dr/r \neq 0`$, realizing both signs.*
2. *(Exact $`\beta = 0`$ Haar susceptibility and Dobrushin high-temperature uniqueness.) For the smoothed central-difference area observable $`B = \frac{1}{2} N \cdot (\delta_i N \times \delta_j N)`$ at $`\beta = 0`$, exact orthogonal-polynomial summation over all `68616` overlapping vertex classes yields*

```math
\chi_{X,\mathrm{area}}(\beta = 0) = \frac{45311}{358318080}, \qquad \mathrm{Var}(\bar{q}_X) = \frac{45311}{358318080\,L^3} \qquad (L \ge 13),
```

   *and direct modulo $`L`$ class merging yields the identical rational value on $`L = 8, 12, 16`$. Maximizing the 4D chord-star determinant yields $`D_{\max} = \max_{0 \le h \le 2}(1 + 4h^2)(1 + 4h - 2h^2)^2 = 63.53055756\ldots`$ (unique interior root of $`6h^3 - 8h^2 - 1 = 0`$) and $`K_\alpha = F_\alpha(D_{\max}) - F_\alpha(1)`$. Because each site shares a star with at most `20` neighbors (`8` nearest, `12` diagonal), Dobrushin coupling proves unique infinite-volume Gibbs measure, exponential spatial correlation decay, and $`\mathrm{Var}(\bar{q}_X) = O(L^{-3})`$ for both discretizations throughout*

```math
0 \le \beta < \frac{2\,\mathrm{artanh}(1/20)}{K_\alpha}
```

   *(exact values `0.0143579282...` at $`\alpha = 0`$ and `0.0140565377...` at $`\alpha = 0.003095`$, giving safe downward 8-digit sufficient bounds `0.01435792` and `0.01405653` strictly inside the proven regime and well below the numerical transition band $`\beta \ge 0.30`$).*

**Theorem 4.4 (Essential Spectrum of Core Hessians, Sharp Second-Moment Form-Factor Bound $`q_1 r_{\mathrm{rms}} \ge \pi`$, and Non-Uniqueness of Finite-Table Continuation).**
1. *(Essential spectrum and minimax $`O(L^{-2})`$ floor.) For any terminal map continued to the infinite lattice at fixed $`h`$ with coefficients approaching the quiet vacuum, the difference from two copies of the seven-point Laplacian $`-\Delta_h`$ is compact in $`\ell^2`$, fixing the fixed $`h`$ lattice essential spectrum to $`[0, 12/h^2]`$ (empty-box Dirichlet floor $`12\sin^2(\pi h/(4L))/h^2`$), so low positive lattice modes in $`(0, 12/h^2]`$ are embedded while isolated lattice eigenvalues above $`12/h^2`$ remain unexcluded by the lattice band alone. In the continuum, Weyl sequences place the entire positive half-axis $`[0, \infty)`$ in the essential spectrum, so every surviving positive localized continuum mode must be embedded, and every fixed $`k`$-th finite-cube eigenvalue of a nonnegative continuum operator with dipole tail obeys an $`O(L^{-2})`$ upper bound by minimax.*
2. *(Sharp second-moment lower bound on the first positive zero.) For every normalized positive measure $`\mu`$ on $`[0, \infty)`$ with finite second moment $`r_{\mathrm{rms}}^2 = \int r^2\,d\mu`$ and $`f(q) = \int \mathrm{sinc}(qr)\,d\mu`$, convexity of $`\mathrm{sinc}(\sqrt{y})`$ on $`[0, 16]`$ (tangent at $`y = \pi^2`$) and $`-1/x \ge (1 - x^2/\pi^2)/2`$ on $`x \ge 4`$ prove*

```math
f(q) \ge \max\!\left\{1 - \frac{q^2 r_{\mathrm{rms}}^2}{6},\; \frac{1 - q^2 r_{\mathrm{rms}}^2/\pi^2}{2}\right\}, \qquad q_1 r_{\mathrm{rms}} \ge \pi,
```

   *sharp on thin spherical shells (saturating $`q_1 r_{\mathrm{rms}} = \pi`$). Furthermore, for any finite set of radial sample nodes $`z_i = r_i^2`$ and any non-real conjugate pair $`p, \bar{p}`$, adding $`\varepsilon e^{-z}\prod(z - z_i)^2/[(z - p)(z - \bar{p})]`$ preserves all nodal densities identically while introducing an arbitrary complex pole, proving that finite radial density tables alone do not identify the nearest complex singularity of a continuum stationary map.*

### Tier II — Primary-Verified Data Tables (Package 184)

#### Table 5. Package 184: Ring-Pair Annihilation, Opposite-Charge Reversal, 1+1 Contact Blow-Up, and Simple-Wave Shock

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Status |
|---|---|---|---|---|
| Smooth fold annihilation (`fold-600`) | $`b = 0.8, \alpha = 0.003095, h = 0.1`$ | vanishes in `[0.275, 0.300]` | $`\min D = 0.215605`$ | max $`W`$ err `3.622e-07` |
| Opposite-charge tube release (`paired-600`) | `(+10, -10)` at $`t = 0`$, $`b = 0.8, \alpha = 0.003095`$ | $`t = 0`$: `10.000`, `-10.000` | $`t = 1.00`$: `-7.118`, `-16.596` | cap margin `0.986764` (`flip <= 1.0`) |
| 1+1 exact pure-root threshold (`A = 0.85, 1.25`) | $`A_c = 0.69113051`$, $`\alpha = 0`$ | `A = 0.85`: $`T = 2.79336398`$, $`D_{\mathrm{orth}} \ge 0.56273240`$ | `A = 1.25`: $`T = 2.71614323`$, $`D_{\mathrm{orth}} \ge 0.00006882`$ | exact $`\cos^2(A^2)`$ floor |
| 1+1 center $`D(T)`$ (`alpha = 0`, `A = 0.85`) | `16384` vs `32768` nodes | `orth`: `271.1892` $`\to`$ `722.0881` | `opposite`: `1102.7127` $`\to`$ `2943.3901` | unbounded blow-up at $`T`$ |
| 1+1 center $`D(T)`$ (`alpha = 0.003095`, `A = 0.85`) | `16384` vs `32768` nodes | `orth`: `141.2727` $`\to`$ `141.9365` | `opposite`: `179.3501` $`\to`$ `180.4162` | stabilized at $`T`$; late open |
| Equatorial simple-wave shock (`A = 0.08`) | $`b = 0.8, \alpha = 0.003095`$, `513` nodes | $`T = 11252.7055`$, rate `-0.00008887` | $`D \in [0.777178, 0.823151]`$ | strictly positive $`D`$ shock |
| Equatorial simple-wave shock (`A = 0.16`) | $`b = 0.8, \alpha = 0.003095`$, `513` nodes | $`T = 5597.8951`$, rate `-0.00017864` | $`D \in [0.754685, 0.846631]`$ | strictly positive $`D`$ shock |

#### Table 6. Package 184: Exact Haar Helicity, Dobrushin Bounds, Finite-Volume Scaling, Core-Mode Localization (`h = 0.6`), and $`H = 1`$ Sign Scan

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Status |
|---|---|---|---|---|
| Exact $`\beta = 0`$ Haar susceptibility | `68616` vertex classes ($`L \ge 13`$) | exact `45311` / `358318080` | float `0.000126454685` | matches $`L = 8, 12, 16`$ |
| Dobrushin high-temperature bound | $`D_{\max} = 63.530558`$ ($`h = 1.416409`$) | $`\alpha = 0`$: $`\beta < 0.01435792`$ ($`K = 6.970606`$) | $`\alpha = 0.003095`$: $`\beta < 0.01405653`$ ($`K = 7.120065`$) | unique measure & $`O(L^{-3})`$ |
| Finite-volume plaquette $`\chi`$ (`beta = 0.45`) | $`\alpha = 0`$, random start, `L = 8, 12, 16` | `L = 8`: `0.074457` $`\pm`$ `0.003085`, `L = 12`: `0.073511` $`\pm`$ `0.001853` | `L = 16`: `0.076040` $`\pm`$ `0.002738` | compatible with $`O(L^{-3})`$ |
| Core lowest modes (`H = 2`, `h = 0.6`) | `L = 12 -> 16.8`, $`\alpha = 0.003095`$, `0.01` | `ritz`: `4.64341e-06` (`0.9262`/`0.9248`), `9.20784e-06` (`0.9359`/`0.9331`) | `shape`: `2.35491e-02` (`0.6867`/`0.3416`), `2.57400e-02` (`0.5727`/`0.2088`) | norm fraction inside $`\lvert y\rvert \le 6`$ |
| Core lowest modes (`H = 3`, `h = 0.6`) | `L = 12 -> 16.8`, $`\alpha = 0.003095`$, `0.01` | `ritz`: `1.03791e-04` (`0.8165`/`0.8226`), `7.41006e-05` (`0.6721`/`0.6587`) | `shape`: `1.68196e-02` (`0.6081`/`0.5464`), `2.08594e-02` (`0.5432`/`0.4392`) | norm fraction inside $`\lvert y\rvert \le 6`$ |
| Core lowest modes (`H = 4`, `h = 0.6`) | `L = 12 -> 16.8`, $`\alpha = 0.003095`$, `0.01` | `ritz`: `3.23480e-03` (`0.6601`/`0.6458`), `2.15876e-04` (`0.7285`/`0.7200`) | `shape`: `9.53331e-03` (`0.6652`/`0.6298`), `1.61566e-02` (`0.6795`/`0.5754`) | norm fraction inside $`\lvert y\rvert \le 6`$ |
| $`H = 1`$ form factor (`alpha = 0.003095`) | `Q2` `128` / `Q4` `96` | $`K_d = 0.068100`$, $`\pi/r_{\mathrm{rms}} = 1.311557`$ | positive to `q = 10.600` (raw root `15.79803`) | sign change `OPEN` |
| $`H = 1`$ form factor (`alpha = 0.01`) | `Q2` `128` / `Q4` `96` | $`K_d = 0.170441`$, $`\pi/r_{\mathrm{rms}} = 1.300846`$ | positive to `q = 11.125` (raw root `17.57582`) | sign change `OPEN` |
| $`H = 1`$ form factor (`alpha = 0.1`) | `Q2` `160` / `Q4` `128` | $`K_d = 0.482207`$, $`\pi/r_{\mathrm{rms}} = 1.295626`$ | positive to `q = 8.475`, interp root `8.78238` | grid bracket `[8.750, 8.800]` |

---

<a id="p185"></a>
## 5. Planar Degree Bounds, Gapless Gyroscopic Branch, Canonical Edge, Lattice Flux Obstruction, and Tube Bounds (Package 185)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Planar Weighted Degree Lower Bound, Curvature Non-Attainment for $`a\alpha > 0`$, and Gapless Sub-Threshold Gyroscopic Mode).**
*On $`\mathbb{R}^2`$ with rotating background $`u = a e_3 \times n`$, $`z = n_3`$, $`U = 1 - \lvert u\rvert^2 = b + a^2 z^2`$, $`s = \sqrt{b}`$, $`c = 1 + 2\alpha`$, and $`V = \sqrt{U} - s + \alpha(U - b)`$:*
1. *(Pointwise-optimal weighted degree floor and strict non-attainment for $`a\alpha > 0`$.) For every smooth finite-energy map of degree $`d`$,*

```math
T \ge \frac{\lvert d\rvert}{1 + 2\alpha} \int_{S^2} \bigl(1 + 2\alpha\sqrt{U} + 2\sqrt{\alpha V}\bigr)\,d\Omega,
```

   *and the weight is pointwise optimal among inequalities $`c w \ge f(n) j`$. The bound is sharp at $`a = 0`$ ($`4\pi\lvert d\rvert`$: attained by weakly conformal rational maps at $`\alpha = 0`$, unattained infimum via $`\lambda \to \infty`$ at $`\alpha > 0`$, where scale variation rules out conformal $`d \neq 0`$ critical points) and sharp at $`a > 0, \alpha = 0`$ ($`4\pi\lvert d\rvert`$ via shrinking, unattained). Whenever $`a\alpha > 0`$, equality for $`d \neq 0`$ requires $`g`$-conformality and $`j = \sqrt{V/\alpha}`$, forcing the pulled-back metric $`g/(j\sqrt{U})`$ to be locally flat; yet near $`z \downarrow 0`$ its Gaussian curvature behaves as $`-2/l^2 \neq 0`$, proving **strict inequality for every smooth $`d \neq 0`$ map** (leaving sharpness of the infimum open). Under $`D_m`$ equivariance, realized degrees are exactly $`m\mathbb{Z}`$, and $`\inf_{D_4} T \le 4\inf_{D_1, d=1} T`$ on compactly supported competitors.*
2. *(Gapless sub-threshold quadratic gyroscopic branch.) For the co-rotating linearized pencil $`K + k^2 S - i\omega C - \omega^2 M`$, the gyroscopic form $`C`$ on Euclidean orbit generators equals the exterior differential of $`\int \pi_0 \cdot \delta n`$, giving $`C_{xy} = 0`$ for commuting translations while pairing translation with rotation proportionally to transverse momentum (vanishing in $`D_4`$, where translations form a doubled 2D irrep, and allowed in $`D_1`$). Suppose a smooth stationary map has bounded jets with regular vacuum limit, $`K \ge 0`$ uniformly elliptic self-adjoint, $`M, S`$ uniformly bounded above and below, and decaying gyroscopic coefficients. Setting $`g = \sup\{\langle f, iCf\rangle : f \in \ker_\mathbb{C} K,\, \langle f, Sf\rangle = 1\}`$, if $`g > 0`$ then **without assuming a spectral gap** in $`K`$, for small $`k`$ there exists a discrete sub-threshold branch satisfying*

```math
\omega_{\min}(k) = \frac{k^2}{g} + o(k^2) \qquad (k \to 0),
```

   *whereas $`g = 0`$ excludes any branch with bounded $`\omega/k^2`$. On the full plane, projecting any negative subspace of $`K`$ onto the orthogonal complement of exact normalizable translations preserves both its dimension and negativity, equating the bare and translation-orthogonal continuum Morse indices.*

**Theorem 5.2 (Canonical $`D \downarrow 0`$ Edge Inversion, $`O(D)`$ Cone Splitting, Exact Stress-Trace Interval, Volume Bound, and Lifespan Non-Determination).**
*In canonical variables $`(N, \Pi) \in T^*S^2`$ ($`C = A(I + GG^{\mathsf{T}})^{-1}`$, $`s = \sqrt{D}`$, $`Q = \Pi^{\mathsf{T}} C^{-1} \Pi`$):*
1. *(Global Legendre diffeomorphism and $`D \downarrow 0`$ asymptotics.) The relation $`c^2 Q = (A - s^2)(1/s + 2\alpha)^2`$ strictly decreases from $`\infty`$ to `0` on $`0 < s \le \sqrt{A}`$, uniquely inverting $`\Pi \mapsto u = c s C^{-1}\Pi/(1 + 2\alpha s)`$ for every finite $`\Pi`$. At fixed spatial jet $`A`$,*

```math
h = \frac{A/s + 2\alpha A - \alpha s^2}{1 + 2\alpha} - F_\alpha(b) = \sqrt{A Q} - F_\alpha(b) + \frac{\sqrt{A}}{2(1 + 2\alpha)^2\sqrt{Q}} + O(Q^{-1}) \qquad (Q \to \infty).
```

   *Along any unit spatial normal $`n`$ ($`l = n^{\mathsf{T}} H^{-1} G^{\mathsf{T}} v`$, $`g = n^{\mathsf{T}} H^{-1} n`$, $`\lvert l\rvert < 1`$), for a fixed spatial jet $`G`$ and fixed direction of $`\Pi`$, both characteristic speed pairs converge as $`D \downarrow 0`$ to the common drift $`-\lim l`$, with branch splitting $`\pm\alpha D(1 - l^2)/\sqrt{Ag} + O(D^{3/2})`$ for $`\alpha > 0`$ (identically zero at $`\alpha = 0`$).*
2. *(Directional stress-trace interval, measure bound on $`\{D \le \varepsilon\}`$, and $`D_{\min}(0)`$ lifespan counterexample.) The spatial stress trace equals $`\mathrm{tr}\,T = 3[F_\alpha(b) - F_\alpha(D)] + 2 F'_\alpha(D)[S - 1 - (A - D) + \lvert v\rvert^2]`$, whose exact attainable range on a fixed spatial jet $`G`$ at fixed $`Q`$ (fixing $`A, B_0, S`$ and hence the eigenvalues $`c_{\min}, c_{\max}`$ of $`C`$) is obtained by sweeping $`\lvert v\rvert^2 \in [(A - D)/c_{\max}, (A - D)/c_{\min}]`$ as the direction of $`\Pi`$ varies. For every $`\lvert a\rvert < 1`$, $`w_R + F_\alpha(b) \ge (1 - \lvert a\rvert)[A/\sqrt{D} + \alpha(2A - D)]/c`$, bounding the measure of the near-singular set by*

```math
\lvert\{D \le \varepsilon\}\rvert \le \frac{W}{(1 - \lvert a\rvert)/(c\sqrt{\varepsilon}) - F_\alpha(b)}
```

   *whenever the denominator is positive. Conversely, because the geodesic scalar equation $`\partial_\mu(F'_\alpha(D)\partial^\mu\varphi) = 0`$ is invariant under $`\varphi(t, x) \mapsto l\varphi(t/l, x/l)`$ (preserving all first jets and $`D_{\min}(0)`$ while scaling lifespan by $`l`$), embedding a scaled supercritical pure-root collision ($`\alpha = 0`$) or compressive simple wave ($`\alpha > 0`$) inside a wide plateau proves that $`D_{\min}(0)`$ alone imposes no positive lower bound on classical lifespan.*

**Theorem 5.3 (Simultaneous Independent-Spin Disorder and Perimeter Law; Hard-Defect Flux-Sector Ergodicity Obstruction; Pure-Quartic Entropic Stiffness).**
1. *(Exact $`\lambda = \beta = 0`$ perimeter bracket and high-temperature disorder window.) At $`\lambda = \beta = 0`$ on $`V = L^d`$, independent Haar spins satisfy $`\langle\lvert M\rvert^2\rangle = 1/V`$, $`\langle\mathrm{tr}\,Q^2\rangle = 2/(3V)`$, $`U = 2/(5V)`$, and for every simple lattice loop without repeated vertices of even length $`p \ge 2`$, the Hermitian transfer kernel $`K(x, y) = \langle z_x, z_y\rangle/\lvert\langle z_x, z_y\rangle\rvert`$ has Hilbert–Schmidt norm `1` and two exact conjugate-spinor eigenfunctions of eigenvalue $`2/3`$ (remaining squared-eigenvalue sum $`1/9`$), proving*

```math
2\left(\frac{2}{3}\right)^p \le \langle W_N\rangle \le 2\left(\frac{2}{3}\right)^p + \left(\frac{1}{3}\right)^p.
```

   *Thus exact spin disorder and a strict zero-area-tension perimeter law coexist at $`\lambda = \beta = 0`$. Dobrushin contraction gives an open disordered region $`56\binom{d}{3}\tanh(3\lambda) + d(d + 1)\tanh(\beta K/2) < 1`$ with exponential spin decay and $`\langle\lvert M\rvert^2\rangle = \Theta(1/V)`$ for influence sum $`\delta < 1/3`$ (extension of the lower perimeter bound into this open region remains open).*
2. *(Exact flux conservation and ergodicity obstruction at $`\lambda = \infty`$.) Under the hard cubic-defect constraint ($`q_{\mathrm{cube}} = 0`$ on every 3-cube), oriented plaquette solid angles form a closed 2-cochain whose integer flux through any coordinate 2-torus is shift-invariant by discrete Stokes' theorem. Every admissible single-site (or parity-colored) update leaves at least one parallel 2-torus untouched in every orientation, **conserving all global 2-torus fluxes identically**. Because smooth degree-1 maps on two coordinates extended constantly along the others generate open positive-measure nonzero-flux sectors on sufficiently large tori, no single-site chain from zero-flux starts samples the full hard-constrained measure.*
3. *(Pure-quartic zero-surface degeneracy vs. mixed-star stiffness.) Under the pure quartic area-squared cost, moving a single spin away from a uniform configuration leaves all incident chords collinear at zero cost (zero quadratic Hessian), whereas on a mixed star with neighbors $`p`$ and $`q \neq p`$ ($`v = q - p`$), the tangent Hessian at $`n = p`$ has two strictly positive eigenvalues $`2\lvert v\rvert^2`$ and $`2(p\cdot v)^2`$, producing a $`\beta_4^{-1}`$ local fluctuation volume.*

**Theorem 5.4 (Velocity-Uniform Closed-Tube Lower Bound, Explicit $`\lvert H\rvert = 1`$ Upper Certificates, and Fixed-Cap Momentum Brackets).**
1. *(Velocity-uniform closed-tube lower bound vs. explicit $`\lvert H\rvert = 1`$ competitors.) For a closed tube of cross-sectional radius $`t \le R/2`$ around a closed curve whose radius of curvature is bounded below by $`R`$ ($`\ell \ge 2\pi R`$, normal volume factor $`\ge 1/2`$), if every normal disk covers absolute area $`S`$, velocity minimization ($`w \ge F_\alpha(D_0) - F_\alpha(b)`$) and the planar bound $`c w \ge m j + \alpha j^2`$ ($`m = 1 + 2\alpha\sqrt{b}`$) yield the velocity-uniform lower bound*

```math
W \ge \frac{\pi R}{1 + 2\alpha}\!\left(m S + \frac{\alpha S^2}{\pi t^2}\right) \ge \frac{4\sqrt{\pi\alpha(1 + 2\alpha\sqrt{b})}}{1 + 2\alpha}\,S^{3/2},
```

   *whereas at $`\alpha = 0`$ shrinking the tube drives $`W \to 0`$. Conversely, the explicit $`\lvert H\rvert = 1`$ quaternionic map $`(\cos f, \sin f\,x/\lvert x\rvert)`$ ($`f = \pi(1 - r/\lambda)_+`$) gives the tightened continuum upper certificate*

```math
\inf_{\lvert H\rvert = 1} W \le \frac{1}{1 + 2\alpha}\inf_{\lambda > 0}\!\left[\frac{4\pi}{3}\bigl(1 - \sqrt{b} + \alpha(1 - b)\bigr)\lambda^3 + \left(\frac{1}{2} + \alpha\right) B_* \lambda + \frac{\alpha J_*}{\lambda}\right],
```

   *with $`B_* = \frac{32\pi}{3}(\frac{\pi^2}{3} + 1)`$ and $`J_* = \frac{64\pi}{3}(\pi^2 + \int_0^1 \frac{\sin^4(\pi r)}{r^2}\,dr)`$. At $`S = 4\pi`$, the tube lower bound lies strictly below the $`\lvert H\rvert = 1`$ upper certificate (`90.14` vs `139.20` at $`a = 0.5, \alpha = 0.1`$), leaving their ordering open; strict exclusion of tubes occurs only above $`S > [c U_H / (4\sqrt{\pi\alpha m})]^{2/3}`$.*
2. *(Fixed-cap charge decoupling and two-sided momentum bracket.) On any fixed geodesic cap of angular radius $`\theta < \pi`$ around $`e_1`$, any prescribed finite axial charge excess $`Q_3`$ can be deposited on a wide flat vacuum patch at cost $`O(Q_3^2/L^3) \to 0`$, so at $`P = 0`$, $`\inf W = 0`$ independently of $`Q_3`$. For $`P \neq 0`$, wide high $`k`$ latitudinal wavepackets ($`\omega^2 = a^2 + b k^2`$) achieve $`\inf W \le \sqrt{b}\,\lvert P\rvert`$, while Fenchel duality at $`v = a K \pm \delta\,\partial_z N`$ with a cap-regularized longitude potential $`f`$ proves a strictly positive lower bound $`\delta(\theta, a, \alpha) > 0`$:*

```math
\delta(\theta, a, \alpha)\,\lvert P\rvert \le \inf W \le \sqrt{b}\,\lvert P\rvert \qquad (P \neq 0),
```

   *collapsing to the exact quiet-background equality $`\inf W = \lvert P\rvert`$ when $`b = 1`$ ($`a = 0`$; uniformity of $`\delta`$ as $`\theta \uparrow \pi`$ remains open).*

### Tier II — Primary-Verified Data Tables (Package 185)

#### Table 7. Package 185: Planar $`D_1 / D_4`$ Energies, Full-Hessian Index, Gyroscopic Branches, and Canonical $`D \downarrow 0`$ Edge Releases

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Status |
|---|---|---|---|---|
| Planar $`D_1`$ vs $`D_4`$ energy (`a = 0.5, alpha = 0.1`) | `L = 12, h = 1/6` (`144^2`) | $`T_1 = 15.33223`$ (res `4.228e-06`) | $`T_4 = 56.45130`$ (res `9.161e-06`) | $`4 T_1 - T_4 = 4.87763 > 0`$ |
| Planar full-Hessian inertia (`L = 12, 18`) | $`h = 1/4`$, shift $`\tau = -1\times 10^{-5}, 0, 1\times 10^{-5}`$ | `d = 1, L = 12`: index `0, 0, 0` (`orth` `0, 0, 0`) | `d = 1, L = 18`: index `0, 1, 1` (`orth` `0, 1, 1`) | `d = 4, L = 18`: `0, 0, 3` (`orth` `0, 0, 1`) |
| Finite-basis gyroscopic branch (`k = 0.08`) | `L = 12, h = 1/6`, order `3` | `d = 1`: `0.028374`, `0.073938` | `d = 4`: `0.069626`, `0.069626` (doubled) | `D_4` forbids trans–rot coupling |
| Central difference $`-\Delta\omega/\Delta a`$ (`k = 0.08`) | `L = 8, h = 1/6`, $`a \in [0.49, 0.51]`$ | `d = 1`: `0.078088`, `0.055749` | `d = 4`: `0.126336`, `0.126336` | exact doubling in `D_4` |
| 1D canonical edge release (`t = 4`) | $`\alpha = 0.003095, D_{\min}(0) = 10^{-4}`$ | `128`: frac `0.668124`, grad `1.134052` | `512`: frac `0.668123`, grad `0.981205` | $`D(4) = 0.000100`$ preserved |
| 3D spherical edge release (`t = 4`) | $`\alpha = 0.003095, D_{\min}(0) = 10^{-4}`$ | `128`: frac `0.288377`, grad `13.631376` | `512`: frac `0.288431`, grad `27.138936` | front slope doubles on refinement |
| 3D ellipsoidal release (`t = 2`) | $`\alpha = 0.003095, D_{\min}(0) = 10^{-4}`$ | `72`: `0.210052`, `144`: `0.212265`, `216`: `0.212447` | half $`dt`$ (`144`): `0.212270` (grad `12.798350`) | drift `4.475e-06`, close to init frac |

#### Table 8. Package 185: Hard-Flux Haar Census, Corrected Hard & Finite-Penalty Ensembles, Pure-Quartic Crossover, and Tube vs. Hopf Certificates

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Outward Bound |
|---|---|---|---|---|
| Independent Haar hard-flux census | `65536` samples each (`d, L`) | `(3, 2)`: `674` / `27188` nonzero flux | `(3, 3)`: `1` / `61` nonzero flux | `(4, 2)`: `0` / `2303` admissible |
| Corrected hard-constraint chain (`L = 12`) | $`\lambda = \infty, \beta = 0`$, two starts | `d = 3`: `0.042206` $`\pm`$ `0.002122`, `0.041535` $`\pm`$ `0.002078` | `d = 4`: `0.129928` $`\pm`$ `0.000225`, `0.129812` $`\pm`$ `0.000288` | max cube err `1.740e-14`, `1.628e-13` |
| Finite-penalty ensemble (`L = 16`) | $`\lambda = 0.5, \beta = 0`$, two starts | `d = 3`: `0.000456` $`\pm`$ `0.000035`, `0.000453` $`\pm`$ `0.000039` | `d = 4`: `0.105205` $`\pm`$ `0.000156`, `0.105321` $`\pm`$ `0.000141` | zero-flux restriction absent |
| Pure-quartic crossover (`d = 3, L = 12`) | $`\lambda = 0`$, $`\beta_4 = 0.03`$ vs `0.3` | `0.03`: `0.000694` $`\pm`$ `0.000067`, `0.000794` $`\pm`$ `0.000077` | `0.3`: `0.240801` $`\pm`$ `0.005594`, `0.239803` $`\pm`$ `0.003626` | finite-volume / finite-time jump |
| Tube vs. $`\lvert H\rvert = 1`$ (`a = 0.5, alpha = 0.1`) | $`S = 4\pi`$, planar floor `13.722638` | tube floor `90.147864` (outward `90.14`) | $`\lvert H\rvert = 1`$ ceil `139.193713` (outward `139.20`) | raw `H=1` ub `603.117343` (overlap) |
| Tube vs. $`\lvert H\rvert = 1`$ (`a = 0.5, alpha = 0.003095`) | $`S = 4\pi`$, planar floor `12.819222` | tube floor `17.508986` (outward `17.50`) | $`\lvert H\rvert = 1`$ ceil `26.651719` (outward `26.66`) | raw `H=1` ub `115.275734` (overlap) |
| Tube vs. $`\lvert H\rvert = 1`$ (`a = 0.5, alpha = 0`) | $`S = 4\pi`$, planar floor `12.566371` | tube floor `0.000000` (shrinking $`\to 0`$) | $`\lvert H\rvert = 1`$ ceil `0.000000` | both infima vanish at $`\alpha = 0`$ |
| Tube vs. $`\lvert H\rvert = 1`$ (`a = 0.9, alpha = 0.1`) | $`S = 4\pi`$, planar floor `14.752729` | tube floor `86.779831` (outward `86.77`) | $`\lvert H\rvert = 1`$ ceil `140.607931` (outward `140.61`) | raw `H=1` ub `612.184329` (overlap) |

---

## 6. Tier III — Exclusions, Rejected Readings, and Comprehensive `OPEN` Ledger

Across Packages **182–185**, the following readings are explicitly **rejected** and barred from downstream citation:
1. **Conflating relative laboratory energy with Routh energy or equating $`\lvert P\rvert = E`$ with $`D \downarrow 0`$ (`packet_182/REJECTED.md`):** On $`b < 1`$, $`T_{\mathrm{sub}}^{00}`$ changes sign and cannot replace $`H_R \ge 0`$; on $`b = 1`$, $`\lvert P\rvert/E = 1`$ characterizes Minkowski-null rank-1 jets at $`D = 1`$, whereas $`D \downarrow 0`$ allows every limit in $`[0, 1]`$.
2. **Ignoring $`M_{0i}`$ in 4D Lorentzian scaling or citing GPU quadrature as a continuum upper bound (`packet_182/REJECTED.md`):** Mixed time–space minors dominate 4D homothety blow-out; Euclidean $`D_E > 0`$ does not imply Lorentzian admissibility; GPU quadrature alone is not a rigorous continuum bound without exact Bernstein/rational majorization; and $`J = \int C/4`$ differs by a factor of `4` from $`\int I_4 = \int C`$.
3. **Treating finite-lattice $`\sigma < 0`$ fits or uncertified sign samples as thermodynamic or topological conclusions (`packet_182/REJECTED.md`, `packet_184/REJECTED.md`, `packet_185/REJECTED.md`):** Negative 4-parameter small-loop $`\sigma`$ fits do not establish negative asymptotic tension; missing bad faces in a finite sample do not certify the full-ensemble $`\pi_4(S^2)`$ sign; degenerate zero-magnetization starts in the first hard-constraint series failed cube checks and were rejected (`REJECTED` in `packet_185`); and single-site hard updates are non-ergodic across global 2-torus flux sectors.
4. **Over-claiming finite-cube stability, $`C_3`$ crossings, form-factor zeros/poles, or late strong-collision counts (`packet_183/REJECTED.md`, `packet_184/REJECTED.md`):** Positive finite-cube factorizations do not prove continuum Morse index `0` or global minimality; the `n = 11` $`C_3`$ crossing at $`\omega \approx 1.2606`$ failed `n = 13` verification; the `24 -> 32` negative $`H = 1`$ form-factor point `q = 9.125` failed `32 -> 40` refinement; single Padé poles or finite radial tables do not localize continuum complex singularities; chord third minors on radial maps are lattice artifacts; late post-singularity or post-hemisphere-loss ring/degree counts depend on grid spacing and are excluded as smooth continuations; and overlapping tube-vs-Hopf bounds (`90.14` vs `139.20`) do not order the two classes.

#### Table 9. Comprehensive `OPEN` Ledger Across Packages 182–185 (Tier III)

| ID | Package / Topic | Established Boundary (Tier I / II) | Remaining `OPEN` Problem (Tier III) | Source Archive Paths |
|---|---|---|---|---|
| `182-O1` | `182` · Relative stress & Routh | Pointwise $`T_{\mathrm{sub}}^{00}`$ sign locus, $`H_R \ge 0`$, and quiet $`\lvert P\rvert \le E`$ closed on $`D > 0`$ | Global variational minimum of energy on a hypersurface of prescribed *integral* charge remains open | `packet_182/OPEN.md`, `packet_182/182.1.md` |
| `182-O2` | `182` · 4D $`\pi_4(S^2)`$ scaling & $`j_*`$ | Bracket tightened to $`4.90257 < j_* \le 781.939863`$; fixed-map Lorentzian homothety blow-out proved | Exact value of $`j_*`$, attainment and compactness modulo area-preserving shears, and uniform scale-dependent thresholds remain open | `packet_182/OPEN.md`, `packet_182/182.2.md` |
| `182-O3` | `182` · 4D lattice & sign domain | Exact $`\beta = 0`$ $`C_z(r) = (2/3)^r`$, $`L = 4\text{--}16`$ scans, and singular-simplex sign obstruction established | Infinite-volume transition order and critical point(s), asymptotic area tension and $`1/R`$ sign, and topological sign beyond certified subensembles remain open | `packet_182/OPEN.md`, `packet_182/182.3.md` |
| `182-O4` | `182` · Critical $`a_2`$ & $`H = 0`$ cap | Indefinite small $`\varepsilon`$ sign of critical $`\langle a_2\rangle`$ proved for every $`\alpha \ge 0`$; cap $`H = 0`$ non-criticality proved | Global zero locus of $`\Delta\langle a_2\rangle`$ at finite amplitude, interval certification of the $`k = 2, \alpha = 1`$ transition, and non-cap rank-2 $`H = 0`$ critical maps at $`\alpha > 0`$ remain open | `packet_182/OPEN.md`, `packet_182/182.4.md` |
| `183-O1` | `183` · Higher-Hopf saddles | Finite-cube slab factorizations separate $`H = 4`$ saddles from positive-bound exits on $`h = 0.8, 0.6`$ | Complete list of continuum local minima in $`H = 2, 3, 4`$, their exact energies and point groups, and converged asymptotic multipole amplitudes remain open | `packet_183/OPEN.md`, `packet_183/183.1.md` |
| `183-O2` | `183` · 1+1/2+1 breakdown | 1+1 $`D_{\min} \asymp (T_* - t)^2`$ breakdown, $`T'_*(0) < 0`$, and 2+1 weak degree closure for $`\alpha > 0`$ proved | Continuation past $`D = 0`$, certified absolute error on $`T_*(\alpha > 0)`$, 2D smoothness amplitude threshold, and late strong-collision recoil remain open | `packet_183/OPEN.md`, `packet_183/183.2.md` |
| `183-O3` | `183` · Radial excess & layers | Exact radial shell energy, $`4\pi/(5R)`$ chord-minus-tangent tail, and $`\mathbb{Z}/(2\lvert Q\rvert)`$ layer index proved | Discretization-independent constant for the total finite chord-minus-tangent lattice excess (varies with discretization rule) remains non-universal/open | `packet_183/OPEN.md`, `packet_183/183.3.md` |
| `183-O4` | `183` · Form factor & rotating ball | Dipole $`\lvert Q\rvert^3`$ cusp, super-algebraic decay, and infinite static index at $`\lvert\omega\rvert > 1`$ proved | Real zeros, exponential decay rate, and nearest complex singularity of exact $`f(Q)`$, plus existence of smooth $`\lvert\omega\rvert > 1`$ critical maps and continuum level crossings remain open | `packet_183/OPEN.md`, `packet_183/183.4.md` |
| `184-O1` | `184` · Ring-pair annihilation | Local smooth fold annihilation inside $`D > 0`$, arbitrary initial tube charges, and opposite-charge sign flip proved | Late strong-interaction continuum smoothness, ring count past hemisphere-margin loss, and existence of other long-lived free charged pairs remain open | `packet_184/OPEN.md`, `packet_184/184.1.md` |
| `184-O2` | `184` · 4-wave & 1+1 blow-up | On-shell 4-wave vertex, pure-root orthogonal $`D \to \infty`$ blow-up, $`\alpha > 0`$ $`1/2`$-Hölder exclusion, and simple-wave shock proved | Type of first regularity loss for supercritical orthogonal pairs at $`\alpha > 0`$, late arbitrarily small $`D`$, and weak continuation uniqueness remain open | `packet_184/OPEN.md`, `packet_184/184.2.md` |
| `184-O3` | `184` · 4D spatial helicity | Exact $`\beta = 0`$ Haar susceptibility `45311/358318080` and Dobrushin decay for $`20\tanh(\beta K_\alpha/2) < 1`$ proved | Thermodynamic transition order, helicity critical exponents beyond the Dobrushin window, and possible narrow growth windows between sampled $`\beta`$ remain open | `packet_184/OPEN.md`, `packet_184/184.3.md` |
| `184-O4` | `184` · Core modes & $`q_1 r_{\mathrm{rms}}`$ | Essential spectrum $`[0, 12/h^2]`$ / $`[0, \infty)`$, sharp $`q_1 r_{\mathrm{rms}} \ge \pi`$, and finite-grid sign bands established | Existence of embedded positive localized continuum core modes, threshold states, and transfer of observed $`\alpha = 0.1`$ grid sign change to exact continuum profiles remain open | `packet_184/OPEN.md`, `packet_184/184.4.md` |
| `185-O1` | `185` · Planar degree & gyroscopic | Planar weighted degree floor (strict for $`a\alpha > 0`$) and conditional gapless $`\omega = k^2/g + o(k^2)`$ law proved | Exact planar infimum and attainment for $`a\alpha > 0`$, continuum Morse index of $`d = 1`$ on large boxes, exact $`g`$ / $`D_4`$ slope, and non-conformal $`a = 0, \alpha > 0`$ saddles remain open | `packet_185/OPEN.md`, `packet_185/185.1.md` |
| `185-O2` | `185` · Canonical $`D \downarrow 0`$ edge | Global Legendre inversion, $`O(D)`$ cone splitting, stress-trace interval, volume bound, and $`D_{\min}(0)`$ counterexamples proved | Late fate of released fast plateaus, classical limit at the peak-gradient front, and a sharp criterion for global smoothness remain open | `packet_185/OPEN.md`, `packet_185/185.2.md` |
| `185-O3` | `185` · Hard flux & perimeter law | Exact $`\lambda = \beta = 0`$ perimeter law $`2(2/3)^p \le \langle W_N\rangle \le 2(2/3)^p + (1/3)^p`$ and $`\lambda = \infty`$ flux non-ergodicity proved | Relative flux-sector weights and thermodynamic order at $`\lambda = \infty`$, open-neighborhood perimeter-plus-disorder extension, and strong pure-quartic entropic selection remain open | `packet_185/OPEN.md`, `packet_185/185.3.md` |
| `185-O4` | `185` · Closed tubes & fixed caps | Velocity-uniform tube floor $`4\sqrt{\pi\alpha m}\,S^{3/2}/(1 + 2\alpha)`$, $`\lvert H\rvert = 1`$ certificates, and fixed-cap $`\delta\lvert P\rvert \le \inf W \le \sqrt{b}\lvert P\rvert`$ proved | Optimal tube constant and exact Hopf infimum, curvature-free diameter bounds, optimal rotating-cap momentum coefficient and its $`\theta \uparrow \pi`$ limit remain open | `packet_185/OPEN.md`, `packet_185/185.4.md` |

---
