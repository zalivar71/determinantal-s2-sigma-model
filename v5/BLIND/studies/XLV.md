# Study XLV

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, and Verification Architecture

All dynamical and static variational statements in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model Lagrangian density on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$), and its four-dimensional Euclidean counterpart on $`\mathbb{R}^4`$ (Sections 3–4),

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(b)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad N(t,x) \in S^2 \subset \mathbb{R}^3,
```

with $`\alpha \ge 0`$ and quiet uniform vacuum normalization $`b = 1`$ (where $`F_\alpha(1) = (1 + \alpha)/(1 + 2\alpha)`$; subtracting bare $`1`$ instead of $`F_\alpha(1)`$ leaves a nonzero vacuum density $`-\alpha/(1+2\alpha)`$ and diverges to $`-\infty`$ on $`\mathbb{R}^3`$, Theorem 3.1). In terms of $`U = N_t`$ and spatial derivatives $`B_i = \partial_i N`$ ($`i = 1, 2, 3`$), the exact four-dimensional determinantal invariant is

```math
D = -\det(\eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N) = \det_{T_N S^2}\!\left(I_2 + \sum_{i=1}^3 B_i B_i^{\mathsf{T}} - U U^{\mathsf{T}}\right) = 1 + \lvert \nabla N \rvert^2 - \lvert N_t \rvert^2 + \frac{1}{2}\sum_{i,j=1}^3 \lvert \partial_i N \times \partial_j N \rvert^2 - \sum_{i=1}^3 \lvert N_t \times \partial_i N \rvert^2.
```

Because $`T_N S^2`$ is two-dimensional, all $`3 \times 3`$ and $`4 \times 4`$ minors of $`\partial_\mu N`$ vanish identically; on static maps ($`U = 0`$), $`D_0 = 1 + \lvert \nabla N \rvert^2 + \lvert B \rvert^2`$ with $`\lvert B \rvert^2 = \frac{1}{2}\sum_{i,j} \lvert \partial_i N \times \partial_j N \rvert^2`$, and in 4D Euclidean space $`D_4 = 1 + G_2 + G_4`$, where $`G_2 = \sum_{\mu=1}^4 \lvert \partial_\mu N \rvert^2`$ and $`G_4 = \frac{1}{2}\sum_{\mu,\nu=1}^4 \lvert \partial_\mu N \times \partial_\nu N \rvert^2 = \lvert N^*\omega_2 \rvert^2`$ ($`\omega_2`$ the unit area form on $`S^2`$).

Following the permanent discipline of this series:
- **Tier I (Continuum Theorems):** Analytical theorems proved from the unmodified action, calculus of variations, Riemannian/elliptic/gauge geometry, and interval arithmetic bounds.
- **Tier II (Verified Certificates, Tables 1–8):** Every numeric token in every row and column of Tables 1–8 is sign-sensitively bound by `verify_paper_xlv.py` directly against `PAPER_XLV_PRIMARY_INPUTS.zip`, with strict outward rounding `[floor, ceil]` on every rounded interval enclosure and downward-safe rounding on every certified lower bound.
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 9):** Every rejected claim, numerical cutoff failure, and unclosed continuum problem from Packages 158–161 is documented explicitly with exact verified `archive_158..161/` provenance.

---

<a id="p158"></a>
## 2. Sharp Ring Virials, Coordinate Scaling, Coupled Radial Positivity, and Preimage Motion (Package 158)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Sharp Virial Ring Infimum $`\sqrt{2}`$, Thin-Ring Refutation, and Quadratic-Branch Separation).**
*Fix $`\alpha > 0`$, $`Q_0 > 0`$, and consider smooth localized cylindrical maps $`N = (\sin\Theta(\rho,z)\cos(\varphi+\omega t), \sin\Theta(\rho,z)\sin(\varphi+\omega t), \cos\Theta(\rho,z))`$ ($`H = 0`$, $`m = 1`$) with $`0 < \omega < 1`$, finite work $`W = \int w_{\mathrm{loc}}\,dV`$, charge $`Q = \int 2\omega F_\alpha'(D)(1+\lvert\nabla\Theta\rvert^2)\sin^2\Theta\,dV`$, and second-moment radius $`R_{\mathrm{eff}}^2 = W^{-1}\int \rho^2 w_{\mathrm{loc}}\,dV`$:*
1. *(Exact lower bound and non-attainment.) Setting $`x = \omega^2\rho^2`$, $`A = x + \frac{1}{2}`$, $`S = \sin^2\Theta`$, $`t = \omega^2 S`$, $`C = 1 + t(1/x - 1)`$, $`G = \lvert\nabla\Theta\rvert^2`$, $`b_1 = (2x)^{-1} - 1`$, and $`f = x - 5/2 + 1/(2x)`$, the unmodified density satisfies the strict integral calibration (even before imposing $`W = 2\omega Q_0`$):*

```math
\int_{\mathbb{R}^3} \left(\omega^2\rho^2 + \frac{1}{2}\right) w_{\mathrm{loc}}\,dV > 2\omega Q \qquad (Q > 0).
```

   *Proof sketch:* Removing the common denominator $`1 + 2\alpha`$, the square-root integrand difference $`B\sqrt{1+G} - A`$ with $`B = (A + b_1 t)/\sqrt{C} > 0`$ dominates the radial divergence $`\rho^{-1}\partial_\rho(\rho h)`$ for $`h(\rho,\Theta) = -\omega^2\rho S/2`$, because $`C[B^2 - (A-t)^2 - xt(1-t)] = t P(x,t)`$ with $`P(x,t) = (x - \frac{1}{2})^2 + \frac{1}{4x} + \frac{t}{4x^2} - \frac{(x-1)^2}{x}t^2`$ concave in $`t \in [0,1]`$, $`P(x,0) > 0`$, and $`4x^2 P(x,1) = 4x^2(x-1)^2 + 5x^2 - 3x + 1 > 0`$ (negative discriminant on $`5x^2 - 3x + 1`$). The linear-in-$`D`$ difference $`(A + tf)G + tf`$ satisfies $`A + tf \ge A(1-S)`$, so $`(A + tf)G \ge A\lvert\partial_\rho\sin\Theta\rvert^2`$; writing $`y = \omega\rho`$, $`u = \sin\Theta`$, combining $`\int_0^\infty y^3 u_y^2\,dy \ge \int_0^\infty y u^2\,dy`$ with $`\frac{1}{2}\int_0^\infty y\lvert u_y - (1/y - \sqrt{2}y)u\rvert^2\,dy \ge 0`$ gives $`(1 + 2\sqrt{2} - 5/2)\int_0^\infty y u^2\,dy > 0`$ on every slice. Imposing $`W = 2\omega Q_0`$ yields $`\omega^2\int\rho^2 w_{\mathrm{loc}}\,dV > \omega Q_0`$, hence $`\kappa^2 := (W R_{\mathrm{eff}}/Q_0)^2 > 2`$ strictly on every admissible smooth map.
2. *(Sharpness and refutation of thin-ring and quadratic-branch bounds.) In transverse logarithmic radius $`t_{\log} = -\log(r_{\min}/w)/l`$ around $`\rho = R`$ with a two-stage smooth plateau ($`\Theta: 0 \to \pi/2`$ over $`T`$, then $`\pi/2 \to \pi/2 + \varepsilon`$ over $`\varepsilon^2`$), letting $`w \downarrow 0`$ eliminates the root term while preserving $`Q = (4\pi\beta\omega R/l)J_s + o(1)`$ and $`W - 2\omega Q = (2\pi\beta R/l)[J_0 + (R^{-2} - 3\omega^2)J_s] + o(1)`$ ($`\beta = \alpha/(1+2\alpha)`$). For $`3\omega^2 > J_0/J_s`$, the simple root $`(R, l)`$ persists at small $`w > 0`$ by local degree; sending $`w \downarrow 0`$, $`T \uparrow \infty`$, $`\varepsilon \downarrow 0`$, $`\omega \uparrow 1`$ yields:*

```math
\inf_{Q = Q_0,\, W = 2\omega Q_0} \frac{W R_{\mathrm{eff}}}{Q_0} = \sqrt{2} \qquad \text{(strictly unattained for every }\alpha > 0,\, Q_0 > 0\text{)}.
```

   *On the wider fixed-$`Q_0`$ class without $`W = 2\omega Q_0`$, the smooth compact thin ring $`\Theta = A h((\rho-R, z)/w)`$ maintains exact $`Q = Q_0`$ with bounded $`W`$ as $`w \downarrow 0`$ ($`\omega w^2 W / Q_0 \to 0`$), refuting any positive-constant lower bound $`c_1 Q_0/(\omega w^2)`$. Separately, the small-field quadratic reduction gives a strictly larger infimum $`\inf_{\mathrm{quad}}\kappa^2 = \max_{\lambda > 0}\{1 + \mu(\lambda) - 3\lambda\}`$ ($`\kappa_{\mathrm{quad}} \approx 2.150684`$), while the anisotropic Gaussian family yields $`\kappa_{\mathrm{Gauss}}^2 = \frac{16}{3} + \frac{4}{3\zeta^2}`$ ($`\zeta = h/l`$; spherical $`\zeta = 1 \implies \sqrt{20/3}`$, axial stretch $`\zeta \to \infty \implies 4/\sqrt{3}`$), proving that the weak-field limit and the small-integral-$`Q_0`$ limit do not coincide.*

**Theorem 2.2 (Homogeneous-Matrix Coordinate Scaling, Coupled Radial Positivity, and Six-Point Underdetermination).**
1. *(Exact 4D coordinate scaling and parameter bijection.) On the isotropic $`\epsilon = 0`$ slice $`H = X\eta`$ ($`X > 0`$, $`\sigma^2 = X/\rho`$, $`A = \alpha X^2`$, $`1 + 2A = (1 + 2\alpha)/\rho`$), setting $`y = t\sigma x`$ ($`t > 0`$) and $`G_y = (\partial_{y^\mu} N \cdot \partial_{y^\nu} N)`$ gives $`H = X(\eta + t^2 G_y/\rho)`$, $`d^4x = (\rho^2/(X^2 t^4))\,d^4y`$, and $`F_\alpha(X^4 d) - F_\alpha(X^4) = (X^2/\rho)[F_A(d) - F_A(1)]`$, so the exact 4D action density transforms as:*

```math
\frac{\rho}{t^4}\Bigl[F_A\bigl(-\det(\eta + t^2 G_y/\rho)\bigr) - F_A(1)\Bigr]\,d^4y.
```

   *Consequently, $`t = \sqrt{\rho}`$ restores the standard determinant with outer prefactor $`\rho^{-1}`$, whereas $`t = \rho`$ produces outer prefactor $`\rho^{-3}`$ and leaves a factor $`\rho`$ multiplying $`G_y`$. A universal prefactor $`\rho^{-5/2}`$ holds only at $`\rho = 1`$ and is refuted on a single smooth rank-1 great-circle jet $`G_y = \mathrm{diag}(0, v, 0, 0)`$ (e.g., at $`\alpha = 1/2, \rho = 2/5, v = 1`$). The map $`(\alpha, \rho) \mapsto (A, J)`$ with $`J = \rho^{-1} - (1+2\alpha)^{-1} = 2A/(1+2\alpha)`$ is a global bijection onto $`\{A > 0,\, 0 < J < 2A\}`$ with explicit inverse $`\alpha = \frac{1}{2}(2A/J - 1)`$, $`\rho = 2A/[J(1+2A)]`$.*
2. *(Cooperative positivity in the coupled radial system and six-point underdetermination.) Consider the coupled radial operator on $`(0, R_{\max})`$ (or $`(0, \infty)`$ with decaying potentials and isolated negative ground eigenvalue $`\lambda_0`$), $`L = -c\partial_r^2 + V_C + V_{\mathrm{core}}`$ with Dirichlet ends, off-diagonal coupling $`b V_T`$ ($`b = \sqrt{8}`$), and second-channel centrifugal-plus-tensor potential $`L + 6c/r^2 - 2V_T`$. If $`V_T \le 0`$ everywhere and $`V_T < 0`$ on a nonempty open interval, then the ground eigenpair satisfies $`u > 0`$, $`w > 0`$, $`\lambda_0 < \inf\mathrm{spec}\,L`$, and $`(L - 4V_T - \lambda_0)(u - \sqrt{2}w) = (6\sqrt{2}c/r^2)w > 0`$, whence*

```math
0 < w(r) < \frac{u(r)}{\sqrt{2}}, \qquad \mathcal{Q} = \frac{1}{20}\int r^2 w\bigl(\sqrt{8}\,u - w\bigr)\,dr > 0, \qquad 3\int w^2\,dr < \int (u^2 + w^2)\,dr,
```

   *with zero small-fraction restriction on $`\int w^2`$. For any prescribed $`\lambda_* < 0`$ and barrier height $`v \ge 0`$ on $`r < r_c`$ ($`B = \mathbf{1}_{r<r_c}`$), exact calibration inversion is given by $`c_*(v) = \sup_{y \neq 0} \langle y, (\lambda_* I - V - vB)y\rangle / K[y]`$ (strictly decreasing in $`v`$, defining the exact admissible interval $`c_*(\infty) < c \le c_*(0)`$ whenever both endpoints are positive). Conversely, fixing six discrete potential pairs on $`[1.2 R_1, 5 R_1]`$ plus an $`O(r^{-3})`$ tail and a fixed target level $`\lambda_* < 0`$ does not determine $`\mathrm{sgn}\,\mathcal{Q}`$: inserting a high-wall isolated subinterval inside $`(0, 1.2 R_1)`$ with constant $`V_T < 0`$ vs $`V_T > 0`$ and tuning its scalar shift realizes the exact same $`\lambda_*`$ and exterior table with opposite signs of $`\mathcal{Q}`$.*

**Theorem 2.3 (Finite-Ball Rotational Gap vs Open-Space Dilution and Preimage-Centroid Discontinuity).**
1. *(Finite inertia, fixed-ball gap, and open-space/orbit-only dilution.) On any smooth finite-energy dipole map in $`H = 1`$ ($`\alpha > 0`$, $`\lvert Z \rvert = \lvert e \times N\rvert = O(r^{-2})`$), $`D(\omega) = D_s - \omega^2 A`$ with $`A = \lvert Z\rvert^2 + \sum_i \lvert Z \times \partial_i N\rvert^2 \le \lvert Z\rvert^2 + (D_s - 1)`$, forcing finite canonical inertia $`I_3 = \int 2F_\alpha'(D_s)A\,dV < \infty`$. On maps supported in a fixed ball $`B_R`$ ($`V = 4\pi R^3/3`$, $`\beta = \alpha/(1+2\alpha) > 0`$) with $`E_s \le M`$, setting $`L = [(\sqrt{2}+2\alpha)/(1+2\alpha)](V + M/\beta)`$ and $`v = \min(1/\sqrt{2}, Q_0/L)`$ gives $`E_{\mathrm{rot}} \ge E_s + v Q_0/2`$ for $`Q_0 > 0`$, strictly separating the rotational infimum from the static infimum $`e_1`$ without assuming attainment. As $`R \to \infty`$, placing a smooth peripheral shell of latitude $`R^{-1}h(r/R)`$ in $`R/2 < r < R`$ adds $`O(R^{-1})`$ static work and $`\asymp R`$ inertia ($`\lvert\omega\rvert = O(R^{-1})`$), driving the rotational infimum monotonically down to $`e_1`$; the same collapse to $`e_1`$ occurs even under a fixed orbit-preimage radius ceiling $`R_{\mathrm{orb}} \le L`$ whenever outer field support is unconstrained.*
2. *(Energy-topology discontinuity of arc-length preimage centroids.) On a smooth $`H = 1`$ map whose regular northern preimage is the unit circle $`z = 0, \rho = 1`$ (centroid $`X_1 = 0`$), perturbing the normal tube coordinate $`u = \rho - 1`$ to $`U = u - \delta h(\varphi)\sin(k\varphi)\chi(r/\delta)`$ with $`\delta = k^{-2/3}`$ and $`h(\varphi) = (1 + \cos\varphi)/2`$ preserves smoothness, $`H = 1`$, and a single regular component, satisfies $`\lVert \Delta N\rVert_\infty = O(\delta)`$ and $`\lVert \Delta \nabla N\rVert_{L^2}^2 + \lVert \Delta B\rVert_{L^2}^2 = O(\delta) \to 0`$ (hence $`\Delta E_{\mathrm{stat}} \to 0`$ for every $`\alpha > 0`$), while the arc-length density $`(\delta k)^{-1}d\ell/d\varphi \to h(\varphi)\lvert\cos(k\varphi)\rvert`$ shifts the centroid to $`X_1 \to \int_0^{2\pi} \cos\varphi\,h(\varphi)\,d\varphi / \int_0^{2\pi} h(\varphi)\,d\varphi = 1/2`$. For any two disjoint smooth closed regular components $`C_1, C_2`$, the same oscillation realizes every exact inter-centroid separation $`d`$ strictly between $`\mathrm{dist}(\mathrm{conv}\,C_1, \mathrm{conv}\,C_2)`$ and $`\max_{x\in C_1, y\in C_2}\lvert x - y\rvert`$ at arbitrarily small energy cost.*

### Tier II — Primary-Verified Data Tables (Package 158)

#### Table 1. Package 158: Coordinate-Scale Jets, Thin-Ring Refutation, Logarithmic-Tube Concentration, and Linear/Gaussian Branches

| Sector / Benchmark | Parameters | Primary Metric A | Primary Metric B | Ratio / Limit / Error |
|---|---|---|---|---|
| 4D coordinate-scale jets | `256` smooth jets, $`\alpha=0.5, \rho=0.4`$ | corrected max error: `5.21111e-15` | candidate $`\rho^{-5/2}`$ error: `0.1923612` | exact prefactor $`1/\rho`$ at $`t=\sqrt{\rho}`$ |
| Thin-ring fixed-$`Q_0`$ sweep | $`n=160`$, $`Q_0=0.1834025`$, $`w/R_0 = 0.6, 0.05, 0.002, 0`$ | $`W(0.6)=2.091332`$, $`W(0.05)=1.469052`$ | $`W(0.002)=0.6018121`$, $`W(0)=0.5464883`$ | $`\omega w^2 W/Q_0`$: `2.873548` $`\to`$ `9.18785e-6` $`\to`$ `0` |
| Logarithmic tube $`\kappa \to \sqrt{2}`$ | $`n=96`$, $`\omega=0.999`$, $`w=0.003`$, $`T=8, 32, 96, 256`$ | $`T=8`$: $`R=0.7406097`$, $`\kappa=1.479738`$ | $`T=96`$: $`R=0.7107940`$, $`\kappa=1.420166`$ | $`T=256`$ ($`\varepsilon=0.04`$): $`R=0.7091121`$, $`\kappa=1.416806`$, $`\log_{10}r_{\mathrm{in}}=-174.1275`$ |
| Linear quadratic dual branch | $`n=640`$, $`R = 6, 9, 12`$ | $`R=6`$: $`\lambda=0.5409242`$, $`\kappa=2.151070`$ | $`R=9`$: $`\lambda=0.5395075`$, $`\kappa=2.150684`$ | $`R=12`$: $`\lambda=0.5394843`$, $`\kappa=2.150707`$ |
| Anisotropic Gaussian branch | $`n=96`$, $`\omega=0.999999`$, $`h/l = 0.5, 1, 128`$ | $`0.5`$: $`\kappa=3.260221`$ (`quad=3.265986`) | $`1`$: $`\kappa=2.581119`$ (`quad=2.581989`) | $`128`$: $`\kappa=2.309428`$ (`quad=2.309419`, limit $`4/\sqrt{3}`$) |
| Preimage centroid shift | $`n=18`$ quad, $`k = 216, 1000, 4096`$ | $`k=216`$: $`\Delta E=0.242512`$, `len=14.73753`, `X1=0.3345218` | $`k=1000`$: $`\Delta E=0.0638297`$, `len=22.22713`, `X1=0.4031459` | $`k=4096`$: $`\Delta E=0.0179105`$, `len=33.82782`, `X1=0.4444299` |

#### Table 2. Package 158: 3D Preimage Motion, Constrained Pairs, Coupled-ODE Calibration, and Finite-Ball Rotation

| Sector / Benchmark | Parameters | Metric A | Metric B | Control / Calibration |
|---|---|---|---|---|
| 3D preimage motion ($`H=1`$, $`t=2`$) | `160` (`dt1, dt2`) & `192` (`dt1, dt2`), $`R=0.29`$ | `192` (`dt2`) curves: `+0.0112157`, `+0.0107923` | `192` (`dt2`) work thresholds: `+0.0033861`, `+0.0034429` | accepted late slices: `24` of `31` (`29` curves, `28` bary, `31` ball) |
| 3D preimage motion ($`H=2`$, $`t=2`$) | `160` (`dt1, dt2`) & `192` (`dt1, dt2`), $`R=0.29`$ | `192` (`dt2`) curves: `-0.0138824`, `-0.0103960` | `192` (`dt2`) work thresholds: `-0.0078255`, `-0.0069640` | accepted late slices: `7` of `31` (`24` curves, `14` bary, `23` ball) |
| 3D pairs (`deep-pairs`, $`d/R_1=3.5, 5`$) | $`45^3`$ & $`55^3`$, 1-pt & 4-pt quad | `55` ($`3.5`$): $`V_\parallel=-1.201524`$, $`V_\perp=+7.445842`$, $`V_{T,4}=-2.733315`$ | `55` ($`5`$): $`V_\parallel=-0.0246158`$, $`V_\perp=+2.285622`$, $`V_{T,4}=-0.7122705`$ | `ratio4`: `-0.1555479` ($`3.5`$), `-0.00583904` ($`5`$); $`G=0.304693`$ |
| 3D pairs (`energy4-pairs`, $`d/R_1=3.5, 5`$) | $`45^3`$ & $`55^3`$, direct 4-pt descent | `45` ($`5`$): $`V_{\parallel,4}=-0.0149921`$, $`V_{\perp,4}=+0.0284747`$, $`V_{T,4}=-0.0144889`$ | `55` ($`5`$): $`V_{\parallel,4}=-0.0148050`$, $`V_{\perp,4}=+0.0127884`$, $`V_{T,4}=-0.0091978`$ | `ratio4`: `-0.5265068` (`45`), `-1.157690` (`55`); $`G=0.0289948`$ |
| Coupled ODE calibration & sign zero | $`N=1000`$, `deep-pairs-quad` (`55`) vs `mixed` ($`c=0.06`$) | `55` `deep-pairs-quad`: $`c(\infty)=0.0893179`$, $`c(0)=0.1488915`$, $`\mathcal{Q}_0=1.177452`$ | `mixed` ($`c=0.06`$): zero at $`V_0/E_1=0.0570357`$, $`\lambda_*`$ at $`1.263780`$ | `mixed` $`\lambda_*`$: $`\mathcal{Q}=0.986966`$, $`\int w^2=0.0735517`$, $`\langle r^2\rangle=32.18547`$ |
| Adaptive finite-ball rotation ($`H=1`$) | $`W_1=20.3399361`$, $`n=40, 56`$, $`R_{\mathrm{loc}}/R_1 = 1.5, 5, 12`$ | `40`: $`E-W_1 = 1.193051, 0.1150316, 0.1080181`$ | `56`: $`E-W_1 = 1.188140, 0.1135783, 0.1045794`$ | `56` ($`12`$): $`\Omega=1.094107`$, $`I_3=0.1661498`$, $`\Delta E_{\mathrm{q6}}=`$ `5.05399e-6` |

---

<a id="p159"></a>
## 3. Static $`\sqrt{\alpha}`$ Scaling, Self-Consistent Cylinder Dilution, Reflection Obstruction, and 4D Transverse Loops (Package 159)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Vacuum Normalization, $`\sqrt{\alpha}`$ Static Scaling, Inertia Rank-1 Sensitivity, and Global $`b_{\max} = \infty`$).**
1. *(Exact vacuum subtraction and $`\sqrt{\alpha}`$ static infimum.) Subtracting literal $`1`$ from $`F_\alpha(D)`$ leaves vacuum density $`-\alpha/(1+2\alpha) < 0`$ and renders every localized $`\mathbb{R}^3`$ energy $`-\infty`$; the unmodified normalized density is $`F_\alpha(D) - F_\alpha(1) = [\sqrt{D} - 1 + \alpha(D - 1)]/(1 + 2\alpha)`$. Under $`x = \sqrt{\alpha}\,y`$ with $`T = \lvert dN/dy\rvert^2`$ and $`j = \lvert B_y\rvert`$,*

```math
\frac{(1 + 2\alpha) W}{\sqrt{\alpha}} = \int_{\mathbb{R}^3} \left(\sqrt{j^2 + \alpha T + \alpha^2} - \alpha + j^2 + \alpha T\right) d^3y.
```

   *Since $`T \ge 2j`$, the integrand is non-decreasing in $`\alpha`$ and converges pointwise as $`\alpha \downarrow 0`$ to $`j + j^2`$. On compactly approximated finite-energy $`H = 1`$ maps ($`\nabla N, B \in L^2`$, $`N - e \in L^6`$), the normalized infimum converges to $`\inf_{H=1} \int (j + j^2)\,d^3y > 0`$ (strictly positive via the Coulomb Whitehead estimate $`\lvert H\rvert \le C \lVert B\rVert_2^{4/3}\lVert B\rVert_1^{2/3}`$).*
2. *(Canonical vs literal inertia and rank-1 scaling shift.) Writing $`Z = e_3 \times N`$, $`g = \lvert Z\rvert^2`$, $`M = \sum_i (Z \cdot \partial_{y_i} N)^2`$, and $`K = \sum_i (\partial_{y_i} N_3)^2`$ ($`M + K = gT`$), expanding $`D(\omega) = D_{\mathrm{stat}} - \omega^2[(1+\mathrm{tr}\,G)g - \sum_i(Z\cdot\partial_{x_i} N)^2]`$ shows that the canonical quadratic inertia of $`\mathcal{L}_\alpha`$ carries $`g + K/\alpha`$, whereas the literal test integral $`I_3`$ carries $`g + M/\alpha`$. In rescaled coordinates,*

```math
\frac{I}{\alpha^{3/2}} = \frac{1}{1+2\alpha}\int_{\mathbb{R}^3} (\alpha g + U)\left(\frac{1}{\sqrt{j^2 + \alpha T + \alpha^2}} + 2\right) d^3y, \qquad U \in \{K, M\}.
```

   *Hence $`I \sim \mathrm{const}\cdot\alpha^{3/2}`$ requires $`j > 0`$ on $`\{U > 0\}`$ with $`U/j \in L^1`$; inserting a smooth rank-1 region of positive measure with $`j = 0, T > 0, U > 0`$ preserves $`H`$ and shifts the inertia scaling to $`O(\alpha)`$. Moreover, translating a stationary $`H=1`$ core by $`z_0(\alpha)`$ along the symmetry axis preserves stationarity while shifting the uncentered squared radius by the general identity $`r_W^2 \mapsto r_W^2 + 2 z_0 \bar{z}_W + z_0^2`$ (reducing to $`r_W^2 \mapsto r_W^2 + z_0^2`$ under the zero first-moment hypothesis $`\bar{z}_W = 0`$), and adding a distant weak bump of amplitude $`L^{-1}`$ and size $`L`$ adds $`O(L^{-1})`$ work but $`O(L)`$ inertia, barring inference of inertia convergence from energy proximity alone.*
3. *(Unbounded equatorial $`b_{\max} = \infty`$.) Because $`s(r) = \sqrt{D_{\mathrm{stat}}(r)} \to 1`$ as $`r \to \infty`$ (and $`s \ge 1`$ everywhere), the equatorial optical radius $`b(r)`$ obeys $`b(r)/r \to 1`$ as $`r \to \infty`$, forcing $`\sup_{r>0} b(r) = \infty`$ for every $`\alpha \ge 0`$ (and $`\Omega_{\mathrm{eq}} = 1/b_{\max} \equiv 0`$). The hypothesis of three simultaneous strict monotone log-slopes including $`\Omega_{\mathrm{eq}}`$ is refuted.*

**Theorem 3.2 (Self-Consistent Cylinder Dilution, Reflection Hopf Obstruction, and 4D Transverse-Loop Excision Law).**
1. *(Self-consistent cylinder $`E_{\mathrm{cyl}}(Q_0) = e_1`$ vs fixed-radius Poincaré obstruction.) For every $`\omega \in (0, 1)`$, $`D = D_0[1 - \omega^2 Z\cdot(I+G)^{-1}Z] \ge (1 - \omega^2)D_0 > 0`$ everywhere on $`\mathbb{R}^3`$, so positivity of $`D`$ does not require confining support inside $`\rho \le 1/\omega`$. For fixed $`\omega > 0`$, Legendre convexity yields $`E(\omega) - E(0) \ge \omega Q(\omega)/2`$. When $`\omega`$ is free inside the self-consistent cylinder $`\rho \le 1/\omega`$, placing a smooth $`H = 0`$ meridional cloud $`f = t\omega\beta(\omega\lvert x - x_c\rvert)`$ inside a ball of radius $`c/\omega`$ ($`0 < c < 1`$, centered at $`z = 3/\omega`$) around a compact nearly minimal $`H = 1`$ core yields $`Q_{\mathrm{cloud}} = t^2\int \beta^2\,dy + O(\omega^2)`$ and cloud work $`\frac{1}{2}\omega t^2\int(\lvert\nabla\beta\rvert^2 + \beta^2)\,dy + O(\omega^3) \to 0`$ as $`\omega \downarrow 0`$, proving $`E_{\mathrm{cyl}}(Q_0) = e_1`$ (unattained for every $`Q_0 > 0`$). Conversely, if the transverse radius of the entire support is bounded by a fixed constant $`R_*`$, the disk Poincaré inequality (first positive root $`j_{0,1}`$ of $`J_0`$) forces*

```math
\frac{Q}{\omega} \le \left(\frac{2}{\sqrt{3}} + 2\alpha\right)\left(1 + \frac{R_*^2}{j_{0,1}^2}\right)\frac{M}{\alpha} \qquad (\omega \le 1/2,\; W \le M),
```

   *excluding purely longitudinal dilution inside any fixed-radius tube.*
2. *(Exact reflection-symmetry Hopf obstruction and bounded-cube moment continuity.) For any continuous based map $`N : S^3 \to S^2`$, any domain isometry $`R \in O(3)`$, and any vacuum-preserving target isometry $`U \in O(3)`$, the Whitehead integral transforms as $`H(N \circ R) = (\deg R) H(N)`$ and $`H(U \circ N) = (\deg U)^2 H(N) = H(N)`$. Consequently, invariance $`N \circ R = U \circ N`$ under any single spatial reflection ($`\det R = -1`$) forces $`H = -H`$, hence $`H = 0`$ identically; both proposed $`H = 2`$ reflection octants are empty (as is the corresponding $`H = 1`$ octant). Separately, half-space separation moments $`d_w, d_B`$ are continuous under strong $`L^2`$ convergence of $`(\nabla N, B)`$ on any bounded cube with positive denominator, but fail to be continuous on $`\mathbb{R}^3`$ under distant $`H = 0`$ perturbations (amplitude $`\varepsilon`$ at $`\pm\varepsilon^{-2}`$ for $`d_w`$, rank-2 amplitude $`\varepsilon`$ at $`\pm\varepsilon^{-4}`$ for $`d_B`$).*
3. *(Sharp 4D transverse-loop excision law and strict $`\alpha`$-monotonicity.) In 4D Euclidean cylindrical coordinates around a circle of length $`\mathcal{L}`$ (volume element $`d\sigma\,u^2\,du\,dS\,J`$, $`J = 1 + (u/R_0)\cos\theta`$), any map carrying transverse degree $`\lvert d\rvert = 1`$ on normal 2-spheres cannot extend smoothly across the circle without excision, and Cauchy--Schwarz on $`\int q\,dS = 4\pi d`$ gives the sharp leading lower bound:*

```math
S_4 \ge \frac{4\pi\alpha\mathcal{L}}{(1 + 2\alpha) a} - O(1) \qquad (a \downarrow 0),
```

   *attained by the radial normal map $`D_4 = (1 + 1/u^2)^2`$ (with two separated excisions summing additively, while the pure $`\alpha = 0`$ square-root density is locally integrable). Neither a single excised circle nor a neutral pair requires infrared divergence: normalizing $`(2R_0 x_3, 2R_0 x_4, \lvert x\rvert^2 - R_0^2)`$ (or replacing the third component by $`(\lvert x\rvert^2 - R_1^2)(\lvert x\rvert^2 - R_2^2)`$ for a pair) is smooth outside the circles and smoothly caps to exact vacuum outside a compact ball. On fixed excised geometry ($`R_1 = 1, R_2 = 2, a = 0.15`$), $`\sqrt{D_4} \ge 1 + \lvert q\rvert/u^2`$ yields a map-independent positive lower bound on $`\int (\sqrt{D_4}-1)^2\,dV`$, proving that the continuum infimum $`c_{\mathrm{pair}}(\alpha) = \inf S_4/(16\pi)`$ is strictly increasing in $`\alpha`$, and bounded below by the disjoint-tube integral $`\sum_{i=1}^2 (\pi R_i/2)\int_a^h [1 - u/R_i + \alpha v/((1+2\alpha)u^2\,\mathrm{artanh}(v))]\,du`$ ($`v = u/R_i`$, $`h = 0.49999`$).*

### Tier II — Primary-Verified Data Tables (Package 159)

#### Table 3. Package 159: Static Meridian $`\alpha`$-Scan, Adjacent Log-Secants, and Self-Consistent Cylinder Dilution

| Sector / Observable | Parameters | Value A | Value B | Secant / Ratio / Control |
|---|---|---|---|---|
| Static meridian ($`n=48`$, endpoints) | $`\alpha = 0.0022, 0.0050`$ | $`W`$: `17.138017` $`\to`$ `25.875985`; $`r_W`$: `0.0934274` $`\to`$ `0.1392570` | $`\Xi_1`$: `1.601160` $`\to`$ `3.603411`; $`\Omega_3`$: `25.61101` $`\to`$ `7.277993` | $`I_3`$: `0.0390457` $`\to`$ `0.1374005`; $`I_{\mathrm{can}}`$: `0.0988748` $`\to`$ `0.3271667` |
| Static meridian ($`n=48`$, $`\alpha=0.0031`$) | $`\alpha = 0.0031`$, $`H=1.0000355`$ | $`W_1=20.357113`$, $`r_W=0.1104568`$, $`\Xi_1=2.248582`$ | $`I_3=0.0658793`$, $`I_{\mathrm{can}}=0.1632716`$, $`\Omega_3=15.17928`$ | `signed r^2=0.01220071`, `abs r^2=0.01220028`, `virial=-0.00016224` |
| Adjacent log-secants ($`n=48`$) | $`[0.0022, 0.0026]`$ vs $`[0.0040, 0.0050]`$ | $`[0.0022, 0.0026]`$: $`W`$ `0.501907`, $`r_W`$ `0.488933`, $`\Xi_1`$ `0.990841` | $`[0.0040, 0.0050]`$: $`W`$ `0.501723`, $`r_W`$ `0.483497`, $`\Xi_1`$ `0.985220` | $`\Omega_3`$: `-1.523086` $`\to`$ `-1.542113`; $`I_{\mathrm{can}}`$: `1.464264` $`\to`$ `1.451235` |
| Self-consistent cylinder ($`Q=0.1`$) | $`n=200`$, $`\omega = 0.025, 0.003125`$ | `0.025`: $`Q_{\mathrm{core}}=0.0040583`$, $`Q_{\mathrm{cloud}}=0.0959417`$, $`\Delta E=0.0934772`$ | `0.003125`: $`Q_{\mathrm{core}}=0.00050728`$, $`Q_{\mathrm{cloud}}=0.0994927`$, $`\Delta E=0.0121088`$ | $`\Delta E/\omega`$: `3.739089` $`\to`$ `3.874805` (`Dmin=1.0`) |
| Self-consistent cylinder ($`Q=0.2`$) | $`n=200`$, $`\omega = 0.025, 0.003125`$ | `0.025`: $`Q_{\mathrm{core}}=0.0040583`$, $`Q_{\mathrm{cloud}}=0.1959417`$, $`\Delta E=0.1908986`$ | `0.003125`: $`Q_{\mathrm{core}}=0.00050728`$, $`Q_{\mathrm{cloud}}=0.1994927`$, $`\Delta E=0.0242786`$ | $`\Delta E/\omega`$: `7.635944` $`\to`$ `7.769140` (`Dmin=1.0`) |

#### Table 4. Package 159: 4D Excised Loop-Pair Equilibria, Second-Variation Spectra, and Continuum Lower Bounds

| $`\alpha`$ | Free Mesh (`n=12, L=6`) | Trace-Fixed (`n=8, L=6`) | Second Variation (`n=8, L=6`, `free`) | Disjoint-Tube Lower Bound (Downward) |
|---|---|---|---|---|
| `0.0022` | $`c=2.230330`$, `slope=0.3042935`, `res=8.79139e-7` | $`c=2.787191`$, `slope=0.2317756` | $`c=2.232313`$, $`\lambda_{\min}=0.0215021`$, `neg=-1.978498` | $`c_{\mathrm{low}} \ge 1.3394995`$ |
| `0.0031` | $`c=2.345120`$, `slope=0.3669533`, `res=9.58510e-7` | $`c=2.875809`$, `slope=0.2869405` | $`c=2.347443`$, $`\lambda_{\min}=0.0331273`$, `neg=-1.966873` | $`c_{\mathrm{low}} \ge 1.3588323`$ |
| `0.0036` | $`c=2.402295`$, `slope=0.3982539`, `res=9.80079e-7` | $`c=2.920760`$, `slope=0.3146946` | $`c=2.404753`$, $`\lambda_{\min}=0.0393054`$, `neg=-1.960695` | $`c_{\mathrm{low}} \ge 1.3695429`$ |
| `0.0050` | $`c=2.545705`$, `slope=0.4773100`, `res=9.37335e-7` | $`c=3.035384`$, `slope=0.3856650` | $`c=2.548351`$, $`\lambda_{\min}=0.0581711`$, `neg=-1.941829` | $`c_{\mathrm{low}} \ge 1.3994197`$ |

---

<a id="p160"></a>
## 4. Critical 4D Pullback-Area Gap, Proper-Rotation $`D_2`$ Coaxial Pairs, Optical Delay, and Open-Space Ring Dilution (Package 160)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Critical 4D Pullback-Area Gap $`C_{\pi_4} > 0`$ and Isolated Hopf-Change Logarithmic Law).**
1. *(4D scaling limit and positive $`\pi_4(S^2)`$ area gap.) On compactly supported smooth maps $`N : \mathbb{R}^4 \to S^2`$, rescaling $`x = \lambda y`$ gives $`(1+2\alpha)S[N_\lambda] = \int[\lambda^2\sqrt{\lambda^4 + \lambda^2 G_2 + G_4} - \lambda^4 + \alpha(\lambda^2 G_2 + G_4)]\,d^4y`$, strictly increasing in $`\lambda > 0`$ for every non-constant map with $`\lambda \downarrow 0`$ limit $`\alpha I_4/(1+2\alpha)`$ ($`I_4 := \int G_4\,d^4y = \lVert N^*\omega_2\rVert_{L^2}^2`$). Moreover, there exists $`\varepsilon > 0`$ depending only on the round spheres $`S^4, S^2`$ such that every smooth based map $`N : S^4 \to S^2`$ with $`\lVert N^*\omega_2\rVert_{L^2} < \varepsilon`$ is null-homotopic:*
   *Proof sketch:* Given a smooth based map $`N : S^4 \to S^2`$ with small $`I_4`$, first deform $`N`$ in a local target chart around the basepoint value so that the deformed map is constant on a small geodesic ball around the basepoint of $`S^4`$, at an arbitrarily small additive cost $`\delta > 0`$ in $`I_4`$ (using boundedness of $`dN`$); this preserves the based homotopy class and makes the stereographic pullback compactly supported on $`\mathbb{R}^4`$. On the trivial $`\mathfrak{so}(3)`$ bundle over $`S^4`$, define the smooth connection path $`A_t = -t N \times dN`$ ($`t \in [0, 1]`$), whose curvature is $`F_t(X,Y) = (t^2 - 2t)d_X N \times d_Y N`$ and whose endpoint satisfies $`dN + A_1 \times N = 0`$. Conformally shrinking the compactly supported stereographic representative by $`\lambda \downarrow 0`$ preserves $`\lVert F_t\rVert_{L^2}`$ conformally while sending $`\lVert A_t\rVert_{L^2} = O(\lambda) \to 0`$. Applying the Petrache--Rivière small-curvature $`W^{2,2}`$ Coulomb gauge lemma on $`S^4`$ (Theorem A.1 in the author's PDF `petrache-riviere-ym-06-13.pdf`, p. 43 / Theorem B.1 in the current arXiv PDF `arXiv:1306.2010`, p. 49; followed by $`W^{1,4}`$ smoothing via geodesic-ball averages) along a fine partition $`0 = t_0 < \dots < t_m = 1`$ yields smooth gauges $`g_i`$ ($`g_0 = 1`$) whose step transitions $`h_i = g_i^{-1} g_{i+1}`$ obey $`\lVert dh_i\rVert_{L^4} \le C(\lVert A_i^{g_i}\rVert_{L^4} + \lVert A_{i+1}^{g_{i+1}}\rVert_{L^4} + \lVert A_i - A_{i+1}\rVert_{L^4}) < \eta_{SO(3)}`$, making every $`h_i`$ and hence $`g_m`$ contractible in $`\pi_4(SO(3))`$. Then $`N' = g_m^{-1} N`$ satisfies $`\lvert dN'\rvert \le C\lvert A_1^{g_m}\rvert`$ with $`\lVert dN'\rVert_{L^4} < \eta_{S^2}`$, so $`N'`$ and $`N`$ are contractible. Evaluating the suspension-Hopf generator $`u(x) = \mathrm{Hopf}(\cos f(r), \sin f(r)\,\mathrm{Hopf}(x/r))`$ ($`\xi = \ln r`$, $`I_4 = \frac{32\pi^2}{3}\int[16\sin^4 f + 8\sin^2 f(\partial_\xi f)^2]\,d\xi`$, Bogomolny profile $`\partial_\xi f = -\sqrt{2}\sin f`$) yields the exact two-sided bound:*

```math
0 < C_{\pi_4} := \inf_{[N] \neq 0 \in \pi_4(S^2)} \int_{S^4} G_4\,dV \le \frac{2048\sqrt{2}\,\pi^2}{9}, \qquad \inf_{[N]\neq 0} S_\alpha[N] = \frac{\alpha}{1 + 2\alpha}\,C_{\pi_4} \quad \text{(unattained at finite scale)}.
```

2. *(Sharp logarithmic divergence at an isolated Hopf-change point.) Any continuous transition on a 4D cylinder from spatial $`H = 1`$ to $`H = 0`$ with constant lateral vacuum must have a boundary $`S^3 \to S^2`$ of Hopf index $`\pm 1`$ and cannot extend continuously through the interior. Around an isolated singularity of Hopf index $`H \neq 0`$, writing $`\beta = N^*\omega_2`$ on unit $`S^3`$ with co-closed primitive $`A`$, Bochner's identity $`\lVert dA\rVert^2 = \lVert\nabla A\rVert^2 + 2\lVert A\rVert^2`$ and $`\lVert dA\rVert^2/2 \le \lVert\nabla A\rVert^2`$ give $`\lVert A\rVert_2 \le \lVert\beta\rVert_2/2`$, so $`16\pi^2\lvert H\rvert \le \lVert\beta\rVert_2^2/2`$. Integrating across $`r_4 \in [\varepsilon, r_0]`$ yields the sharp leading action for $`\lvert H\rvert = 1`$ (attained on the standard Hopf cone $`N(x) = \eta(x/\lvert x\rvert)`$ with $`D_4 = (1 + 4/r_4^2)^2`$ and finite at $`\alpha = 0`$):*

```math
S_{\mathrm{point}}(\alpha; r_0, \varepsilon) = \frac{32\pi^2\alpha}{1 + 2\alpha}\,\log\!\left(\frac{r_0}{\varepsilon}\right) + O(1) \qquad (\varepsilon \downarrow 0).
```

**Theorem 4.2 (Proper-Rotation $`D_2`$ Coaxial Equivalence, Equatorial Delay Scaling, and Open-Space Ring Dilution).**
1. *(Proper-rotation $`D_2`$ classification and exact coaxial degeneracy.) Under the coordinate half-turn group $`D_2 = \{1, X, Y, Z\}`$ with vacuum-preserving target characters $`\sigma : D_2 \to \{\pm 1\}`$ on the transverse target plane, $`\sigma_Z = +1`$ forces any compact upper core to factor through the degree-2 branched double cover $`z \mapsto z^2`$, forcing even individual $`H`$. Thus odd individual cores leave exactly two characters, $`(\sigma_X, \sigma_Y, \sigma_Z) = (+--)`$ and $`(-+-)`$, both requiring a longitudinal normal to any rank-2 dipole plane (excluding transverse rank-2 dipole cores). Spatial quarter-turn conjugation $`L`$ around the $`z`$-axis swaps $`X`$ and $`Y`$ while preserving $`Z`$, the square box, and the separation weight $`\psi`$, proving that the two coaxial characters have identically equal static infima at every separation $`d`$, with gluing upper bound $`V_D := E_{\mathrm{pair}} - 2E_{\mathrm{single}} \le 0`$ (measuring both interaction and midplane vacuum-trace release).*
2. *(Equatorial optical delay scaling.) Under the radial refractive index $`n^2(s) = s^3(1+2\alpha s)/(1+2\alpha s^3)`$ ($`s = \sqrt{D}`$) and $`x = \sqrt{\alpha}\,y`$, the exact identity $`\alpha n^2 = (\frac{1}{2} + \alpha s)[2\alpha s^3/(1 + 2\alpha s^3)]`$ sends $`\sqrt{\alpha}\,n \to \sqrt{1/2 + j}`$ on $`\{j > 0\}`$ and $`1/\sqrt{2}`$ on $`\{j = 0, T > 0\}`$. Thus on any fixed compact profile encountering nonzero gradient on the equatorial ray, $`\Delta T = \int_0^\infty (n_{\mathrm{eq}} - 1)\,dr`$ converges to a finite positive constant as $`\alpha \downarrow 0`$ rather than scaling as $`\sqrt{\alpha}`$; if instead a fixed infinite profile carries an equatorial area tail $`j(y) \sim c y^{-6}`$ ($`c > 0`$, $`T = O(y^{-6})`$), substituting $`y = \alpha^{-1/9} z`$ yields $`\Delta T \sim \alpha^{-1/9}\int_0^\infty c^{3/2}(z^{18} + 2c^3)^{-1/2}\,dz`$.*
3. *(Open-space $`H = 0, m = 1, Q > 0`$ ring dilution and unconditional $`\sigma_z \to \infty`$.) For fixed $`\alpha > 0, Q > 0`$ on open $`\mathbb{R}^3`$, testing $`\Theta = L^{-1}t\beta(\rho/L, z/L)`$ with $`\omega = 1/L`$ achieves exact $`Q`$ with $`E = O(L^{-1})`$, so $`\inf E = 0`$ (unattained). Along every minimizing sequence, $`\omega \to 0`$, every ball of radius $`r`$ loses charge uniformly via $`Q(B_r) \le C_\alpha \omega(1 + r^2)E \to 0`$, and integrating by parts against $`(z - z_0)^2`$ establishes the unconditional RMS axial thickness bound (without any compact-support hypothesis):*

```math
Q \le C_\alpha\bigl[\sigma_z\sqrt{\omega Q E} + \omega E\bigr] \implies \sigma_z \ge c_\alpha\sqrt{\frac{Q}{\omega E}} \longrightarrow \infty,
```

   *while the smooth dilated sequence simultaneously achieves vanishing strong tangent $`L^2`$ Euler--Lagrange residual $`O(L^{-3/2}) \to 0`$.*

### Tier II — Primary-Verified Data Tables (Package 160)

#### Table 5. Package 160: Proper-Rotation $`D_2`$ Coaxial Pair Descents, Preimage Reconfiguration, and 4D Area/Point Action

| Sector / Run | Grid / Parameters | Metric A | Metric B | Control / Linking / Cutoff |
|---|---|---|---|---|
| Deep $`D_2`$ coaxial pairs ($`\sigma_X = \pm 1`$) | $`97^3`$, $`d/R_1 = 2.6, 3.5, 5.0`$ | $`2.6`$: $`V=-0.0564245`$, `comp=[2,2]` | $`3.5`$: $`V=-0.0291859`$, `comp=[2,2]` | $`5.0`$: $`V=-0.0097945`$, `margin=0.953197`, `grad=9.78295e-6` |
| Deep $`D_2`$ step sensitivity ($`d/R_1 = 2.6`$) | $`65^3`$ & $`81^3`$, `180` steps vs deep | `65`: `-0.0573025` (`180`) vs `-0.0641294` (deep) | `81`: `-0.0390655` (`180`) vs `-0.0594119` (deep) | `81` `180`-step fails `20%` depth cutoff; `97` deep `-0.0564245` |
| Continuation & fiber linking ($`81^3`$, $`\sigma_X=+1`$) | $`d/R_1 = 1.4, 1.8, 2.0, 2.2`$ | `1.4`: $`V_8=-3.183012`$, `V27=-3.215785`, `diag(1,1)` (cross) | `1.8`: $`V_8=-1.293637`$, `[[2]]`; `2.0`: $`V_8=-0.757296`$, `[[1],[1]]` | `2.2`: $`V_8=-0.385509`$, `V27=-0.386476`, `diag(1,1)` (separated) |
| Matched excised cylinder ($`\varepsilon=0.08`$) | `[24, 80, 40]`, $`\alpha = 0.0026, 0.0031, 0.0034, 0.0040`$ | `0.0026`: $`S=8.189552`$; `0.0031`: $`S=9.057290`$ | `0.0034`: $`S=9.554743`$; `0.0040`: $`S=10.508018`$ | `margin >= 0.962502`, `inner=-1`; coarse `[12,32,24]` `3` rejected (`margin < 0`) |
| 4D Cartesian & suspension descents | $`29^4, 33^4`$ (`S`, `I4`) & `160` suspension | `33^4`: $`S: 270.9627 \to 121.9211`$; $`I_4: 3964.571 \to 3219.162`$ | `160` (`quartic`, $`\pm 0.6`$): $`I_4 \to 3176.365`$ | exact analytic suspension infimum $`2048\sqrt{2}\pi^2/9 = 3176.159`$ |

#### Table 6. Package 160: Equatorial Optical Delay, $`\ell = 1`$ Open-Operator Pole, and Open-Space Ring Dilution ($`Q = 0.18`$)

| Sector / Observable | Parameters | Value A | Value B | Scaling / Residual |
|---|---|---|---|---|
| Equatorial delay & $`\ell=1`$ pole (`n=48`) | $`\alpha = 0.0022, 0.0031, 0.0050`$ | `0.0022`: $`\Delta T=6.087176`$, $`\mathrm{Re}\,k=0.782211`$, $`-\mathrm{Im}\,k=0.000216104`$ | `0.0031`: $`\Delta T=6.039559`$, $`\mathrm{Re}\,k=0.778022`$, $`-\mathrm{Im}\,k=0.000402465`$ | `0.0050`: $`\Delta T=5.956615`$, $`\mathrm{Re}\,k=0.771150`$, $`-\mathrm{Im}\,k=0.000939187`$ |
| Delay-normalized invariants (`n=48`) | $`\alpha = 0.0022, 0.0031, 0.0050`$ | $`1/(W_1\Delta T)`$: `0.00958569`, `0.00813352`, `0.00648789` | $`\mathrm{Re}\,k / W_1`$: `0.0456419`, `0.0382187`, `0.0298018` | monotonic decrease; contradicts $`\Delta T \propto \sqrt{\alpha}`$ |
| Open-space ring ($`Q=0.18`$, $`n=48`$) | $`L = 3, 6, 12, 24`$ | `L=3`: $`E=0.2484483`$, $`\omega=1.379861`$, $`R_{\mathrm{rms}}=1.732327`$, $`\sigma_z=1.083895`$ | `L=6`: $`E=0.1242636`$, $`\omega=0.690369`$, $`\sigma_z=2.169157`$ | `L=12`: $`E=0.0621312`$, $`\sigma_z=4.338238`$; `L=24`: $`E=0.0310653`$, $`\sigma_z=8.676343`$ |
| Open-space ring convergence ($`n=48`$) | $`L = 3, 24`$ | `L=3`: `min D=0.9953263`, `weak_l2=1.56901e-8` | `L=24`: `min D=0.9999989`, `weak_l2=3.17545e-9` | $`R_{\mathrm{rms}}(24)=13.85577`$ ($`E \propto L^{-1}`$, $`\sigma_z \propto L`$) |

---

<a id="p161"></a>
## 5. Nonlinear Bessel Cylinder Thresholds, Traveling-Ring Exclusion, $`O(r^{-4})`$ Cones, and Transverse Proper-Rotation Pairs (Package 161)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Nonlinear Bessel Cylinder Threshold $`R_*(\alpha)`$ and $`O(Q^4)`$ Exact-vs-Quadratic Cylinder Energy Gap).**
1. *(Determinant identity, linear spectral threshold, and nonlinear critical radius $`R_*(\alpha)`$.) On an infinite cylinder of radius $`R`$ with lateral vacuum trace and $`m = 1`$ phase rotation $`u = -\omega(e_3 \times N)`$, the determinant factors exactly as*

```math
D_\omega = 1 + \lvert n_\rho\rvert^2 + \lvert n_z\rvert^2 + \lvert n_\rho \times n_z\rvert^2 + (\rho^{-2} - \omega^2)A, \qquad A = 1 - n_3^2 + n_{3,\rho}^2 + n_{3,z}^2,
```

   *so $`D_\omega \ge 1`$ for every profile whenever $`\lvert\omega\rvert R \le 1`$. Near vacuum, the quadratic form has spectral bottom $`j_{1,1}^2/R^2 - \omega^2`$ (strictly positive on every nonzero compactly supported $`L^2`$ probe even at equality, where coercivity fails; closing Dirichlet ends at $`\pm Z`$ adds $`(\pi/2Z)^2`$). Exactly on the critical line $`\lvert\omega\rvert R = j_{1,1}`$, writing $`t = \rho/R`$, $`f(t) = J_1(j_{1,1} t)`$, $`h_* = t^{-2} - j_{1,1}^2`$, $`d = 1 + 2\alpha`$, the energy per $`2\pi`$ length of $`\theta = \epsilon f`$ starts at $`\epsilon^4(C_0 + C_1/R^2)`$ with*

```math
C_0 = \frac{1}{2}\int_0^1 t f^2 f'^2\,dt > 0, \qquad B = \frac{1}{2}\int_0^1 t h_* f^2 f'^2\,dt < 0, \qquad A_J = \frac{1}{8}\int_0^1 t (f'^2 + h_* f^2)^2\,dt > 0, \qquad C_1 = B - \frac{A_J}{d} < 0,
```

   *fixing a unique nonlinear critical radius $`R_*(\alpha) = \sqrt{(A_J/d - B)/C_0}`$ for every $`\alpha \ge 0`$ (at $`\alpha = 0.0031`$, outward interval-certified in `[4.338566791298, 4.338566791299]`):*
   - *For $`R < R_*(\alpha)`$: choosing $`\theta = \epsilon f(t)\zeta(z/\epsilon^{-3/2})`$ gives strictly negative reduced energy with vanishing $`H^1`$ norm $`O(\epsilon^{1/4})`$ and $`D \to 1`$, so vacuum loses local energetic minimality.*
   - *For $`R > R_*(\alpha)`$: decomposing $`w(\rho,z) = f(\rho/R)c(z) + h_1(\rho,z)`$ ($`c \in \mathbb{R}^2`$, $`h_1 \perp f`$ in $`L^2(\rho\,d\rho)`$) absorbs mixed $`O(\lvert c\rvert^3 \lVert h_1\rVert)`$ terms into the second radial eigenvalue gap, proving that vacuum is locally minimal across all sufficiently small uniform regular $`m=1`$ jets (both tangent polarizations).*
   - *At $`R = R_*(\alpha)`$: in the cubic-corrected family $`\theta = \epsilon f + u \epsilon^3 f^3`$ at $`\alpha = 0.0031`$, the sixth-order coefficient $`a_0 + a_1 u + a_2 u^2`$ attains an interval-certified positive minimum in `[0.0012437771, 0.0012437772]` at $`u_* \in [-0.0484058814, -0.0484058813]`$.*
2. *(Unconditional $`O(Q^4)`$ cylinder energy gap and movable-wall collapse.) On any fixed bounded cylinder with nonempty $`H = 1`$ sector and $`\alpha > 0`$, without assuming minimizer attainment or non-degeneracy, there exist $`C \ge c > 0`$ such that for all sufficiently small $`\lvert Q\rvert`$:*

```math
-C Q^4 \le \inf E_{\mathrm{ex}}(Q) - \inf E_{\mathrm{quad}}(Q) \le -c Q^4, \qquad E_{\mathrm{quad}} := E_{\mathrm{stat}} + \frac{Q^2}{2I}, \qquad I = 2\int F_\alpha'(D_0)A\,dV.
```

   *Proof sketch:* On any bounded static sublevel, post-composing by a polar-cap collapsing map and applying the divergence-free Whitehead bound $`1 \le C \lVert B_*\rVert_2^2 \lvert V\rvert^{1/3}`$ on the equatorial belt $`V = \{\lvert n_3\rvert < c_0\}`$ establishes uniform positive lower bounds on $`I`$ and $`U = \int A^2 D_0^{-3/2}\,dV`$, while $`A \le D_0`$ gives uniform upper bounds; substituting $`o(Q^4)`$-minimizers of each functional into the other yields both sides. On a smooth non-degenerate minimizing sheet, both functionals share the same $`O(Q^2)`$ profile shift, so their leading difference coefficient equals $`-U/[8(1+2\alpha)I^4]`$ evaluated on the static map (whereas replacing $`I`$ by the literal scalar-product integral $`I_{159}`$ shifts the difference already at order $`O(Q^2)`$ with coefficient $`(1/I - 1/I_{159})/2`$). Under an open axial domain with self-consistent movable wall $`R = I/Q`$, attaching a diluted $`H = 0`$ torus at $`\rho \asymp L, z \asymp 3L`$ collapses the infimum to the static infimum (blocked at fixed height $`Z`$ by the vertical Poincaré bound $`I \le C_\alpha(1+Z^2)E_{\mathrm{stat}}`$).*

**Theorem 5.2 (Open-Space Traveling-Ring Infimum $`E \downarrow P`$, Negative Second Variation, $`O(r^{-4})`$ Characteristic Cones, and Transverse Proper-Rotation Characters).**
1. *(Exact open-space traveling-ring infimum and local-minimizer exclusion.) On $`H = 0, m = 1`$ maps with conserved azimuthal charge $`Q > 0`$ and axial momentum $`P > 0`$, testing $`u = -\mathrm{sgn}(P) n_z`$ in the Legendre Hamiltonian gives $`D(u) = 1 + \lvert B_\rho\rvert^2 + \lvert B_\varphi\rvert^2 + \lvert B_\rho \times B_\varphi\rvert^2 \ge 1`$ and strictly $`E > \lvert P\rvert`$ on every smooth localized map. Conversely, the dilated $`H = 0`$ torus wavepacket $`\theta = t L^{-3/2}\beta(\rho/L, z/L)`$, $`\Phi = \varphi + kz`$, $`v = 1/2`$, $`\omega = (1-v)k`$ yields $`(Q, P, E) = (C_\beta t^2 k, C_\beta t^2 k^2, C_\beta t^2 k^2) + O(L^{-2})`$, proving $`\inf E = P`$ (unattained). Moreover, no regular localized traveling local minimizer exists with $`0 < v < 1`$, uniformly quiet tail, and absolutely convergent charge under the following exact branch hypotheses:*
   - *If $`\omega \neq 0`$ and the $`(\omega, v)`$ budget response matrix $`\partial(Q, P)/\partial(\omega, v)`$ of the core is invertible: placing a distant meridional bump on a torus of large radius $`S`$ yields a strictly negative vacuum Hessian $`2\pi\int\rho[\beta_\rho^2 + (1-v^2)\beta_z^2 + (\rho^{-2}-\omega^2)\beta^2]\,d\rho\,dz < 0`$, and restoring exact $`(Q, P)`$ via the inverse $`(\omega, v)`$ response matrix incurs an arbitrarily small Schur-complement correction as the torus recedes along $`z`$.*
   - *If $`\omega = 0`$ and $`\alpha > 0`$ (or, at $`\alpha = 0`$, assuming $`\lvert j'_\rho\rvert/\rho \in L^1(\rho > 1)`$ explicitly): boosting to the comoving frame gives a static map with $`\nabla\cdot\mathbf{j}' = 0`$, $`j_z' \in L^1`$, and $`\lvert j_\rho'\rvert/\rho \in L^1(\rho > 1)`$ (guaranteed automatically by finite energy whenever $`\alpha > 0`$), forcing $`\partial_z \int j_z'\,d^2x = 0`$, hence $`\int j_z'\,d^2x \equiv 0`$ and $`Q = 0`$, contradicting $`Q > 0`$.*
2. *(Traceless Ricci uniqueness vs $`O(r^{-4})`$ characteristic-cone asymptotics.) For the independent traceless Ricci equation $`R_{\mu\nu} = \frac{1}{4} R g_{\mu\nu}`$ in isotropic coordinates $`A = e^{2f}, B = e^{2h}`$, the contracted Bianchi identity plus asymptotic flatness forces $`R \equiv 0`$, $`R_{\mu\nu} = 0`$, and unique exterior coefficients $`(\gamma_1, \beta_2, \gamma_2) = (1, 1, 1)`$ ($`M > 0`$). By contrast, for the unmodified determinantal action $`\mathcal{L}_\alpha`$, on ANY smooth rank-1 or rank-2 jet with $`4 \times 2`$ derivative matrix $`B`$ ($`C = (I_2 + B^{\mathsf{T}}\eta^{-1}B)^{-1}`$, $`\theta = -2DF_\alpha''/F_\alpha'`$), the principal symbol determinant factors as $`(K - x^{\mathsf{T}}Cx)(K - \theta x^{\mathsf{T}}Cx)`$, fixing the two covariant cone representatives*

```math
G_1 = \eta + B B^{\mathsf{T}}, \qquad G_2 = \eta + \theta B\bigl[I_2 + (1 - \theta)B^{\mathsf{T}}\eta^{-1}B\bigr]^{-1} B^{\mathsf{T}}.
```

   *On every quiet asymptotic end with $`\lvert B\rvert = O(r^{-2})`$ (and likewise after determinant normalization to $`\det G = -1`$), both $`G_1`$ and $`G_2`$ have identically vanishing $`r^{-1}`$ and $`r^{-2}`$ terms and leading $`O(r^{-4})`$ field corrections, so no positive $`1/r`$ cone mass $`M_{\mathrm{cone}}`$ exists on such quiet ends.*
3. *(Proper half-turn transverse $`H = +2`$ classes.) Under the single proper coordinate half-turn $`X = \mathrm{diag}(1, -1, -1)`$ ($`\det X = +1`$), the vacuum-preserving subgroup $`SO(2)`$ has exactly two involutions $`T \in \{I, R_3(\pi)\}`$. Because $`H[T \circ N \circ X] = (\deg X)(\deg T)^2 H[N] = H[N]`$ and the upper center $`(0, 0, d/2)`$ has trivial stabilizer in $`\{1, X\}`$, both characters admit smooth compactly supported transverse $`H = +2`$ representatives (whereas any improper spatial reflection still forces $`H = 0`$).*

### Tier II — Primary-Verified Data Tables (Package 161)

#### Table 7. Package 161: Bessel Critical-Line Intervals, Fixed-Cylinder $`O(Q^4)`$ Gap, Movable-Wall Dilution, and Traveling Rings

| Sector / Benchmark | Parameters | Primary Metric A | Primary Metric B | Exact Control / Outward Interval |
|---|---|---|---|---|
| Bessel critical-line intervals | $`\alpha = 0.0031`$, $`\lvert\omega\rvert R = j_{1,1}`$ | $`C_0 \in [0.0338539423, 0.0338539424]`$, $`C_1 \in [-0.6372382342, -0.6372382341]`$ | $`B \in [-0.2607009810, -0.2607009809]`$, $`A_J \in [0.3788717841, 0.3788717842]`$ | $`R_* \in [4.338566791298, 4.338566791299]`$, $`j_{1,1} \in [3.8317059702, 3.8317059703]`$ |
| Critical-line quartic & 6th-order check | $`n=96`$ ($`\epsilon=0.01`$) & $`n=64`$ ($`\epsilon=0.015`$) | $`R_*/2`$: `-0.1015617` (`anal=-0.1015618`); $`2R_*`$: `+0.02539041` (`anal=+0.02539046`) | 6th-order outward min: `[0.0012437771, 0.0012437772]` at `u* in [-0.0484058814, -0.0484058813]` | direct 6th-order ($`\epsilon=0.015`$): `0.001243734` |
| Static cylinder sheet ($`H=1`$) | $`n_\rho = 40, 60`$, $`\alpha = 0.0031`$ | `40`: $`W=20.416953`$, $`I=0.1596571`$, $`I_{159}=0.0619045`$ | `60`: $`W=20.393120`$, $`I=0.1589539`$, $`I_{159}=0.0615522`$ | `60` predictions: $`c_4 = -0.4325615`$, $`c_{2,159} = -4.977615`$ |
| Fixed-cylinder $`O(Q^4)`$ vs $`O(Q^2)`$ | $`n_\rho = 60`$, $`Q = 0.01125, 0.045, 0.18, 0.30`$ | $`\Delta/Q^4`$: `-0.4324787`, `-0.4312686`, `-0.4126734`, `-0.3810905` | $`\Delta_{159}/Q^2`$: `-4.975693`, `-4.945348`, `-2.429439`, `-0.7643965` | `omega*R`: `0.0297214` $`\to`$ `0.7212194` (`min D=1.0`) |
| Movable wall $`R=I/Q`$ (`order=96`) | $`Q = 0.045, 0.18, 0.30`$, $`R = 6, 24`$ | `0.045`: $`\Delta E = 0.0511387`$ (`R=6`) $`\to`$ `0.0249766` (`R=24`) | `0.18`: $`\Delta E = 0.3996961`$ (`R=6`) $`\to`$ `0.1121026` (`R=24`) | `0.30`: $`\Delta E = 0.7096226`$ (`R=6`) $`\to`$ `0.1895537` (`R=24`) |
| Traveling ring ($`Q=0.18, P=0.25`$) | $`n_\rho=64`$, $`L = 6, 12, 24`$ & distant Hessian | $`E-P`$: `0.0259900`, `0.0066638`, `0.0017357` (`rho_rms`: `3.46328` $`\to`$ `13.81516`) | explicit probe (`96`): $`E-P = 0.0661792, 0.0159774, 0.0039618`$ | distant probe ($`\epsilon=0.001`$): $`H = -0.3256236`$ (`L=6`), `-0.3551905` (`L=24`) |

#### Table 8. Package 161: Algebraic Cone/Ricci Controls and Transverse Proper-Rotation $`H = +2`$ Pair Channels ($`T \in \{R_3(\pi), I\}`$)

| Channel / Series | Grid & $`d/R_1`$ | Primary $`V`$ (8-pt / 27-pt) | Alternative Quad / Coaxial Ref | Preimage Components / Rank / Status |
|---|---|---|---|---|
| Cone & Ricci exact controls | `500` tests, rank-1 & rank-2 | det err: `1.33227e-15` (rot & travel); `j11^2=14.68197` (`FEM64=14.68389`) | cone err: `4.94049e-15` (phase), `5.68989e-15` (lat), `6.43929e-15` (rank-2) | Ricci $`(\gamma_1,\beta_2,\gamma_2)=(1,1,1)`$; wrong-coeff res `(7.0, 6.0, 6.0)` |
| Transverse `path` ($`T = R_3(\pi)`$, $`\sigma=-1`$) | $`65^3, 81^3, 97^3`$, $`d/R_1 = 3.5`$ | `65`: `-0.0156242`, `81`: `-0.0149459`, `97`: `-0.0145473` | `97` alt: `-0.0143533`; coaxial `97`: `-0.0291859` | `[2, 2]` separated, `sigma2/sigma1 = 0.949774` (`min=0.228926`), `OK` |
| Transverse `path` ($`T = R_3(\pi)`$, $`\sigma=-1`$) | $`65^3, 81^3, 97^3`$, $`d/R_1 = 5.0`$ | `65`: `-0.0062199`, `81`: `-0.0060980`, `97`: `-0.0060235` | `97` alt: `-0.0060338`; coaxial `97`: `-0.0097945` | `[2, 2]` separated, `sigma2/sigma1 = 0.969595` (`min=0.961419`), `OK` |
| Transverse `short` 27-pt ($`T = R_3(\pi)`$) | $`65^3, 81^3`$, $`d/R_1 = 2.6`$ | `65`: `-0.0367923`, `81`: `-0.0333208` | `81` alt: `-0.0347448`; coaxial `81`: `-0.0594119` | `[2, 2]` separated, `sigma2/sigma1 = 0.903256`, `OK` (`iso` stalls at `0.0503`) |
| Transverse `path` ($`T = I`$, $`\sigma=+1`$) | $`65^3, 81^3, 97^3`$, $`d/R_1 = 3.5, 5.0`$ | `97` ($`3.5`$): `-0.0983449` (`grad=0.0202295`); `97` ($`5.0`$): `-0.1992229` (`grad=0.0244323`) | `97` alt: `-0.0989697` ($`3.5`$), `-0.1999516` ($`5.0`$) | `[2, 2]`, stalls at rank cutoff `sigma2/sigma1 = 0.051115` / `0.050001` |
| Transverse `warm` ($`T = I`$, $`\sigma=+1`$) | $`65^3, 81^3, 97^3`$, $`d/R_1 = 3.5, 5.0`$ | `97` ($`3.5`$): `-2.357643` (`[1, 1]` merged); `97` ($`5.0`$): `-0.3008724` (`[2, 2]` sep) | `5.0`: `65` `-0.3023128`, `81` `-0.3014048`, `97` alt `-0.3015205` | `5.0` `warm`: `[2, 2]` separated, `sigma2/sigma1 = 0.322862`, `OK` |

---

## 6. Tier III: Complete Exclusions Ledger & Explicit `OPEN` Problems

Strictly following the series integrity rule, every negative certificate, numerical cutoff rejection, and unresolved continuum problem across Packages 158–161 is stated explicitly without extrapolation:
1. **Constrained ring subclasses & 3D dipole asymptotics (Theorems 2.1–2.3):** While $`\inf_{Q=Q_0, W=2\omega Q_0} W R_{\mathrm{eff}}/Q_0 = \sqrt{2}`$ is exact for free $`0 < \omega < 1`$, sharp constants at fixed $`\omega < 1`$ and classification of all minimizing sequences remain open, and the scalar virial identity alone does not prove existence of a stationary PDE solution. In 3D pair descents with only a single scalar separation constraint, core axes can rotate, arc-length centroids lack energy-topology compactness, and the asymptotic dipole ratio $`V_\parallel/V_\perp \to -2`$ is not confirmed on the tested $`d/R_1 \le 5`$ nodes. Likewise, 3D preimage displacements at $`t \le 2`$ (`24/31` for $`H=1`$, `7/31` for $`H=2`$) leave late-time velocity beyond $`t = 2`$ and continuum convergence open.
2. **Coupled radial potentials & finite-ball minimality (Theorems 2.2–2.3):** Cooperative positivity $`\mathcal{Q} > 0`$ holds unconditionally whenever $`V_T \le 0`$ ($`< 0`$ on an open interval), and calibration $`c_*(v)`$ is exact for any prescribed spline; however, continuum 3D potentials, kinetic coefficient $`c/(E_1 R_1^2)`$, and global minimality of the adaptive finite-ball rotational branch (plus equality of full 3D and axisymmetric static infima $`e_1`$) remain open.
3. **Static meridian global minimality & 4D excised-loop continuum gap (Theorems 3.1–3.2):** Numerical secants across 7 values of $`\alpha \in [0.0022, 0.0050]`$ do not certify the continuous derivative sign between nodes or the asymptotic exponent of inertia/radius along a global minimizing sheet; and for the 4D excised loop pair ($`R_1 = 1, R_2 = 2, a = 0.15`$), a real quantitative gap remains between the disjoint-tube continuum lower bound (`1.3395..1.3994`) and the local discrete minimum (`2.2303..2.5457`), with infinite-box convergence rate and full 4D non-axisymmetric stability open.
4. **Optimal $`C_{\pi_4}`$ constant, finite-excision minimum, & coaxial pair global minimality (Theorems 4.1–4.2):** $`0 < C_{\pi_4} \le 2048\sqrt{2}\pi^2/9`$ proves a strict gap without determining the exact global constant or existence of a pure-$`I_4`$ minimizer; likewise, global minimality at finite excision $`\varepsilon = 0.08`$ on the Hopf-change cylinder, continuum preimage-reconnection threshold inside $`d/R_1 \in [1.4, 2.2]`$, infinite-box global minimum and dynamical force of coaxial pairs, the $`\alpha \downarrow 0`$ law of $`\Delta T`$ along relaxed meridians, and metastable positive-energy axial ring branches remain open.
5. **Bessel $`R = R_*`$ general sixth-order minimality & fixed-cylinder $`O(Q^6)`$ remainder (Theorem 5.1):** At the double threshold $`\lvert\omega\rvert R = j_{1,1}`$, $`R = R_*(\alpha)`$, the cubic-corrected sixth coefficient is strictly positive (`[0.0012437771, 0.0012437772]`), but arbitrary $`\epsilon^3`$ radial profile corrections and dynamical orbital stability remain open. On fixed bounded cylinders, $`-C Q^4 \le \inf E_{\mathrm{ex}} - \inf E_{\mathrm{quad}} \le -c Q^4`$ is proved unconditionally, while non-degeneracy of the static Hessian, uniqueness of a global $`c_4`$ coefficient, and $`O(Q^6)`$ remainder control remain open (a degenerate $`x^4`$ quartic model shifts the remainder to $`O(Q^{14/3})`$).
6. **Traveling-ring saddles/lifetimes, multi-mode cones, & transverse $`T = I`$ path existence (Theorem 5.2):** Excluding regular localized traveling local minimizers ($`0 < v < 1`$, quiet tail, absolutely convergent charge, under invertible $`(\omega, v)`$ response matrix for $`\omega \neq 0`$ and $`\alpha > 0`$ or explicit $`\lvert j'_\rho\rvert/\rho \in L^1(\rho > 1)`$ for $`\omega = 0`$) does not exclude regular saddle solutions or measure free-release confinement lifetimes. The $`O(r^{-4})`$ cone proof relies on quiet $`\lvert B\rvert = O(r^{-2})`$ ends and does not derive a separate metric evolution from $`N \in S^2`$ or classify multi-mode non-spherical radiation backgrounds. In transverse proper-rotation $`H=+2`$ pairs, global minimality, free dynamical force, and existence of a uniformly rank-regular path from registered starts to the separated $`T = I`$ witness at $`d/R_1 = 5.0`$ (or to the 27-point $`d/R_1 = 2.6`$ branch) remain open.

### Table 9. Consolidated Tier III `OPEN` Ledger (Packages 158–161)

| Topic | Exact Status (`OPEN` vs Proved/Excluded) | Primary Archive Provenance |
|---|---|---|
| Fixed-$`\omega`$ ring infima, 3D pair asymptotics, & $`t > 2`$ preimage velocity | Free-$`\omega`$ infimum $`\sqrt{2}`$, thin-ring refutation, $`\rho^{-1}`$ scaling, and centroid discontinuity are proved; fixed-$`\omega`$ sharp constants, continuum 3D $`V_\parallel/V_\perp \to -2`$ convergence, and $`t > 2`$ core velocity remain open | `archive_158/OPEN.md`, `archive_158/SHARP.md`, `archive_158/RINGS.md`, `archive_158/PAIR.md`, `archive_158/CENTROID.md`, `archive_158/MOTION.md` |
| Coupled radial continuum potentials & finite-ball global minimality | Cooperative $`\mathcal{Q} > 0`$ ($`V_T \le 0`$), Rayleigh calibration $`c_*(v)`$, six-point underdetermination, and fixed-ball rotational gap are proved; continuum 3D potentials, global finite-ball minimality, and 3D vs axisymmetric $`e_1`$ equality remain open | `archive_158/OPEN.md`, `archive_158/SPECTRAL.md`, `archive_158/CALIBRATION.md`, `archive_158/ROTATION.md`, `archive_158/FINITE-BALL.md`, `archive_158/REJECTED.md` |
| Static meridian global minimality & continuous $`\alpha`$-derivatives | $`\sqrt{\alpha}`$ static infimum law, $`b_{\max} = \infty`$ refutation, self-consistent $`E_{\mathrm{cyl}}(Q_0) = e_1`$, and reflection $`H = 0`$ obstruction are proved; global minimality of the meridian branch and continuous $`\alpha`$-exponents of inertia/radius remain open | `archive_159/OPEN.md`, `archive_159/SCALE.md`, `archive_159/HELICITY.md`, `archive_159/CYLINDER.md`, `archive_159/TOPOLOGY.md`, `archive_159/REJECTED.md` |
| 4D excised-loop continuum gap & non-axisymmetric 4D stability | Sharp $`4\pi\alpha\mathcal{L}/[(1+2\alpha)a]`$ divergence, compact finite-action extensions, strict $`\alpha`$-monotonicity, and positive smallest eigenvalue $`\lambda_{\min}`$ of the discrete axisymmetric Hessian are established; closing the continuum lower-bound gap (`1.3588` vs `2.3451` at $`\alpha=0.0031`$) and full 4D stability remain open | `archive_159/OPEN.md`, `archive_159/LOOPS.md`, `archive_159/TABLES.md`, `archive_159/measurements.json`, `archive_159/REJECTED.md` |
| Optimal $`C_{\pi_4}`$ constant & finite-excision Hopf-change global minimum | Strict gap $`0 < C_{\pi_4} \le 2048\sqrt{2}\pi^2/9`$, finite-scale non-attainment, and sharp $`[32\pi^2\alpha/(1+2\alpha)]\log(r_0/\varepsilon)`$ Hopf-cone divergence are proved; exact $`C_{\pi_4}`$, pure-$`I_4`$ minimizer existence, and finite-$`\varepsilon`$ global minimum remain open | `archive_160/OPEN.md`, `archive_160/GAP.md`, `archive_160/POINT.md`, `archive_160/TABLES.md`, `archive_160/REJECTED.md` |
| Coaxial pair continuum threshold, $`\alpha \downarrow 0`$ delay, & metastable rings | $`D_2`$ coaxial degeneracy, $`V_D \le 0`$ gluing, non-$`\sqrt{\alpha}`$ delay scaling, and open-space ring $`\inf E = 0, \sigma_z \to \infty`$ are proved; infinite-box coaxial force, continuum fiber-reconnection threshold, relaxed $`\alpha \downarrow 0`$ delay law, and metastable positive-energy rings remain open | `archive_160/OPEN.md`, `archive_160/GROUP.md`, `archive_160/OPTICS.md`, `archive_160/RING.md`, `archive_160/measurements.json`, `archive_160/REJECTED.md` |
| Bessel $`R = R_*`$ arbitrary 6th-order stability & cylinder $`O(Q^6)`$ remainder | Nonlinear threshold $`R_*(\alpha)`$, $`R < R_*`$ instability, $`R > R_*`$ local minimality, cubic-corrected positive 6th coefficient, and unconditional $`\Theta(Q^4)`$ cylinder gap are proved; arbitrary $`\epsilon^3`$ correction at $`R = R_*`$, orbital stability, and global static-Hessian non-degeneracy / $`O(Q^6)`$ remainder remain open | `archive_161/OPEN.md`, `archive_161/EDGE.md`, `archive_161/CYLINDER.md`, `archive_161/TABLES.md`, `archive_161/REJECTED.md` |
| Traveling-ring saddles/lifetimes, multi-mode cones, & transverse $`T = I`$ paths | Traveling $`\inf E = P`$, exclusion of regular localized traveling local minimizers under the hypotheses of Theorem 5.2(1), $`O(r^{-4})`$ quiet-end cone law, and $`T = R_3(\pi)`$ separated pairs are proved; regular traveling saddles, free-release lifetimes, non-spherical multi-mode cones, and rank-regular paths to separated $`T = I`$ pairs remain open | `archive_161/OPEN.md`, `archive_161/TRAVEL.md`, `archive_161/RADIAL.md`, `archive_161/TRANSVERSE.md`, `archive_161/measurements.json`, `archive_161/REJECTED.md` |

---
