# Study XLIV

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, and Verification Architecture

All dynamical statements in this monograph refer strictly to the pure, unmodified determinantal $`S^2`$ sigma-model Lagrangian density on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$),
```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(b)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad N(t,x) \in S^2 \subset \mathbb{R}^3,
```
where $`\alpha \ge 0`$, $`b = 1 - a^2 > 0`$, $`s = \sqrt{b}`$, and on a static uniform background $`b = 1`$ (generalizing to $`D_a`$ on the co-rotating branch $`b = 1 - a^2`$) the exact four-dimensional determinantal invariant is given in terms of $`U = N_t`$ and $`B_i = \partial_i N`$ ($`i=1,2,3`$) by
```math
D = -\det(\eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N) = \det_{T_N S^2}\!\left(I_2 + \sum_{i=1}^3 B_i B_i^{\mathsf{T}} - U U^{\mathsf{T}}\right) = 1 + \lvert \nabla N \rvert^2 - \lvert N_t \rvert^2 + \frac{1}{2}\sum_{i,j=1}^3 \lvert \partial_i N \times \partial_j N \rvert^2 - \sum_{i=1}^3 \lvert N_t \times \partial_i N \rvert^2.
```
In spatial-rank-one specializations (such as purely one-dimensional or radial profiles $`\nabla N = \hat{r}\otimes N_r`$), only the spatial-spatial quartic cross-product minors $`\frac{1}{2}\sum_{i,j=1}^3 \lvert \partial_i N \times \partial_j N \rvert^2`$ vanish, while the mixed spatiotemporal term $`-\sum_{i=1}^3 \lvert N_t \times \partial_i N \rvert^2 = -\lvert N_t \rvert^2 \lvert \nabla N \rvert^2 + (N_t \cdot \nabla N)^2`$ survives and combines with $`1 + \lvert \nabla N \rvert^2 - \lvert N_t \rvert^2`$ into $`(1 - \lvert N_t \rvert^2)(1 + \lvert \nabla N \rvert^2) + (N_t \cdot \nabla N)^2`$. Whenever weighted or bulk-penalized static comparison functionals ($`E_{\varepsilon}`$ with radial taper $`w_\varepsilon(r)`$, or $`E_{B_V}`$ with bulk penalty $`B_V \int (1 - N_3)/2\,d^3x`$) appear in Sections 3–4, they serve solely as explicit static test functionals and are never introduced into the dynamical field equations.

Following the permanent discipline of this series:
- **Tier I (Continuum Theorems):** Analytical theorems proved from the action, calculus of variations, Riemannian/elliptic geometry, exact rational algebra, and interval arithmetic bounds.
- **Tier II (Verified Certificates, Tables 1–8):** Every numerical value in Tables 1–8 is bound 100% per-token by `verify_paper_xliv.py` directly against `PAPER_XLIV_PRIMARY_INPUTS.zip`.
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 9):** Every unclosed continuum threshold, unconstrained stability question, and resolution limitation is stated explicitly with exact `archive_154..157/` provenance.

---

<a id="p154"></a>
## 2. Scale-Variable Concavity, Rotating-Line Elliptic Cost, and Rank-2 Memory (Package 154)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Scale-Variable Monotonicity, Pointwise Concavity, and Singular-Value Saturation).**
*Set $`t = 2\alpha/(1 + 2\alpha) \in (0, 1)`$ and rescale spatial coordinates by $`x = \sqrt{t}\,y`$. On any spatial map $`N(y)`$ with finite singular values $`s_1(y), s_2(y) \ge 0`$ and Jacobian area density $`j(y) = s_1(y)s_2(y)`$, write the rescaled static density integrand $`G(t; y) = (1 - t)E(t) + t\bigl(A + C/t\bigr)/2`$ with $`E(t) := \sqrt{t^2 + tA + C} - t`$, $`A = s_1^2 + s_2^2 \ge 2j`$, and $`C = j^2`$. Then pointwise for every $`y`$ and every $`t \in (0, 1)`$:*
1. *$`E'(t) = (2t + A)\bigl/\bigl[2\sqrt{t^2 + tA + C}\bigr] - 1 \ge 0`$, $`E''(t) = (4C - A^2)\bigl/\bigl[4(t^2 + tA + C)^{3/2}\bigr] \le 0`$, and $`G_t''(t; y) = (1-t)E''(t) - 2E'(t) \le 0`$, with equality across all $`0 < t < 1`$ if and only if $`s_1(y) = s_2(y)`$.*
2. *Consequently, the normalized infimum $`g_H(t) = \inf_{N \in \mathcal{C}_H} W_\alpha(N)/\sqrt{t}`$ over any dilation-invariant admissible class $`\mathcal{C}_H`$ is non-decreasing and concave in $`t \in (0,1)`$, without assuming minimizer existence or differentiability, and connects the $`t \downarrow 0`$ limit $`\inf \int (j + j^2/2)\,d^3y`$ to the $`t \uparrow 1`$ limit $`\inf \int (s_1^2 + s_2^2 + j^2)/2\,d^3y`$.*

**Theorem 2.2 (Through-Ray Scalings, Co-Rotating $`\mathbb{RP}^2`$ Elliptic Cost, and $`\mathbb{Z}_4`$ Torus Lift).**
1. *Smooth static dipole tails generate a leading through-ray radial deflection proportional to $`-B^{-6}`$ in both cones in the measured impact geometry. On a stationary exterior phase-flux background, the through-ray deflection angle scales as $`O(B^{-4})`$ (reducing to $`O(B^{-8})`$ along the cancellation curve $`\alpha = [2\sqrt{b}(6-7b)]^{-1}`$ for $`0 < b < 6/7`$, and to $`O(B^{-12})`$ at the exceptional point $`b = 11/14`$), whereas a weak retarded compact pulse on the second cone admits an $`O(B^{-1})`$ linear amplitude deflection angle whose integral over all outgoing retarded phases vanishes identically (the first-cone linear term vanishes).*
2. *On the co-rotating $`\mathbb{RP}^2`$ branch minimizing the reduced density $`W_a = E - a J_k`$ ($`\lvert a \rvert < 1`$) over canonical momentum at fixed $`B_i = \partial_i N`$, the unique minimizer satisfies $`N_t = a(k \times N)`$ inside the $`D > 0`$ ellipsoid, reducing the determinant to $`D_a = 1 - a^2 \lvert k \times N \rvert^2 + \sum_i (\lvert B_i \rvert^2 - a^2 (k \cdot B_i)^2) + \sum_{i<j} \lvert B_i \times B_j \rvert^2`$. Its quadratic tangent metric $`g_a = dN^2 - a^2 d(k\cdot N)^2`$ is the antipodally quotiented metric of an ellipsoid with semiaxes $`(1, 1, \sqrt{1-a^2})`$, whose shortest odd closed geodesic has exact length $`L_0 = 2E(a^2)`$, yielding the exact minimal logarithmic cost per unit defect length:*
```math
C_{\min}(\alpha, a) = \frac{\alpha\,[2E(a^2)]^2}{2\pi\,(1 + 2\alpha)}, \qquad C_{\min}(\alpha, 0) = \frac{\pi\alpha}{2(1+2\alpha)}, \qquad \lim_{a \uparrow 1} \frac{C_{\min}(\alpha, a)}{C_{\min}(\alpha, 0)} = \frac{4}{\pi^2}.
```
3. *On tubular boundary tori in $`\mathbb{R}^3`$ enclosing spatial defect lines whose meridional loops map into $`\mathbb{RP}^2`$, lifted longitudinal frame indices form $`\mathbb{Z}_4`$, odd longitudinal monodromy of a single trivially knotted circle is excluded on the zero longitude, and rigid global rotation carries class $`H \bmod 2`$ while leaving a non-rigid $`H=0`$ cycle.*

**Theorem 2.3 (Exact Rank-2 Periodic Traveling Wave Memory and Half-Cycle Reversal).**
*In light-cone variables $`u = t - x, v = t + x`$, let $`N(u, y) = U(u)\,n_0(y)`$ with $`n_0(y) = (\cos ky, \sin ky, 0)`$ and smooth periodic $`U(u) = R_z(\omega u) R_x(2\omega u) \in SO(3)`$, $`\partial_v N = \partial_z N = 0`$. Then $`h_{uv} = -1/2`$, $`h_{vv} = h_{vy} = 0`$, $`h_{yy} = 1 + k^2`$, and $`D = 1 + k^2`$ is strictly constant independent of $`U(u)`$; all $`\partial_v`$ terms vanish identically in $`\mathrm{pr}_{T_N S^2}\partial_\mu(2DF'(D)h^{\mu\nu}\partial_\nu N) = 0`$, reducing the PDE to $`N_{yy} = -k^2 N`$ and solving every $`F_\alpha(D)`$ action identically on $`T^3`$. Taking $`k = \omega = 2\pi/16`$ gives pointwise vanishing cycle average $`\overline{N} \equiv 0`$ alongside exact return correlation $`C_N(\tau) = \frac{5}{8}\cos(\omega\tau) + \frac{1}{4}\cos(2\omega\tau) + \frac{1}{8}\cos(3\omega\tau)`$ and exact oriented-area holonomy contrast $`\mathcal{W} = J_0(2\omega L_x \sin(k L_y/2))`$ over an $`L_x \times L_y`$ rectangle. Reversing the second half-cycle through a smooth transition splice (flat derivatives at quarter-cycle boundaries) preserves $`\overline{N} \equiv 0`$ and preserves the pointwise work density after averaging over a temporal period at each spatial point, while identically cancelling the average oriented area.*

### Tier II — Primary-Verified Data Tables (Package 154)

#### Table 1. Package 154: Axisymmetric Scale Sheet, Double-Cone Extrema, and Outgoing Poles

| Sector / Probe | Parameters | Primary Metric A | Primary Metric B | Ratio / $`Q`$ / Slope |
|---|---|---|---|---|
| Static sheet $`H=1,2`$ endpoints | $`\alpha=0.001, 2`$, $`n=96`$ | $`g_1: 258.27509 \to 273.12451`$ (`+5.74946%`) | $`g_2: 432.83084 \to 446.00838`$ | $`g_2/g_1: 1.675852 \to 1.632986`$ |
| Fixed-$`R`$ log-slope reversal | $`R=4`$, $`n=96`$, $`\alpha=2, 8, 32, \infty`$ | $`\alpha=2`$: `-1.50289e-5` (`1.633043`) | $`\alpha=8`$: `+2.13186e-5` (`1.633084`) | $`\alpha=32`$: `+7.39892e-6`; $`\infty`$: `0.000259115` |
| Double-cone extrema ($`\alpha=0.003095`$) | $`H=1, 2`$, Cones $`1, 2`$ | $`H=1`$: `(0.1869044, 0.2892256)` / `(0.2428799, 0.2881724)` | $`H=2`$: `(0.2239824, 0.3794045)` / `(0.3077659, 0.3786401)` | Contrasts: `3.070032` / `1.253486` ($`H=1`$); `4.699193` / `1.357174` ($`H=2`$) |
| Double-cone extrema ($`\alpha=0.001`$) | $`H=1, 2`$, Cones $`1, 2`$ | $`H=1`$: `(0.1073737, 0.1678254)` / `(0.1449161, 0.1676452)` | $`H=2`$: `(0.1280697, 0.2195716)` / `(0.1797179, 0.2194250)` | Contrasts: `5.194657` / `1.501002` ($`H=1`$); `8.083360` / `1.623018` ($`H=2`$) |
| Outgoing poles ($`\alpha=0.003095`$) | $`n=128`$, $`k=3, 5`$ | $`k=3`$: $`\omega=3.561745`$, $`\Gamma=`$ `4.234928e-6` | $`k=5`$: $`\omega=5.531266`$, $`\Gamma=`$ `2.898238e-9` | $`Q=841040.3`$ ($`k=3`$), `1.908493e9` ($`k=5`$) |
| Outgoing poles ($`\alpha=0.01`$) | $`n=96`$, $`k=3, 5`$ | $`k=3`$: $`\omega=3.449481`$, $`\Gamma=`$ `3.537234e-4` | $`k=5`$: $`\omega=5.441565`$, $`\Gamma=`$ `3.632618e-6` | $`Q=9751.918`$ ($`k=3`$), `1497973` ($`k=5`$) |

#### Table 2. Package 154: $`\mathbb{RP}^2`$ Line Cost, Continuous-Cadence Cloud, and Exact Rank-2 Memory

| Sector / Probe | Parameters | Measurement A | Measurement B | Control / Contrast |
|---|---|---|---|---|
| Static $`\mathbb{RP}^2`$ line cost | $`n=512`$, `end=24`, $`m=1, 3`$ | $`\alpha=0`$: $`W=0.1488726`$, $`C=0`$ ($`m=1`$) | $`\alpha=0.003095`$: $`W=0.2494226`$, $`C=0.00483171`$ ($`m=1`$); $`1.371854`$, $`0.0434854`$ ($`m=3`$) | $`\alpha=0.1, m=1`$: $`W=2.872954`$, $`C=0.1308997`$ |
| Free cloud cadence ($`R=0.6`$) | $`H=1, M=8, \text{scale}=1.4`$, $`n=128, 144`$ | `128`: `direct=0.0118121`, `substep=0.365413`, `four=0.365462` | `144`: `direct=0.034722`, `substep=0.41181`, `four=0.41188` | `direct_total`: `1.46337` (`128`), `1.5232` (`144`), `signed_error=0` |
| Free cloud cadence ($`R=0.85, 1.15`$) | $`H=1, M=8, \text{scale}=1.4`$, $`n=128, 144`$ | `128`: `substep=0.115431`, `0.086155` | `144`: `substep=0.14169`, `0.11901` | `direct_total`: `0.880707`, `0.546964` (`128`); `0.88700`, `0.56783` (`144`) |
| Direct edge aperture traction | $`H=1, M=8, \text{scale}=1.0`$, $`x=0.65, 0.95`$ | `96`: `dTxx=-0.628619`, `ang=-0.284717` (`0.65`); `-0.795783`, `-0.095805` (`0.95`) | `128`: `dTxx=-0.623875`, `ang=-0.147198` (`0.65`); `-0.651301`, `-0.083948` (`0.95`) | `step=1`, vacuum calibrated |
| Rank-2 periodic wave memory | $`\delta=0.3927`$, $`k=\omega=2\pi/16`$, $`n=128, 96`$ | `128` (`step=1`): `avg_N=0.00263592`, `C=0.9999118` | `96` (`step=1`): `avg_N=0.00466824`, `C=0.9997238` | `128` $`J_0`$ holonomy: `0.9941494`, `0.9775820`, `0.9118350` |

---

<a id="p155"></a>
## 3. Weighted Scale Non-Existence, Zero-Barrier Minimax, and Exterior Balance (Package 155)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Stereographic Exact Identities, Translational Non-Existence, and Zero-Barrier Minimax).**
1. *On the stereographic Hopf map $`q = (r^2 - R^2, 2Rx)/(r^2 + R^2) \in S^3`$, $`N = q k q^{-1}`$, the conformal factor $`\Omega`$ yields $`T = \lvert \nabla N \rvert^2 = 8\Omega^2`$, $`\lvert B \rvert^2 = 16\Omega^4`$, $`D = (1 + 4\Omega^2)^2`$, identically vanishing sphere-transfer flux, and exact normalized azimuthal inertia*
```math
I_{\mathrm{az}}(R=1) = \frac{2}{\pi}\left[\frac{32}{3}\int_0^\infty \frac{r^4}{(1+r^2)^4}\,dr - \frac{512}{15}\int_0^\infty \frac{r^6}{(1+r^2)^6}\,dr\right] = \frac{4}{15}.
```
*Under any bulk penalty $`B_V > 0`$, the uncut stereographic map satisfies $`\int_{B_L} (1 - N_3)/2\,d^3x = (32\pi R^2/3)L + O(1)`$ (infinite total energy), so bulk-penalized admissibility requires $`N - e_3 \in L^2(\mathbb{R}^3)`$.*
2. *Fix $`\alpha > 0`$ and topological sector $`H \neq 0`$, and consider separately the two weighted static comparison functionals on translation-closed finite-energy classes: (i) the radial taper functional $`E_\varepsilon`$ ($`\varepsilon > 0`$, homogeneous asymptotic weight $`\varepsilon^2`$), and (ii) the bulk-penalized functional $`E_{B_V}`$ ($`B_V > 0`$, homogeneous asymptotic weight $`0`$, on the admissible class with $`N - e_3 \in L^2(\mathbb{R}^3)`$). In both cases the global infimum equals the translation-removed homogeneous infimum (proved for $`E_{B_V}`$ via the density of compactly supported approximations in the declared finite-energy $`L^2`$-tail class), scales at fixed $`\alpha > 0, H \neq 0`$ as $`\Theta(\varepsilon)`$ for $`E_\varepsilon`$ and $`\Theta(B_V^{1/4})`$ for $`E_{B_V}`$ as the regulator weakens, and is never attained by any non-constant map. Moreover, for $`E_\varepsilon`$ the translational second variation of every centered stereographic profile is strictly negative ($`-\frac{4\pi}{3}\int_0^\infty r^2 w'(r) y'(r) f_{wy}(w,y)\,dr < 0`$), and for $`E_{B_V}`$ in the compactly spliced strip $`R \ge 40`$, $`R/\xi \ge 12`$, $`2\alpha/(1+2\alpha) \ge 0.006`$, the translational second variation is strictly negative.*
3. *(Exact zero-barrier counterexamples.) At $`\alpha = 1/2`$, $`\varepsilon = 0.08`$, interval certification establishes zero full minimax barrier in both tested $`\xi`$ regimes: at $`\xi = 15/\sqrt{2}`$ (`R_1 in [0.92960, 0.92962]`, `R_2 in [82.78991, 82.78994]`), translating both centers far apart and then inflating the inner scale up to $`R_2`$ keeps $`E(\gamma(t)) \le E(\gamma(0))`$ identically, while at $`\xi = 8/\sqrt{2}`$ (`R_1 in [1.20944, 1.20946]`, `R_2 in [45.27664, 45.27666]`), direct inflation of $`l`$ up to $`R_2`$ (`bound-65536.txt`, `maxUpper = 19.77531 <= 19.77535`) proves*
```math
\inf_\gamma \max_t E(\gamma(t)) - E(\gamma(0)) = 0.
```

**Theorem 3.2 (Exterior Trial Divergence, Stationary Stress Balance, and Standing Cell Cancellation).**
1. *For the regular weak exterior trial $`x = A\cos(kt)/k`$, $`y = B\cos(kr)/k`$ ($`A = \sqrt{2r_s/r}`$, $`B = \sqrt{2r_s/(r-r_s)}`$, $`r > 2r_s`$), the strong PDE residual has leading phase-RMS amplitude $`\Theta(k\sqrt{r_s/r})`$ and pointwise $`\limsup_{k\to\infty} \lvert \mathcal{E}(t,r) \rvert / k \ge \sqrt{2r_s/r}`$ at $`kt \in 2\pi\mathbb{Z}`$; substituting a time-averaged metric into the nonlinear determinant does not annihilate the leading residual.*
2. *Any true weakly nonlinear radial history ($`\lvert U \rvert + \lvert V \rvert = O(r^{-p/2})`$, $`p > 0`$, $`\langle U^2 \rangle \sim A_0 r^{-p}`$, $`\langle V^2 \rangle \sim B_0 r^{-p}`$) with stationary mean $`\partial_t T^{0r}`$ vanishing in average obeys the exact stress balance $`p(A_0 + B_0) = 4B_0`$, excluding every unimodular leading tail with $`A_0 = B_0 > 0, p = 1`$ (and for $`\alpha > 0`$, finite total energy additionally bounds $`\int r^2 \langle \lvert U \rvert^2 + \lvert V \rvert^2 \rangle\,dr < \infty`$ on the unbounded exterior).*
3. *Conversely, in two distinct regimes---(a) linearized multi-mode superposition over a finite sum of nonzero frequencies and fixed angular numbers $`\ell`$ with $`kr \gg 1`$, and (b) the exact nonlinear radial standing-wave family $`N = (\sin\theta(r)\cos\omega t, \sin\theta(r)\sin\omega t, \cos\theta(r))`$ at fixed $`\omega > 0`$ ($`\lvert X(r_0) \rvert \le \delta`$)---averaging over a radial cell ($`k\Delta r \gg 1, \Delta r/r \ll 1`$) eliminates cross-interference, drives $`\delta \overline{h}_{rr}/\delta(-\overline{h}_{00}) \to -1`$, and cancels the leading determinantal trace while leaving both densities positive at order $`r^{-2}`$.*

### Tier II — Primary-Verified Data Tables (Package 155)

#### Table 3. Package 155: Stereographic Identities, Scale Curves, Zero-Barrier Proofs, and 3D Control

| System / Probe | Parameters | Start / Lower / Inertia | Middle / Saddle / Pass | Upper / Margin / Ratio |
|---|---|---|---|---|
| Stereographic identity | $`n=64, 128`$, $`\alpha=0.5`$, $`R=1`$ | $`I_{\mathrm{az}} = 0.2666667`$, $`W_{\mathrm{quiet}} = 236.87051`$ | `max det_rel`: `1.9984e-15` (`64`), `2.3315e-15` (`128`) | `max flux`: `1.3600e-15` (`64`), `1.7764e-15` (`128`) |
| Weighted scale curve | $`\alpha=0.5, \varepsilon=0.08, \xi\sqrt{2}=15, n=64`$ | $`R_1=0.929609`$, $`E_1=194.76112`$ | $`R_{\mathrm{bar}}=8.681253`$, $`R_2=82.789925`$ | $`E_2=137.95836`$, `trans_hess=-0.02182838` |
| Interval zero-barrier ($`\xi=15/\sqrt{2}`$) | $`\alpha=0.5, \varepsilon=0.08, \xi=15/\sqrt{2}`$ | `R_1 in [0.92960, 0.92962]`, `R_2 in [82.78991, 82.78994]` | `1024`: `[25.99851, 27.60569]`, `pass3=25.76348` | `2048`: `[26.36211, 27.22251]`, `pass3=25.19793`, `ratio=2.267738` |
| Interval zero-barrier ($`\xi=8/\sqrt{2}`$) | $`\alpha=0.5, \varepsilon=0.08, \xi=8/\sqrt{2}`$ | `R_1 in [1.20944, 1.20946]`, `R_2 in [45.27664, 45.27666]` | `65536` base: `[19.77535, 19.79313]` | `maxUpper=19.77531` (`< lowerStart`) |
| Small-$`\alpha`$ scale curve | $`\alpha=0.003095, \varepsilon=0.08, \xi\sqrt{2}=15`$ | $`R_1=0.0891063`$, $`R_2=14.91051`$ | `initial=51.8291` | `weighted_double=12.89137` |
| 3D FP64 topological control | `64^3` vs `96^3`, `48` runs (`47` pass) | `96^3` (`24/24`): `16-step=0.2347914`, `end=0.2445722` | `64^3` fail `B1e-9`: `-0.00106116 -> -0.00813903` | `failed_tetra: 28 -> 14`, `zeros: 2 -> 4`, `repeat_err=0` |

#### Table 4. Package 155: Closed-Sphere Cloud Impulse, Exterior Residual, Standing Balance, and Shell Release

| System / Probe | Parameters | Measurement A | Measurement B | Residual / Ratio |
|---|---|---|---|---|
| Closed-sphere impulse (`144^3`) | $`H=1, 2`$, `t=2.0`, `spin=0`, `ref=2` | $`H=1`$: `dP/W=(-0.00542576, -0.00522541)` | $`H=2`$: `dP/W=(+0.0201264, +0.0192287)` | `rel`: `(0.333934, 0.524733)` ($`H=1`$); `(0.190147, 1.279303)` ($`H=2`$) |
| Closed-sphere impulse (`160^3`) | $`H=1, 2`$, `t=2.0`, `spin=0`, `ref=2` | $`H=1`$: `dP/W=(-0.00546512, -0.00535132)` | $`H=2`$: `dP/W=(+0.0142783, +0.0135799)` | `rel`: `(0.505772, 0.608940)` ($`H=1`$); `(0.460734, 1.362069)` ($`H=2`$) |
| Exterior high-$`k`$ trial | $`\alpha=0.003095`$, `phases=24`, $`k=8, 128, 512`$ | `k=8`: `RMS/k=0.1594108`, `err=0.0394997` | `k=128`: `0.1728530`, `err=0.00278216` | `k=512`: `0.1736611`, `err=0.000701203`, `fd=1.80544e-9` |
| Exact standing exterior | $`\alpha=0.003095`$, `tol=1e-12`, `r=320` | `0.1/0`: `minD=0.9994142`, `res=2.76387e-11` | `0/0.2`: `minD=0.9986705`, `res=4.61016e-11` | `ratio_cell`: `-1.000002` (`0.1/0`), `-1.000019` (`0/0.2`) |
| Shell release (`C^2`, `[1,2]`) | `fv` `0.005` (`ref=1`) vs `144^3` (`ref=2`) | `fv`: `W0=1.874850`, `T0r=-0.00535646` (`r=2`), `+0.00128586` (`r=4`) | `144^3`: `T0r=-0.00509161` (`r=2`), `+0.00120710` (`r=4`) | `err`: `0.043769`, `0.085682`, `0.085292` |

---

<a id="p156"></a>
## 4. Full-Grid Minimax, Exact Tensor Residues, Pair Wells, and Momentum Diagnostics (Package 156)

### Tier I — Exact Continuum & Algebraic Results

**Theorem 4.1 (Grid Minimax Extinction, Restricted Sign Bracket, and Exact Rational Tensor Reduction).**
1. *On the tested 16-point weighted parameter grid ($`\xi\sqrt{2} \in \{8, 15\}`$, $`\alpha \in [0.003095, 0.5]`$, including $`\alpha = 0.4189`$ and $`\alpha = 0.4732`$), interval certification of continuous paths to the constant map establishes $`\inf_\gamma \max_t E(\gamma(t)) - E(\gamma(0)) = 0`$ for the prescribed endpoints. Specifically at $`\xi = 8/\sqrt{2}`$, the zero-crossing of the restricted-arm excess (holding the outer scale fixed) is bracketed strictly in the open interval $`\alpha \in (0.003390, 0.003790)`$, while two distinct scale minima survive across $`0.003095 \le \alpha \le 0.5`$.*
2. *In the symmetric rank-2 tensor-operator algebra on 4D Minkowski/Euclidean spacetime with $`\omega = kk/k^2`$, $`\theta = \eta - \omega`$, $`(X \odot Y)S = (XSY + YSX)/2`$, and $`(X \otimes Y)S = X(Y:S)`$, the four operators $`P_2 = \theta \odot \theta - \theta \otimes \theta/3`$, $`P_1 = 2\theta \odot \omega`$, $`P_s = \theta \otimes \theta/3`$, $`P_w = \omega \otimes \omega`$ are orthogonal idempotents summing to $`I`$, while $`P_{sw} = \theta \otimes \omega/\sqrt{3}`$ and $`P_{ws} = \omega \otimes \theta/\sqrt{3}`$ are nilpotent ($`P_{sw}^2 = P_{ws}^2 = 0`$, $`P_{sw}P_{ws} = P_s`$, $`P_{ws}P_{sw} = P_w`$). In exact rational arithmetic, the leading $`(m^2)^2, m^2 k^2, (k^2)^2`$ poles (divided by $`1/(16\pi^2\eta)`$) satisfy:*
   - *Ratio of $`m^2 k^2`$ coefficients between scalar transverse ($`P_s`$) and traceless ($`P_2`$) channels: `-2` for the $`T`$-numerator vs `5/2` for the $`O`$-numerator;*
   - *Vector channel ($`P_1`$): vanishing $`m^2 k^2`$ and $`k^4`$ coefficients in both $`O`$ and $`T`$; longitudinal ($`P_w`$) and mixed ($`P_{sw}, P_{ws}`$) channels vanish in $`m^2 k^2`$ and $`k^4`$ only for $`T`$;*
   - *For a literal $`-\Lambda D`$ determinant term, first-order cancellation fixes $`\Lambda = -1/2`$ uniquely and yields $`V^{(2)} = (\mathrm{tr}\gamma)^2 / [8(1 + 2\alpha)]`$ (with vanishing $`\mathrm{tr}(\gamma^2)`$);*
   - *For off-diagonal mixing $`-\sqrt{3}\mu^4`$ in the $`(X = M^2 k^2, u = \mu^4)`$ block, the determinant equals $`Xu/2`$, the inverse element is $`-2/X`$, and on transverse sources $`S, T`$ the response equals $`[4 S:T - 2(\mathrm{tr}S)(\mathrm{tr}T)] / (M^2 k^2)`$ independent of $`\mu`$ (whereas $`-3u`$ introduces a $`\mu`$-dependent pole at $`X = 12u`$).*
3. *For the three static-comparison ray functionals (I: homogeneous scale; II: tapered scale; III: bulk scale) with $`h = 16\pi Z_4 / A`$ and $`C = 2\alpha/(1+2\alpha)`$, all ray products $`E_* R_* / h`$ are exact rational multiples of $`\pi`$ (for $`Z_4 = 1`$) or $`\pi^2`$ (for $`Z_4 = A/(16\pi)`$), while individual radii $`R_*`$ and energies $`E_*`$ remain algebraic radicals in general (for example, $`R_* = \sqrt{C} = 1/\sqrt{2}`$ on ray I at $`\alpha = 1/2`$).*

**Theorem 4.2 (Certified Two-Center Repulsion, Finite-Separation Wells, and Two-Sphere Diagnostic Necessity).**
1. *On the two-center spatial composition (aligned by $`d/R_1`$ and relative twist $`\chi`$), interval certification establishes strictly positive outward repulsive forces (negative radial work derivatives) in $`d/R_1 \in [1.2, 1.201]`$ and $`[1.599, 1.6]`$ for both ($`\alpha = 0.003095, \chi = \pi/2`$) and ($`\alpha = 0.4189, \chi = \pi`$), together with strict local energy wells along the separation coordinate (cross-checked separately by 112th-order continuum quadrature):*
   - *Channel 1 ($`\alpha = 0.003095, \chi = \pi/2`$): local minimum inside $`2.8 < d/R_1 < 3.55`$, with normalized well depth strictly enclosed by interval arithmetic in `[0.0213547, 0.0218731]` (outward `[2.1354%, 2.1874%]`) of two isolated cores;*
   - *Channel 2 ($`\alpha = 0.4189, \chi = \pi`$): local minimum inside $`5 < d/R_1 < 6.5`$, with normalized well depth strictly enclosed by interval arithmetic in `[0.0566169, 0.0632801]` (outward `[5.6616%, 6.3281%]`).*
2. *Across the 31 common recorded dynamical slices (`160^3` steps 1 and 2, plus `192^3` step 1), the best-of-worst two-sphere momentum-balance residual obeys the downward-safe lower bounds `>= 43.1064%` ($`H=1`$, $`t=1.92`$) and `>= 115.1929%` ($`H=2`$, $`t=1.00`$), with zero common accepted two-sphere slices and with $`192^3`$ global momentum conservation error comparable to the ball momentum signal; `224^3` in the sealed package provides exact-wave calibration and initial topological control, leaving the measured mechanical core recoil sign `OPEN` and proving preimage-center tracking is required.*

### Tier II — Primary-Verified Data Tables (Package 156)

#### Table 5. Package 156: Grid Minimax Barriers, Restricted Sign Bracket, and Exact Rational Tensor Operators

| Sector / Operator | Parameters / Channel | Lower / $`O`$-Residue / Start | Upper / $`T`$-Residue / End | Margin / Invariant |
|---|---|---|---|---|
| Grid minimax & no-interp chain | $`\alpha=0.003095`$, $`\xi\sqrt{2}=15`$ | $`l \in [0.0809109, 0.0809142]`$, `64^3`: `end=1.14355` | $`R \in [82.780666, 82.783978]`$, `96^3`: `end=0` | `margins`: `0.56871` (`64`), `0.79259` (`96`), `full=0` |
| Restricted-arm bracket | $`\xi=8/\sqrt{2}`$, $`\alpha \in [0.003390, 0.003790]`$, `0.4189, 0.4732` | `0.003390`: `+0.138860` (`r=0.093`) | `0.003790`: `[-0.0106103, +0.0002050]` (`0.091..0.0915`) | `l(0.4189)=[0.8745393, 0.8745744]`, `l(0.4732)=[0.9124945, 0.9125311]` |
| Scalar residues ($`P_s, P_w`$) | $`(b^2, bK, K^2)`$ | $`O`$: `(5/8, 5/24, 1/48)`, `(3/8, 1/8, 1/16)` | $`T`$: `(-1/8, -1/6, 1/12)`, `(1/8, 0, 0)` | $`bK`$ ratio `5/2` ($`O`$) vs `-2` ($`T`$) |
| Tensor/vector/mixed & $`\Lambda`$ | $`P_2, P_1, P_{sw}/\sqrt{3}`$ | $`P_2`$: `(1/4, 1/12, 1/120)`, $`P_1`$: `(1/4, 0, 0)` | $`P_{sw}/\sqrt{3}`$: $`O`$ `(1/8, 1/8, 1/48)`, $`T`$ `(-1/8, 0, 0)` | $`\Lambda=-1/2`$ (`1/8`), off-diag `-2/X` |
| Exact rational $`E_* R_* / h`$ | $`\alpha=619/200000, 4189/10000`$ | $`Z_4=1`$: `84825283490563*pi/50309500000000`, `574043800552453*pi/4594500000000` | $`Z_4=A/(16\pi)`$: `19808*pi^2/100619`, `134048*pi^2/9189` | `N_II=137035999177*pi/500000000`, `N_III=137035999177*pi/750000000` |

#### Table 6. Package 156: Two-Center Repulsion, Certified Pair Wells, and `160^3/192^3/224^3` Momentum Balance

| Channel / Run | Parameters | Metric A | Metric B | Bound / Residual |
|---|---|---|---|---|
| Short-range pair repulsion | $`d/R_1 \in [1.2, 1.201], [1.599, 1.6]`$ | $`\alpha=0.003095, \chi=\pi/2`$: `force in [0.138051, 0.165404]`, `[0.074707, 0.097904]` | $`\alpha=0.4189, \chi=\pi`$: `force in [0.075105, 0.094412]`, `[0.065559, 0.081680]` | order `112` (`d=1.6`): `+0.019870`, `+0.032768` |
| Certified well 1 ($`\chi=\pi/2`$) | $`\alpha=0.003095`$, $`d/R_1 \in [2.8, 3.55]`$ | `96^3` (`2.8, 3.2, 3.55`): `-0.0194209`, `-0.0204602`, `-0.0200532` | order `112` (`d=3.0`): `-0.021200` | Depth `[0.0213547, 0.0218731]` (`[2.1354%, 2.1874%]`) |
| Certified well 2 ($`\chi=\pi`$) | $`\alpha=0.4189`$, $`d/R_1 \in [5, 6.5]`$ | `96^3` (`5.0, 6.0, 6.5`): `-0.0517621`, `-0.0526136`, `-0.0521219` | order `112` (`d=6.0`): `-0.056706` | Depth `[0.0566169, 0.0632801]` (`[5.6616%, 6.3281%]`) |
| `192^3` single-step momentum | `step=1`, `t=2.0`, $`r=0.29, 0.38`$ | $`H=1`$: `B/W=(-0.0028466, -0.0028608)` | $`H=2`$: `B/W=(+0.0148327, +0.0146769)` | `global=-0.0028953` (`err=0.374871`); `+0.0164452` (`err=1.302741`) |
| Finite-window residual floor | `31` slices (`160^3` `1,2` + `192^3` `1`) | $`H=1`$: `>= 0.4310649` at `t=1.92` | $`H=2`$: `>= 1.1519297` at `t=1.00` | `0` accepted two-sphere slices |
| Great-circle wave calibration | `order=24`, `144^3 -> 224^3` | $`r=0.29`$: `vol 0.00400475 -> 0.00146735`, `flux 0.0160020 -> 0.0066490` | $`r=0.38`$: `vol 0.00341255 -> 0.00138563`, `flux 0.0069497 -> 0.0029084` | `< 1.61%` flux & `< 0.41%` volume |

---

<a id="p157"></a>
## 5. Helical Virial Factorization, Matrix Schur Dichotomy, Free-Loop Bounds, and Outgoing Radial Lines (Package 157)

### Tier I — Exact Continuum & Algebraic Results

**Theorem 5.1 (Helical $`H=0`$ Determinant Factorization, Boost Virial Balance, $`2\omega M_1 = m Q`$, and $`b_0 < 1`$ Obstruction).**
*In cylindrical coordinates $`(t, \rho, \varphi, z)`$ on the helical ansatz $`N = (\sin\Theta(\rho,z)\cos\Phi, \sin\Theta(\rho,z)\sin\Phi, \cos\Theta(\rho,z))`$ with $`\Phi = m\varphi + \omega t`$, let $`T = d\Theta`$ and $`U = \sin\Theta\,d\Phi`$:*
1. *(Exact factorization and boost preservation.) At $`v=0`$, the mixed inner product vanishes identically ($`T \cdot U = 0`$), yielding*
```math
D = (1 + T^2)(1 + U^2) - (T \cdot U)^2 = A C, \qquad A = 1 + \Theta_\rho^2 + \Theta_z^2, \qquad C = 1 + \sin^2\Theta\left(\frac{m^2}{\rho^2} - \omega^2\right).
```
*Under the Lorentz boost $`z' = \gamma(z - vt)`$, $`t' = \gamma(t - vz)`$, $`\Phi = m\varphi + \omega_0 t'`$ ($`\gamma = (1-v^2)^{-1/2}`$), all three inner products $`T^2, U^2, T\cdot U`$ remain identically invariant independently of the equations of motion.*
2. *(Boost virial balance.) For any localized profile with $`T^{0z} = 0`$ at rest under quiet-vacuum subtraction ($`b_0 = 1`$), setting $`\Sigma := \int T^{zz}\,d^3x = \int [2F'(D) C \Theta_z^2 + \mathcal{L}]\,d^3x`$ yields*
```math
W_v = \gamma(W_0 + v^2\Sigma), \qquad P_v = \gamma v(W_0 + \Sigma), \qquad W_v^2 - P_v^2 = W_0^2 - v^2\Sigma^2.
```
*On any stationary localized solution with vanishing boundary stress ($`\int_{\partial B_R} z T^{iz} \nu_i \to 0`$), integrating $`\partial_i(z T^{iz}) = T^{zz}`$ forces $`\Sigma = 0`$, restoring exact relativistic invariance $`W_v^2 - P_v^2 = W_0^2`$; arbitrary trial maps with $`\Sigma \neq 0`$ retain the explicit $`-v^2\Sigma^2`$ offset.*
3. *(Profile-independent radial identity and $`b_0 < 1`$ obstruction.) With $`C_1 = 2F'(D)A\sin^2\Theta`$, the canonical source variations satisfy $`L_{A_\varphi} = m C_1/\rho`$, $`L_{A_0} = -\omega C_1`$, and $`L_\omega = \omega C_1`$, forcing the profile-independent identity $`2\omega M_1 = m Q_0 = m Q`$ whenever the integrals converge (at $`\omega Q \neq 0`$ and finite work, $`g = 2 \iff -\int L\,d^3x = \omega Q`$, a single scalar relation that does not select a variational profile). However, for any prescribed asymptotic subtraction $`b_0 < 1`$ and $`\Theta \to 0`$ at spatial infinity, $`A \ge 1`$ and $`C \ge 1 - \omega^2\sin^2\Theta \to 1`$ give $`W = \omega^2 C_1 + F_\alpha(D) - F_\alpha(b_0) \ge F_\alpha(1) - F_\alpha(b_0) > 0`$ outside a bounded ball, causing total work to diverge on $`\mathbb{R}^3`$ for every $`b_0 < 1`$ (including $`b_0 = 0.90`$) and making two-parameter constrained roots on finite cylinders $`\rho \le R, \lvert z \rvert \le R`$ (where $`R`$ is both cylinder radius and half-length, `prod` $`= W R_{\mathrm{eff}}/(2Q_*)`$ with $`Q_* = 8\pi/137.035999177`$, and `D_b` is the Q1-elementwise lower bound on $`D`$; Table 7) depend explicitly on the volume cutoff $`R`$ and subtraction $`b_0`$ (whereas Row 2 of Table 7 evaluates the smooth localized trial $`\Theta = 0.3(\rho/l)\exp[-(\rho^2+z^2)/(2l^2)]`$ in $`\rho \le 6, \lvert z \rvert \le 6`$ at quiet subtraction $`b_0 = 1`$).*

**Theorem 5.2 (4D Matrix Duality Involution and $`\epsilon = 1`$ vs $`\epsilon = 0`$ $`20\times 20`$ Schur Dichotomy).**
*On the Lorentzian symmetric-tensor domain $`\{d = -\det S > 0\}`$ in $`d=4`$ spacetime dimensions, define $`T(S) := \sqrt{d}\,S^{-1}`$ and consider the auxiliary quadratic/potential system with coupling $`c = 1 + 2\alpha`$, $`h = \sqrt{-\det H}`$, and background switch $`\epsilon \in \{0, 1\}`$:*
1. *(Exact involution and saddle equations.) $`\det T(S) = \det S`$, so $`T^2(S) = S`$ identically. Stationary equations give $`S = h(1 + 2\alpha h)H^{-1}/c`$, $`T(S) = (1 + 2\alpha h)H/c`$, and $`H - \epsilon\eta = \rho T(S)`$. At $`\epsilon = 1`$, this forces proportionality $`H = x\eta`$, whereas at $`\epsilon = 0`$ it constrains only the determinant $`h = \sqrt{-\det H} = x^2`$, admitting any Lorentzian-signature symmetric matrix $`H`$ of that determinant. Along the isotropic line $`H = x\eta, S = y\eta`$,*
```math
y = \frac{x(1 + 2\alpha x^2)}{1 + 2\alpha}, \qquad \rho = \frac{x - \epsilon}{y}.
```
*For $`\alpha > 0`$: at $`\epsilon = 1`$, $`\rho'(x)`$ has the sign of $`1 + 6\alpha x^2 - 4\alpha x^3`$, which admits a unique fold maximum at $`x_{\max}(\alpha) > 3/2`$ (two branches for $`0 < \rho < \rho_{\max}`$, none above $`\rho_{\max}`$, one sub-unit root for $`\rho < 0`$); at $`\epsilon = 0`$, the unique positive scale root $`x = \sqrt{(c - \rho)/(2\alpha\rho)}`$ ($`y = x/\rho`$) exists for every $`\rho \in (0, c)`$. (In the degenerate limit $`\alpha = 0`$, $`\rho(x) = (x - \epsilon)/x`$ has no fold at $`\epsilon = 1`$, and at $`\epsilon = 0`$ forces $`\rho = 1`$ with free positive scale $`x > 0`$.)*
2. *(Exact $`20\times 20`$ Schur complementation and transverse response.) Adding the second-order Taylor quadratic coefficient $`F^{(2)}`$ about $`H = x\eta, S = y\eta`$ (half the full Hessian $`2F^{(2)}`$; adding $`2F^{(2)}`$ doubles the pole positions with unchanged signs) for the auxiliary fluctuation $`(U, W)`$ to $`+Q_{\mathrm{kin}} = +\frac{1}{4} M^2 y k^2\,\Gamma:(P_2 - 2P_s)\Gamma`$ ($`\Gamma = -W + \frac{1}{2}w\eta`$, $`r = \alpha x^3/(1 + 6\alpha x^2)`$, $`t = \epsilon/2 - r`$) eliminates $`U_{\mathrm{tf}} = -\widehat{W}_{\mathrm{tf}}`$ and $`u = A w/(A + 4B)`$ ($`A = xy`$, $`B = \alpha x^4/c`$) identically, yielding on compatible transverse sources in $`\Gamma`$ for $`k^2 \neq 0`$ (projector decomposition undefined on the null cone $`k^2 = 0`$):*
```math
D_2 = \frac{4/y}{M^2 k^2 - \epsilon}, \qquad D_s = \frac{4/y}{-2M^2 k^2 + \epsilon(4t - \epsilon)/(\epsilon - t)}.
```
*At $`\epsilon = 1`$ ($`\alpha > 0`$), the spin-2 pole lies at $`k_2^2 = +1/M^2`$ (residue $`4/(y M^2)`$) and the scalar pole lies at $`k_s^2 = (1 + 6\alpha x^2 - 4\alpha x^3)/[M^2(1 + 6\alpha x^2 + 2\alpha x^3)]`$ (residue $`-2/(y M^2)`$, crossing zero at the fold $`x_{\max}`$): away from the poles ($`k^2 \notin \{k_2^2, k_s^2\}`$, $`k^2 \neq 0`$), $`\mathop{\mathrm{rank}}\nolimits K_{20} = 20`$, whereas at $`k^2 = k_2^2`$ the $`5`$-dimensional $`P_2`$-subspace enters the kernel ($`\mathop{\mathrm{rank}}\nolimits K_{20} = 15`$, e.g. at $`k^2 = 1`$ for $`\alpha = 1/4, x = 3/2, M = 1`$) and at $`k^2 = k_s^2 \neq k_2^2`$ the scalar channel enters the kernel ($`\mathop{\mathrm{rank}}\nolimits K_{20} = 19`$, e.g. at $`k^2 = 16/97`$ for $`\alpha = 1/4, x = 3/2, M = 1`$). At $`\epsilon = 0, \alpha > 0`$, the scalar Schur determinant equals $`-2M^2 k^2 t \neq 0`$ while the three mixed vector modes $`k_{(\mu} v_{\nu)}`$ ($`k \cdot v = 0`$, paired uniquely with $`U`$) form an exact $`3`$-dimensional kernel ($`\mathop{\mathrm{rank}}\nolimits K_{20} = 17`$ for every $`k^2 \neq 0`$), both mass terms vanish identically, and the compatible-source saturated pseudo-inverse response satisfies $`D_s / D_2 = -1/2`$ for every $`k^2 \neq 0`$ and every $`\rho \in (0, 1+2\alpha)`$.*

**Theorem 5.3 (4D Unpinned Plaquette Flip Saddle, $`(P_4)^4`$ Resistance Lower Bound, and Radial Outgoing Spectrum).**
1. *(Exact single-spin flip saddle and spectral graph-resistance lower bound.) On the unpinned 4-dual-link Berg--Lüscher sector on lattices $`L \in \{4, 5\}`$ (fixed exterior boundary spins, all interior spins free), rotating one active corner across the discriminant $`\theta_{00} + \theta_{11} = \pi`$ converges ($`\delta \downarrow 0`$) to an explicit stationary single-spin flip saddle ($`\det(1+P) = 17`$ at one site and $`5`$ at its four backward coordinate neighbors), with exact height independent of $`L \in \{4, 5\}`$ (negative index $`\ge 2`$):*
```math
E_{\mathrm{flip}}(\alpha) = g(16) + 4g(4) = \frac{\sqrt{17} + 4\sqrt{5} - 5 + 32\alpha}{1 + 2\alpha}, \qquad g(t) := \frac{\sqrt{1+t} - 1 + \alpha t}{1 + 2\alpha}.
```
*Conversely, any unit 3-cube carrying nonzero lattice degree cannot lie in an open hemisphere, so $`0`$ lies in the convex hull of up to four vertices ($`\sum_i \lambda_i N_i = 0`$, $`\sum_{i,j}\lambda_i\lambda_j \lvert N_i - N_j \rvert^2 = 2`$). Embedding the central cube inside the $`(P_4)^4`$ subgraph (whose $`P_4`$ eigenvalues are $`\{0, 2-\sqrt{2}, 2, 2+\sqrt{2}\}`$) fixes exact maximum graph resistance $`R_{\max} = 26992857 / 86883328`$, giving $`2 \le (3/4) R_{\max} S`$ and, by $`\det(1+P_h) - 1 \ge \mathrm{tr} P_h`$ and concavity of $`g`$, the rigorous two-sided bound on the normalized infimum of the 4-link free-loop sector:*
```math
\frac{g(695066624 / 80978571)}{16\pi} \le c_{\mathrm{geom}}^{\mathrm{free}}(\alpha) \le \frac{E_{\mathrm{flip}}(\alpha)}{16\pi}.
```
2. *(Radial outgoing resonance restriction.) On the preregistered scalar radial model $`-f'' + \ell(\ell+1)f/(rn)^2 = k^2 f`$ in optical coordinate $`x = \int_0^r n\,dr`$, defined by*
```math
n^2(s_\alpha) := \frac{s_\alpha^3(1 + 2\alpha s_\alpha)}{1 + 2\alpha s_\alpha^3}, \qquad s_\alpha := \sqrt{D[N]}
```
*(evaluated either on the equatorial slice $`\theta = \pi/2`$ or via the spherical average $`\bar n(r) = \bigl(\frac{1}{2}\int_{-1}^{1} n^2\,d\cos\theta\bigr)^{1/2}`$; note that the full static Jacobi principal symbol depends on gradient directions rather than $`D`$ alone), the potential $`V = \ell(\ell+1)/(rn)^2 = O(x^{-2})`$ is strictly positive, so the negative spectrum is empty and no $`L^2`$ embedded eigenfunction exists for any real $`k \ge 0`$ (since $`k=0`$ regular solutions are strictly convex with positive derivative and $`k>0`$ transfer matrices converge to invertible finite limits). Consequently, no positive-frequency discrete $`L^2`$ bound state can exist (any complex pole in $`\mathrm{Im}\,k < 0`$ is necessarily an outgoing resonance $`k = \omega - i\gamma/2`$, $`\gamma > 0`$; this $`L^2`$ exclusion does not by itself prove continuum pole existence, whereas 24 outgoing numerical lines are measured on the discrete maps in Table 8).*

### Tier II — Primary-Verified Data Tables (Package 157)

#### Table 7. Package 157: Helical Cylinder Roots, Quiet Boost Virials, $`20\times 20`$ Matrix Controls, and Free-Loop Bounds

| Sector / Test | Parameters | Primary Metric A | Primary Metric B | Exact Control / Outward Interval |
|---|---|---|---|---|
| Helical finite-cylinder roots | $`\alpha=0.003095`$, $`b_0=0.90`$, $`n=96`$ | $`R=0.6`$: $`\omega=3.69076284`$, `prod=1.1423360`, `D_b=0.395595` | $`R=1.0`$: $`\omega=3.22412247`$, `prod=1.8144123`, `D_b=0.630677` | $`R=2.0`$: $`\omega=9.70255247`$, `prod=12.6196720`, `D_b=0.704140` |
| Helical quiet boost ($`v=0, 0.9, 0.99`$) | $`n=96`$, $`\alpha=0.003095, 0.4189, 0.4732`$ | `0.003095`: $`\Sigma=-0.1064015`$, $`W_v^2-P_v^2 = (0.2767527, 0.2675825, 0.2656567)`$ | `0.4189`: $`\Sigma=-0.1074098`$, $`(0.2794877, 0.2701428, 0.2681804)`$ | `0.4732`: $`\Sigma=-0.1074783`$, $`(0.2796741, 0.2703173, 0.2683524)`$ |
| Rational $`20\times 20`$ matrix controls | $`\alpha=1/4, x=3/2, M=1, k^2=-3`$ | $`\epsilon=0`$: $`\mathop{\mathrm{rank}}\nolimits=17`$, $`D_2=-32/51`$, $`D_s=16/51`$ | $`\epsilon=1`$: $`\mathop{\mathrm{rank}}\nolimits=20`$, $`D_2=-8/17`$, $`D_s=1552/5219`$ | `48` random cases: `schur <= 4.88e-15`, `inv <= 1.25e-13` |
| Free-loop bounds ($`\alpha=0.003095, 0.25`$) | $`L=4, 5`$, starts `0.58` (`4->6`), `1.24` (`4->0`) | `0.003095` ($`L=4`$): `25.3774225` (`0.58`), `21.1053540` (`1.24`) | `0.25` ($`L=4`$): `32.8639397` (`0.58`), `27.3248044` (`1.24`) | Outward: `[0.0419613, 0.1614663]` (`0.003095`), `[0.0562550, 0.2131003]` (`0.25`) |
| Free-loop bounds ($`\alpha=0.4189, 0.4732`$) | $`L=4, 5`$, starts `0.58` (`4->6`), `1.24` (`4->0`) | `0.4189` ($`L=5`$): `35.6798773` (`0.58`), `29.4382710` (`1.24`) | `0.4732` ($`L=5`$): `36.3782084` (`0.58`), `29.9428733` (`1.24`) | Outward: `[0.0616084, 0.2324385]` (`0.4189`), `[0.0629347, 0.2372297]` (`0.4732`) |

#### Table 8. Package 157: Lowest Radial Outgoing Resonance Lines ($`\ell=1,2,3`$) and $`\alpha`$-Well Continuation

| Regime / $`\alpha`$ | Slice / Grid | Mode $`\ell=1`$ ($`\omega, \gamma`$) | Mode $`\ell=2`$ ($`\omega, \gamma`$) | Mode $`\ell=3`$ ($`\omega, \gamma`$) / Continuation |
|---|---|---|---|---|
| $`\alpha=0.003095`$ (below barrier) | `avg` (`r=0.2132 / 0.3778`) | `0.7781408`, `0.0008039047` ($`\Delta\omega=0.00022`$) | `1.0991149`, `7.627094e-6` ($`\Delta\omega=0.00032`$) | `1.4151331`, `8.776734e-8` ($`\Delta\omega=0.00042`$, $`\Delta\gamma=9.4e-11`$) |
| $`\alpha=0.003095`$ (below barrier) | `eq` (`r=0.2502 / 0.3896`) | `0.7517585`, `0.0007955087` ($`\Delta\omega=0.00056`$) | `1.0579742`, `7.671268e-6` ($`\Delta\omega=0.00079`$) | `1.3568327`, `8.837273e-8` ($`\Delta\omega=0.00098`$, $`\Delta\gamma=4.2e-10`$) |
| $`\alpha=0.10`$ (below barrier) | `avg` & `eq` (`r=0.8956 / 1.5934`, `1.0002 / 1.6740`) | `avg`: `0.6988459`, `0.1114669`; `eq`: `0.6689382`, `0.1078966` | `avg`: `1.0673525`, `0.03687146`; `eq`: `1.0202798`, `0.03579377` | `avg`: `1.4254422`, `0.01188662`; `eq`: `1.3606876`, `0.01152208` |
| $`\alpha=0.25`$ ($`\ell=1,2`$ above, $`\ell=3`$ below) | `avg` & `eq` (`r=1.2488 / 1.9996`, `1.3325 / 2.0832`) | `avg`: `0.6833786`, `0.2132446`; `eq`: `0.6499829`, `0.2035254` | `avg`: `1.0487571`, `0.124161`; `eq`: `0.9964754`, `0.1179021` | `avg`: `1.4087476`, `0.07794671`; `eq`: `1.3373622`, `0.07324607` |
| $`\alpha=0.4189`$ (above barrier) | `avg` (`r=1.4000 / 2.1579`) | `0.6856921`, `0.2645481` ($`\Delta\omega=0.0062`$, $`\Delta\gamma=0.012`$) | `1.0431860`, `0.1921383` ($`\Delta\omega=7.8e-5`$) | `1.4005339`, `0.1470198` ($`\Delta\omega=0.00011`$, $`\Delta\gamma=5.8e-5`$) |
| $`\alpha=0.4189`$ (above barrier) | `eq` (`r=1.5082 / 2.2661`) | `0.6458697`, `0.2563899` ($`\Delta\omega=0.0023`$, $`\Delta\gamma=0.0052`$) | `0.9873958`, `0.1807547` ($`\Delta\omega=0.00037`$) | `1.3246347`, `0.1366689` ($`\Delta\omega=0.0005`$, $`\Delta\gamma=0.00029`$) |
| Macro-well $`\alpha`$-continuation | `n=96` (`alpha=0.55, 0.7, 0.9, 1.3..8.0`) | `0.55`: `eq=0.037460`, `avg=0.024827` | `0.7`: `eq=0.016033`, `avg=0.007443` | `0.9`: `eq=0.003887`, `avg=0.000000`; `>=1.3`: `0.000000` (both) |

---

## 6. Tier III: Complete Exclusions Ledger & Explicit `OPEN` Problems

Strictly following the series integrity rule, every boundary, negative certificate, and unresolved continuum step from Packages 154–157 is recorded explicitly without extrapolation:
1. **Axisymmetric global minimality & extremal count (Theorem 2.1):** Monotonicity and concavity in $`t = 2\alpha/(1+2\alpha)`$ hold pointwise over any dilation-invariant admissible class, but global minimality, uniqueness, and non-degeneracy of the numerically continued axisymmetric sheet among all 3D maps remain open, and the finite-grid slope-sign flip between $`\alpha=2`$ and $`\alpha=8`$ does not prove the global extremum count on $`\alpha \in (0, \infty)`$.
2. **Double-cone 3D orbit stability & high-$`k`$ spectrum (Theorem 2.2):** Bracketing of radial maxima and outer saddles on discrete grids does not certify genuine 3D closed orbits or the continuum pair-birth parameter; likewise, $`k=3, 5`$ poles do not establish existence, completeness, or monotonicity across the full $`k \to \infty`$ ladder.
3. **Free-cloud asymptotic attenuation & mixing limits (Theorems 2.2–2.3):** Finite-aperture tractions and coherent projections depend on aperture size and cadence (`128^3` vs `144^3` threshold split on $`R=0.60`$; transverse sign split between `96^3` and `128^3`). Long-time mixing of irregular multi-wave baths and infinite-domain attenuation laws remain open.
4. **Weighted critical existence & closed-sphere recoil sign (Theorems 3.1–3.2):** Ruling out centered stereographic minimizers and localized global minimizers does not classify displaced/reconstructed critical points or continuum/off-grid restricted-arm small-$`\alpha`$ positive barriers (whereas full minimax on the 16-point grid of Theorem 4.1 already vanishes); and $`144^3/160^3`$ closed-sphere flux residuals (`50.57%–136.21%`) leave the mechanical center recoil sign open.
5. **Exterior weak-field scattering & shell focal continuation (Theorem 3.2):** Exact stress balance $`p(A_0 + B_0) = 4B_0`$ rules out unimodular $`A_0 = B_0 > 0, p=1`$ tails, but strong non-periodic histories and shell continuation through the focal region near the origin remain open.
6. **Two-center unconstrained relaxation & $`192^3/224^3`$ preimage recoil (Theorem 4.2):** Local wells along the constrained composition separation coordinate do not establish unconstrained stable two-center bound states, and two-sphere momentum residuals (`>= 43.1064%` for $`H=1`$, `>= 115.1929%` for $`H=2`$) prove that preimage-center tracking is required.
7. **Quiet-side helical existence & free-loop global optimality (Theorems 5.1, 5.3):** While $`b_0 < 1`$ finite-work helical maps on $`\mathbb{R}^3`$ are strictly excluded and finite-cylinder roots solve only two scalar constraints on two-parameter trial families without testing or certifying the full Euler--Lagrange equations, existence of a localized critical $`H=0`$ helical profile on the quiet ($`b_0=1`$) side remains open; likewise, closing the two-sided 4-link loop interval `[0.0419613, 0.1614663]` (at $`\alpha=0.003095`$), global optimality of $`E_{\mathrm{flip}}`$, and existence of an interior free-loop minimizer remain open.
8. **Full Jacobi operator spectrum & continuum resonance precision (Theorem 5.3):** Non-existence of $`L^2`$ states is proved for the scalar radial operator, whereas the 24 outgoing lines ($`s_\alpha = \sqrt{D[N]}`$) are numerical measurements on discrete maps (not an analytical existence proof of continuum poles); relating them to the full 2D Jacobian operator, establishing continuum pole existence and completeness across $`\mathbb{C}`$, sharpening the $`\alpha=0.003095`$ center shift (`4.17e-4` vs width `8.78e-8`), sharpening the wide $`\alpha=0.4189, \ell=1`$ width (`0.27634 -> 0.26455` under meridian refinement), and establishing exact continuum critical $`\alpha`$ and monotonicity for macro-well detectability remain open.

### Table 9. Consolidated Tier III `OPEN` Ledger (Packages 154–157)

| Topic | Exact Status (`OPEN` vs Proved/Excluded) | Primary Archive Provenance |
|---|---|---|
| Scale-sheet global minimality, extremum count, & $`k \to \infty`$ pole ladder | Concavity in $`t = 2\alpha/(1+2\alpha)`$ and $`k=3,5`$ poles are established; global 3D minimality, continuum pair-birth parameter, full-axis extremum count, and $`k \to \infty`$ spectrum remain open | `archive_154/OPEN.md`, `archive_154/SCALE.md`, `archive_154/CONCAVITY.md`, `archive_154/SLOPE.md`, `archive_154/BARRIER.md`, `archive_154/SPECTRUM.md` |
| Rotating-line singularity reconnection, cloud attenuation, & bath mixing | Minimal $`\mathbb{RP}^2`$ cost $`C_{\min}(\alpha,a)`$ and rank-2 $`J_0`$ memory vs reversal cancellation are established; singularity reconnection laws, infinite-environment decay, and long-time bath mixing remain open | `archive_154/OPEN.md`, `archive_154/ROTATING-LINE.md`, `archive_154/MEMORY.md`, `archive_154/REVERSAL.md`, `archive_154/CLOUD.md`, `archive_154/TRACTION.md` |
| Reconstructed weighted critical maps & restricted-arm small-$`\alpha`$ barriers | Translational non-existence of localized global minimizers, the $`\alpha=1/2`$ zero-barrier homotopies, and zero full minimax on the 16-point grid of Theorem 4.1 are established; reconstructed critical maps and continuum/off-grid restricted-arm small-$`\alpha`$ lower bounds remain open | `archive_155/OPEN.md`, `archive_155/HOPF.md`, `archive_155/TAPER-TRANSLATION.md`, `archive_155/INFIMUM.md`, `archive_155/PATH.md`, `archive_155/RELAXATION.md` |
| Closed-sphere mechanical recoil & focal shell continuation | Exterior balance $`p(A_0+B_0)=4B_0`$ excludes $`A_0=B_0>0, p=1`$, and $`144^3`$ shell release matches radial flow to $`10\%`$; final closed-sphere core recoil sign and focal $`r \to 0`$ continuation remain open | `archive_155/OPEN.md`, `archive_155/SPHERE.md`, `archive_155/EXTERIOR.md`, `archive_155/HARMONICS.md`, `archive_155/STANDING.md`, `archive_155/SHELL-RELEASE.md` |
| Unconstrained two-center bound states & intermediate-$`\alpha`$ restricted barriers | Full 16-case grid minimax $`=0`$, exact rational tensor residues, and constrained pair repulsion/wells are established; unconstrained two-center separation stability and continuum $`\alpha`$ zero uniqueness remain open | `archive_156/OPEN.md`, `archive_156/BARRIER.md`, `archive_156/PARAMETER.md`, `archive_156/TENSORS.md`, `archive_156/PAIR.md`, `archive_156/REPULSION.md` |
| Preimage-tracked core recoil on $`160^3/192^3/224^3`$ | Negative finite-window certificate (`>= 43.1064%` $`H=1`$, `>= 115.1929%` $`H=2`$ across 31 slices) excludes sign extraction without core tracking; full preimage-tracked continuum recoil remains open | `archive_156/OPEN.md`, `archive_156/CLOUD.md`, `archive_156/TABLES.md`, `archive_156/REJECTED.md`, `archive_156/source table`, `archive_156/topology-224.json` |
| Quiet-side helical critical existence & 4-link loop minimax optimality | Helical boost balance, $`b_0 < 1`$ exclusion, $`E_{\mathrm{flip}}`$ saddle, and $`(P_4)^4`$ resistance lower bound are established (finite-cylinder roots test only two scalar constraints); quiet-side full Euler--Lagrange helical existence, closing the two-sided 4-link bounds, and interior free-loop minimizer remain open | `archive_157/OPEN.md`, `archive_157/HELIX.md`, `archive_157/LOOP.md`, `archive_157/BOX-PREREG.md`, `archive_157/COLLAPSE-PREREG.md`, `archive_157/TABLES.md` |
| Full Jacobi spectrum, continuum pole existence/precision, & macro-well threshold | Non-existence of $`L^2`$ states and 24 numerical outgoing lines on discrete maps ($`s_\alpha=\sqrt{D[N]}`$) are established; continuum pole existence/completeness, full 2D Jacobi correspondence, resonance convergence, and exact macro-well critical $`\alpha`$ remain open | `archive_157/OPEN.md`, `archive_157/RADIAL.md`, `archive_157/SPECTRAL-LINES.md`, `archive_157/RADIAL-PREREG.md`, `archive_157/WELL-PREREG.md`, `archive_157/REJECTED.md` |

---
