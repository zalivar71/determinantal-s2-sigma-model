# Study XLVI

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, and Verification Architecture

All dynamical, static, and variational statements belonging directly to the $`S^2`$ sigma model in this monograph refer strictly to the unmodified, potential-free determinantal Lagrangian density on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$),

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(b)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad N(t,x) \in S^2 \subset \mathbb{R}^3,
```

with $`\alpha \ge 0`$ and quiet uniform vacuum normalization $`b = 1`$ (where $`F_\alpha(1) = (1 + \alpha)/(1 + 2\alpha)`$ and $`F_\alpha'(1) = \frac{1}{2}`$). In terms of $`U = N_t`$ and spatial derivatives $`B_i = \partial_i N`$ ($`i = 1, 2, 3`$), the exact four-dimensional determinantal invariant is

```math
D = -\det(\eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N) = \det_{T_N S^2}\!\left(I_2 + \sum_{i=1}^3 B_i B_i^{\mathsf{T}} - U U^{\mathsf{T}}\right) = 1 + \lvert \nabla N \rvert^2 - \lvert N_t \rvert^2 + \frac{1}{2}\sum_{i,j=1}^3 \lvert \partial_i N \times \partial_j N \rvert^2 - \sum_{i=1}^3 \lvert N_t \times \partial_i N \rvert^2.
```

Each of the four sealed packages (**162–165**) also investigates explicitly formulated auxiliary mathematical problems—volume-stationary matrix functionals, nonlinear scalar elliptic boundary-value problems, off-shell tensor projections and canonical Dirac constraint chains, thermal integral-kernel ODEs, weighted Fisher–Schur regression, and 2D relative heat-kernel traces—whose exact definitions are preserved verbatim in `PAPER_XLVI_PRIMARY_INPUTS.zip`. Following the explicit provenance rule of the source packages, no derivation of one independent auxiliary problem from another is assumed unless established by a proof.

Throughout this monograph:
- **Tier I (Continuum Theorems):** Analytical theorems proved from the unmodified action and the explicitly stated mathematical inputs, with complete hypotheses matching the sealed `RESULT.md`, `OPEN.md`, and `REJECTED.md` boundaries.
- **Tier II (Verified Certificates, Tables 1–8):** Every numeric token in every row and column of Tables 1–8 is sign-sensitively bound by `verify_paper_xlvi.py` directly against `PAPER_XLVI_PRIMARY_INPUTS.zip`.
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 9):** Every rejected claim, failed numerical root, and unclosed continuum problem across Packages 162–165 is documented explicitly with verified `archive_162..165/` provenance.

---

<a id="p162"></a>
## 2. Volume Stationarity, Inner Quadrupole Scaling, and Null Conserved-Source Residues (Package 162)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Matrix Stationary Elimination, Reference-Volume Bianchi Locking, Unit-Volume Exterior Chart, and Rotating Apsidal Advance).**
*Consider the four-dimensional matrix functional with contravariant tensor density $`\Sigma`$, symmetric Lorentzian tensor $`h`$, $`y = \sqrt{-\det h} > 0`$, $`v = \sqrt{-\det\Sigma} > 0`$, and $`g = v\Sigma^{-1}`$ ($`\det g = \det\Sigma`$ in $`d = 4`$, $`\Sigma = v g^{-1}`$), defined on a manifold relative to a fixed nonvanishing reference volume form $`\epsilon_0`$ (so $`v = d\mathrm{vol}_g/\epsilon_0`$ is a scalar; without $`\epsilon_0`$, a nonlinear function of the coordinate determinant under $`d^4x`$ is not diffeomorphism-invariant):*
1. *(Unbounded global maximum vs unique strictly convex stationary elimination.) Fixing $`\Sigma = \mathrm{diag}(-1, 1, 1, 1)`$ and $`h = \mathrm{diag}(-T, T^{-1}, 1, 1)`$ keeps $`y = 1`$ fixed while the linear trace pairing equals $`\frac{1}{2}(T + T^{-1} + 2) \to +\infty`$ as $`T \to +\infty`$; hence the global maximum over Lorentzian $`h`$ does not exist even at fixed determinant and time orientation. By contrast, stationarity with respect to symmetric $`h`$ gives $`\Sigma = 2 y^2 F_\alpha'(y^2) h^{-1} = y c h^{-1}`$ with $`c = (1 + 2\alpha y)/(1 + 2\alpha)`$, hence $`g = c h`$, $`v = y c^2`$, and $`dv/dy = (1 + 2\alpha y)(1 + 6\alpha y)/(1 + 2\alpha)^2 > 0`$ (global diffeomorphism $`(0, \infty) \to (0, \infty)`$). Eliminating $`h`$ uniquely produces the strictly convex stationary potential*

```math
-V_{\mathrm{stat}}(v) = \frac{y + 3\alpha y^2}{1 + 2\alpha}, \qquad V_{\mathrm{stat}}'(v) = -\frac{1}{c}, \qquad V_{\mathrm{stat}}''(v) = \frac{2\alpha(1 + 2\alpha)^3}{(1 + 2\alpha y)^3(1 + 6\alpha y)} > 0 \qquad (\alpha > 0).
```

2. *(Bianchi volume locking for $`\alpha > 0`$ and asymptotically flat vacuum.) Compactly supported variations of the inverse metric at fixed $`\epsilon_0`$ yield $`\kappa_R G_{\mu\nu} + \frac{1}{2}(\rho_0 + V_{\mathrm{stat}}'(v))g_{\mu\nu} = 0`$ (the $`\delta h`$ term vanishes by its stationarity equation). Covariant divergence and metricity enforce $`dV_{\mathrm{stat}}'(v) = 0`$. For $`\alpha > 0`$, strict convexity $`V_{\mathrm{stat}}''(v) > 0`$ makes $`V_{\mathrm{stat}}'`$ strictly increasing and therefore locks $`v = v_*`$ on each connected component (at $`\alpha = 0`$, $`V_{\mathrm{stat}}' \equiv -1`$ identically, so $`dV_{\mathrm{stat}}'(v) = 0`$ does not fix $`v`$). On any asymptotically flat end (with $`\alpha > 0`$), $`\rho_0 = 1/c(y_*)`$ and $`R_{\mu\nu} = 0`$ (allowing $`0 < \rho_0 < 1 + 2\alpha`$ for arbitrary $`v_* > 0`$; fixing $`v_* = 1`$ forces $`y_* = 1`$, $`\rho_0 = 1`$, and $`h = g`$).*
3. *(Unit-volume rotating exterior chart and equatorial periapsis advance.) On the exterior rotating vacuum family ($`u = -\cos\theta`$, $`C = r^2 + a_*^2 u^2`$, $`d = r^2 - 2Mr + a_*^2`$, $`h = 1 - u^2`$, full determinant $`-C^2`$), setting $`\xi = r^3/3 + a_*^2 r u^2`$ ($`\partial_r \xi = C > 0`$, $`dr = (d\xi - 2a_*^2 r u\,du)/C`$, keeping the mixed $`d\xi\,du`$ term; naive $`\xi = r^3/3`$ leaves volume factor $`1 + a_*^2 u^2/r^2`$ whenever $`a_* u \neq 0`$) produces an exterior off-axis chart with $`\det g = -1`$ and all ten Ricci components identically zero. For equatorial bound geodesics ($`L > 0`$, $`\epsilon = M/p`$, $`\sigma = a_*/M`$, eccentricity $`e`$), the angle between consecutive periapses obeys the homothety-invariant expansion*

```math
\Delta\varphi - 2\pi = 6\pi\epsilon - 8\pi\frac{a_*}{M}\epsilon^{3/2} + O(\epsilon^2),
```

   *refuting any dimensional factor $`a_*`$ in place of $`a_*/M`$ under $`(M, p, a_*) \mapsto \lambda(M, p, a_*)`$. On the two non-self-consistent isotropic test substitutions ($`A = 1 - 2X + 2\beta_2 X^2 + \cdots`$, $`B = 1 + 2\gamma_1 X + \cdots`$, $`q = 2\alpha/(1 + 2\alpha)`$, $`\gamma_1 = (1 + q)/(1 - q)`$, $`\beta_2 = 2/(1 - q)`$ and $`-3q/(1 - q)^2`$ respectively), the $`q \to 0`$ leading periapsis factor $`\Upsilon = (2 - \beta_2 + 2\gamma_1)/3`$ equals $`2/3`$ and $`4/3`$.*

**Theorem 2.2 (Inner Quadrupole Regularity, Finite $`\mu_1`$ Monopole Correction, and Piecewise-Saturation Integral).**
*Consider a weak solution outside the origin of $`\mathrm{div}(\mu(\lvert g\rvert) g) = 0`$ with $`g = \nabla\Phi`$, isolated unit monopole source at $`0`$, uniform asymptotic gradient $`-\eta e_z`$ ($`\eta > 0`$), $`B(g) = (1 - \mu(\lvert g\rvert))g`$, and subtracted residual $`U = \Phi + 1/r + \eta z`$ ($`\Delta U = \mathrm{div}\,B(g)`$ in distributions), for the six laws $`\mu_n(s) = s/(1 + s^n)^{1/n}`$ ($`n = 1, 2, 3, 8`$), $`\mu_{\mathrm{exp,root}}(s) = \sqrt{1 - e^{-s^2}}`$, and $`\mu_\infty(s) = \min(s, 1)`$:*
1. *(Uniform annular gradient control and finite $`P_2`$ projection.) Because $`B`$ is globally bounded for all six laws, $`U`$ is bounded and continuous across $`0`$ (ruling out any divergent monopole potential at $`\mu_1`$). On the rescaled annulus $`\frac{1}{2} < \lvert X\rvert < 2`$, $`\Phi_r(X) = r\Phi(rX) \to -1/\lvert X\rvert`$ uniformly and the radial flux $`g_r(t) = t\mu(t/r^2)`$ satisfies $`1 \le t g_r'/g_r \le 3`$, yielding uniform $`C^{1,\beta}`$ compactness and uniform gradient convergence to $`X/\lvert X\rvert^3`$. Writing $`v = \Phi - \Phi_{\mathrm{rad}}`$ ($`\Phi_{\mathrm{rad}}' = G`$, $`G\mu(G) = r^{-2}`$), the difference equation $`\mathrm{div}(A\nabla v) = 0`$ has $`A - I = O(r^{2n})`$ for $`\mu_n`$ ($`A = I`$ near $`0`$ for $`\mu_\infty`$), so the point $`0`$ is removable and $`v \in C^{2,\beta}(0)`$. For $`\mu_n`$,*

```math
\Phi_{\mathrm{rad}}(r) + \frac{1}{r} = \mathrm{const} + \frac{r^{2n-1}}{n(2n - 1)} + O(r^{4n-1}),
```

   *so the sole non-$`C^2`$ singularity at $`\mu_1`$ is $`+\lvert x\rvert`$, which is finite and drops out identically from the $`P_2`$ projection; for $`n \ge 2`$ and $`\mu_{\mathrm{exp,root}}`$, $`U \in C^2(0)`$ with $`q_2 = -\frac{2}{3}(\partial_{zz} - \partial_{xx})U_{\mathrm{reg}}(0)`$. Exact punctured-ball harmonicity is impossible for every smooth strictly increasing law ($`\Delta\Phi = 0`$ would require $`\nabla\Phi\cdot\nabla\lvert\nabla\Phi\rvert = 0`$, whereas the scaled limit gives $`-2r^{-5}(1 + o(1)) \neq 0`$), while $`\mu_\infty`$ is exactly harmonic in a small punctured ball. Moreover, the decay condition $`1 - \mu = o(s^{-3/2})`$ alone does not control $`\mu'`$ (smooth monotone steps of height and width $`s_j^{-2}`$ at $`s_j = 2^j`$ make $`(\Phi_{\mathrm{rad}} + 1/r)''`$ unbounded).*
> [Line omitted in this extract.]

```math
q_2 = -\frac{1}{2\pi}\int_{\Omega_<} B(g)\cdot\nabla_y\!\left(\frac{P_2(y_z/\lvert y\rvert)}{\lvert y\rvert^3}\right) d^3y.
```

   *Because the integrand takes both signs on actual solutions, non-emptiness of $`\Omega_<`$ does not imply $`q_2 > 0`$ globally; strict positivity for every $`\eta > 1`$ remains `OPEN` (numerically resolved as positive at $`\eta = 1.50, 1.75`$). On the literal textual law $`\mu_{\mathrm{exp,sq}}(s) = 1 - e^{-s^2} \sim s^2`$, $`q_2(\mu_{\mathrm{exp,sq}}) > q_2(\mu_3)`$ at both $`\eta`$, serving as an explicit negative control against the six-law ordering verified for $`\mu_{\mathrm{exp,root}}`$.*

**Theorem 2.3 (Null Conserved-Source Residue, Exact $`2/5`$ & $`1/10`$ Angular Averages, and Double-Curl Counterexample).**
*In signature $`(-+++)`$ with unit positive spin-2 pole residue and a complex symmetric conserved Fourier source $`k_\mu \tau^{\mu\nu} = 0`$:*
1. *(Pre-limit elimination and TT norm equality.) Neither $`P^{(2)}`$ nor $`P^{(0,s)}`$ is defined uncontracted at $`k^2 = 0`$, because $`\theta_{\mu\nu} = \eta_{\mu\nu} - k_\mu k_\nu/k^2`$ is singular. On conserved sources, all $`k`$-terms drop out **before** taking $`k^2 \to 0`$ (trace coefficients $`-1/3`$ from $`P^{(2)}`$ and $`-1/6`$ from $`-\frac{1}{2}P^{(0,s)}`$ combine to $`-1/2`$), yielding on the null cone ($`\mathbf{k} \parallel e_3`$, $`\tau^{0\nu} = -\tau^{3\nu}`$)*

```math
\mathcal{F} = \tau_{\mu\nu}^*\tau^{\mu\nu} - \frac{1}{2}\lvert \tau^\mu{}_\mu\rvert^2 = \frac{1}{2}\lvert \tau^{11} - \tau^{22}\rvert^2 + 2\lvert\tau^{12}\rvert^2 = \bigl\lVert \Lambda^{TT}(\mathbf{n})\tau^{ij}\bigr\rVert^2,
```

   *vanishing identically on pure spatial traces and longitudinal symmetric tensors.*
2. *(Exact angular averages and sufficient mass-quadrupole dominance condition.) The $`S^2`$-averaged TT projector annihilates spatial traces and acts on the 5-dimensional traceless spatial subspace as the unique $`SO(3)`$-invariant scalar $`\mathrm{tr}(\Lambda^{TT})/5 = 2/5`$. For spatially compact conserved sources ($`\ddot{I}_{ij} = 2\int \tau^{ij}\,d^3x`$), replacing the spatial Fourier transform by its zero harmonic $`\tau^{ij}_0 = -\frac{1}{2}\omega^2 Q^{ij}`$ yields*

```math
\langle \mathcal{F}\rangle_{\mathrm{mass\,quad}} = \frac{2}{5}\left\lVert -\frac{\omega^2}{2} Q\right\rVert^2 = \frac{\omega^4}{10} Q_{ij}^* Q_{ij},
```

   *with replacement error bounded by $`2\lVert T_0\rVert D_1 + D_1^2`$ ($`T_0 = \int \tau^{ij}\,dx`$, $`D_1 = \lvert k\rvert\int \lvert x\rvert\,\lVert \tau^{ij}\rVert\,dx`$), so $`D_1 = o(\omega^2\lVert Q\rVert)`$ suffices for relative dominance.*
3. *(Zero-quadrupole double-curl counterexample.) The condition $`\lvert k\rvert R_{\mathrm{src}} \ll 1`$ alone does **not** force mass-quadrupole dominance across all compact conserved sources: for any smooth compactly supported $`f`$ with $`\int f \neq 0`$ and constant traceless symmetric matrix $`C \neq 0`$ (e.g., $`\mathrm{diag}(1, -1, 0)`$), $`\tau^{ij} = \epsilon_{iab}\epsilon_{jcd} C_{bd}\partial_a\partial_c f\,e^{-i\omega t}`$ with $`\tau^{0\mu} = 0`$ is symmetric and identically conserved, has all mass multipoles identically zero ($`Q = 0`$), and radiates nonzero TT flux of order $`O(\omega^4)`$ as $`\omega \downarrow 0`$.*

### Tier II — Primary-Verified Data Tables (Package 162)

#### Table 1. Package 162: Inner Quadrupole Six-Law Ordering, Suppression Ratios, and Signed Green Projections

| Benchmark / Law | Parameters | Coarse Mesh ($`160\times 64`$) | Fine Mesh ($`256\times 96`$) | Independent Control / Decomposition |
|---|---|---|---|---|
| Six laws at $`\eta = 1.50`$ (`1`, `2`, `3`) | $`R_{\max} = 128`$, Q1 FEM | `0.2086377`, `0.1260831`, `0.0841321` | `0.2106079`, `0.1273563`, `0.0849658` | fine spreads (%): `0.3217`, `0.4548`, `0.4551` |
| Six laws at $`\eta = 1.50`$ (`exp_root`, `8`, `cap`) | $`R_{\max} = 128`$, Q1 FEM | `0.0785462`, `0.0248942`, `0.0109313` | `0.0793396`, `0.0251214`, `0.0109805` | literal `exp_sq`: `0.1373349` $`\to`$ `0.1386892` (`> law 3`) |
| Six laws at $`\eta = 1.75`$ (`1`, `2`, `3`) | $`R_{\max} = 128`$, Q1 FEM | `0.2408786`, `0.1293658`, `0.0765185` | `0.2431124`, `0.1306384`, `0.0772492` | fine spreads (%): `0.3179`, `0.4547`, `0.4551` |
| Six laws at $`\eta = 1.75`$ (`exp_root`, `8`, `cap`) | $`R_{\max} = 128`$, Q1 FEM | `0.0614938`, `0.0150862`, `0.0062547` | `0.0620840`, `0.0151950`, `0.0062675` | literal `exp_sq`: `0.1096810` $`\to`$ `0.1106941` (`> law 3`) |
| Ratio $`q_2(\mu_2)/q_2(\mu_\infty)`$ & $`R_{\max}=256`$ | $`\eta = 1.50`$ vs $`\eta = 1.75`$ | `11.534171` (`1.50`), `20.683060` (`1.75`) | `11.598374` (`1.50`), `20.843816` (`1.75`) | $`R_{\max}=256`$ $`q_2`$: `0.0109820` (`0.01321`%), `0.0062440` (`0.3741`%) |
| Green projection $`\mu_\infty`$ ($`\eta = 1.50`$) | $`384\times 128`$ (vs $`256\times 96`$) | `256`: plat `0.01098053`, vol `0.01102440` | `384`: plat `0.01100141`, vol `0.01102314` | `384` signed parts: `+0.01919794`, `-0.00817480` |
| Green projection $`\mu_\infty`$ ($`\eta = 1.75`$) | $`384\times 128`$ (vs $`256\times 96`$) | `256`: plat `0.00626749`, vol `0.00628337` | `384`: plat `0.00627301`, vol `0.00628122` | `384` signed parts: `+0.01206605`, `-0.00578483` |

#### Table 2. Package 162: Unit-Volume Rotating Orbits ($`\epsilon = 10^{-5}`$) and Global Residual Bounds

| Metric / Witness | Parameters | Fine RK4 Advance | Independent Affine ($`M = 2`$) | Residual $`(\Delta\varphi - \mathrm{pred})/\epsilon^2`$ or Max Error |
|---|---|---|---|---|
| `vac` ($`a_*/M = 0.0`$) | $`\epsilon = 10^{-5}`$, $`e = 0.2`$ vs $`e = 0.8`$ | `0.000188504060804`, `0.000188504343595` | `0.000188504060800`, `0.000188504343602` | `85.01589` (`0.2`), `87.84380` (`0.8`) |
| `vac` ($`a_*/M = 0.2`$) | $`\epsilon = 10^{-5}`$, $`e = 0.2`$ vs $`e = 0.8`$ | `0.000188345130786`, `0.000188345413577` | `0.000188345130788`, `0.000188345413590` | `85.24983` (`0.2`), `88.07774` (`0.8`) |
| `test1` ($`\Upsilon = 2/3`$) | $`\epsilon = 10^{-5}`$, $`e = 0.2`$ vs $`e = 0.8`$ | `0.000125663655887`, `0.000125662901926` | `0.000125663655876`, `0.000125662901934` | `-0.50256` (`0.2`), `-8.04218` (`0.8`) |
| `test2` ($`\Upsilon = 4/3`$) | $`\epsilon = 10^{-5}`$, $`e = 0.2`$ vs $`e = 0.8`$ | `0.000251339878989`, `0.000251338370973` | `0.000251339878979`, `0.000251338370973` | `124.66701` (`0.2`), `109.58686` (`0.8`) |
| Chart & orbit global maxima | `60` chart pts, `24` orbits, `30` FEM rows | max $`\lvert\det g + 1\rvert`$: `1.3323e-15` | max $`H_\varphi`$ drift: `6.1561e-15`, affine: `6.3182e-17` | max quad diff: `4.3521e-14`, Newton res: `2.2737e-13` |
| Null conserved-source witness | `48` random sources (seed `162`), $`6, 12`$ quad | max $`\lvert k\tau\rvert`$: `3.1233e-16` | max $`\lvert\mathrm{cov} - \mathrm{TT}\rvert`$: `3.5527e-15` | angular coeff ($`6, 12`$): `0.1000000000000000`, `0.1000000000000001` |

---

<a id="p163"></a>
## 3. Steepness Minimax Tradeoffs, $`\eta^{-7/2}`$ Pocket Asymptotics, Scalar-Block Inversion, and Integral-Kernel ODEs (Package 163)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Inverse-Curve Minimax Uniqueness, Exact Dipole Cancellation, and $`\eta^{-7/2}`$ Pocket Asymptotics).**
1. *(Monotone inverse curve and unique minimax $`n_*`$.) Setting $`t = \sqrt{y}`$, $`D_{\mathrm{ref}} = 1 - e^{-t}`$, $`x_{\mathrm{ref}}(y) = y/D_{\mathrm{ref}}`$, and $`x_n(y) = y[(1 + \sqrt{1 + 4y^{-n}})/2]^{1/n}`$ ($`x_\infty(y) = \max(y, \sqrt{y})`$), we have $`\partial_n x_n(y) < 0`$ strictly for all $`y > 0, n > 0`$. On $`y \in [0.2, 5]`$, $`x_1 > x_{\mathrm{ref}}`$ strictly ($`2\sinh(t/2) > t`$), whereas a finite rational cell certificate (width $`10^{-3}`$ in $`t`$) establishes $`x_n < x_{\mathrm{ref}}`$ strictly for all $`n \ge 3/2`$ (and refutes the literal non-radical copy $`y/(1 - e^{-y})`$, which fails already at $`y = 5, n = 1.5`$). Consequently, $`\Delta_\infty(n) = \lVert\log_{10}(x_n/x_{\mathrm{ref}})\rVert_\infty`$ admits a unique global minimizer $`n_* \in (1, 3/2)`$ characterized by equioscillation $`\max E = -\min E`$, while both $`\Delta_\infty(n)`$ and $`\Delta_2(n)`$ increase strictly for $`n \ge 3/2`$.*
2. *(Exact dipole-kernel cancellation.) For $`\mu_\infty(s) = \min(s, 1)`$ at every $`\eta > 1`$, the divergence-free stress tensor $`T_{ij} = g_i A_j - \delta_{ij}\int_0^{\lvert g\rvert} s\mu(s)\,ds`$ integrates to $`4\pi g_{\mathrm{reg}}(0)`$ on a small inner sphere and $`4\pi(-\eta e_3)`$ on a large outer sphere, forcing $`\nabla U(0) = 0`$ and therefore the exact identity*

```math
\int_{\mathbb{R}^3} B(g)\cdot\nabla K_1\,d^3x = 0 \qquad \bigl(K_l(x) = P_l(x_3/r)/r^{l+1}\bigr),
```

   *which eliminates the naive $`\eta^{-5/2}`$ leading order identically.*
3. *(Exact $`\eta^{-7/2}`$ pocket asymptotics and finite $`\eta \downarrow 1`$ limit.) Under the saddle-pocket rescaling $`x = x_0 + \eta^{-3/2}Z`$ ($`x_0 = \eta^{-1/2}e_3`$), the background gradient satisfies $`G_{0,\eta}(Z) \to H Z`$ with $`H = \mathrm{diag}(1, 1, -2)`$. Uniform $`\dot{H}^1`$ energy control ($`\lVert\nabla v_\eta\rVert_2 \le C`$), uniform confinement of the pockets $`\{\lvert G_\eta\rvert < 1\}`$ inside a single bounded $`Z`$-ball (via annular $`L^2`$-to-Hölder gradient estimates on the radial-flux structure $`1 \le t\Phi_r'/\Phi_r \le 2`$), and strict monotonicity of $`A`$ prove $`B(G_\eta) \to B(G)`$ in $`L^1`$ on a common compact support, where $`G = H Z + \nabla v`$ ($`\mathrm{div}\,A(G) = 0`$, $`\nabla v \in L^2(\mathbb{R}^3)`$) is the unique odd limiting pocket solution. Expanding $`K_2 - \frac{3}{2r_0}K_1`$ around $`x_0`$ (vanishing gradient, Hessian $`-\frac{3}{2}r_0^{-5} H`$) gives*

```math
q_2(\eta) = C_\infty \eta^{-7/2} + o(\eta^{-7/2}) \quad (\eta \to \infty), \qquad C_\infty = \frac{3}{4\pi}\int_{\mathbb{R}^3} B(G)\cdot H Z\,d^3Z \ge \frac{3}{4\pi}\int_{\mathbb{R}^3} \mu(1 - \mu)\lvert G\rvert^2\,d^3Z > 0,
```

   *proving $`q_2(\eta) > 0`$ for all sufficiently large $`\eta`$ (without an effective threshold). As $`\eta \downarrow 1`$, uniform $`L^2`$ bounds on $`1 \le \eta \le 1.1`$, uniform separation of $`\mathrm{supp}\,B`$ from $`0`$, and $`\lvert B\rvert \le 1/4`$, $`\lvert\nabla K_2\rvert = O(r^{-4})`$ establish a finite right-hand limit $`\lim_{\eta\downarrow 1} q_2(\eta) < \infty`$ (strict positivity at $`\eta = 1`$ and on the intermediate continuum interval remains `OPEN`).*

**Theorem 3.2 (Off-Shell Scalar-Block Inversion, Nonzero-$`k`$ Reduction vs Homogeneous Jordan Blocks, and Integral-Kernel Threshold).**
1. *(Off-shell scalar block and double contraction.) On the Lorentz-orthonormal scalar basis $`e_s = \theta/\sqrt{3}`$, $`e_w = \omega`$ at $`d = k^2 \neq 0`$ and $`c = c_0 \neq 0`$, the $`2\times 2`$ scalar block $`M = \begin{pmatrix}-2d - 3c & -\sqrt{3}c\\ -\sqrt{3}c & -c\end{pmatrix}`$ has $`\det M = 2dc`$ (the $`c^2`$ terms cancel identically) and inverse*

```math
M^{-1} = \begin{pmatrix} -\dfrac{1}{2d} & \dfrac{\sqrt{3}}{2d} \\ \dfrac{\sqrt{3}}{2d} & -\dfrac{1}{c} - \dfrac{3}{2d} \end{pmatrix}.
```

   *On symmetric $`4\times 4`$ tensors ($`5 + 3 + 2`$), the full operator has rank 7 and kernel $`\mathrm{im}\,P^{(1)}`$, with no poles away from $`d = 0`$ at fixed $`c \neq 0`$. A conserved source $`k_\mu S^{\mu\nu} = 0`$ annihilates $`P^{(1)}S, P^{(0,w)}S, P^{(0,sw)}S`$, yet can retain nonzero $`P^{(0,ws)}S = \omega\,\mathrm{tr}\,S/\sqrt{3}`$ (explicit witness: $`S = \theta \mapsto \sqrt{3}\omega`$); the second contraction removes it identically, giving $`\langle S, K_\perp^{-1} S\rangle = (S_{\mu\nu}^* S^{\mu\nu} - \frac{1}{2}\lvert\mathrm{tr}\,S\rvert^2)/k^2`$ independently of $`c_0`$.*
2. *(Derivative normalization, nonzero-$`\mathbf{k}`$ reduction, and $`\mathbf{k} = 0`$ Jordan structure.) Under $`h^* K h/2`$, the literally written four-term derivative density carries coefficients $`(1/2, 0, -1)`$ on $`-k^2`$ (half the proposed absolute derivative normalization, preserving the ratio $`1 : 0 : -2`$) and penalty $`-c_0\eta\otimes\eta`$. At every $`\lvert\mathbf{k}\rvert > 0`$ and either sign $`c_0 \neq 0`$, Dirac constraint reduction yields 7 first-class and 2 second-class constraints, leaving $`(20 - 2 - 2\cdot 7)/2 = 2`$ strictly positive TT oscillator pairs with frequencies $`\pm\lvert\mathbf{k}\rvert`$ and zero Jordan blocks. By contrast, on the formal spatially homogeneous mode ($`\mathbf{k} = 0`$), 3 first-class shift momenta and 1 second-class pair $`(p_A, A - h_{ii})`$ leave 6 canonical pairs with Hamiltonian $`\pi_{ij}^2 - \frac{1}{2}(\mathrm{tr}\,\pi)^2`$ (5 positive traceless directions, 1 negative trace direction) and six $`2\times 2`$ zero-eigenvalue Jordan blocks.*
3. *(Integral-kernel detailed balance and exact $`\mu = 1`$ zero-temperature threshold.) For $`f_T(x) = (1 + e^{x/T})^{-1}`$ and $`w = \sqrt{q^2 + \mu^2}`$, when $`u_* = u`$ we have $`\lambda_-(q)/\lambda_+(q) = e^{-1/u}`$ pointwise in $`q`$, fixing exact equilibrium $`X = (1 + e^{1/u})^{-1}`$ and massless auxiliary values $`(\rho, P, s) = (7/4, 7/12, 7/4)`$ (from $`\int_0^\infty y^3(e^y + 1)^{-1}\,dy = 7\pi^4/120`$). As $`u, u_* \downarrow 0`$ along any path, $`\lambda_- \to 0`$ for every $`\mu > 0`$, while $`\lambda_+ \to 0`$ for $`\mu \ge 1`$ and converges for $`0 < \mu < 1`$ ($`t = \sqrt{1 - \mu^2}`$) to*

```math
\int_0^t q^2(w - 1)^2\,dq = \frac{t^5}{5} + \frac{(1 + \mu^2)t^3}{3} - \frac{t(2 - \mu^2)}{4} + \frac{\mu^4}{4}\log\frac{1 + t}{\mu} > 0.
```

### Tier II — Primary-Verified Data Tables (Package 163)

#### Table 3. Package 163: Minimax Pareto Curve, Level-Set Roots, $`\eta^{-7/2}`$ Compensated Tail, and Limiting Pocket

| Benchmark / Parameter | Coarse / Metric A | Fine / Metric B | Secondary / Lower Bound | Shift / Residual / Control |
|---|---|---|---|---|
| Continuous minimax $`n_*`$ | $`n_* = 1.073477754`$ | $`\Delta_\infty = 0.008852686`$ | $`\Delta_2 = 0.006292486`$ | literal $`1 - e^{-y}`$ witness (`n=1.5, y=5`): `0.0200471` |
| Pareto $`n = 1, 2, 4`$ ($`\eta = 1.75`$) | $`\Delta_\infty`$: `0.019401102`, `0.095212592`, `0.147125749` | $`\Delta_2`$: `0.011659595`, `0.081449905`, `0.117310453` | $`q_2`$ (`256`): `0.243112359`, `0.130638427`, `0.049266508` | $`q_2`$ (`160`): `0.240878570`, `0.129365768`, `0.048812780` |
| Pareto $`n = 8, 12, \mathrm{cap}`$ ($`\eta = 1.75`$) | $`\Delta_\infty`$: `0.173151038`, `0.181831875`, `0.199200085` | $`\Delta_2`$: `0.129028245`, `0.131479762`, `0.133586647` | $`q_2`$ (`256`): `0.015195044`, `0.009467199`, `0.006267491` | $`q_2`$ (`160`): `0.015086153`, `0.009417137`, `0.006254672` |
| Level-set roots $`q_* = 0.050, 0.027, 0.015`$ | `160`: `3.94243000`, `5.63064138`, `8.03098795` | `256`: `3.96455813`, `5.65817115`, `8.07000132` | mesh shifts: `0.022128`, `0.027530`, `0.039013` | direct 2D solves at $`\eta = 1.75`$ |
| $`\mu_\infty`$ tail ($`\eta = 1.001, 4, 20`$) | Green (`fine`): `0.05468284`, `0.0003330895`, `1.183647e-6` | plateau (`fine`): `0.05430489`, `0.0003317542`, `1.178956e-6` | $`\eta^{7/2} q_{\mathrm{comp}}`$: `0.05490179`, `0.04264562`, `0.04226958` | signed $`\eta=20`$: `+1.883582e-5`, `-1.765218e-5` |
| Limiting pocket $`C_\infty`$ (`160x64, Z=32`) | $`C_\infty = 0.042248431`$ | strict lower integral: `0.034990201` | residual: `1.00e-12` | `189` iterations |
| Limiting pocket $`C_\infty`$ (`256x96, Z=32, 64`) | $`Z=32`$: `0.042247592` (`low=0.035002904`) | $`Z=64`$: `0.042243438` (`low=0.034998119`) | residuals: `9.74e-13`, `9.73e-13` | matches $`\eta=20`$ `0.04226958` |

#### Table 4. Package 163: Off-Shell Scalar Block, Nonzero-$`k`$ Dynamics, and Integral-Kernel ODE Certificates

| Sector / Benchmark | Parameters | Primary Value A | Primary Value B | Control / Error / Difference |
|---|---|---|---|---|
| Off-shell scalar block (`10` pairs) | $`k^2 \in \{2.01, -1.96\}`$, $`c_0 \in [10^{-6}, 10^6]`$ | max conv err: `5.85e-16`, trans err: `1.97e-15` | max inverse res: `1.16e-15` | max nonzero `ws` norm: `3.45` (`20` sources each) |
| Full 20-var dynamics ($`c_0 = \pm 1`$) | $`k = 0.7`$ vs $`k = 1.8`$ | $`H`$: `0.8350640` (`0.7`), `4.8035181` (`1.8`) | $`H`$ drift: `3.15e-12` (`0.7`), `1.30e-11` (`1.8`) | TT err: `1.79e-12`, `1.33e-12`; constraint err: `0` |
| Homogeneous mode ($`\mathbf{k} = 0`$) | $`6`$ Jordan $`2\times 2`$ blocks | `zero_rank`: `6` | `zero_square`: `0` | linear drift check error: `8.88178e-16` |
| Kernel ODE $`Y(\mu)`$ (`0.25, 0.395125, 1, 1.5`) | Radau II vs integrating factor II | `0.2185835383735`, `0.2438621608772` | `0.3460088723475`, `0.3873311273956` | factor II at $`\mu_0`$: `0.2438621608772` (matches Radau II) |
| Sensitivity $`\partial Y/\partial\ln\mu`$ at $`\mu_0`$ | Level II central ($`h = 0.002 \to 0.00025`$) | `0.098963796563`, `0.098963911848` | variational II: `0.098963913678` | variational I: `0.098963913712` |
| Bilateral roots $`\delta Y = \pm 0.003`$ | Level I vs Level II | `-1`: `0.3829562876489` $`\to`$ `0.3829562876438` | `+1`: `0.4069430539653` $`\to`$ `0.4069430539685` | level diffs: `5.13e-12`, `3.16e-12`; Radau res: `3.05e-16` |
| Bilateral roots $`\delta Y = \pm 0.006`$ | Level I vs Level II | `-1`: `0.3703288045219` $`\to`$ `0.3703288045090` | `+1`: `0.4184929577120` $`\to`$ `0.4184929577169` | level diffs: `1.29e-11`, `4.86e-12`; max Radau res: `9.44e-16` |

---

<a id="p164"></a>
## 4. Gauss–Codazzi Heat Traces, Canonical Constraint Reduction, Trace-Free Homogeneous Integrals, and Fisher–Schur Bias (Package 164)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Spherical 2-Jet Variation, Pullback-Area Curvature Identity, and Local Heat-Trace Sign Polarity).**
1. *(Exact 2-jet metric variation and frame curvature.) On a local oriented orthonormal frame $`(e_1, e_2, N_0)`$ ($`e_1 \times e_2 = N_0`$) with $`\partial_\mu N_0 = e_A V_\mu^A`$, $`\partial_\mu e_A = e_B \omega_\mu^{BA} - N_0 V_\mu^A`$, $`P = \phi^A e_A`$, and $`D_\mu = \partial_\mu + \omega_\mu^{12} J`$ ($`J_{12} = 1, J_{21} = -1`$), the spherical 2-jet $`N_\varepsilon`$ satisfies $`\lvert N_\varepsilon\rvert^2 = 1 + \frac{1}{4}\varepsilon^4\lvert\phi\rvert^4`$, induces $`h^{(0)}_{\mu\nu} = V_\mu\cdot V_\nu`$, $`h^{(1)}_{\mu\nu} = V_\mu\cdot D_\nu\phi + V_\nu\cdot D_\mu\phi`$, and $`h^{(2)}_{\mu\nu} = D_\mu\phi\cdot D_\nu\phi + (\phi\cdot V_\mu)(\phi\cdot V_\nu) - \lvert\phi\rvert^2 V_\mu\cdot V_\nu`$, and obeys the gauge-invariant pullback-area identity (valid even where $`\mathrm{rank}\,dN_0 < 2`$)*

```math
f_{\mu\nu} := (d\omega^{12})_{\mu\nu} = V_\mu^1 V_\nu^2 - V_\nu^1 V_\mu^2 = N_0\cdot(\partial_\mu N_0 \times \partial_\nu N_0), \qquad D_\mu V_\nu - D_\nu V_\mu = 0.
```

2. *(Local heat-kernel coefficients and opposite sign polarity.) For the Laplace-type operator $`O = -(\nabla^2 + E)`$ with $`M_{AB} = g^{\mu\nu} V_\mu^A V_\nu^B`$, $`S = \mathrm{tr}\,M`$, $`E = S I - M`$, $`f_{\mu\nu}f^{\mu\nu} = 2\det M`$, and $`\Omega_{\mu\nu} = J f_{\mu\nu}`$ ($`\mathrm{tr}(\Omega_{\mu\nu}\Omega^{\mu\nu}) = -2 f_{\mu\nu}f^{\mu\nu}`$ because $`J^2 = -I`$), the diagonal heat-kernel coefficients after factoring $`(4\pi t)^{-2}`$ are*

```math
a_0 = 2, \qquad a_1 = \frac{R}{3} + S, \qquad a_2 = \frac{C^2}{60} + \frac{R^2}{36} - \frac{G}{180} + \frac{RS}{6} + \frac{S^2}{2} - \frac{4}{3}\det M + \nabla^2\!\left(\frac{R}{15} + \frac{S}{6}\right),
```

   *where the pure bundle-curvature contribution prior to combining with $`E^2`$ is $`-\frac{1}{6}f_{\mu\nu}f^{\mu\nu}`$. Thus in $`+\frac{1}{2}\mathrm{Tr}\,e^{-tO}`$ the coefficients of $`R`$ and the connection $`f_{\mu\nu}f^{\mu\nu}`$ term are $`(+1/6, -1/12)`$, whereas in the Euclidean proper-time integral $`+\frac{1}{2}\mathrm{Tr}\log O = -\frac{1}{2}\int_\delta^\infty \mathrm{Tr}\,e^{-tO}\,dt/t + \mathrm{const}`$ the overall minus sign flips both to $`(-1/6, +1/12)`$. Obtaining simultaneous $`(+1/6, +1/12)`$ within the same convention is algebraically excluded. Furthermore, the full Hessian of $`F_\alpha(-\det(\eta + h))`$ includes terms quadratic in $`h^{(1)}`$, so coincidence with $`O`$ does not follow from the $`h`$-expansion alone.*

**Theorem 4.2 (Canonical Boundary Representatives, Nine-Constraint Reduction, Trace-Free Homogeneous First Integral, and Fisher–Schur Compression).**
1. *(Canonical representatives and $`k > 0`$ constraint chain.) For the standing-wave Fourier quadrature with spatial period average $`1/2`$ ($`m = \kappa/2`$, $`z = n + (T + l)/2`$, potential $`-c_0 z^2/2`$), the ADM-type kinetic representative $`L_g`$ relates to the 4D $`\Gamma\Gamma`$ representative and the first-order Fierz–Pauli bilinear representative $`L_{\mathrm{FP}}`$ by exact time derivatives:*

```math
L_{\Gamma\Gamma} = L_g + \dot B_\Gamma \quad \Bigl(B_\Gamma = -\frac{\kappa k}{4} b(T + l - 2n)\Bigr), \qquad L_{\mathrm{FP}} = L_g + \frac{1}{2}\dot B \quad \Bigl(B = \kappa k\bigl[-nb + s\cdot v + \tfrac{1}{2}b(l - T)\bigr]\Bigr).
```

   *Therefore subtracting $`\dot B`$ from $`L_{\mathrm{FP}}`$ leaves shifted primary momenta $`-B_{q_a}/2`$ (a canonical transformation preserving reduced dynamics); choosing the sufficient boundary representative $`L_0 = L_g + \dot B`$ yields literal vanishing of all four primary momenta together with the specified TT normalization $`H_{\mathrm{phys}} = p_h^2/\kappa + \kappa k^2 h^2/4 > 0`$ (this representative is not unique: adding e.g. $`\frac{d}{dt}(\lambda T^2)`$ also keeps all four primary momenta identically zero and preserves the TT normalization). At every $`c_0, \kappa, k > 0`$, the 9 constraints $`\phi = (p_{s_1}, p_{s_2}, p_n, p_b, p_{v_1}, p_{v_2}, Y, p_l, T)`$ ($`Y = c_0 z - m k^2 T`$) are linearly independent with Dirac bracket matrix $`C = -c_0(E_{37} - E_{73}) + \frac{c_0}{2}(E_{78} - E_{87})`$ ($`\mathrm{rank}\,C = 2`$, $`\mathrm{nullity}\,C = 7`$: 7 first-class, 2 second-class $`(p_n, Y)`$), leaving 2 strictly positive TT pairs of frequency $`k`$. Substituting $`k = 0`$ into constraints already divided by $`k`$ is invalid; direct $`k = 0`$ reduction yields 6 homogeneous pairs of frequency $`0`$ with 5 positive and 1 negative kinetic directions.*
2. *(Trace-free determinant slice and homogeneous first integral.) On the diagonal trace-free deformation slice, $`D(\varepsilon) = (1 - \varepsilon)(1 + \varepsilon/3)^3 = 1 - \frac{2}{3}\varepsilon^2 - \frac{8}{27}\varepsilon^3 - \frac{1}{27}\varepsilon^4`$ satisfies $`D'(0) = 0`$, $`D''(0) = -4/3`$, strictly decreases on $`[0, 1]`$, and has unique positive root $`\varepsilon = 1`$ (and triple root $`-3`$). Along any prescribed positive scale factor $`a(t) > 0`$ with $`u = a^3\Psi'`$, $`s = \sqrt{1 - u^2}`$, cyclicity of $`\Psi`$ gives the exact first integral $`a^3 j_\alpha(u) = J_0`$ with $`j_\alpha(u) = u(s^{-1} + 2\alpha)/(1 + 2\alpha)`$ strictly increasing onto $`[0, \infty)`$ (uniquely fixing $`u`$ at every $`t`$), and for every finite $`\alpha > 0`$ the ratio $`w = p/\rho`$ decreases strictly from $`1`$ ($`u \downarrow 0`$, continuous extension at rest) to $`0`$ ($`u \uparrow 1`$):*

```math
w(u) = 1 - \frac{1 - s}{1 + \alpha s(1 + s)}, \qquad w'(u) = -\frac{u}{s}\frac{1 + \alpha(1 + 2s - s^2)}{\bigl[1 + \alpha s(1 + s)\bigr]^2} < 0 \qquad (0 < u < 1),
```

   *while at fixed $`0 < u < 1`$, $`\lim_{\alpha\to\infty} w = 1`$ (so $`\alpha \to \infty`$ and $`u \uparrow 1`$ do not commute).*
3. *(Omitted-regressor bias and rank-sensitive Schur compression.) For full-rank weighted least squares ($`W \succ 0`$), omitting column $`j`$ shifts $`\hat\theta_i`$ by $`b_i = -r(\sigma_i/\sigma_j)s_0`$ with $`\sigma_{i,\mathrm{red}} = \sigma_i\sqrt{1 - r^2}`$ and $`\lvert b_i\rvert/\sigma_{i,\mathrm{red}} = (\lvert r\rvert/\sqrt{1 - r^2})(\lvert s_0\rvert/\sigma_j)`$ (amplification as $`\lvert r\rvert \to 1`$ holds at fixed $`\lvert s_0\rvert/\sigma_j`$, not universally at fixed dimensional $`s_0`$ if $`\sigma_j`$ grows). After Schur elimination of block 3 ($`G = F_{SS} - F_{S3}F_{33}^{-1}F_{3S} \succ 0`$), fixing block 1 reduces block-2 covariance by*

```math
V_f - V_l = G_{22}^{-1} G_{21}\bigl(G_{11} - G_{12}G_{22}^{-1}G_{21}\bigr)^{-1} G_{12} G_{22}^{-1} \succeq 0,
```

   *with exact rank $`\mathrm{rank}(V_f - V_l) = \mathrm{rank}(G_{12}) \in \{0, 1, 2\}`$ and equal-level contour area compression $`\kappa_{\mathrm{area}} = \sqrt{\det V_f/\det V_l} \ge 1`$ ($`> 1`$ whenever $`\mathrm{rank}(G_{12}) \ge 1`$; rank-1 coupling compresses area without strictly reducing variance along all directions). Diagonal scaling $`D = \mathrm{diag}\,F`$ leaves all pairwise correlations strictly invariant ($`\widetilde{C} = D^{1/2} C D^{1/2}`$).*

### Tier II — Primary-Verified Data Tables (Package 164)

#### Table 5. Package 164: Frame/Heat-Trace Residuals, 36-System Canonical Audit, and Homogeneous $`w = p/\rho`$ Grids

| Sector / Benchmark | Parameters | Primary Metric A | Primary Metric B | Error / Bound |
|---|---|---|---|---|
| Frame & heat-trace (`40` pts) | seed `164`, both gauges | `connection`: `1.66533e-16`, `triple`: `3.46945e-17` | `heat_trace`: `5.55112e-17`, `gauge_strain`: `6.93889e-17` | `area`: `3.46945e-17`, `gauge_curv`: `4.16334e-17` |
| Frame & heat-trace (`160` pts) | seed `164`, both gauges | `connection`: `1.66533e-16`, `triple`: `5.20417e-17` | `heat_trace`: `8.32667e-17`, `gauge_strain`: `6.93889e-17` | `area`: `4.85723e-17`, `gauge_curv`: `5.55112e-17` |
| Canonical constraints (`36` systems) | $`\alpha \in \{0.0001, 0.003095, 0.1, 1.0\}`$, `9` $`(\kappa, k)`$ each | $`c_0`$: `0.00019988`, `0.00607715`, `0.125`, `0.285714` | `rank M = 9`, `rank C = 2`, `nullity C = 7` | max $`\lvert\delta C\rvert = 0`$, min TT Hessian: `0.0625` |
| Homogeneous $`w(u)`$ ($`\alpha = 0.0001, 0.003095`$) | $`N = 1025`$ open nodes | min $`w`$: `0.04416624`, `0.04429823` | max $`w`$: `0.999999524`, `0.999999527` | max $`w'`$: `-0.000975415`, `-0.000969608`; $`J_0`$ err $`\le`$ `6.66134e-16` |
| Homogeneous $`w(u)`$ ($`\alpha = 0.1, 1.0, 10.0`$) | $`N = 1025`$ open nodes | min $`w`$: `0.04854918`, `0.08629471`, `0.34581862` | max $`w`$: `0.999999603`, `0.999999841`, `0.999999977` | max $`w'`$: `-0.000813009`, `-0.000325204`, `-4.64577e-5`; $`J_0`$ err $`\le`$ `9.79217e-14` |

#### Table 6. Package 164: Fisher–Schur Omitted-Regressor Bias, Rank-Sensitive Compression, and Gram Conditioning

| $`r`$ | Rank of $`G_{12}`$ | Bias $`b_i`$ & $`\sigma_{\mathrm{miss}}`$ | $`\lvert b_i\rvert/\sigma_{\mathrm{red}}`$ & $`\kappa_{\mathrm{area}}`$ | Gram `cond` Before $`\to`$ After & Max Residual |
|---|---|---|---|---|
| `-0.999` | `0`, `1`, `2` | `0.783831`, `13.1566` | `1.01898`; $`\kappa_{\mathrm{area}}`$: `1`, `11.2278`, `15.037` | `1.26099e+26` $`\to`$ `3276.45` (`rk 2`); max err `4.89931e-13` (`rk 1`) |
| `-0.95` | `0`, `1`, `2` | `0.745385`, `1.88386` | `0.969`; $`\kappa_{\mathrm{area}}`$: `1`, `1.88788`, `2.36968` | `3.56514e+24` $`\to`$ `65.0241` (`rk 2`); max err `7.56866e-15` (`rk 1`) |
| `+0.95` | `0`, `1`, `2` | `-0.745385`, `1.88386` | `0.969`; $`\kappa_{\mathrm{area}}`$: `1`, `1.88788`, `2.36968` | `3.56514e+24` $`\to`$ `66.1018` (`rk 2`); max err `8.82680e-15` (`rk 2`) |
| `+0.999` | `0`, `1`, `2` | `-0.783831`, `13.1566` | `1.01898`; $`\kappa_{\mathrm{area}}`$: `1`, `11.2278`, `15.037` | `1.26099e+26` $`\to`$ `3324.79` (`rk 2`); max err `4.60966e-13` (`rk 2`) |

---

<a id="p165"></a>
## 5. Cauchy–Binet Lattice Identities, Two-Center Sturm–Liouville Degeneracy, Low-Frequency Virial Caps, and 2D Heat-Kernel Sign Curves (Package 165)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Cauchy–Binet Minor Combination, 4D Periodic Lattice Identity, Circle Threshold $`\sqrt{3}`$, Two-Center Quadratic Scaling, and Non-Monotone Two-Channel Fraction).**
1. *(Algebra, fluxes, 4D lattice, and circle kernel.) For $`G = V^\top V`$ ($`V`$ two-column), $`I_2 = \mathrm{tr}\,G`$, $`E = \mathrm{adj}\,G`$, and ordered sum $`\sum_{\mu,\nu}\Omega_{\mu\nu}^2 = 2\det G`$, the $`2\times 2`$ characteristic polynomial gives $`\frac{1}{2}\mathrm{tr}\,E^2 = \frac{1}{2}I_2^2 - \frac{1}{2}\sum_{\mu,\nu}\Omega_{\mu\nu}^2`$; combining with the connection piece $`-\frac{1}{6}\sum_{\mu,\nu}\Omega_{\mu\nu}^2`$ fixes the total coefficient $`-2/3`$ ($`4\times`$ larger in magnitude than connection alone, holding also at degenerate $`G`$). On $`S^2`$, $`dA = \frac{1}{2}\sin\theta\,d\theta\wedge d\varphi = \frac{1}{2}d\omega`$ integrates to $`2\pi`$ and $`4\pi`$. On the 4D periodic lattice of side $`L \ge 2`$ without zero mode ($`-\Delta G = \delta_0 - L^{-4}`$), sign and permutation symmetry give $`8(G(0) - G(e_1)) = 1 - L^{-4}`$ and $`\frac{\pi}{2}I_\square(L) = \frac{\pi}{4}(1 - L^{-4}) \to \pi/4`$. For the circle average $`I(R, s) = \frac{1}{2}[(s^2 + 2R^2)/(s\sqrt{s^2 + 4R^2}) - 1]`$, $`\Phi(x) = 2[1 - (1 + x^2)^{-1/2}]`$ strictly increases from $`0`$ to $`2`$ with unique critical ratio $`\Phi(x) = 1`$ at $`x = d/a = \sqrt{3}`$.*
2. *(Two-center quadratic scaling and factor-of-2 overlap limit.) Writing $`\rho = 1 + N_{1,3}`$, under uniform integrability and tail decay—explicitly proved for the orientation-preserving radially stretched Hopf witness $`y = (1 + \lvert x\rvert^2)x`$, where $`H = 2`$ for $`d > 0`$, $`H = 1`$ at $`d = 0`$, $`\rho = O(r^{-6})`$, and the coalescing meridional pole ring contributes at most $`O((\epsilon + d)^2)`$ after dividing by $`d^2`$—we obtain*

```math
\lim_{d\downarrow 0}\frac{I_{\mathrm{rel}}(d)}{d^2} = C_0 = \frac{1}{16}\int_{\mathbb{R}^3} 2F_\alpha'(D_*)\,A[N_*]\,(\partial_3\log\rho)^2\,dx > 0,
```

   *giving exponent $`p = 1`$; spatial parity of $`\partial_3\rho`$ enters squared and does not cancel $`C_0`$. For normalized affinity overlap $`S(d) = (f, f(\cdot + d e_3))/M`$ ($`f = \sqrt{\rho} \in H^1`$, $`M = \lVert f\rVert^2`$), $`S'(d) = -2\gamma d + o(d)`$ with $`\gamma = \lVert\partial_3 f\rVert^2/(2M)`$, whence $`U^2(d) = c^2 \frac{[S'(d)]^2}{1 - S(d)^2} \to 2c^2\gamma = -c^2 S''(0)`$ (twice $`c^2\gamma`$; dropping the square root in the numerator violates $`S(0) = 1`$ in general).*
3. *(Strict eigenvalue monotonicity vs non-monotone channel fraction.) On any interval where the coupled two-channel Sturm–Liouville ground state $`\lambda_0(\beta)`$ is simple and isolated with smooth $`U \ge 0`$ ($`U \not\equiv 0`$), $`\lambda_0'(\beta) = \int U(\lvert u\rvert^2 + \lvert w\rvert^2) > 0`$ strictly. By contrast, the second-channel fraction $`P_2(\beta)`$ is **not** guaranteed monotone for either algebraic $`-K/r^3`$ or exponentially screened tails: separating three Dirichlet wells with $`U = 3, 1, 0`$, $`V_T < 0`$ on the middle well only, and adding a smooth barrier $`L h \to \infty`$ outside the wells forces $`P_2(\beta)`$ to rise and then fall across $`\beta = 0, 7, 20`$ while preserving an everywhere-negative smooth tail of either decay type.*

**Theorem 5.2 (Elliptic Virial Identity, Amplitude-Cap Ceiling $`4/3`$, Near-Threshold Cubic Branch, and Low-Frequency $`\omega^{-3}`$ Minimax Barrier).**
*Consider the azimuthal-averaged $`m`$-winding meridional functional $`I = \int [F_\alpha(D) - F_\alpha(b)]\,2\pi\rho\,d\rho\,dz`$ with background vacuum constant $`b = 1 - a^2`$ ($`0 < a < 1`$, distinct from the quiet uniform vacuum $`b = 1`$ of Section 1), $`C = b + a^2\sin^2(\Theta\cos\chi)`$, $`S = \Theta^2\sin^2\chi`$, $`B = \cos^2\chi\lvert\nabla\Theta\rvert^2 + m^2 S/\rho^2`$, and $`D = C(1 + B) - \omega^2 S > 0`$:*
1. *(Exact virial/amplitude identities and amplitude-cap ceiling $`4/3`$.) On every nontrivial regular localized critical point with finite stress integral and $`D > 0`$, spatial dilation and amplitude variation yield*

```math
3I = 2G, \qquad 2G + T = \omega Q, \qquad R := 1 + \frac{2G}{3\omega Q} = \frac{4}{3} - \frac{T}{3\omega Q} > 1,
```

   *where $`G = \int F_\alpha'(D) C B`$, $`Q = 2\omega\int F_\alpha'(D) S`$, and $`T = \int F_\alpha'(D)\Theta C_\Theta(1 + B)`$. On the entire amplitude cap $`\lVert\Theta\rVert_\infty \le \pi/2`$, $`\Theta C_\Theta \ge 0`$ unconditionally forces $`1 < R \le 4/3`$ (for general amplitude, $`R < 2 \iff T > -2\omega Q`$).*
2. *(Near-threshold cubic branch and low-frequency unbounded amplitude.) As $`\delta = a^2 - \omega^2 \downarrow 0`$, any branch converging strongly to a nontrivial localized cubic solution ($`-\Delta_{\mathrm{ax}} U + m^2 U/y_\rho^2 + U - U^3 = 0`$) obeys $`R = 1 + \delta/\omega^2 + o(\delta) \to 1`$ and $`Q \sim \mathrm{const}\cdot\omega/\sqrt{\delta}`$ (incompatible with $`Q' < 0`$ near threshold). Conversely, as $`\omega \downarrow 0`$, no nontrivial critical family can remain uniformly bounded ($`\lVert\Theta\rVert_\infty \le K`$): concavity yields $`3I - 2G \ge G + 3\int[F_\alpha(D_0) - F_\alpha(b)] > 0`$ for small $`\omega`$ (including $`\alpha = 0`$), contradicting $`3I = 2G`$.*
3. *(Two-sided $`\omega^{-3}`$ minimax barrier and conditional $`4/3`$ limit.) Fix $`m \ge 1`$, $`\alpha \ge 0`$, and $`0 < a < 1/\sqrt{3}`$ (lower bound valid for all $`0 < a < 1`$; under $`b = 1 - a^2`$, $`a < 1/\sqrt{3}`$ guarantees that the upper-bound plateau interval $`U^2 \in (2a^2, b)`$ is nonempty). Let $`\mathcal{C}(\omega)`$ be the minimax infimum of $`\max I`$ over $`H^1`$-continuous admissible ($`D > 0`$) paths from $`0`$ to $`\{I < 0\}`$. Then for all sufficiently small $`\omega > 0`$,*

```math
c\,\omega^{-3} \le \mathcal{C}(\omega) \le C\,\omega^{-3},
```

   *proved via a 3D BV Sobolev lower bound on $`\phi = \min(1, \max(0, 2\omega\lvert\Theta\rvert/k - 1))`$ and a smooth toroidal plateau upper path $`\Theta = t U\zeta(\omega x)/\omega`$ with $`U^2 \in (2a^2, b)`$. Along any differentiable critical branch realizing $`\mathcal{C}(\omega)`$ down to $`\omega = 0`$ ($`I' = -Q`$),*

```math
\int_\omega^{\omega_0}\frac{d\nu}{\nu\,[R(\nu) - 1]} = \log\frac{I(\omega)}{I(\omega_0)} = 3\log\frac{\omega_0}{\omega} + O(1),
```

   *which excludes $`R \to 1`$ and forces $`\lim_{\omega\downarrow 0} R(\omega) = 4/3`$ whenever the limit exists.*

**Theorem 5.3 (2D Relative Heat-Kernel Sign Curve, Spectral-Edge $`\epsilon\log\epsilon`$ Law, and Real vs Tensor Correlator Extrema).**
1. *(Duhamel expansion, exact weak threshold, and finite-$`g`$ polynomial-root curve.) For smooth rapidly decaying radial $`v = (f')^2`$ on $`\mathbb{R}^2`$, $`V = -g v`$ ($`g = A^2 > 0`$), and $`M = m^2 > \lvert\lambda_0(g)\rvert`$, the 2D heat coefficients are $`A_1 = -\int V`$, $`A_2 = \frac{1}{2}\int V^2 > 0`$, and $`A_3 = -\frac{1}{6}\int V^3 - \frac{1}{12}\int\lvert\nabla V\rvert^2`$; for the Gaussian $`v = r^2 e^{-r^2}`$, $`A_1 = \pi g`$, $`A_2 = \pi g^2/8`$, and $`A_3 = \pi(g^3/81 - g^2/24)`$ (indefinite sign). For the subtracted finite proper-time integral $`J_{\mathrm{fin}}(g, M)`$ (cutoff at $`s = 1`$),*

```math
\frac{J_{\mathrm{fin}}(g, M)}{g^2} = B(M) + \sum_{n=3}^\infty b_n(M)\,g^{n-2}, \qquad b_n(M) \in (0, \infty),
```

   *with $`e^M B(M)`$ strictly decreasing for every nonconstant $`f`$. For the Gaussian, $`B(0^+) = (5/2 - \log 2)/32 > 0`$, giving a unique weak sign-change mass $`M_* \approx 0.9982048704`$: $`J_{\mathrm{fin}} > 0`$ for all admissible $`g > 0`$ when $`B(M) \ge 0`$, while for $`B(M) < 0`$ the exact zero curve in $`g < g_{\mathrm{edge}}(M)`$ is the decreasing limit $`g_*(M) = \lim_{N\to\infty} t_N`$ of unique positive roots of $`B + \sum_{n=3}^N b_n t^{n-2} = 0`$.*
2. *(Finite spectral-edge value and exact $`\epsilon\log\epsilon`$ singularity.) At the simple isolated negative ground state $`M_0 = \lvert\lambda_0(g)\rvert > 0`$, $`J_{\mathrm{fin}}`$ remains finite and obeys*

```math
J_{\mathrm{fin}}(M_0 + \epsilon) = J_{\mathrm{edge}} + \epsilon\log\epsilon + O(\epsilon) \qquad (\epsilon \downarrow 0),
```

   *with unit logarithmic coefficient (from $`\int_1^\infty (e^{-\epsilon s} - 1)s^{-2}\,ds`$), and $`J_{\mathrm{fin}} \sim A_3/(4\pi M)`$ as $`M \to \infty`$ whenever $`A_3 \neq 0`$.*
3. *(Real factorizable vs optimized tensor correlator ceilings.) For $`v_0 = (0, 1, -1, 0)/\sqrt{2}`$, $`\langle\sigma_i\otimes\sigma_j\rangle = -\delta_{ij}`$ ($`E = -u\cdot w`$, marginals $`1/2`$). Over the full class of real factorizable responses ($`\lvert f_i\rvert, \lvert g_j\rvert \le 1`$), $`\lvert g_1 - g_2\rvert + \lvert g_1 + g_2\rvert = 2\max(\lvert g_1\rvert, \lvert g_2\rvert) \le 2`$ (attained by constants $`1`$; $`0`$ on the fixed zero response; violated to $`2\sqrt{2}`$ if complex scalar phases $`g_1 = 1, g_2 = i`$ are admitted). For $`A_i = M(u_i)`$, $`C_i = M(w_i)`$, $`B^2 = 4I + [A_1, A_2]\otimes[C_1, C_2]`$ yields $`\lVert B\rVert = 2\sqrt{1 + \lvert u_1\times u_2\rvert\,\lvert w_1\times w_2\rvert} \le 2\sqrt{2}`$ ($`\lVert B\rVert^2 \le 8`$, attained at orthogonal pairs; coinciding directions give $`\lVert B\rVert = 2`$ and product states factorize).*

### Tier II — Primary-Verified Data Tables (Package 165)

#### Table 7. Package 165: Cauchy–Binet, 4D Lattice, Circle, Two-Center Stretched Hopf, and Non-Monotone Two-Channel Fraction

| Sector / Benchmark | Parameters | Metric A | Metric B | Limit / Control / Error |
|---|---|---|---|---|
| Cauchy–Binet & circle quad | `64`, `512` vectors; `512`, `1024` circle nodes | `512` vec max err: `8.88178e-16` | circle `1024` max err: `6.66134e-16` | Hopf fluxes: `6.283185307`, `12.566370614` |
| 4D lattice Green (`L = 8, 12, 16, 24`) | $`8(G_0 - G_1) = 1 - L^{-4}`$ | $`G_0`$: `0.15277771`, `0.15468997` (`8`, `24`) | $`\frac{\pi}{2}I_\square`$: `0.78520642` $`\to`$ `0.78539580` | max id err: `4.74244e-16`, Poisson: `5.55112e-16` |
| Two-center Hopf (`order = 48`) | $`d = 0.5, 0.25, 0.125, 0.0625`$ | $`I_{\mathrm{rel}}/d^2`$: `7.1172318`, `8.5125027`, `8.9894533`, `9.1201298` | $`U^2/c^2`$: `0.61791972`, `0.69216783`, `0.71232526`, `0.71747399` | continuum limits: $`C_0 = 9.1648168`$, $`2\gamma = 0.71920021`$ |
| Two-channel SL ($`\mu = 0`$, $`2\sqrt{2}`$) | fine $`h = 0.03`$, $`\beta = -10, 5, 30`$ | $`\lambda_0`$: `-64.832000`, `-24.430495`, `-9.9816077` | $`P_2`$: `0.0006256727`, `0.32652879`, `4.8905917e-5` | $`d\lambda_0/d\beta`$: `2.9931033`, `1.0035121`, `0.0044448212` |
| Two-channel SL ($`\mu = 1`$, $`2\sqrt{2}`$) | fine $`h = 0.03`$, $`\beta = -10, 5, 30`$ | $`\lambda_0`$: `-64.831002`, `-24.429150`, `-9.9816048` | $`P_2`$: `1.5253548e-5`, `0.32652628`, `2.2035204e-9` | $`d\lambda_0/d\beta`$: `2.9931030`, `1.0035118`, `0.0044448198` |

#### Table 8. Package 165: Elliptic Virial Branch, Local Crest, 2D Relative Heat-Kernel Sign Curve, and Tensor Bounds

| Sector / Benchmark | Parameters | Primary Value A | Primary Value B | Control / Rejection / Precision |
|---|---|---|---|---|
| Elliptic branch ($`a = 0.15, \alpha = 0.0031`$) | $`40\times 40`$, $`\omega/a = 0.99, 0.95, 0.85`$ | $`R`$: `1.0171925`, `1.0780967`, `1.1888715` | $`D_{\mathrm{P1}}`$: `0.96937511`, `0.94396008`, `0.90609575` | $`dQ/d\omega`$: `9294314.9`, `500890.95`, `-318195.63` |
| Rejected converged root (`D <= 0`) | $`40\times 40`$, $`a = 0.5, \alpha = 0.5, \omega/a = 0.85`$ | $`R = 1.1895731`$, raw res `7.69128e-14` | $`D_{\mathrm{P1}} = -0.0475964`$ (rejected) | `91` accepted of `92` converged (`106` total attempts) |
| Local crest convergence | $`a = 0.15, \alpha = 0.0031`$; $`N = 24, 40, 48, 60`$ | $`\omega/a`$: `0.5648724`, `0.5616027`, `0.5615809`, `0.5604804` | $`R`$: `1.3084165`, `1.3061139`, `1.3061151`, `1.3054031` | $`60\times 60`$ $`D_{\mathrm{P1}} = 0.8966523`$; low-edge virial: `-0.4976`, `-0.5044` |
| 2D heat coefficients & weak $`B(M)`$ | $`A = 0.5, 1, 2`$; weak zero $`M_*`$ | $`A_3`$: `-0.007575214`, `-0.092114599`, `0.38785094` | $`M_* = 0.9982048704`$ | $`B(0.6) = 0.004280759`$, $`B(1.5) = -0.001910400`$ |
| 2D finite-$`g`$ zeros (`roots` of $`J_{\mathrm{fin}}`$) & edge $`\gamma_{\log}`$ | $`h = 0.05`$, $`g = 0.5, 1, 2, 4`$ | zero $`M_{\mathrm{root}}`$ ($`t_0 = 0.04`$): `1.1874775`, `1.4193249`, `2.1205211` | zero $`M_{\mathrm{root}}`$ ($`t_0 = 0.08`$): `1.1878636`, `1.4203107`, `2.1246030` | edge ($`g=2, 4`$): $`J = 0.2864099, 0.6862807`$; $`\gamma_{\log} = 0.9999666, 0.9999911`$ |
| Factorizable vs tensor correlators | singlet $`v_0`$, $`B^2 = 4I + [A_1,A_2]\otimes[C_1,C_2]`$ | `fact = 2`, `attained = 2.8284271` | `norm_square = 8` | corr err `2.22045e-16`, marg `1.11022e-16`, sq `8.88178e-16` |

*Note on Table 8 row 5:* The entries `1.1874775`, `1.4193249`, `2.1205211` ($`t_0 = 0.04`$) and `1.1878636`, `1.4203107`, `2.1246030` ($`t_0 = 0.08`$) are the finite-$`g`$ sign-change zeros (`roots`) of $`J_{\mathrm{fin}}(m^2)`$ from `archive_165/heat_curve.json`, distinct from the spectral edge $`M_0 = \lvert\lambda_0(g)\rvert`$ appearing in Theorem 5.3(2).

---

## 6. Tier III — Honest Exclusions, Negative Controls, and `OPEN` Ledger

Every negative test, refuted claim, computational boundary, and unclosed continuum problem from Packages **162–165** is preserved explicitly in Table 9 with verified primary-archive paths.

#### Table 9. Consolidated Exclusions and `OPEN` Boundaries (Packages 162–165)

| Pkg | Item / Boundary | Status | Exact Scope & Exclusion Summary | Primary Archive Path |
|---|---|---|---|---|
| 162 | Global $`h`$-maximization & $`\epsilon_0`$-free scalar volume | `EXCLUDED` | Global max over Lorentzian $`h`$ is $`+\infty`$ at fixed $`y = 1`$; without reference volume form $`\epsilon_0`$, $`V(\sqrt{-\det\Sigma})`$ is not diffeomorphism-invariant; $`\xi = r^3/3`$ fails for $`a_* u \neq 0`$; dimensional $`a_*`$ fails homothety. | `archive_162/REJECTED.md` |
| 162 | Global $`q_2(\mu_\infty) > 0`$ for all $`\eta > 1`$ & infinite-domain error | `OPEN` | Exact signed volume integral is proved and positive at $`\eta = 1.50, 1.75`$ (two methods), but strict positivity on the full continuum half-line $`\eta > 1`$ and rigorous infinite-domain a posteriori error bounds remain open. | `archive_162/OPEN.md` |
| 162 | Universal mass-quadrupole dominance & $`\mu_{\mathrm{exp,sq}}`$ | `EXCLUDED` | Uncontracted projectors at $`k^2 = 0`$ are undefined; $`2/5`$ on $`\omega^4 Q^*Q`$ is refuted (exact factor $`1/10`$); double-curl compact source gives $`Q = 0`$ with $`O(\omega^4)`$ TT flux; literal $`1 - e^{-s^2}`$ breaks six-law ordering; global uniqueness of exterior chart for arbitrary inner boundary remains open. | `archive_162/REJECTED.md`, `archive_162/OPEN.md` |
| 163 | Continuum $`q_2(\mu_\infty) > 0`$ on intermediate $`\eta`$ & $`\eta = 1`$ | `OPEN` | Strict $`C_\infty > 0`$ proves $`q_2 > 0`$ for large $`\eta`$ (without effective threshold) and finite right-hand limit at $`\eta \downarrow 1`$, while strict sign at $`\eta = 1`$ and on the intermediate continuum interval remains open; continuous monotonicity/root uniqueness of $`q_2(n)`$ and rigorous continuum intervals for $`C_\infty`$ remain open. | `archive_163/OPEN.md` |
| 163 | Naive $`\eta^{-5/2}`$ scaling, literal $`L_2`$ norm, & $`P^{(0,ws)}S = 0`$ | `EXCLUDED` | Dipole stress cancellation refutes $`\eta^{-5/2}`$; uniform error is non-monotone on $`[1, 3/2]`$ (unique minimax $`n_* \approx 1.07348`$); $`P^{(0,ws)}S \neq 0`$ for $`S = \theta`$; literal $`L_2`$ derivative Hessian is half the proposed normalization; $`\mathbf{k} = 0`$ has 6 zero Jordan blocks and 1 negative kinetic direction. | `archive_163/REJECTED.md` |
| 163 | Global monotonicity of $`Y(\mu)`$ & interval-certified ODE roots | `OPEN` | Bilateral roots match across two solver levels to $`< 1.3\times 10^{-11}`$, but global strict monotonicity of $`Y(\mu)`$ for all $`\mu > 0`$ and machine-certified interval bounds on all 10 digits remain open. | `archive_163/OPEN.md` |
| 164 | Simultaneous $`(+R/6, +f^2/12)`$ & global $`\frac{1}{2}\mathrm{Tr}\log O`$ | `EXCLUDED` / `OPEN` | Simultaneous $`(+1/6, +1/12)`$ within the same proper-time/trace convention is excluded ($`J^2 = -I`$); global spectrum, zero/negative modes, boundary terms, and renormalized $`\frac{1}{2}\mathrm{Tr}\log O`$ (and any universal sign of finite $`R`$-constant) remain open; full nonlinear $`F_\alpha`$ Hessian includes $`h^{(1)2}`$ terms beyond $`O`$. | `archive_164/REJECTED.md`, `archive_164/OPEN.md` |
| 164 | Boundary-agnostic zero momenta, $`k=0`$ substitution, & rank-1 Loewner | `EXCLUDED` / `OPEN` | Literal zero of all four primary momenta fails for arbitrary boundary representative ($`L_{\mathrm{FP}} - L_g = \dot B/2`$; literal zero holds for the sufficient representative $`L_0 = L_g + \dot B`$, non-unique up to e.g. $`\frac{d}{dt}(\lambda T^2)`$); plugging $`k = 0`$ into $`k`$-divided constraints is invalid; $`a(t) > 0`$ is externally prescribed; rank-1 $`G_{12}`$ shrinks area without strict Loewner shrinkage in all directions; integral-only representative choice for $`L_0`$ and exact probabilistic coverage beyond noise covariance remain open; CPU FP64 only (V100 SSH unavailable). | `archive_164/REJECTED.md`, `archive_164/OPEN.md` |
| 165 | General $`N_1`$ two-center limit & non-monotone $`P_2(\beta)`$ | `EXCLUDED` / `OPEN` | Removing $`\sqrt{\cdot}`$ from overlap numerator violates $`S(0) = 1`$ and $`c^2\gamma`$ understates $`U^2/c^2 \to 2\gamma`$ by a factor of $`2`$; spatial parity does not cancel $`I_{\mathrm{rel}}/d^2`$; $`\lambda_0' > 0`$ does not imply monotone $`P_2(\beta)`$; $`p = 1`$ for arbitrary smooth $`N_1`$ without integrability/coalescence bounds remains open. | `archive_165/REJECTED.md`, `archive_165/OPEN.md` |
| 165 | Global elliptic $`\sup R < 2`$, attainment of $`\mathcal{C}(\omega)`$, & $`a = 0.5`$ crest | `OPEN` | Attainment of $`\mathcal{C}(\omega)`$, uniqueness, global Morse index, global $`\sup R < 2`$, and global maximum coordinates remain open; $`R \to 4/3`$ is conditional on a differentiable branch realizing $`\mathcal{C}(\omega)`$ with existing limit; low-frequency continuation has $`\sim 0.5`$ virial error; consistent $`D > 0`$ crest at $`a = 0.5`$ not achieved; odd index is sensitive to translational mode. | `archive_165/OPEN.md` |
| 165 | Small-residual $`D \le 0`$ root & universal $`Q' < 0`$ | `EXCLUDED` | Converged $`40\times 40`$ root at $`(a=0.5, \alpha=0.5, \omega/a=0.85)`$ has residual $`7.69\times 10^{-14}`$ yet $`D_{\mathrm{P1}} = -0.0475964`$ (excluded); boundedness of $`\sin^2`$ alone does not prove $`R \to 1`$; universal $`Q' < 0`$ is refuted near $`\omega \uparrow a`$. | `archive_165/REJECTED.md` |
| 165 | Universal $`J_{\mathrm{fin}}`$ sign, polynomial-root convergence rate, & fixed-input $`2\sqrt{2}`$ | `EXCLUDED` / `OPEN` | Universal sign of $`J_{\mathrm{fin}}`$ is refuted by $`B(M)`$ sign change; zero spectral edge does not cause logarithmic divergence of $`J_{\mathrm{fin}}`$ itself; uniform convergence rate of polynomial roots $`t_N \to g_*(M)`$ and weak-binding edge error remain open; bound $`2`$ fails for complex scalar phases and $`2\sqrt{2}`$ requires optimized non-factorizable inputs; CPU FP64 only (V100 SSH unavailable). | `archive_165/REJECTED.md`, `archive_165/OPEN.md` |

---
