# Study XCIII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Backgrounds, Symbol Conventions, and Verification Architecture

All continuum theorems and numerical controls in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ ($`\eta = \mathrm{diag}(-1, 1, 1, 1)`$, $`c = 1`$) at its pure root branch $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N, \qquad D = -\det(g) = \det\bigl(I + B B^{\mathsf{T}} - U U^{\mathsf{T}}\bigr) > 0,
```

where $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ is a smooth unit-vector field ($`\lvert N\rvert = 1`$), $`U = N_t`$, $`B = (N_1, N_2, N_3)`$ is the $`2 \times 3`$ matrix of spatial derivatives in an orthonormal tangent frame of $`S^2`$, $`C = I + B B^{\mathsf{T}}`$, $`d_{\mathrm{det}} = \sqrt{D}`$, $`\Lambda = d_{\mathrm{det}}(C - U U^{\mathsf{T}})^{-1}`$ ($`\det\Lambda = 1`$), canonical momentum $`\Pi = \Lambda U`$, energy density $`h = \det C / d_{\mathrm{det}} = \sqrt{\det C + \Pi^{\mathsf{T}} C \Pi}`$, momentum density $`S = -B^{\mathsf{T}}\Pi`$, and spatial stress tensor $`T = B^{\mathsf{T}}\Lambda B + (s_0 - d_{\mathrm{det}})I`$ (with $`s_0 = s`$ on the uniform rotor and $`s_0 = 1`$ on the quiet vacuum; $`G = B^{\mathsf{T}}\Lambda B`$). The $`SO(3)`$ Noether current is $`\mathbf{q} = N \times \Pi`$, $`\mathbf{j}_i = -N \times \Lambda B_i`$, with axial components $`q_{\mathrm{ax}} = (N \times \Pi)_3 = K^{\mathsf{T}}\Pi`$ ($`K = e_3 \times N`$) and $`j_i = -B_i^{\mathsf{T}}\Lambda K`$. In Section 4 (Package 352), the same flat-space action is written covariantly inside the future light cone $`\tau = \sqrt{t^2 - x^2 - y^2 - z^2} > 0`$ with metric $`ds^2 = -d\tau^2 + \tau^2 d\ell^2`$ ($`D = \det(g_{\mathrm{cone}} + dN^{\mathsf{T}} dN)/\det g_{\mathrm{cone}} > 0`$) and local orthonormal frame derivatives $`U = N_\tau`$, $`B = \nabla_H N/\tau`$.

Two exact homogeneous backgrounds are studied across Sections 2–5:
- **Uniform equatorial rotating background (Sections 2–3; Packages 350–351):** $`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`h_0 = 1/s`$, $`q_b = a/s`$, $`N_b(t) = R_3(at) e_1`$, co-rotating relative velocity $`Y_{\mathrm{rel}} = U - a K = N_t - a(e_3 \times N)`$, with excess charge/current $`(\rho, j) = (K\cdot\Pi - a/s, -B^{\mathsf{T}}\Lambda K)`$, excess energy/momentum $`(e, S) = (h - 1/s, -B^{\mathsf{T}}\Pi)`$, and nonnegative excess work current $`(w, F) = (e - a\rho, S - aj) = (h - s - a K\cdot\Pi, -B^{\mathsf{T}}\Lambda Y_{\mathrm{rel}})`$ obeying $`\lvert F\rvert \le w`$ and $`\mathrm{tr}\,G \le 2w`$.
- **Quiet flat vacuum background (Sections 4–5; Packages 352–353):** $`a = 0`$, $`s = 1`$, $`N_\infty = e_3`$, $`e = h - 1 \ge 0`$, $`S = -B^{\mathsf{T}}\Pi`$, $`T = B^{\mathsf{T}}\Lambda B + (1 - d_{\mathrm{det}})I`$, mean pressure $`P = \mathrm{tr}\,T/3`$, and vector Noether current $`(q, j)`$.

To prevent symbol collisions across Sections 1–6, section-local notations are explicitly disambiguated:
- **Global:** $`D`$ denotes the spacetime determinant ($`d_{\mathrm{det}} = \sqrt{D}`$), $`U`$, $`B`$, $`C = I + B B^{\mathsf{T}}`$, $`\Lambda`$, $`\Pi`$, $`h`$, $`K = e_3 \times N`$, $`Z = N_3`$, rotor constants $`(a, s, q_b)`$, and excess work $`(w, F)`$.
- **Section 2 (Package 350):** co-rotating map $`m = R_3(-at) N`$, relative velocity $`Y_{\mathrm{rel}} = U - a K`$, area vector $`b_i = \frac{1}{2}\epsilon_{ijk} m\cdot(m_j \times m_k)`$, mixed area form $`E_i = m\cdot(m_t \times m_i)`$, divergence-free test mask $`X(y) = \mathrm{curl}_y A(y)`$ ($`y = (x - c)/R`$, $`K_X = \sup\lvert X\rvert`$), local readout $`L = \int S\cdot X\,dx`$, signed fibre integral $`F(p) = R\int_{m = p} A(y)\cdot dx`$, flat cap coordinates $`(u, v) = (m_1, m_2)`$ on square $`B_{\mathrm{sq}} = (-r, r)^2`$ and inscribed disk $`D_{\mathrm{disk}}`$ ($`0 < r < 1/\sqrt{2}`$, $`z_0 = \sqrt{1 - 2r^2}`$, flat probability $`\mu`$), paired colour observable $`H(p_+, p_-) = -2\pi q_b[F_+(p_+) - F_-(p_-)]`$, variation bound $`\Delta_X`$, temporal area-flux integral $`\mathcal{D}_X(T)`$, normal level velocity $`v_{\mathrm{lev}}`$, polar remainder $`T_X = \int Z^2\lvert X\cdot\nabla\phi\rvert\,dx`$, multi-loop parameters $`(k, \xi, \tau, \varepsilon)`$, rescaled planar-loop coordinates $`(X_R, Y_R) = (x/R, y/R)`$, and single-loop twist/gradient parameters $`(\delta, \ell, p)`$.
- **Section 3 (Package 351):** acoustic operator $`\mathcal{B} = \partial_t^2 - s^2\Delta`$, acoustic stress $`\Sigma = T - s^2 e I = G - b_{\mathrm{ac}} I`$ ($`b_{\mathrm{ac}} = d_{\mathrm{det}} + s^2 h - 2s`$), spherical-mean propagator $`(H_\tau, C_\tau)`$, forward/backward acoustic forecasts $`A_\sigma`$ ($`\sigma \in \{-1, +1\}`$) and subtracted readouts $`\mathcal{Q}_\sigma`$, neutral height perturbation $`z = \varepsilon Z + O(\varepsilon^3)`$, wide-packet scale $`L`$, wave vector $`k`$, frequency $`\omega = \sqrt{a^2 + s^2\lvert k\rvert^2}`$, group velocity $`v = s^2 k/\omega`$, $`\gamma_v = 1 - \lvert v\rvert^2/s^2`$, $`C_v = \lvert v\rvert^2/s^4`$, scaled work density $`W_v`$ supported in $`B_{r_0}`$, ellipsoidal mask $`D_{\mathrm{ell}} = \mathrm{diag}(B, B, \sqrt{\gamma_v}\,B\lambda)`$, ellipsoidal shape factor $`N_{\mathrm{ell}}(\lambda)`$ (distinct from the field map $`N`$), filtered densities $`b_{(\sigma)}`$ ($`\sigma \in \{-1, +1\}`$), generic test density $`b`$ with nonnegative parts $`b_\pm = \max(\pm b, 0)`$, tracking envelopes $`l \le \chi \le u`$, collar $`D_{\mathrm{col}}`$ of volume $`V_{\mathrm{col}}`$, and deterministic second-order energy residual $`(\delta(t), B(t))`$.
- **Section 4 (Package 352):** future-cone proper time $`\tau = \sqrt{t^2 - \lvert x\rvert^2} > 0`$, null coordinate $`u = t - z`$, horospherical hyperbolic coordinates $`(r, b)`$ ($`b = (x, y)/u`$, $`d\ell^2 = dr^2 + e^{-2r} db^2`$, $`dV_H = e^{-2r} dr\,d^2 b`$), log-time $`\eta = \log(\tau/\tau_0)`$, initial onset $`\delta = \tau - \tau_0`$, comoving charge $`M = \tau^3 q`$, initial momentum modulus $`p`$ and angle $`\beta`$ ($`d_0 = (1 + p^2)^{-1/2}`$, $`V = p d_0`$, $`g = d_0 V^2`$), equivariant slope $`k`$, null-deficit scalar $`L = e - S`$, monotone amplitude $`Y = \tau^3\sqrt{L(2 + L)}`$, rotated limit $`m = R_3(k\eta) n \to m_\infty`$ ($`A = \lvert e_3 \times m_\infty\rvert^2`$), observer rapidity $`\chi`$ and future unit laboratory time vector $`(\cosh\chi, \vec b)`$ in the observer frame (with spatial part $`\vec b`$ distinct from horospherical $`b`$), lab energy $`E_{\mathrm{lab}}`$ on rapidity window $`D_{\mathrm{win}}`$ ($`\chi \le \chi_*`$, volume $`V_D`$), and cylindrical hyperbolic coordinates $`(R_{\mathrm{cyl}}, \varphi, \zeta)`$ with azimuthal winding $`m \in \mathbb{Z}\setminus\{0\}`$ and cut flux $`\mathcal{I}`$.
- **Section 5 (Package 353):** finite measurement volume $`\mathcal{V}`$, scalar canonical log-dilation parameter $`\varsigma \in \mathbb{R}`$ ($`F = e^\varsigma I`$), spatial invariants $`b = \mathrm{tr}(B B^{\mathsf{T}})`$, $`c = \det(B B^{\mathsf{T}})`$, $`f = \lvert S\rvert^2`$, $`M_{\mathrm{sc}} = 3 + 2b + c - f`$, dilated energy $`\mathcal{E}(\varsigma)`$, canonical dilation curvature $`K = \mathcal{E}''(0)`$, integrated pressure $`\mathcal{P}(t) = \int P(t)`$, second energy moment $`I(t) = \int\lvert x\rvert^2 e`$, static great-circle profile $`F_{\mathrm{st}}`$ ($`g = \nabla F_{\mathrm{st}}`$, $`R_g = \sqrt{1 + \lvert g\rvert^2}`$, $`J_0 = \mathrm{div}(g/R_g)`$, ratio $`\lambda = K_s/A_s`$, scale $`b_{\mathrm{st}}`$), kinetic plateaus $`d_i = (i + 1)/8`$ with widths $`z_i^\pm`$ in $`z = r^3`$, zone repeat counts $`(M, m)`$, longitudinal susceptibility $`H`$, and $`L_2 = \int e^2/h`$ with $`u_{\mathrm{sc}} = 3h^2 - M_{\mathrm{sc}}`$.

Three epistemic tiers are strictly separated throughout this monograph:
> [Line omitted in this extract.]
- **Tier II (Primary-Archive & Pure-Stdlib Verified Numerical Certificates, Tables 1–14):** Every numeric token in every row, numeric column, column header, and caption of Tables 1–14 (`74` numerical rows total) is sign-sensitively bound by `verify_paper_xciii.py` directly against all four bundled verbatim primary JSON certificates (`packet_350..353/raw/data.json` inside `PAPER_XCIII_PRIMARY_INPUTS.zip`) together with independent pure-stdlib recomputations across all four packages:
  - *Package 350:* pure-stdlib recomputation from scratch of all 10 `metric` states, all 4 `pole` rows (pseudo-inverse normal lift, exact periodic DFT spectral derivatives, central differences at $`h = 0.01, 0.005`$, and 120-point Gauss–Legendre analytic reference), all 6 `many` rows (160 loops), and the 120-point Gauss–Legendre radial moment $`M`$, alongside direct primary-JSON audit of the archived 3D `integrals` (`n = 40, 72`) volume quadratures against the 120-point radial reference.
  - *Package 351:* pure-stdlib recomputation from scratch of all 12 `metric` 4×4 states (including 3×3 Jacobi eigenvalues of $`\Sigma`$ and charge-work inequality), all 8 `acoustic` rows (including 16-point and 32-point Gauss–Legendre source integrals), all 3 `signs` rows, all 64 envelope corners and all 3 `bounds` rows (12-point Gauss–Legendre), and the 3 axisymmetric center `newton` rows at `n = 32`, alongside direct primary-JSON audit of all 18 archived 3D `newton` rows (`n = 32, 56`) against exact $`1 - N_{\mathrm{ell}}(\lambda)`$.
  - *Package 352:* pure-stdlib recomputation from scratch of all 8 full RK4 `runs` orbits ($`1/\Delta\eta \in \{128, 256\}`$, $`0 \le \eta \le 3`$), all 24 `early` RK4 jet orbits, all 3 `cut` 4×4 graph states, and all 3 `n = 40` 2D Gauss–Legendre `cut` quadratures (with 8-point time quadrature), plus full composite-Simpson balance, constraint, reversal, uniform-case, and finite-tail band audits across every sample of all 8 orbits, alongside direct primary-JSON audit of the archived 3D `compact` (`n = 48, 80`), 3D `split` (`n = 32, 56`), and `n = 72` `cut` rows.
  - *Package 353:* pure-stdlib recomputation from scratch of all 12 oblique `metric` 4×4 states (including 3-step Richardson symbol extrapolation at $`\varepsilon \in \{0.01, 0.005, 0.0025\}`$), all 7 exact rational `Fraction` divided-difference identities (`j = -3, ..., 3`), and the static-ball quadratures `As`, `Ks`, and `Stat` at both `n = 64` and `n = 112`, alongside direct primary-JSON audit of all archived multi-segment kinetic/static job rows, finite scale-price ratios, barycentric jet extrapolations, and weak-family $`L_2`$ bounds.
> [Line omitted in this extract.]
- **Tier III (Exclusions, Sealed Mid-Run Corrections, and `OPEN` Ledger, Section 6 & Table 15):** Every exclusion from `packet_350..353/REJECTED.md` (`22` items), all sealed mid-run diagnostics/corrections (Package 350 core-boundary quadrature repair and minor `POLE.md` wording note; Package 351 unaccepted optional `0.001` external-comparison threshold; Package 352 Simpson $`h/6 \to h/3`$ and vector-axis repair, missing `Y` reversal column, and bisection-split sign quadrature for `m_3 = 0`), and all `13` open items verbatim in scope from `packet_350..353/OPEN.md` are recorded transparently in Section 6 and Table 15.

---

<a id="p350"></a>
## 2. Colour-Fibre History Consensus, Polar Remainder Bounds, and Regular-Pole Sign Reversal (Package 350)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Single-Slice Colour-Fibre $`L^2`$ Consensus, Reconnection-Tolerant Temporal Total Variation, and Single-Branch Attribution):**
*Work in unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ on the smooth regular branch over the uniform equatorial rotor $`N_b(t) = R_3(at) e_1`$ ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`q_b = a/s`$) with compact initial deviation. Track colours in the co-rotating frame $`m = R_3(-at) N`$, with spatial area vector $`b_i = \frac{1}{2}\epsilon_{ijk} m\cdot(m_j \times m_k)`$ and mixed area form $`E_i = m\cdot(m_t \times m_i)`$. For a smooth compactly supported vector potential $`A(y)`$ ($`y = (x - c)/R`$), divergence-free mask $`X(y) = \mathrm{curl}_y A(y)`$, $`K_X = \sup\lvert X\rvert`$, and region $`\Omega \supset \mathrm{supp}\,A`$, define the local momentum readout and signed colour-fibre integral*

```math
L = \int S\cdot X\,dx, \qquad F(p) = R \int_{m = p} A(y)\cdot dx,
```

*where each fibre $`m = p`$ is oriented by $`b`$ and $`F(p)`$ sums over all branches of regular colour $`p`$ (giving $`\int F(p) f(p)\,d\sigma = R\int A(y)\cdot b\,f(m)\,dx`$ by coarea).*

> [Line omitted in this extract.]

```math
\int_{B_{\mathrm{sq}}} F_\pm\,\partial_u f\,du\,dv = \pm\int X\cdot f(m)\nabla v\,dx, \qquad \int_{B_{\mathrm{sq}}} F_\pm\,\partial_v f\,du\,dv = \mp\int X\cdot f(m)\nabla u\,dx.
```

   *Using the pointwise rotor bound $`w \ge a s\lvert Z\rvert\lvert d_x N\rvert`$ (Paper XCII, Package 349) on the two disjoint caps gives total variation masses $`V_\pm = \lvert D_u F_\pm\rvert(B_{\mathrm{sq}}) + \lvert D_v F_\pm\rvert(B_{\mathrm{sq}})`$ satisfying*

```math
V_+ + V_- \le \frac{\sqrt{2}\,K_X W_\Omega}{a s z_0}, \qquad \|F_\pm - \bar F_\pm\|_{L^2(\mu)} \le \frac{2 V_\pm}{\sqrt{\pi}\,r},
```

   *where the second inequality follows by estimating $`\int_{B_{\mathrm{sq}}} \lvert g\rvert^2 \le 4 V^2`$ for a zero-mean function $`g`$ on a square of side $`l`$ via horizontal/vertical line integration and minimizing over the disk mean. Consequently, for **any** joint probability law on $`(p_+, p_-)`$ whose two marginals equal $`\mu`$ (independence is not required; e.g. paired points over the same flat disk coordinate),*

```math
\|H - L\|_{L^2} \le K_X W_\Omega\left(C_r + \frac{4\sqrt{2\pi}\,q_b}{r a s z_0}\right) =: \Delta_X.
```

   *For any error threshold $`b_0 > 0`$, the fraction of colour pairs with $`\lvert H - L\rvert > b_0`$ is at most $`\Delta_X^2 / b_0^2`$. For vector readouts $`P, J`$ with tolerances $`b_P, b_J`$, the product $`P\cdot J`$ deviates by at most $`\lvert J\rvert b_P + (\lvert P\rvert + b_P) b_J`$, preserving the strict sign whenever this bound lies below $`\lvert P\cdot J\rvert`$. On the mirrored pair of Paper XCII (Package 349 `PAIR.md`, where $`\lvert P_L\rvert, \lvert J_L\rvert = O(R^2)`$, $`\lvert P_L\cdot J_L\rvert \ge c R^4`$, and $`W = O(R\log R)`$ up to $`c_* R^2/\log R`$ conditional on smooth existence), at fixed $`r`$ the excluded pair fraction on each slice is $`O((\log R / R)^2)`$ (controlling the time-averaged fraction of bad slices, not every time for a single fixed pair; letting $`r \downarrow 0`$ blows up the bound as $`1/r`$ and does not control the exact pole).*

2. *(Reconnection-tolerant temporal total variation and single-branch attribution.) Allowing a moving window center $`c(t)`$ at fixed scale $`R`$ and weight orientation, spacetime closedness of the pullback $`f(m)\,d\sigma`$ gives $`\partial_t[f(m) b] = \mathrm{curl}_x[f(m) E]`$, and hence*

```math
\frac{d}{dt}\int F(p, t) f(p)\,d\sigma = \int f(m) X(y)\cdot(E - \dot c \times b)\,dx.
```

   *Along a regularly continuing fibre branch $`\gamma(t)`$ with unit tangent $`\ell = b/\lvert b\rvert`$ and normal level velocity $`v_{\mathrm{lev}}`$ defined by $`m_t + d_x m\,v_{\mathrm{lev}} = 0`$, $`v_{\mathrm{lev}}\cdot b = 0`$ (note $`v_{\mathrm{lev}}`$ is a level-set speed, not an energy or causal speed), $`E = v_{\mathrm{lev}} \times b`$ and $`\dot F_\gamma = \int_{\gamma(t)} X\cdot[(v_{\mathrm{lev}} - \dot c) \times \ell]\,dl`$ (with zero boundary term on $`\mathrm{supp}\,A`$). Without assuming any bound on the number of reconnections or critical events, define $`\mathcal{D}_X(T) = \int_0^T\int\lvert X\cdot(E - \dot c \times b)\rvert\,dx\,dt`$. Weak-derivative measure mass and lower semicontinuity of total variation yield*

```math
\int \mathrm{Var}_{[0, T]} H\,d\mathbb{P} \le \frac{2 q_b}{r^2}\mathcal{D}_X(T), \qquad \lvert E\rvert \le \sqrt{Y_{\mathrm{rel}}^{\mathsf{T}}\Lambda Y_{\mathrm{rel}}\,\mathrm{tr}\,G} \le w, \qquad \lvert b\rvert \le \frac{w}{s},
```

   *where $`Y_{\mathrm{rel}} = U - a K = N_t - a(e_3 \times N)`$ is the co-rotating relative velocity, so $`\mathcal{D}_X(T) \le K_X\int_0^T(1 + \lvert\dot c\rvert/s) W_{\Omega(t)}\,dt`$ (with $`Y_{\mathrm{rel}}`$ replaceable by $`Y_{\mathrm{rel}} + B\dot c`$ for relative $`E`$). Combining slice control at $`t = 0`$ with temporal total variation controls **all** regular times simultaneously for a single initial colour-pair draw:*

```math
\mathbb{P}\left\{\sup_{t\text{ reg.}} \lvert H(t) - L(0)\rvert > b_0 + b_1\right\} \le \frac{\Delta_X(0)^2}{b_0^2} + \frac{2 q_b \mathcal{D}_X(T)}{r^2 b_1}.
```

   *On the Paper XCII Package 349 pair at fixed $`r`$ and $`c`$, the all-interval sign-loss probability is $`O((\log R / R)^2 + T\log R / R)`$, tending to $`0`$ on any $`T = o(R/\log R)`$ and remaining strictly below $`1`$ on a small constant multiple of $`R/\log R`$ (conditional on smooth existence). Attributing a readout to a **single** continuing branch $`\gamma(t)`$ (rather than a signed sum over multiple branches) is certified whenever (i) all visible preimages are regular without boundary loss on $`[0, T]`$, (ii) all other branches have total contribution below the margin in $`\lvert P\cdot J\rvert`$, and (iii) for a single positively signed branch, $`\sup_{t \in [0, T]}\bigl(-\int_0^t \dot F_\gamma\bigr) < F_\gamma(0)`$ (plus transverse control).*

**Theorem 2.2 (Exact Polar Remainder, Uniform Submersion Criterion, and Two Regular-Pole Sign-Reversal Counterexamples):**
*Under the setting of Theorem 2.1, write the horizontal part of $`m`$ as $`u + iv = \rho e^{i\phi}`$ ($`\rho^2 = 1 - Z^2`$) with locally integrable longitude differential $`\nabla\phi = (u\nabla v - v\nabla u)/\rho^2`$ on the complement of regular polar fibres.*

1. *(Exact polar remainder and uniform submersion criterion.) Whenever both poles $`\pm e_3`$ are regular on the support of the weights $`A,X`$ (empty preimages allowed), $`\int X\cdot\nabla\phi\,dx = 2\pi[F(e_3) - F(-e_3)]`$ in distributions, giving the exact identity*

```math
L - H_{\mathrm{pole}} = \int X\cdot(S + q_b\mathcal{A})\,dx + q_b\int Z^2 X\cdot\nabla\phi\,dx, \qquad \mathcal{A} = (1 - Z^2)\nabla\phi,
```

   *and hence*

```math
\lvert L - H_{\mathrm{pole}}\rvert \le \frac{K_X W_\Omega}{s} + q_b T_X, \qquad T_X = \int Z^2\lvert X\cdot\nabla\phi\rvert\,dx.
```

   *Outside $`\rho < \rho_0`$, the contribution to $`T_X`$ is bounded by $`K_X W_\Omega/(a s\rho_0)`$, so any large discrepancy at $`W = o(R^2)`$ requires concentration of $`T_X`$ inside every fixed polar neighborhood. Suppose that on $`0 \le \rho < \rho_0 < 1`$ within $`\mathrm{supp}\,X`$ plus a fixed spatial collar, the uniform quantitative submersion bounds*

```math
\sigma_{\min}\bigl(d_x(u, v)\bigr) \ge \kappa > 0, \qquad \lvert d_x m\rvert \le M, \qquad \lvert d_x^2 m\rvert \le M_2
```

   *hold (where $`\sigma_{\min}`$ is the smaller singular value of the $`2 \times 3`$ derivative matrix). Covering $`\{\rho < \rho_0/2\} \cap \mathrm{supp}\,X`$ by Vitali balls of fixed radius $`l`$ (disjoint half-balls carry strictly positive work density $`w \ge \sqrt{s^2 + a^2(1 - \rho_0^2)} - s > 0`$, bounding the ball count by $`C W/l^3`$) and integrating $`1/\rho`$ in local submersion coordinates proves $`T_X = O(W)`$ uniformly in $`t`$ and $`R`$ **without** time accumulation. On the Paper XCII Package 349 pair, uniform $`T_X = o(R^2)`$ across the six components implies exact polar-window sign agreement over the full horizon $`c_* R^2/\log R`$ (conditional on smooth existence; the initial loop satisfies these bounds at $`t = 0`$, but persistence of the submersion bounds in time is **not** deduced from the initial slice and remains `OPEN`). If the submersion hypotheses hold throughout the swept closed ball near the poles and no small-cap colour reaches its boundary at any time, the component count inside is conserved. The local bounds on the weighted region also imply $`\lvert F(p) - F(e_3)\rvert \le C W r`$ on the smaller cap.*

2. *(Two smooth $`H = 0`$ regular-pole sign-reversal counterexamples with zero critical events.)*
   - *(Multi-loop free-evolution counterexample at fixed large window reserve, `POLE.md`.)* Take the Paper XCII (Package 349 `PAIR.md`) upper loop with $`\lambda = 1/2`$ shifted to the origin, whose initial physical polar impulse and angular momentum are $`P_z^{\mathrm{pole}} = 4\pi^2 q_b R^2`$ and $`J_z^{\mathrm{pole}} = -\frac{3}{2}\pi^2 q_b R^3`$ (corresponding to the moment normalized by $`R`$, $`J_z^{\mathrm{pole}}/R = -\frac{3}{2}\pi^2 q_b R^2`$, used in `POLE.md` and `PAIR.md`). Inside a ball of radius $`9`$ (where the base map is equatorial to $`O(1/R)`$), set $`u = x^2/4 + y^2 - 1`$, $`g_k(u) = \cos(2\pi k u)`$, $`d_k(u) = -\sin(2\pi k u)`$ on $`0 \le u \le 1`$ (smoothly cut off to $`1, 0`$ within $`1/(8k)`$ with no extra zeros), ball cutoff $`\chi`$ ($`1`$ on $`r \le 4`$, $`0`$ on $`r \ge 5`$), and for $`0 \le \xi \le 1`$:

```math
f_1 = 1 + \chi(g_k - 1), \qquad f_2 = \chi\bigl(z - \beta(\xi) d_k x y\bigr), \qquad \beta(\xi) = \frac{1 - 2\xi}{4}.
```

Choosing first $`R`$, then integer $`k > R^3`$, then sufficiently small $`\tau > 0`$ with $`\varepsilon = \tau^{3/2}`$, prescribe on $`B_5`$ the initial data $`(m_1, m_2)(0) = -\varepsilon f(0)`$, $`(\partial_t m_1, \partial_t m_2)(0) = -(\varepsilon/\tau)\partial_\xi f(0)`$ (positive $`Z`$ root, smooth meridional transition to the base equator on $`5.5 \le r \le 9`$, $`H = 0`$, uniform margin $`D > 0`$). By local quasilinear hyperbolic well-posedness around the smooth polar limit ($`\tau \downarrow 0`$), the exact free solution on $`0 \le t \le \tau`$ obeys $`-\varepsilon^{-1}(m_1, m_2)(t) = f(t/\tau) + O_{R, k}(\sqrt{\tau})`$ in $`C_x^1(B_5)`$, continuously tracking all $`2k + 1`$ regular north-pole loops with zero critical events and empty south pole. In physical units (matching Table 2; dividing $`\Delta J_z^{\mathrm{pole}}`$ by $`R`$ yields the form normalized by $`R`$ in `POLE.md (15)`), their limiting polar additions are

```math
\Delta P_z^{\mathrm{pole}} = 4\pi^2 q_b \sum_{j = 0}^{2k - 1} \sigma_j(1 + u_j) = 2\pi^2 q_b, \qquad \Delta J_z^{\mathrm{pole}} = -3\pi^2 q_b \beta \sum_{j = 0}^{2k - 1} (1 + u_j)^2,
```

where $`u_j = (2j + 1)/(4k)`$, $`\sigma_j = (-1)^{j + 1}`$, and $`\sum_{j = 0}^{2k - 1}(1 + u_j)^2 = 2k\bigl[\frac{7}{3} - \frac{1}{12(2k)^2}\bigr] > 2k`$. At $`t = \tau`$ ($`\xi = 1`$, $`\beta = -1/4`$), $`\Delta J_z^{\mathrm{pole}} > 0`$ outweighs the main loop's negative moment ($`-\frac{3}{2}\pi^2 q_b R^3`$) and **reverses the sign of the exact pole product**, while for sufficiently small $`\tau`$ the small-ball contribution to $`W, P_L, J_L`$ is bounded by a constant independent of $`R, k`$, so the window and every fixed-width cap retain their original sign.
   - *(Single regular loop counterexample at identical divergence-free momentum tests, Package 350 `ONE.md`.)* Take the planar $`\lambda = 0`$ smooth $`H = 0`$ closed loop of Paper XCII (Package 348 `RIBBON.md`, $`A = 2, B_0 = 1, R > 1`$, rescaled coordinates $`X_R = x/R, Y_R = y/R, u = X_R^2/4 + Y_R^2 - 1, v = z/R, \rho = \lvert u + iv\rvert`$, single regular north-pole ellipse $`x = 2R\cos b, y = R\sin b, z = 0`$, empty south pole) with twisted longitude addition $`\gamma = \delta X_R Y_R\eta(\rho)`$ ($`0 < \delta < \pi`$) and gradient momentum perturbation $`\Pi_p = q_b K + p\nabla_{S^2} f(N)`$ ($`f(N) = N_1\chi(N_3)`$, with smooth $`\chi`$ equal to one near the north pole and zero below a fixed positive height, $`p = \pm p_*`$, $`p_* > 0`$). Because $`\Pi_p - \Pi_0`$ shifts $`S`$ by the pure gradient $`-p\nabla_x f`$, **every** compact divergence-free momentum test coincides at $`t = 0`$ across $`\pm p_*`$, giving physical moments $`P_z = 4\pi^2 q_b R^2`$ and $`J_z = 6\pi^2 q_b \delta R \int_0^1 t\cos^2\theta(t)\,dt > 0`$, while $`J_z^{\mathrm{pole}}(0) = 0`$. With $`\ell = \theta'(0) > 0`$, $`d_1 = 1 + \ell^2(\cos^2 b + 4\sin^2 b)`$, $`d_2 = 1 + \ell^2`$, and $`h^2 = d_1 d_2 + p^2(d_1\cos^2\gamma + d_2\sin^2\gamma)`$, the exact initial vertical pole velocity is $`\dot z = \frac{p d_2\sin(\delta\sin 2b)}{\ell h}`$, yielding the exact free-evolution initial derivative

```math
\frac{d J_z^{\mathrm{pole}}}{dt}(0) = -3\pi q_b R^2 \int_0^{2\pi} \dot z\sin(2b)\,db, \qquad \mathrm{sgn}\,\dot J_z^{\mathrm{pole}}(0) = -\mathrm{sgn}\,p.
```

Global $`(E, W, P, J, Q_3)`$ match identically between $`+p_*`$ and $`-p_*`$ by the symmetry $`(x, y, z) \mapsto (x, -y, -z)`$ and target reflection $`\mathrm{diag}(1, -1, 1)`$ (with optional remote pure-rotor $`e_3`$ compensation matching the full vector $`Q`$). Local smooth well-posedness continues the **single** regular loop across $`t = 0`$ with strictly opposite pole-product signs for $`\pm p_*`$ (or crossing zero inside one solution) while the window sign remains positive (consistent with Theorem 2.2(1), `packet_350/TRACE.md (18)`, because $`J_z = O(R)`$ lacks a large margin over $`W`$).

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Tables 1–2)

**Table 1.** Single regular twisted planar loop initial polar-moment derivative $`\dot J_z^{\mathrm{pole}}(0)`$ at $`R = 4, \delta = 0.7, \ell = 1, q_b = 0.75`$ (`packet_350/raw/data.json`, `pole` block; 100% recomputed in pure Python stdlib including pseudo-inverse normal lift, periodic DFT spectral derivatives, central differences at $`h = 0.01, 0.005`$, and 120-point Gauss–Legendre analytic reference). Pure-stdlib verified max residuals across all Package 350 pure-PDE controls: 10 metric states $`D`$ $`\le 5.013 \times 10^{-16}`$, signed $`S`$ $`\le 1.111 \times 10^{-16}`$, mixed bound $`\lvert E\rvert \le w`$ `0`, north-pole-vanishing gradient pulse $`\Pi = q_b K + f(Z)(e_3 - Z N)`$ (Jacobian rate $`-f(1)\,\mathrm{tr}\,C/h`$) $`\le 1.388 \times 10^{-17}`$, normal lift $`\le 4.441 \times 10^{-16}`$, single-loop area-current rate $`\le 1.513 \times 10^{-12}`$, coarse difference $`\le 7.587 \times 10^{-8}`$, fine difference $`\le 1.897 \times 10^{-8}`$ (4× step-halving convergence).

| $`n`$ | $`p`$ | Area-current rate | Central diff. $`h = 0.01`$ | Central diff. $`h = 0.005`$ | Analytic formula |
|---|---|---|---|---|---|
| `40` | `0.31` | `-54.6844244721` | `-54.6844286208` | `-54.6844255093` | `-54.6844244722` |
| `40` | `-0.31` | `54.6844244721` | `54.6844286208` | `54.6844255093` | `54.6844244722` |
| `72` | `0.31` | `-54.6844244722` | `-54.6844286209` | `-54.6844255094` | `-54.6844244722` |
| `72` | `-0.31` | `54.6844244722` | `54.6844286209` | `54.6844255094` | `54.6844244722` |

**Table 2.** Multi-loop regular pole comparison family ($`2k = 160`$ small loops plus main loop at $`R = 4, q_b = 0.75`$, physical $`J_z`$ without dividing by $`R`$, i.e. $`R`$ times the moments normalized by $`R`$ in `POLE.md (15)`; `packet_350/raw/data.json`, `many` block; 100% recomputed in pure Python stdlib). Pure-stdlib verified max residuals: $`\Delta P_z^{\mathrm{pole}}`$ $`\le 3.480 \times 10^{-15}`$, $`\Delta J_z^{\mathrm{pole}}`$ $`\le 2.195 \times 10^{-16}`$; archived 3D volume quadrature (`integrals`, $`n = 40, 72`$) audited against 120-point Gauss–Legendre radial moment: colour mean $`\le 3.350 \times 10^{-11}`$, signed shape rate $`\le 3.350 \times 10^{-11}`$, shift vector residual $`\le 3.331 \times 10^{-16}`$, twist moment $`\le 2.708 \times 10^{-14}`$, two-grid volume discrepancy $`\le 3.350 \times 10^{-11}`$.

| $`n`$ | $`k`$ | $`\xi`$ | Small-loop $`\Delta P_z`$ | Small-loop $`\Delta J_z`$ | Total $`J_z`$ at $`R = 4`$ |
|---|---|---|---|---|---|
| `40` | `80` | `0` | `14.8044066` | `-2072.614033` | `-2783.22555` |
| `40` | `80` | `0.5` | `14.8044066` | `0` | `-710.6115169` |
| `40` | `80` | `1` | `14.8044066` | `2072.614033` | `1362.002516` |
| `72` | `80` | `0` | `14.8044066` | `-2072.614033` | `-2783.22555` |
| `72` | `80` | `0.5` | `14.8044066` | `0` | `-710.6115169` |
| `72` | `80` | `1` | `14.8044066` | `2072.614033` | `1362.002516` |

---

<a id="p351"></a>
## 3. Exact Finite-Horizon Acoustic Charge Subtraction and Moving-Aperture Sign Reversal (Package 351)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Exact Nonlinear Acoustic Subtraction, Finite-Horizon Error Budget, Moving-Aperture Sign Reversal, and Reverse-Limit Emptying):**
*Work in unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ over the uniform equatorial rotor ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$) with local densities and fluxes $`(\rho, j)`$, $`(e, S)`$, $`(w, F) = (e - a\rho, S - aj)`$, and acoustic wave operator $`\mathcal{B} = \partial_t^2 - s^2\Delta`$.*

1. *(Exact nonlinear acoustic identities and two-shell finite-horizon subtraction.) On every smooth regular solution,*

```math
\mathcal{B} e = \partial_i\partial_j \Sigma_{ij}, \qquad a\mathcal{B}\rho = \partial_i\partial_j \Sigma_{ij} - \mathcal{B} w, \qquad \Sigma = T - s^2 e I = G - b_{\mathrm{ac}} I, \qquad b_{\mathrm{ac}} = d_{\mathrm{det}} + s^2 h - 2s.
```

> [Line omitted in this extract.]

```math
b_{\mathrm{ac}} = \frac{(d_{\mathrm{det}} - s)^2 + s^2(\det C - 1)}{d_{\mathrm{det}}} \ge 0, \qquad 2w - b_{\mathrm{ac}} = \frac{\lvert\Pi - a h K\rvert^2 + \lvert S\rvert^2}{h} + a^2 h N_3^2 \ge 0, \qquad \|\Sigma\|_{\mathrm{op}} \le 2w.
```

   *For a smooth compactly supported mask $`\chi`$ at $`t = 0`$, let $`H_\tau(x) = \tau\int_{S^2} \chi(x + s\tau n)\frac{d\Omega_n}{4\pi}`$ ($`\tau \ge 0`$), $`C_\tau = \partial_\tau H_\tau`$, and for $`\sigma \in \{-1, +1\}`$ define the free acoustic forecast from slice $`\sigma T`$ and subtracted readout:*

```math
A_\sigma(f, g) = \int \bigl[C_T f - \sigma\nabla H_T\cdot g\bigr](\sigma T, x)\,dx, \qquad \mathcal{Q}_\sigma = \int \chi\rho(0) - A_\sigma(\rho, j).
```

   *Then every smooth solution between times $`0`$ and $`\sigma T`$ obeys the exact identity*

```math
a\mathcal{Q}_\sigma = -\int \chi w(0) + A_\sigma(w, F) + \int_0^T d\tau \int \Sigma(\sigma\tau, x) : \nabla^2 H_\tau(x)\,dx.
```

   *Consequently, adding any homogeneous linear acoustic solution $`(\rho_{\mathrm{rad}}, j_{\mathrm{rad}})`$ ($`\mathcal{B}\rho_{\mathrm{rad}} = 0`$, $`\partial_t\rho_{\mathrm{rad}} + \mathrm{div}\,j_{\mathrm{rad}} = 0`$) to the records leaves both $`\mathcal{Q}_-`$ and $`\mathcal{Q}_+`$ identically unchanged even under overlap (and for finite-amplitude unidirectional equatorial phase waves $`at + f(x_1 - st)`$ with $`s + a f' > 0`$, $`\mathcal{Q}_\sigma \equiv 0`$). Restricting the right-hand side to a chosen spacetime domain leaves an omitted-region charge uncertainty bounded by $`\frac{1}{a}\bigl[\int_{R_0}\lvert\chi\rvert w + \int_{R_T}(\lvert C_T\rvert + \lvert\nabla H_T\rvert)w + 2\int_0^T\int_{R_\tau}\|\nabla^2 H_\tau\|_* w\bigr]`$ (where $`\|\cdot\|_*`$ is the sum of absolute eigenvalues), without any small-field hypothesis.*

> [Line omitted in this extract.]

```math
w_2 = \frac{Z_t^2 + s^2\lvert\nabla Z\rvert^2 + a^2 Z^2}{2s}, \qquad F_2 = -s Z_t\nabla Z, \qquad \Sigma_2 = s(\nabla Z \otimes \nabla Z - \lvert\nabla Z\rvert^2 I), \qquad \mathcal{B} e_2 = s\bigl[(\Delta Z)^2 - \lvert\nabla^2 Z\rvert^2\bigr],
```

   *with $`a\rho_2 = e_2 - w_2`$, $`e_2(0) = w_2(0)`$, $`e_{2, t}(0) = \mathrm{div}(Z_1\nabla Z_0/s)`$. Take the wide single-carrier packet $`Z_0 = L^{-3/2} A(x/L)\cos(k\cdot x)`$, $`Z_1 = L^{-3/2}\omega A(x/L)\sin(k\cdot x)`$ ($`A \in C_c^\infty(\mathbb{R}^3)\setminus\{0\}`$, $`\omega = \sqrt{a^2 + s^2\lvert k\rvert^2}`$, $`v = s^2 k/\omega`$, $`\lvert v\rvert < s`$, $`W_0(y) = \omega^2 A(y)^2/(2s)`$, $`W_v(y) = W_0(y - v\tau)`$, $`W_* = \int W_0`$). On $`t = L\tau, x = Ly`$ in the ordered limit $`\lim_{L\to\infty}\lim_{\varepsilon\to 0}`$, with axis $`3`$ along $`v`$, $`\gamma_v = 1 - \lvert v\rvert^2/s^2`$, $`C_v = \lvert v\rvert^2/s^4`$, and Fourier multiplier $`\widehat{\mathcal{P}_{\gamma_v} f}(p) = \frac{\lvert p_\perp\rvert^2}{\lvert p_\perp\rvert^2 + \gamma_v p_3^2}\hat f(p)`$, once the initial acoustic front clears ($`(s - \lvert v\rvert)\tau > R + r_0`$ for $`\mathrm{supp}\,W_0 \subset B_{r_0}`$ and test mask in $`B_R(v\tau)`$), the rescaled densities converge weakly against smooth masks in this cleared region, with $`L^3 e_2(L\tau,Ly)\rightharpoonup C_v\mathcal{P}_{\gamma_v} W_v`$ and $`L^3\rho_2(L\tau,Ly)\rightharpoonup\rho_{\mathrm{near}}`$, where $`\rho_{\mathrm{near}} = (C_v\mathcal{P}_{\gamma_v} W_v - W_v)/a`$. For every smooth compactly supported ellipsoidal-plateau mask $`\chi(y) = f(\lvert D_{\mathrm{ell}}^{-1}(y - y_c)\rvert)`$ ($`D_{\mathrm{ell}} = \mathrm{diag}(B, B, \sqrt{\gamma_v}\,B\lambda)`$, $`B, \lambda > 0`$, $`f \equiv 1`$ on $`[0, 1]`$) whose plateau interior contains $`\mathrm{supp}\,W_v`$, the scaled limiting charge $`Q(\lambda) = \lim_{L\to\infty}\lim_{\varepsilon\to 0}\varepsilon^{-2}\int\chi(x/L)\rho(L\tau, x)\,dx = \int\chi(y)\rho_{\mathrm{near}}(y)\,dy`$ obeys*

```math
\frac{a Q(\lambda)}{W_*} = C_v\bigl[1 - N_{\mathrm{ell}}(\lambda)\bigr] - 1, \qquad N_{\mathrm{ell}}(\lambda) = \int_0^1 \frac{u^2\,du}{\lambda^2 + (1 - \lambda^2)u^2}.
```

   *The normalized limit is independent of $`B`$, center shift $`y_c`$, and profile $`W_0`$. For a fixed finite collection of masks after clearance, strict signs persist for sufficiently large finite $`L`$ and then sufficiently small nonzero $`\varepsilon`$ depending on $`L`$ and the horizon. Since $`N_{\mathrm{ell}}(\lambda)`$ decreases strictly from $`1`$ to $`0`$ ($`N_{\mathrm{ell}}(1) = 1/3`$), $`v = 0`$ gives $`-W_*/a`$, $`0 < \lvert v\rvert \le s^2`$ is strictly negative for all finite $`\lambda`$, and for $`s^2 < \lvert v\rvert < s`$ (equivalently $`\lvert k\rvert > 1`$) **both opposite signs occur on the same slice of a single run**, with a unique zero of the limiting law in $`\lambda`$. Moreover, in this ordered limit with forecast length $`T`$ in scaled time, when $`(s - \lvert v\rvert)T > R + r_0`$ and $`(s - \lvert v\rvert)(\tau - T) > R + r_0 + (s + \lvert v\rvert)T`$, **both** forward and backward subtracted readouts $`\mathcal{Q}_\pm`$ equal raw $`Q(\lambda)`$ identically. Conversely, in the **reverse limit order** (fixed finite $`L`$, $`t \to \infty`$ on $`\rho_2`$), stationary-phase decay $`O_L((1 + t)^{-3/2})`$ of the massive Klein–Gordon field $`Z`$ yields uniform moving-window emptying:*

```math
\sup_c \left\lvert \int \chi(x - c)\rho_2(t, x)\,dx \right\rvert \le C_{L, \chi, a}(1 + t)^{-1/3}.
```

**Theorem 3.2 (Tracking-Range Sharp Envelopes, Collar Charge-Work Bound, Exchange Law, and Two Falsification Criteria):**
*Under the setting of Theorem 3.1:*

1. *(Sharp mask-envelope bounds, collar inequality, and transport balance.) Let a pre-registered family of masks $`\chi`$ (chosen by shape/work tracking, not by the sign of $`\rho`$) satisfy $`l(x) \le \chi(x) \le u(x)`$, and let $`b`$ denote any of the three densities $`\rho`$ or $`b_{(\sigma)}`$ ($`\sigma \in \{-1, +1\}`$, where $`b_{(\sigma)} = \rho(0) - C_T^{\mathrm{op}}\rho(\sigma T) - \sigma H_T^{\mathrm{op}}\mathrm{div}\,j(\sigma T)`$, so $`\int\chi b_{(\sigma)} = \mathcal{Q}_\sigma`$), and let $`b_+ = \max(b, 0)`$, $`b_- = \max(-b, 0)`$ denote the nonnegative positive and negative parts of $`b`$ (distinct from the time-direction index $`\sigma`$). Then the sharp attainable bounds across the extended mask class are*

```math
\int (l b_+ - u b_-) \le \int \chi b \le \int (u b_+ - l b_-),
```

   *with exact interval width $`\int (u - l)\lvert b\rvert`$. On any collar region $`D_{\mathrm{col}}`$ of volume $`V_{\mathrm{col}}`$ and work $`W_D = \int_{D_{\mathrm{col}}} w`$, the algebraic bound $`h \ge \sqrt{1 + q^2}`$ ($`q = \rho + a/s`$, $`h = 1/s + w + a\rho`$) and Cauchy–Schwarz yield*

```math
\int_{D_{\mathrm{col}}} \lvert\rho\rvert \le \frac{a W_D + \sqrt{W_D^2 + 2 s V_{\mathrm{col}} W_D}}{s^2}.
```

   *Raw integrated charge obeys $`Q_\chi(t_2) - Q_\chi(t_1) = \int_{t_1}^{t_2}\int(\chi_t\rho + \nabla\chi\cdot j)`$, so small net change alone does not certify small flux exchange.*

2. *(Parameter-free two-aspect falsifier and deterministic $`O(\varepsilon^2)`$ error bound.) In the single-carrier limit of Theorem 3.1(2), two plateau aspects $`\lambda_1 < \lambda_2`$ must obey the parameter-free identity*

```math
\frac{a(Q_2 - Q_1)}{W_*} = C_v\bigl[N_{\mathrm{ell}}(\lambda_1) - N_{\mathrm{ell}}(\lambda_2)\bigr] > 0 \qquad (v \neq 0).
```

   *At finite $`L`$ on the pure transverse $`O(\varepsilon^2)`$ system, for any smooth trial profile $`\tilde Z`$ define $`\mathcal{N}(Z) = (Z_t, s\nabla Z, a Z)/\sqrt{2s}`$, $`\delta(t) = \|\mathcal{N}(Z - \tilde Z)(0)\|_2 + (2s)^{-1/2}\int_0^t \|(\mathcal{B} + a^2)\tilde Z\|_2\,du`$, and $`B(t) = (2\sqrt{W_2} + \delta(t))\delta(t)`$ ($`W_2 = \int w_2(0)`$). Retaining exact initial $`(e_2, S_2)`$ and substituting $`\tilde Z`$ into the terminal work and stress source gives the deterministic forecast error bound for $`\int\chi\rho_2(T)`$:*

```math
\frac{1}{a}\left(\|\chi\|_\infty B(T) + 2\int_0^T \sup_x \|\nabla^2 H_{T - u}(x)\|_* B(u)\,du\right).
```

   *(This certifies the $`O(\varepsilon^2)`$ coefficient; certifying finite $`\varepsilon`$ additionally requires higher-order bounds.)*

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Tables 3–6)

**Table 3.** Non-parallel two-mode cross-harmonic acoustic subtraction control ($`k = (1, 2, -1)`$, $`l = (1/2, -1, 2)`$, $`a = 0.6, s = 0.8`$, free acoustic add-on amplitude $`\eta = 0.9`$; `packet_351/raw/data.json`, `acoustic` block; 100% recomputed in pure Python stdlib including 16-point and 32-point Gauss–Legendre quadratures). Max residuals across metric and acoustic controls: 12 metric states $`D`$ $`\le 5.526 \times 10^{-16}`$, current $`\le 6.662 \times 10^{-16}`$, energy-momentum $`\le 6.140 \times 10^{-16}`$, stress $`\le 6.539 \times 10^{-16}`$, identity `FILTER.md (2)` $`\le 8.882 \times 10^{-16}`$, inequalities `0`, Hessian source $`\le 1.154 \times 10^{-16}`$, forecast $`\le 6.480 \times 10^{-16}`$, 16-node source $`\le 1.002 \times 10^{-7}`$, 32-node source $`\le 5.998 \times 10^{-14}`$, subtraction balance `FILTER.md (3)` $`\le 8.494 \times 10^{-14}`$.

| $`T`$ | $`\sigma`$ | Forecast shift $`\Delta A`$ | Filtered charge $`a\mathcal{Q}_\sigma`$ | Source integral ($`n = 32`$) |
|---|---|---|---|---|
| `1.7` | `-1` | `0.8924057043` | `-1.175244316` | `-4.189528348` |
| `1.7` | `1` | `0.8924057043` | `-0.6294406469` | `-2.243839343` |
| `5.1` | `-1` | `0.8924057043` | `0.400854458` | `1.428971911` |
| `5.1` | `1` | `0.8924057043` | `0.7792030208` | `2.777714472` |

> [Line omitted in this extract.]

| $`n`$ | $`\lambda`$ | Center | Offset 1 | Offset 2 | Analytic $`1 - N_{\mathrm{ell}}(\lambda)`$ |
|---|---|---|---|---|---|
| `32` | `0.65` | `0.546904318675` | `0.546904318675` | `0.546904318675` | `0.546904318675` |
| `32` | `1` | `0.666666666667` | `0.666666666667` | `0.666666666667` | `0.666666666667` |
| `32` | `3` | `0.891290534961` | `0.8912905344` | `0.891290534809` | `0.891290534947` |
| `56` | `0.65` | `0.546904318675` | `0.546904318675` | `0.546904318675` | `0.546904318675` |
| `56` | `1` | `0.666666666667` | `0.666666666667` | `0.666666666667` | `0.666666666667` |
| `56` | `3` | `0.891290534947` | `0.891290534947` | `0.891290534947` | `0.891290534947` |

**Table 5.** Leading limit $`a Q(\lambda)/W_* = C_v[1 - N_{\mathrm{ell}}(\lambda)] - 1`$ across group speeds $`v \in \{0, 0.64, 0.72\}`$ at $`a = 0.6, s = 0.8`$ (exact sign-flip threshold $`v = s^2 = 0.64`$, $`\lvert k\rvert = 1`$; 100% recomputed in pure Python stdlib). At $`v = 0.72`$ ($`r_0 = 0.25, R = 2, T = 32, \tau = 800`$), both two-shell acoustic cone clearances are strictly positive (`0.31` and `10.55` in scaled $`y`$ units), and opposite signs appear simultaneously (`-0.3078242217` at $`\lambda = 0.65`$ vs. `+0.1280395833` at $`\lambda = 3`$). Max velocity-inversion residual $`\le 1.111 \times 10^{-16}`$.

| $`v`$ | $`\lvert k\rvert`$ | $`C_v`$ | $`\lambda = 0.65`$ | $`\lambda = 1`$ | $`\lambda = 3`$ |
|---|---|---|---|---|---|
| `0` | `0` | `0` | `-1` | `-1` | `-1` |
| `0.64` | `1` | `1` | `-0.4530956813` | `-0.3333333333` | `-0.1087094651` |
| `0.72` | `1.548556204` | `1.265625` | `-0.3078242217` | `-0.15625` | `0.1280395833` |

**Table 6.** Deterministic second-order approximation bound on the unit periodic torus ($`Z = \cos(at)`$, $`\tilde Z = 1 + (at)^2/2`$, $`\chi = 1`$, $`a = 0.6, s = 0.8`$; `packet_351/raw/data.json`, `bounds` block; 100% recomputed in pure Python stdlib together with all 64 vertices of the 6-cell sharp envelope extremum check). Max residuals: 64-vertex sharp interval extremum $`\le 1.683 \times 10^{-16}`$, Theorem 3.2(2) defect bound (`TEST.md` (17)) $`\le 1.111 \times 10^{-16}`$.

| $`T`$ | Actual $`O(\varepsilon^2)`$ error | Energy residual $`\delta(T)`$ | Deterministic bound |
|---|---|---|---|
| `0.2` | `-0.01081944` | `0.1139786062` | `0.2018678711` |
| `0.5` | `-0.068259375` | `0.2867395268` | `0.5904075938` |
| `1` | `-0.28215` | `0.5862862782` | `1.499886` |

---

<a id="p352"></a>
## 4. Expanding-Observer Current Exchange, Global Null-Wave Asymptotics, and Azimuthal Circulation (Package 352)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Expanding-Observer Balance Laws, Matched-Stress Gradient Onset, and Global Future Null-Wave Asymptotics):**
*Work in unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ inside the future light cone $`\tau = \sqrt{t^2 - x^2 - y^2 - z^2} > 0`$ of flat Minkowski spacetime ($`u = t - z`$, $`r = \log(\tau/u)`$, $`b = (x, y)/u`$, $`ds^2 = -d\tau^2 + \tau^2 d\ell^2`$, $`d\ell^2 = dr^2 + e^{-2r} db^2`$, $`dV_H = e^{-2r} dr\,d^2 b`$, log-time $`\eta = \log(\tau/\tau_0)`$, initial slice $`\tau_0 > 0`$, no smoothness assumed at the cone vertex). In the orthonormal observer frame ($`U = N_\tau`$, $`B = \nabla_H N/\tau`$, $`e = h - 1`$, $`S = -B^{\mathsf{T}}\Pi`$, $`T = B^{\mathsf{T}}\Lambda B + (1 - d_{\mathrm{det}})I`$, $`q = N \times \Pi`$, $`j_i = -N \times \Lambda B_i`$, $`M = \tau^3 q`$):*

1. *(Exact conservation laws and matched-stress hidden gradient jets.) Every smooth solution obeys*

```math
\partial_\tau M = -\tau^2\mathrm{div}_H j, \qquad \partial_\eta e + 3e + \mathrm{tr}\,T + \mathrm{div}_H S = 0, \qquad \partial_\eta S + 4S + \mathrm{div}_H T = 0,
```

   *and on any fixed observer region $`A \subset H^3`$ with weight $`X`$, $`\int_A X M(\tau) = \int_A X M(\tau_0) + \int_{\tau_0}^\tau \sigma^2 d\sigma(\int_A j\cdot\nabla_H X - \int_{\partial A} X j_\nu)`$. For initial data $`N(\tau_0) = e_3`$, $`\Pi(\tau_0) = p\,l`$ ($`l = (\cos\beta, \sin\beta, 0)`$, constant $`p > 0`$, smooth $`\beta`$, $`h_0 = \sqrt{1 + p^2}`$, $`d_0 = 1/h_0`$, $`V = p/h_0`$), the initial values $`N = e_3`$, $`e = h_0 - 1`$, $`S = 0`$, $`T = (1 - d_0)I`$, $`q_3 = 0`$, and $`j = 0`$ are identical across all choices of $`\beta`$, yet at $`\delta = \tau - \tau_0`$:*

```math
M_0' = 0, \qquad -\frac{M_0\cdot M_0''}{\lvert M_0\rvert^2} = \frac{\lvert\nabla_H\beta\rvert^2}{\tau_0^2 h_0^2}, \qquad j_3 = -\frac{d_0 V^2}{\tau_0}\delta^2\nabla_H\beta + O(\delta^3), \qquad M_3 = \frac{\tau_0 d_0 V^2}{3}\delta^3\Delta_H\beta + O(\delta^4).
```

2. *(Global future equivariant ODE and non-vanishing null-wave limit.) On full $`H^3`$ (infinite transverse support, not finite total energy) with $`\beta = k r`$ ($`p > 0, k \neq 0`$), substituting the equivariant ansatz $`N = R_3(kr) n(\tau)`$ ($`B = B_r = (k/\tau) K`$, $`B_\perp = 0`$) **after** variation reduces the exact PDE to the smooth tangent-bundle ODE*

```math
n_\tau = \frac{C\Pi}{h}, \qquad \Pi = q \times n, \qquad q_\tau = -\frac{3q}{\tau} + \frac{2j - k e_3 \times j}{\tau}, \qquad j = -n \times \Lambda B,
```

   *with $`n(\tau_0) = e_3, q(\tau_0) = p e_2`$. Its axial component and energy-momentum satisfy*

```math
\partial_\tau(\tau^3 q_3) = 2\tau^2 j_3 = -2k\tau K\cdot\Lambda K, \qquad S = S_r = -\frac{k q_3}{\tau} > 0 \quad (\tau > \tau_0),
```

   *so $`\mathrm{sgn}\,q_3 = -\mathrm{sgn}\,k`$ strictly for all $`\tau > \tau_0`$. Defining the nonnegative null-flux deficit $`L = e - S > 0`$ and $`Y = \tau^3\sqrt{L(2 + L)}`$ ($`Y_0 = \tau_0^3 p`$), exact algebra yields*

```math
\partial_\eta L = -\frac{3\lvert U + B\rvert^2}{d_{\mathrm{det}}} = -\frac{3 L(2 + L)}{h}, \qquad \partial_\eta\log Y = \frac{3 S}{h} \ge 0.
```

   *Since $`\lvert S\rvert/h \le \lvert B\rvert/\sqrt{1 + \lvert B\rvert^2}`$ and $`\lvert B\rvert \le \lvert k\rvert/\tau`$, $`h = (1 + L)/(1 - S/h)`$ and $`1/d_{\mathrm{det}}`$ remain uniformly bounded forward in time, proving **global future smooth existence for all $`\tau \ge \tau_0`$ and all $`p > 0`$ without any smallness hypothesis**, together with the exact envelope*

```math
1 \le \frac{Y_\infty}{Y(\tau)} \le \exp\bigl[3\,\mathrm{arsinh}(\lvert k\rvert/\tau)\bigr], \qquad \lvert m(\tau) - m_\infty\rvert \le \frac{Y(\tau)\exp\bigl[3\,\mathrm{arsinh}(\lvert k\rvert/\tau)\bigr]}{2\tau^2},
```

   *where $`m = R_3(k\eta) n \to m_\infty`$. If the limit were a pole, the preceding bound would give $`K=O(\tau^{-2})`$, hence $`B=O(\tau^{-3})`$. The deficit identity gives $`U+B=O(\tau^{-3})`$, so $`\Pi=O(\tau^{-3})`$ and $`\tau^3 q_3=\tau^3 K\cdot\Pi=O(\tau^{-2})`$. This contradicts the strict nonzero accumulation of $`\lvert\tau^3 q_3\rvert`$ in Part (2). Thus $`A = \lvert e_3 \times m_\infty\rvert^2 > 0`$, and the solution approaches a **non-vanishing** exact null wave ($`D = 1`$):*

```math
N = R_3\bigl(-k\log(u/\tau_0)\bigr) m_\infty + O(\tau^{-2}), \qquad \tau q_3 = -kA + O(\tau^{-2}), \qquad \tau j_3 = -kA + O(\tau^{-2}), \qquad \tau^2 e = \tau^2 S + O(\tau^{-4}) = k^2 A + O(\tau^{-2}),
```

   *with $`L/e = O(\tau^{-4})`$ and signed $`k = -\tau S/q_3`$. In sharp contrast, $`k = 0`$ gives $`j = B = S = 0`$, $`M = \tau_0^3 p e_2`$, and $`e \sim \tau_0^6 p^2/(2\tau^6)`$ (the limits $`k \to 0`$ and $`\tau \to \infty`$ do not commute for $`S/e`$, which tends to one at fixed nonzero $`k`$ and is zero for $`k=0`$).*

**Theorem 4.2 (Compact Boundary-Free Redistribution, Finite-Energy Horizon Obstruction, and Density-Invisible Azimuthal Circulation):**
*Under the setting of Theorem 4.1:*

1. *(Compact-support redistribution equivalence and finite-energy obstruction.) For compactly supported smooth $`p \ge 0`$ and a smooth real angle lift $`\beta`$ on a neighborhood of $`\mathrm{supp}\,p`$ ($`g = p^2/(1 + p^2)^{3/2}`$), testing $`M_3`$ against $`X = \beta`$ (smoothly cut off in the quiet collar) gives, while boundary flux vanishes,*

```math
\int X M_3\,dV_H = -\frac{\tau_0\delta^3}{3}\int g\lvert\nabla_H\beta\rvert^2\,dV_H + O(\delta^4), \qquad \int M_3\,dV_H \equiv 0.
```

   *Hence non-constant $`\beta`$ on any connected component of $`\{p > 0\}`$ strictly produces both opposite signs of $`M_3`$ inside the region at zero total axial charge, whereas on a single connected component vanishing of the cubic integral is equivalent to constant direction (which forces $`q_3 = j_3 \equiv 0`$ identically by target reflection). Pairing two isometric hyperbolic balls with angles shifted by $`\pi`$ equalizes initial $`N, e, S, T`$ pointwise and **all** Minkowski Killing integrals (with $`Q = 0`$) between $`\beta = 0`$ and $`\beta = kr`$, while light-cone causality reproduces the exact ray solution of Theorem 4.1(2) on an interior plateau as long as $`\mathrm{dist}_{H^3}(\cdot, \partial\,\mathrm{plateau}) > \log(\tau/\tau_0)`$ (extended smoothly across the exterior for small $`p`$). Conversely, writing the future unit laboratory time vector in the observer orthonormal frame as $`(\cosh\chi, \vec b)`$ (where $`\chi`$ is the observer rapidity relative to the laboratory frame and $`\vec b`$ is its spatial 3-vector component with $`\lvert\vec b\rvert = \sinh\chi`$, distinct from the horospherical coordinate $`b = (x, y)/u`$), conserved laboratory energy $`E_{\mathrm{lab}} = \int\tau^3(e\cosh\chi - S\cdot\vec b)\,dV_H`$ and pointwise $`e \ge \lvert S\rvert`$, $`\lvert q\rvert^2 \le e(e + 2)`$ give on any fixed bounded rapidity window $`D_{\mathrm{win}}`$ ($`\chi \le \chi_*`$, volume $`V_D = \int_{D_{\mathrm{win}}} dV_H`$):*

```math
\int_{D_{\mathrm{win}}} \tau^3 e \le e^{\chi_*} E_{\mathrm{lab}} = E_*, \qquad \int_{D_{\mathrm{win}}} \tau^3\lvert q\rvert \le \sqrt{E_*(E_* + 2\tau^3 V_D)},
```

   *forcing $`\tau^{-2}\int_{D_{\mathrm{win}}}\tau^3\lvert q\rvert \to 0`$ as $`\tau \to \infty`$ and ruling out eternal persistence of $`\tau^2 e \ge c > 0`$ or $`\tau q_3 \to -kA \neq 0`$ on any fixed positive-volume observer window at finite energy.*

2. *(Density-invisible compact azimuthal circulation.) Removing the real-lift hypothesis in cylindrical hyperbolic coordinates $`d\ell^2 = dR_{\mathrm{cyl}}^2 + \sinh^2 R_{\mathrm{cyl}}\,d\varphi^2 + \cosh^2 R_{\mathrm{cyl}}\,d\zeta^2`$, take nonzero smooth compact $`p(R_{\mathrm{cyl}}, \zeta) \ge 0`$ ($`p \not\equiv 0`$) supported away from $`R_{\mathrm{cyl}} = 0`$ and initial data*

```math
N(\tau_0) = e_3, \qquad \Pi(\tau_0) = p(R_{\mathrm{cyl}}, \zeta)(\cos m\varphi, \sin m\varphi, 0), \qquad m \in \mathbb{Z}\setminus\{0\}.
```

   *All such $`m`$ share identical initial $`N, e, S, T`$ and $`Q = 0`$. By exact coupled rotation-and-reflection symmetry, any smooth solution retains the meridional form $`N = (\sin f\cos m\varphi, \sin f\sin m\varphi, \cos f)`$ ($`f = f(\tau, R_{\mathrm{cyl}}, \zeta)`$) and obeys pointwise for all smooth times*

```math
q_3 \equiv 0, \qquad j_{R3} = j_{\zeta 3} \equiv 0, \qquad S_\varphi \equiv 0, \qquad j_{\varphi 3} = -\frac{m}{\tau\sinh R_{\mathrm{cyl}}} K\cdot\Lambda K.
```

   *Every fixed-weight density integral $`\int X q_3`$ vanishes identically, yet the integrated flux $`\mathcal{I}(\delta)`$ across any meridional half-section $`\varphi = \mathrm{const}`$ (physical area element $`\tau^2\cosh R_{\mathrm{cyl}}\,dR_{\mathrm{cyl}}\,d\zeta`$) over $`[\tau_0, \tau_0 + \delta]`$ satisfies*

```math
\mathcal{I}(\delta) = -\frac{m\tau_0\delta^3}{3}\int \coth R_{\mathrm{cyl}}\,g(R_{\mathrm{cyl}}, \zeta)\,dR_{\mathrm{cyl}}\,d\zeta + O(\delta^4),
```

   *retaining a strict sign on every smooth interval after onset (with $`\pm m`$ having identical stress-energy histories and opposite cut fluxes; integer $`m`$ is not topologically protected if $`\Pi`$ passes through zero).*

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Tables 7–11)

**Table 7.** Global future-cone equivariant ODE evolution at $`\eta = 3`$ ($`\tau_0 = 1`$, RK4 without projection at $`1/\Delta\eta \in \{128, 256\}`$; `packet_352/raw/data.json`, `runs` block; 100% recomputed in pure Python stdlib with full composite-Simpson balance, 2×2 graph metric, constraint, reflection, uniform, and finite-tail audits across every sample). Max residuals: RK4 recomputation $`\le 6.651 \times 10^{-16}`$, time/initial/reflection/uniform-current/finite-tail `0`, $`D`$ $`\le 6.662 \times 10^{-16}`$, signed stress $`\le 1.524 \times 10^{-15}`$, signed current $`\le 1.666 \times 10^{-16}`$, constraints $`\le 1.117 \times 10^{-9}`$, charge $`\le 3.471 \times 10^{-10}`$, Theorem 4.1(2) null-deficit identity (`RAY.md` (8)) $`\le 8.526 \times 10^{-16}`$, axial momentum $`\le 3.405 \times 10^{-10}`$, scaled deficit $`\le 1.186 \times 10^{-15}`$, Simpson balances ($`M, e, S, L, \log Y`$) $`\le 1.902 \times 10^{-7}`$, uniform $`k = 0`$ $`\le 2.308 \times 10^{-8}`$, uniform energy $`\le 4.164 \times 10^{-10}`$, two-grid $`\le 1.780 \times 10^{-7}`$.

| $`p`$ | $`k`$ | $`1/\Delta\eta`$ | $`\min D`$ | $`\tau q_3`$ | $`\tau^2 e`$ | $`Y`$ | Lower $`\lvert e_3 \times m_\infty\rvert`$ | Upper $`\lvert e_3 \times m_\infty\rvert`$ | Max balance err. |
|---|---|---|---|---|---|---|---|---|---|
| `1` | `0` | `128` | `0.5` | `0` | `3.072106306e-06` | `1.000000023` | `0.4369314543` | `0.4394102065` | `2.322664811e-08` |
| `1` | `0` | `256` | `0.5` | `0` | `3.072106127e-06` | `1.000000001` | `0.4369314543` | `0.4394102065` | `1.437565177e-09` |
| `1` | `1` | `128` | `0.5` | `-0.1035808242` | `0.1035841246` | `1.036512516` | `0.3190749499` | `0.3220579113` | `1.171388088e-07` |
| `1` | `1` | `256` | `0.5` | `-0.1035808241` | `0.1035841246` | `1.036512403` | `0.3190749502` | `0.3220579113` | `7.274464642e-09` |
| `1` | `-1` | `128` | `0.5` | `0.1035808242` | `0.1035841246` | `1.036512516` | `0.3190749499` | `0.3220579113` | `1.171388088e-07` |
| `1` | `-1` | `256` | `0.5` | `0.1035808241` | `0.1035841246` | `1.036512403` | `0.3190749502` | `0.3220579113` | `7.274464642e-09` |
| `2` | `2` | `128` | `0.2` | `-0.2593232888` | `0.5186656321` | `2.490520329` | `0.3560756921` | `0.3643941584` | `1.901930092e-07` |
| `2` | `2` | `256` | `0.2` | `-0.2593232875` | `0.5186656304` | `2.490520607` | `0.3560756914` | `0.3643941586` | `1.182717116e-08` |

**Table 8.** Initial onset Taylor jet coefficients at $`p = 1, \tau_0 = 1`$ (`packet_352/raw/data.json`, `early` block; all 24 RK4 orbits recomputed in pure Python stdlib). Richardson extrapolation from $`h = 0.02, 0.01`$ matches exact $`k^2/2`$ and $`-k/(3\sqrt{2})`$ with max error $`\le 1.746 \times 10^{-8}`$ (recomputation mismatch $`\le 2.221 \times 10^{-16}`$).

| $`k`$ | Steps | Mod. $`h = 0.02`$ | Axial $`h = 0.02`$ | Mod. $`h = 0.01`$ | Axial $`h = 0.01`$ | Mod. extrap. | Axial extrap. |
|---|---|---|---|---|---|---|---|
| `0` | `8` | `-5.107025913e-11` | `0` | `0` | `0` | `1.702341971e-11` | `0` |
| `0` | `16` | `-2.220446049e-12` | `0` | `4.440892099e-12` | `0` | `6.661338148e-12` | `0` |
| `1` | `8` | `0.5001542365` | `-0.2357269898` | `0.500038546` | `-0.235708448` | `0.4999999825` | `-0.2357022674` |
| `1` | `16` | `0.5001542365` | `-0.2357269816` | `0.500038546` | `-0.235708446` | `0.4999999825` | `-0.2357022674` |
| `-1` | `8` | `0.5001542365` | `0.2357269898` | `0.500038546` | `0.235708448` | `0.4999999825` | `0.2357022674` |
| `-1` | `16` | `0.5001542365` | `0.2357269816` | `0.500038546` | `0.235708446` | `0.4999999825` | `0.2357022674` |

**Table 9.** Single compact hyperbolic bump ($`p = \prod_i \psi(x_i)`$, $`\beta = r`$, $`\tau_0 = 1`$) unsplit $`\delta^3`$ volume quadratures (`packet_352/raw/data.json`, `compact` block; archived 3D Gauss–Legendre quadratures audited directly). Max residuals: divergence $`\le 1.498 \times 10^{-9}`$, positive-plus-negative sum $`\le 2.776 \times 10^{-17}`$, weighted moment vs. $`-\frac{1}{3}\int g`$ $`\le 1.551 \times 10^{-9}`$, smooth-quantity two-grid $`\le 1.542 \times 10^{-9}`$.

| $`n`$ | Total $`\int m_3`$ | Weighted moment | $`\int g`$ | Unsplit positive part | Unsplit negative part |
|---|---|---|---|---|---|
| `48` | `1.497829832e-09` | `-0.2432932654` | `0.7298797915` | `0.3099825179` | `-0.3099825164` |
| `80` | `5.495603972e-14` | `-0.2432932638` | `0.7298797915` | `0.3099421683` | `-0.3099421683` |

**Table 10.** Bisection-split $`\delta^3`$ sign-part quadratures across the unique zero locus $`m_3 = 0`$ (`packet_352/raw/data.json`, `split` block; archived 3D split quadratures audited directly). Max residuals: split sum $`\le 1.331 \times 10^{-9}`$, split two-grid discrepancy $`\le 2.215 \times 10^{-9}`$, fine unsplit (`n = 80`) vs. split (`n = 56`) discrepancy $`\le 9.339 \times 10^{-7}`$.

| $`n`$ | Split positive part | Split negative part |
|---|---|---|
| `32` | `0.3099412354` | `-0.3099412367` |
| `56` | `0.3099412345` | `-0.3099412345` |

**Table 11.** Compact azimuthally circulating winding class ($`m \in \{-1, 1, 2\}`$, $`n \in \{40, 72\}`$, `packet_352/raw/data.json`, `cut` block; all 3 4×4 graph states and all 3 `n = 40` 2D Gauss–Legendre cut quadratures recomputed directly in pure Python stdlib). Max residuals: cut determinant $`\le 3.032 \times 10^{-16}`$, cut graph current $`\le 5.552 \times 10^{-17}`$, azimuthal $`S_\varphi`$ `0`, $`m = \pm 1`$ stress-mirror `0`, 3-point extrapolated flux vs. volume coefficient $`/(2\pi m)`$ $`\le 8.093 \times 10^{-8}`$, `n = 40` vs. `72` cut grids $`\le 2.898 \times 10^{-10}`$.

| $`m`$ | $`n`$ | Volume ref. | $`\mathcal{I}/\delta^3`$ ($`0.02`$) | $`\mathcal{I}/\delta^3`$ ($`0.01`$) | $`\mathcal{I}/\delta^3`$ ($`0.005`$) | Extrap. |
|---|---|---|---|---|---|---|
| `-1` | `40` | `0.09310033731` | `0.09451318782` | `0.09380272183` | `0.09345050223` | `0.09310029157` |
| `-1` | `72` | `0.09310033733` | `0.09451318784` | `0.09380272185` | `0.09345050226` | `0.0931002916` |
| `1` | `40` | `-0.09310033731` | `-0.09451318782` | `-0.09380272183` | `-0.09345050223` | `-0.09310029157` |
| `1` | `72` | `-0.09310033733` | `-0.09451318784` | `-0.09380272185` | `-0.09345050226` | `-0.0931002916` |
| `2` | `40` | `-0.1862006746` | `-0.1890212424` | `-0.1876041498` | `-0.1869006796` | `-0.1862005937` |
| `2` | `72` | `-0.1862006747` | `-0.1890212425` | `-0.1876041498` | `-0.1869006797` | `-0.1862005937` |

---

<a id="p353"></a>
## 5. Independent Isotropic Dilation Curvature vs. Free Pressure Acceleration and Uniform-Weakness Positivity Criterion (Package 353)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Averaged Linear Symbol, Canonical Dilation Curvature, Free Pressure Acceleration, and Four Independent Sign Combinations at Matched Isotropic Averages):**
*Work in unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ on the quiet flat vacuum ($`\alpha = 0`$, compact deviation inside a common finite measurement volume $`\mathcal{V}`$ with no boundary signal on the considered interval).*

1. *(Averaged metric inverse, canonical dilation curvature, and free pressure acceleration.) Pointwise matrix inversion yields*

```math
\left\langle -d_{\mathrm{det}} g^{-1} \right\rangle = \begin{pmatrix} 1 + \langle e\rangle & \langle S\rangle^{\mathsf{T}} \\ \langle S\rangle & \langle T\rangle - I \end{pmatrix},
```

   *while the exact pointwise second-variation symbol for covector $`\xi`$ and tangent polarization $`v`$ is $`(-d_{\mathrm{det}} g^{-1}(\xi, \xi))\,v^{\mathsf{T}}(C - U U^{\mathsf{T}})^{-1} v`$ (so the averaged quadratic form alone does not establish an actual dispersion branch). Under canonical dilation $`x \mapsto e^\varsigma x`$, $`N_\varsigma(e^\varsigma x) = N(x)`$, $`\Pi_\varsigma(e^\varsigma x) = e^{-3\varsigma}\Pi(x)`$ ($`\varsigma \in \mathbb{R}`$, which preserves the canonical symplectic form, full vector $`Q`$, zero momentum, and angular momentum), writing $`b = \mathrm{tr}(B B^{\mathsf{T}})`$, $`c = \det(B B^{\mathsf{T}})`$, $`f = \lvert S\rvert^2`$, and $`M_{\mathrm{sc}} = 3 + 2b + c - f`$, the exact dilated energy*

```math
\mathcal{E}(\varsigma) = \int \left[\sqrt{e^{6\varsigma} + b e^{4\varsigma} + c e^{2\varsigma} + \lvert\Pi\rvert^2 + f e^{-2\varsigma}} - e^{3\varsigma}\right]
```

   *satisfies*

```math
\mathcal{E}'(0) = \int \left(\frac{M_{\mathrm{sc}}}{h} - 3\right) = -3\int P, \qquad K = \mathcal{E}''(0) = \int \left[\frac{18 + 8b + 2c + 2f}{h} - \frac{M_{\mathrm{sc}}^2}{h^3} - 9\right],
```

   *giving instantaneous bulk modulus $`-d\langle P\rangle/d\log\mathcal{V} = K/(9\mathcal{V})`$ when $`\int P = 0`$. Independently, under free PDE evolution of $`\mathcal{P}(t) = \int P(t)`$, on any smooth kinetic ball ($`N = e_3, B = 0, \Pi = p(\cos\beta, \sin\beta, 0)`$, $`V = p/h`$), $`\mathcal{P}'(0) = 0`$ and*

```math
\mathcal{P}''(0) = 4\int \left[h\left(V^2 - \frac{1}{3}\right)\lvert\nabla V\rvert^2 - \frac{d_{\mathrm{det}}}{3} V^2\lvert\nabla\beta\rvert^2\right],
```

   *while on any static great-circle ball ($`\Pi = 0`$, angle $`F_{\mathrm{st}}`$, $`g = \nabla F_{\mathrm{st}}`$, $`R_g = \sqrt{1 + \lvert g\rvert^2}`$, $`J_0 = \mathrm{div}(g/R_g)`$), $`\mathcal{P}(0) = \int[1 - (2R_g + R_g^{-1})/3]`$, $`\mathcal{P}'(0) = 0`$, and*

```math
\mathcal{P}''(0) = \int \left[\left(R_g + \frac{\lvert g\rvert^2}{3 R_g}\right) J_0^2 + \frac{R_g J_0}{3}\mathrm{div}\left(\frac{(2 - R_g^{-2}) g}{R_g}\right)\right].
```

   *For compact data with $`S(0) = 0`$, $`\mathcal{P}(0) = \mathcal{P}'(0) = 0`$, the free second energy moment $`I(t) = \int\lvert x\rvert^2 e(t, x)`$ obeys $`I''(t) = 6\mathcal{P}(t)`$, whence $`I(t) - I(0) = \frac{1}{4}\mathcal{P}''(0) t^4 + o(t^4)`$.*

2. *(Four independent sign combinations at matched isotropic one-point averages.) Assemble disjoint radial balls inside $`\mathcal{V}`$ (one static great-circle ball at the origin with non-constant smooth compact radial profile $`F_{\mathrm{st}}`$, where $`A_s = \int(2R_g + R_g^{-1} - 3) > 0`$, $`K_s = \int(4R_g + 6 R_g^{-1} - R_g^{-3} - 9) > 0`$, and $`0 < \lambda = K_s/A_s < 2`$, rescaled by $`F_{\mathrm{st}}(r) \mapsto b_{\mathrm{st}} F_{\mathrm{st}}(r/b_{\mathrm{st}})`$ so $`b_{\mathrm{st}}^3 A_s = 3\int_{\mathrm{kin}}(1 - d_{\mathrm{det}})`$ and $`\int T = 0`$; six opposite-copied kinetic pairs with partners rotated by $`\pi`$ killing $`Q`$ and odd moments; and one common two-zone kinetic pair). At zero mean pressure, total $`K = \int_{\mathrm{kin}} \mathcal{F}(d_{\mathrm{det}})`$ with $`\mathcal{F}(d_{\mathrm{det}}) = 3(1 - d_{\mathrm{det}})[3(d_{\mathrm{det}}^2 + d_{\mathrm{det}} - 1) + \lambda]`$ satisfies $`\mathcal{F}(1/8) < 0 < \mathcal{F}(3/4)`$. Choosing plateau lengths in $`z = r^3`$ (units $`8\pi/3`$) as*

```math
d_i = \frac{i + 1}{8}, \qquad w_i = \binom{5}{i} d_i^2, \qquad z_i^\pm = w_i\left[1 \pm \frac{(-1)^{5 - i}}{2}\right] \qquad (i = 0, \dots, 5),
```

   *shifted identically across transitions and compensated by a single common plateau extension on $`i = 0`$ or $`i = 5`$, satisfies the exact finite-difference identities $`\sum(z_i^+ - z_i^-) d_i^j = 0`$ for $`j \in \{-2, -1, 0, 1, 2\}`$, $`= 120/8^5`$ for $`j = 3`$, and $`= -8/6`$ for $`j = -3`$, yielding*

```math
K^\pm = \mp \frac{540}{8^5} \qquad (\text{in units of } 8\pi/3)
```

   *at **identical** initial map $`N`$, $`E`$, $`\int T = 0`$, $`S = 0`$, $`Q = 0`$, and **all** first and second one-point moments of $`(N, U, B, \Pi)`$ (while the integrated longitudinal velocity susceptibility over the kinetic plateaus, $`\int h^3`$, shifts by $`-8/6`$ in units of $`8\pi/3`$ between $`+`$ and $`-`$). In the seventh common kinetic pair, repeating a smooth modulus oscillation with flat ends and matching endpoint values in one fixed interval of $`z`$ away from zero, $`1/\sqrt{3} < V < 1`$, $`M`$ times ($`+\Theta(M^2)`$ in $`\mathcal{P}''(0)`$) and a full $`2\pi`$ direction turn with flat ends at constant nonzero $`V`$ on a second disjoint fixed interval away from zero, $`m`$ times ($`-\Theta(m^2)`$ in $`\mathcal{P}''(0)`$) preserves the **entire** one-point joint distribution of $`(N, U, B, \Pi)`$ (and at fixed $`\pm`$ row, changing $`m`$ leaves $`T_{\mu\nu}`$ and all scalar products of $`U, B_i, \Pi`$ **pointwise identical**). Choosing first $`M`$ large enough for $`\mathcal{P}''(0) > 0`$ at $`m = 1`$ and then $`m`$ large enough for $`\mathcal{P}''(0) < 0`$ realizes **all four sign pairs** $`(\mathrm{sgn}\,K, \mathrm{sgn}\,\mathcal{P}''(0)) \in \{+, -\}^2`$ on a common positive smooth time interval.*

**Theorem 5.2 (Anisotropy-Free Exact Curvature Identity, $`L_2`$ Deviation Bracket, and Uniform-Weakness Positivity Criterion):**
*Without any isotropy hypothesis, let $`E = \int e`$, $`A = \mathcal{E}'(0) = -3\int P`$, $`K = \mathcal{E}''(0)`$, $`u_{\mathrm{sc}} = 3h^2 - M_{\mathrm{sc}} = b + 2c + 3\lvert\Pi\rvert^2 + 4f`$, and $`L_2 = \int e^2/h`$. Completing the square in Theorem 5.1(1) yields the exact identity*

```math
K + 2A - 3E = \int \left[\frac{6e^2 - 2c + 6f}{h} - \frac{u_{\mathrm{sc}}^2}{h^3}\right].
```

*Since every $`S^2`$ map obeys $`e \ge \sqrt{c}`$, $`e \ge \sqrt{f} = \lvert S\rvert`$, and $`0 \le u_{\mathrm{sc}} \le 3(h^2 - 1) + f \le 6e + 4e^2 \le 6eh`$ pointwise, the deviation from $`3E + 6\int P`$ is universally bracketed by $`L_2`$:*

```math
-32 L_2 \le K - 6\int P - 3E \le 12 L_2.
```

*Whenever $`\int P = 0`$, $`E > 0`$, and $`e \le \delta`$ everywhere, $`u_{\mathrm{sc}}/h^2 \le 6e`$ implies*

```math
K \ge 3E + 4 L_2 - 6\delta\int \frac{u_{\mathrm{sc}}}{h} = (3 - 18\delta)E + 4 L_2.
```

*In particular, $`\max e \le 1/6`$ strictly forces $`K > 0`$, and along any uniformly weak zero-pressure family ($`\delta \downarrow 0`$),*

```math
\frac{K}{E} \longrightarrow 3, \qquad \frac{-d\langle P\rangle / d\log\mathcal{V}}{\langle e\rangle} \longrightarrow \frac{1}{3}.
```

*(Small spatial mean $`\langle e\rangle`$ without pointwise $`\max e`$ is insufficient because diluting the four-sign construction preserves both signs of $`K`$ at arbitrarily small $`\langle e\rangle`$; uniform smallness of $`e`$ likewise does not bound the angular frequency $`\lvert\nabla\beta\rvert`$ in $`\mathcal{P}''(0)`$, and the limit $`1/3`$ refers to canonical dilation, not a wave speed.)*

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Tables 12–14)

**Table 12.** All four sign combinations of $`(K, \mathcal{P}''(0))`$ at matched isotropic one-point averages ($`M = 32`$, $`m \in \{1, 32\}`$, $`n \in \{64, 112\}`$, plateau sign $`\pm 1`$ from Theorem 5.1(2) / `packet_353/FOUR.md (9)`, integrals in units of $`8\pi/3`$; `packet_353/raw/data.json`, `jobs` block; static-ball `As`, `Ks`, `Stat`, all 12 oblique 4×4 `metric` states with 3-step symbol extrapolation, and all 7 exact `Fraction` divided-difference identities recomputed directly in pure Python stdlib). Pure-stdlib verified max residuals: $`\det D`$ $`\le 4.800 \times 10^{-16}`$, signed $`S`$ $`\le 2.221 \times 10^{-16}`$, stress $`\le 4.441 \times 10^{-16}`$, symbol $`\le 3.276 \times 10^{-10}`$, first variation $`\le 1.349 \times 10^{-15}`$, point identity $`\le 4.441 \times 10^{-15}`$, widths/time-steps `0`, zero pressure $`\le 7.106 \times 10^{-15}`$, $`\min D = 1/64`$ $`\le 1.111 \times 10^{-16}`$, curvature $`\mp 540/8^5`$ $`\le 1.066 \times 10^{-14}`$, compensation $`\le 6.562 \times 10^{-16}`$, same input $`\le 7.092 \times 10^{-15}`$, prices at fixed law $`\le 3.132 \times 10^{-15}`$, extrapolated $`\mathcal{E}'(0)`$ $`\le 9.711 \times 10^{-12}`$, extrapolated $`K`$ $`\le 1.769 \times 10^{-8}`$, release grid $`\le 2.803 \times 10^{-15}`$, jet $`\mathcal{P}''(0)`$ $`\le 1.453 \times 10^{-6}`$.

| $`n`$ | Plateau sign | $`m`$ | $`E`$ | $`\int P`$ | Analytic $`K`$ | Scale-price $`K`$ | Analytic $`\mathcal{P}''(0)`$ | Jet $`\mathcal{P}''(0)`$ |
|---|---|---|---|---|---|---|---|---|
| `64` | `1` | `1` | `43.11064923` | `4.440892099e-15` | `-0.01647949219` | `-0.01647949561` | `3866.643143` | `3866.637528` |
| `64` | `-1` | `1` | `43.11064923` | `7.105427358e-15` | `0.01647949219` | `0.0164794745` | `3866.921168` | `3866.915553` |
| `64` | `1` | `32` | `43.11064923` | `5.329070518e-15` | `-0.01647949219` | `-0.01647949661` | `-1033680.696` | `-1033680.704` |
| `64` | `-1` | `32` | `43.11064923` | `7.105427358e-15` | `0.01647949219` | `0.01647949838` | `-1033680.418` | `-1033680.426` |
| `112` | `1` | `1` | `43.11064923` | `5.329070518e-15` | `-0.01647949219` | `-0.01647949764` | `3866.643143` | `3866.643027` |
| `112` | `-1` | `1` | `43.11064923` | `5.329070518e-15` | `0.01647949219` | `0.01647948443` | `3866.921168` | `3866.921052` |
| `112` | `1` | `32` | `43.11064923` | `5.329070518e-15` | `-0.01647949219` | `-0.01647949863` | `-1033680.696` | `-1033680.698` |
| `112` | `-1` | `32` | `43.11064923` | `6.217248938e-15` | `0.01647949219` | `0.01647949635` | `-1033680.418` | `-1033680.42` |

**Table 13.** Decomposition of $`\mathcal{P}''(0)`$ (radial modulus, angular rotation, and static great-circle parts) and longitudinal kinetic susceptibility $`H`$ (`packet_353/raw/data.json`, `jobs` block). Across row signs $`+1 \to -1`$, $`H`$ shifts by exact $`+8/6`$ (i.e. $`H_+ - H_- = -8/6`$) with max susceptibility residual $`\le 8.413 \times 10^{-15}`$ and pure-stdlib static-part recomputation residual $`\le 2.566 \times 10^{-15}`$.

| $`n`$ | Plateau sign | $`m`$ | Radial modulus part | Angular rotation part | Static great-circle part | Kinetic susceptibility $`H`$ |
|---|---|---|---|---|---|---|
| `64` | `1` | `1` | `4839.77911` | `-1011.903734` | `38.76776725` | `904.1603695` |
| `64` | `-1` | `1` | `4840.057135` | `-1011.903734` | `38.76776725` | `905.4937029` |
| `64` | `1` | `32` | `4839.77911` | `-1038559.243` | `38.76776725` | `904.1603695` |
| `64` | `-1` | `32` | `4840.057135` | `-1038559.243` | `38.76776725` | `905.4937029` |
| `112` | `1` | `1` | `4839.77911` | `-1011.903734` | `38.76776725` | `904.1603695` |
| `112` | `-1` | `1` | `4840.057135` | `-1011.903734` | `38.76776725` | `905.4937029` |
| `112` | `1` | `32` | `4839.77911` | `-1038559.243` | `38.76776725` | `904.1603695` |
| `112` | `-1` | `32` | `4840.057135` | `-1038559.243` | `38.76776725` | `905.4937029` |

**Table 14.** Uniformly weak $`\zeta = 0.1`$ re-compensated zero-pressure family (`packet_353/raw/data.json`, `bounds` block), verifying $`\max e = 1/\sqrt{1 - 0.01(63/64)} - 1 < 1/6`$, $`K > 0`$, $`K/E \to 3`$, and both $`L_2`$ bounds ($`-32 L_2 \le K - 6\int P - 3E \le 12 L_2`$ and $`K \ge (3 - 18\delta)E + 4 L_2`$). Max residuals: pair zero pressure $`\le 4.441 \times 10^{-15}`$, integrated $`L_2`$ identity $`\le 7.405 \times 10^{-14}`$, original-data cross-check $`\le 1.066 \times 10^{-14}`$, weak-maximum exactness `0`.

| $`n`$ | Plateau sign | $`m`$ | $`E`$ | $`L_2`$ | $`\max e`$ | $`K`$ | $`K/E`$ |
|---|---|---|---|---|---|---|---|
| `64` | `1` | `1` | `0.2090945864` | `0.0003377154299` | `0.00495851295` | `0.621761565` | `2.973589971` |
| `64` | `-1` | `1` | `0.2090938607` | `0.0003374722902` | `0.00495851295` | `0.6217666271` | `2.9736245` |
| `64` | `1` | `32` | `0.2090945864` | `0.0003377154299` | `0.00495851295` | `0.621761565` | `2.973589971` |
| `64` | `-1` | `32` | `0.2090938607` | `0.0003374722902` | `0.00495851295` | `0.6217666271` | `2.9736245` |
| `112` | `1` | `1` | `0.2090945864` | `0.0003377154299` | `0.00495851295` | `0.621761565` | `2.973589971` |
| `112` | `-1` | `1` | `0.2090938607` | `0.0003374722902` | `0.00495851295` | `0.6217666271` | `2.9736245` |
| `112` | `1` | `32` | `0.2090945864` | `0.0003377154299` | `0.00495851295` | `0.621761565` | `2.973589971` |
| `112` | `-1` | `32` | `0.2090938607` | `0.0003374722902` | `0.00495851295` | `0.6217666271` | `2.9736245` |

---

## 6. Tier III — Exclusions, Sealed Mid-Run Corrections, and `OPEN` Ledger

### 6.1 Exclusions (`REJECTED.md`) and Sealed Mid-Run Corrections

Every exclusion recorded across `packet_350..353/REJECTED.md` (`22` items total) and every sealed mid-run diagnostic/correction is preserved verbatim in scope:

- **Package 350 (`7` exclusions, `packet_350/REJECTED.md`):**
  1. One cannot interchange "on every slice for most colours" and "for most colours over the whole interval"; the latter requires the time-accumulated total-variation estimate `HISTORY.md (11)`.
  2. One flat disk coordinate corresponds to two antipodal spherical cap points; in spherical orientation a minus sign separates them, and the summed signed area does not determine the branch count, individual signs, or individual branch areas.
  3. Neither the absence of critical events nor ordinary regularity of the exact pole guarantees the window sign on that pole: in `POLE.md (13)–(15)` high multiplicity compensates small scale, and in Theorem 2.2(2) (omitted `ONE.md (19)–(20)`) a single regular loop suffices when the reserve is small.
  4. Letting the colour-window width shrink to zero at fixed error in `SECTION.md (5)` is invalid; uniformity in time and scale is essential in the submersion condition `TRACE.md (18)`.
  5. Level-set speed $`v_{\mathrm{lev}}`$ can grow without comparable work-transport speed, and identical initial divergence-free momentum readouts do not determine $`v_{\mathrm{lev}}`$.
  6. The sign of the geometric moment does not determine the sign of $`Q_3`$, and neither agreement nor sign reversal of these readouts establishes an autonomous carrier.
  7. Contour differences along initial velocities are not a time-evolved PDE solution.
  - *Sealed mid-run corrections (Package 350):* (a) In the initial draft quadrature for $`J`$, restricting the geometric impulse integral itself (rather than its curl) to the core omitted the exterior equatorial gradient and yielded `+5.846` instead of `-287.282`; restricting only the curl (which vanishes identically outside the core) repaired both the sign and full accuracy. (b) Minor editorial wording clarification in `POLE.md` (first derivative of the second component in $`z`$; formula $`\partial_z f_2 = 1`$ and proof unchanged).

- **Package 351 (`5` exclusions, transcribed cleanly from omitted `packet_351/REJECTED.md`):**
  1. Uniqueness of a local charge sign from translation/homothety invariance and agreement of forward and backward acoustic forecasts is refuted in the leading limit by `SIGN.md`; opposite signs across window shapes have a strict gap and persist on finite data (exact plateau constancy at finite amplitude is not claimed).
  2. Large linear phase transit cannot be subtracted as a superposition of two nonlinear solutions; the filter `FILTER.md (3)` eliminates only homogeneous linear acoustic contributions, while positive shell work and the interior stress source can change the readout and are not individually conserved currents.
  3. Small net change over time does not certify small boundary exchange; sign reversal in a small window does not certify reversal of total charge; and a nonzero filtered readout does not certify an autonomous body.
  4. The aspect-ratio formula `SIGN.md (11)` uses open three-dimensional space, a fixed rotor, a pure transverse neutral start, and a specific limit order; it does not determine the sign of a strong nonlinear loop, and grid comparisons of observables do not reconstruct missing exterior acoustic shells (see mid-run note below).
  5. Neither masses, quantization, nor external charge-selection rules were introduced.
  - *Sealed mid-run note (Package 351):* An optional `0.001` threshold for Richardson-extrapolated early-slope comparison on an omitted external-archive series (not part of the preregistered pure-PDE acceptance tolerances and excluded from this monograph) was not met and therefore explicitly rejected rather than accepted; all preregistered pure-PDE tolerances passed cleanly.

- **Package 352 (`5` exclusions, `packet_352/REJECTED.md`):**
  1. Equality of initial energy and momentum densities does not imply equality of internal motions even when the entire initial map, stress tensor, and global budgets coincide; full local vectors $`q`$ generally differ from $`\tau_0`$.
  2. There is no separate charge conservation law per observer: in `RAY.md (5)` independence from $`r`$ of $`j_3`$ coexists with nonzero divergence, whereas in `CUT.md (14)` azimuthal independence gives zero divergence; the surface-area measure is essential.
  3. Under `CUT.md (14)` the axial density and its full history never detect the azimuthal circulation; sign relative to a fixed orientation does not create two disconnected state classes, as integer $`m`$ labels only the winding of nonzero $`\Pi`$ on the chosen loop and passage through $`\Pi = 0`$ is lawful.
  4. The global future theorem `RAY.md (11)` relies on infinite transverse support; for compact data it transfers only into a causally protected window for a finite time, and no general global regularity theorem for strong 3D data is proved here.
> [Line omitted in this extract.]
  - *Sealed mid-run corrections (Package 352):* (a) In the cumulative interval sums, repairing the vector summation axis and the composite Simpson factor from $`h/6`$ to $`h/3`$ eliminated a `0.2071` energy residual in the $`k = 0`$ test, and the missing $`Y`$ column was restored in the $`k \mapsto -k`$ reversal check (the RK4 integrator itself was unchanged). (b) Direct unsplit quadratures of the positive and negative parts of $`m_3`$ at $`n = 48, 80`$ differed by $`\approx 4.03 \times 10^{-5}`$ across the non-smooth zero locus $`m_3 = 0`$; locating the unique root by 50-step bisection and splitting the quadrature at $`n = 32, 56`$ reduced the two-grid discrepancy below $`3 \times 10^{-9}`$ (with both original unsplit rows retained in Table 9). (c) A third step $`h = 0.005`$ was added to the cut-flux check to eliminate both linear and quadratic step errors via $`(D_{0.02} - 6 D_{0.01} + 8 D_{0.005})/3`$.

- **Package 353 (`5` exclusions, `packet_353/REJECTED.md`):**
  1. Spatial averaging on a single slice is not time averaging or stationary-ensemble averaging; isotropy applies to one-point spatial-index statistics, not spatial correlations or target axes.
  2. Zero mean pressure does not fix the sign of the canonical dilation curvature $`K`$ in general strong data, nor does it require pointwise zero pressure; disjoint regions of one map cancel each other.
  3. Opposite signs of $`K`$ are achieved at matched moments through second order, not matched full one-point distributions; when the entire one-point distribution of local states coincides, all frozen affine canonical energies coincide, yet free pressure accelerations $`\mathcal{P}''(0)`$ can still have opposite signs.
  4. Positive instantaneous dilation curvature is not stability, negative curvature on a nonstationary start does not yield a growth rate, initial contraction of $`I(t)`$ does not prove localization, the threshold $`V^2 = 1/3`$ governs the kinetic coefficient in `RELEASE.md (5)`, and the limit $`1/3`$ in `BOUND.md (14)` belongs to canonical dilation rather than wave propagation.
  5. Only short-time smooth separation, initial jets, and quadratures are proved/verified; saturation times, far fields, and genuine dispersion of a free probe remain outside this work.
  - *Sealed mid-run note (Package 353):* All four sign combinations were achieved on the first run ($`M = 32`$, $`m \in \{1, 32\}`$) with zero mid-run failures.

### 6.2 Complete `OPEN` Ledger (Table 15)

**Table 15.** Complete consolidated `OPEN` ledger (`13` open problems transcribed verbatim in scope from `packet_350..353/OPEN.md`, all four of which are bundled verbatim inside `PAPER_XCIII_PRIMARY_INPUTS.zip`).

| ID | Pkg | Archive Source | Concise Pure-PDE Open Problem Statement | Status |
|---|---|---|---|---|
| `OPEN-350.1` | 350 | `packet_350/OPEN.md` | Does the polar remainder integral $`T_X`$ remain sufficiently small on a natural large loop up to $`R^2/\log R`$ conditional on smoothness (separately measuring geometric and dynamic terms, contributions by $`\rho`$ bands at two resolutions, and transport of a fixed colour set)? | `OPEN` |
| `OPEN-350.2` | 350 | `packet_350/OPEN.md` | Can the absolute relative-flux time integral in the temporal variation bound be tightened at long times by exploiting signed cancellations along individual contours? | `OPEN` |
| `OPEN-350.3` | 350 | `packet_350/OPEN.md` | At large moment-to-work ratio, can a **single** regular loop still reverse sign rapidly without near-degeneracy of the surrounding colour family, and what occurs when submersion margin fails only on nearby colours while the pole itself stays regular? | `OPEN` |
| `OPEN-350.4` | 350 | `packet_350/OPEN.md` | For the north-pole-vanishing gradient-pulse perturbation $`\Pi = q_b K + f(Z)(e_3 - Z N)`$ (whose initial Jacobian rate is $`-f(1)\,\mathrm{tr}\,C/h`$), what is the first nonzero difference in contour motion after two matching initial derivatives? Long-time retention of work and charge excess by a single filament remains separate. | `OPEN` |
| `OPEN-351.1` | 351 | `packet_351/OPEN.md` | Execute the joint discriminating test recording two nested masks of distinct aspect ratios, full fields on two separated acoustic shells, boundary flux history, independent work-center speed, and late fixed-width emptying at multiple delays and widths. | `OPEN` |
| `OPEN-351.2` | 351 | `packet_351/OPEN.md` | Can measured stresses alone bound the contribution of an arbitrary multi-wavevector dispersive transverse packet without assuming a single carrier $`k`$, including cross-terms with a strong core? | `OPEN` |
| `OPEN-351.3` | 351 | `packet_351/OPEN.md` | Establish explicit higher-order error control in $`(\varepsilon, L)`$ for the full nonlinear PDE, and determine whether a localized configuration of positive work and bounded diameter can retain a consistent charge excess after waves depart. | `OPEN` |
| `OPEN-352.1` | 352 | `packet_352/OPEN.md` | Break simultaneous azimuthal/target symmetry in the circulating class (e.g. $`m\varphi \mapsto m\varphi + \varepsilon\sin(l\varphi)`$, $`l > \lvert m\rvert`$) at matched initial $`(e, S, T, Q)`$ and determine beyond $`O(\varepsilon\delta^3)`$ whether a net through-circulation persists once local accumulations appear. | `OPEN` |
| `OPEN-352.2` | 352 | `packet_352/OPEN.md` | Determine the late-time fate of a compactly truncated equivariant patch after boundary arrival: escape beyond a fixed rapidity horizon versus work retention inside a shrinking comoving volume. | `OPEN` |
| `OPEN-352.3` | 352 | `packet_352/OPEN.md` | Determine which expanding-observer exchange and asymptotic-wave properties survive if smooth extension of the field all the way to the light-cone vertex is required. | `OPEN` |
| `OPEN-353.1` | 353 | `packet_353/OPEN.md` | Does stationary single-map statistics (e.g. cycle-averaged variation with free period adjustment, including phase-endpoint terms) force consistency between canonical dilation curvature and dynamical pressure response? | `OPEN` |
| `OPEN-353.2` | 353 | `packet_353/OPEN.md` | Determine the sharp positivity region for $`K`$ at $`\int P = 0`$ (tightening the sufficient uniform ceiling $`\max e \le 1/6`$) and test realizability of extremal $`L_2`$ moments by a single smooth map. | `OPEN` |
| `OPEN-353.3` | 353 | `packet_353/OPEN.md` | Reconstruct the genuine long-wavelength linearized operator on a genuinely stable inhomogeneous medium including internal-direction relaxation and non-constant probe gradients, distinguishing real propagation branches from the arithmetic average $`\langle -d_{\mathrm{det}} g^{-1}\rangle`$. | `OPEN` |

---
