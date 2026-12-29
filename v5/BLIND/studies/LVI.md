# Study LVI

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, and Verification Architecture

All dynamical, variational, spectral, and topological results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$) specialized to the quiet uniform vacuum ($`a = 0, b = 1`$):

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(1)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad N(t, x) \in S^2 \subset \mathbb{R}^3,
```

with parameter $`\alpha \ge 0`$ (benchmarked numerically across $`\alpha \in \{0, 0.003095, 0.04, 1\}`$). Denoting orthonormal spatial derivatives by $`B_i = \partial_i N`$ ($`i = 1, 2, 3`$), velocity by $`u = \partial_t N`$, tangent-plane spacetime matrix $`M_{\mathrm{st}} = I + \sum_i B_i B_i^{\mathsf{T}} - u u^{\mathsf{T}}`$ with determinant $`D = \det M_{\mathrm{st}}`$, and induced spacetime metric $`G = \eta + dN^{\mathsf{T}} dN`$ ($`\det(-G) = D`$), the canonical momentum, Noether $`SO(3)`$ charge density and spatial current, energy density, momentum density, and stress tensor on the admissibility domain $`D > 0`$ are

```math
f(D) = 2 F'_\alpha(D) = \frac{D^{-1/2} + 2\alpha}{1 + 2\alpha}, \qquad \Pi = f(D)\,\mathrm{adj}(M_{\mathrm{st}})\,u, \qquad q = N \times \Pi, \qquad j_i = -f(D)\,N \times \bigl(\mathrm{adj}(M_{\mathrm{st}})\,B_i\bigr),
```

```math
e = \Pi \cdot u - \mathcal{L}_\alpha, \qquad p_i = -\Pi \cdot B_i, \qquad \partial_t q + \partial_i j_i = 0, \qquad \partial_t e + \partial_i p_i = 0, \qquad F_{xt} = N \cdot (N_x \times N_t).
```

Across Packages **202–205**, two topological regimes are studied without ever adding external potentials, stabilizing terms, or in-flight projections:
- **Zero-Hopf planar, 3D diagonal, and finite-aperture sectors (Packages 202–204):** $`H = 0`$, quiet exterior vacuum $`N \to e_3`$, combining exact 1D/3D analytical theorems with V100 FP64 evolutions (53 releases in Package 202, 165 releases in Package 203, 51 axisymmetric 3D + 7 planar source + 2 quadrature/exact suites in Package 204).
- **Transverse degree-$`2`$ periodic medium and longitudinal closure (Package 205):** $`\mathbb{R} \times T^2`$ and $`S^1_L \times T^2`$ with fixed Eisenstein transverse 2-torus of degree $`d = (4\pi)^{-1}\int N \cdot (N_y \times N_z)\,dy\,dz = 2`$, together with quiet-sector $`\mathbb{R}^3`$ no-go bounds and 10 high-precision primary JSON certificate suites (`exchange`, `wrong-phase`, `bloch`, `restricted`, `probe`, `neutral`, `soft`, `ratio`, `loop`, `erase`).

Throughout this monograph:
- **Tier I (Continuum Theorems):** Exact algebraic identities, pointwise/integral bounds, variational coercivity proofs, retarded radiation functionals, and topological invariants derived strictly from the unmodified action with complete hypotheses.
- **Tier II (Verified Certificates, Tables 1–8):** Every numeric token in every row and column of Tables 1–8 is sign-sensitively bound by `verify_paper_lvi.py` directly against primary JSON certificates inside `PAPER_LVI_PRIMARY_INPUTS.zip`, with strict outward-only rounding (`floor` on lower bounds, `ceil` on upper bounds) for certified brackets and upper-margin inequalities.
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 9):** Every rejected numerical control, falsified preliminary formula, and remaining open PDE/variational problem across Packages 202–205 is documented explicitly with verified `packet_202..205/` archive provenance.

---

<a id="p202"></a>
## 2. Neutral-Cycle Noether Currents, Exact Finite-Time Planar Splitting, and 3D Diagonal-Mode Transport (Package 202)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Finite-Region Noether Charge Bound, Periodic Neutral Helix Rocking Cycle, Transverse Floquet Instability, and Planar Null-Wave Vector-Area Identity).**
*Consider smooth solutions of the quiet determinantal $`S^2`$ action ($`a = 0, b = 1, \alpha \ge 0`$) on $`D > 0`$:*
1. *(Finite-region Noether charge bound.) Writing $`A = \det(I + \sum_i B_i B_i^{\mathsf{T}})`$, $`C_{\mathrm{sp}} = \mathrm{adj}(I + \sum_i B_i B_i^{\mathsf{T}})`$, $`u^{\mathsf{T}} C_{\mathrm{sp}} u = A - D`$, and $`I \le C_{\mathrm{sp}} \le A I`$, the root density obeys $`e_0 + 1 = A/\sqrt{D} \ge \lvert\Pi_0\rvert`$ and the normalized linear density $`(D - 1)/2`$ obeys $`e_1 + \tfrac{1}{2} = \tfrac{1}{2}(A + u^{\mathsf{T}} C_{\mathrm{sp}} u) \ge \lvert\Pi_1\rvert`$. By convex combination, on every measurable region $`\Omega`$,*

```math
\lvert Q_\Omega\rvert \le E + \frac{1 + \alpha}{1 + 2\alpha}\,\lvert\Omega\rvert.
```

   *Hence a strictly nonzero average net Noether inflow per cycle into a fixed finite spatial region cannot persist indefinitely at finite total energy $`E`$ (though this bound does not exclude a finite-time transient remnant).*
2. *(Exact neutral helix rocking cycle and transverse Floquet instability.) On a flat torus of longitudinal period $`2\pi/\lvert k\rvert`$, the ansatz $`N = (\sin h(t)\cos kx, \sin h(t)\sin kx, \cos h(t))`$ is an exact reduction for every $`\alpha \ge 0`$, with $`D = B(1 - \dot h^2)`$, $`B = 1 + k^2\sin^2 h`$, and specific energy*

```math
e = \frac{1}{1 + 2\alpha}\left[\frac{\sqrt{B}}{\sqrt{1 - \dot h^2}} - 1 + \alpha\bigl(B(1 + \dot h^2) - 1\bigr)\right].
```

   *For any turning angle $`0 < h_0 < \pi/2`$ released from rest, $`h(t)`$ oscillates periodically between $`\pm h_0`$ in finite period $`T = 4\int_0^{h_0} dh/\lvert\dot h\rvert`$ with exact return of both $`N`$ and $`\Pi`$, pointwise $`P = 0`$, integrated $`Q = 0`$ (pointwise $`q_3 = 0`$), and vanishing spacetime area integral $`\int_0^T F_{xt}\,dt = \int_0^T (-k\sin h\,\dot h)\,dt = 0`$, yet strictly nonzero integrated axial spatial current*

```math
I_3 = \int_0^T j_x^3\,dt = -k\int_0^T f(D)\,(1 - \dot h^2)\sin^2 h\,dt \neq 0, \qquad I_3 = -\pi\,\mathrm{sgn}(k)\,h_0^2 + O(h_0^4) \quad (h_0 \to 0).
```

   *Reversing $`k \mapsto -k`$ reverses $`I_3`$ at identical $`E, T, P = 0, Q = 0`$; there is no integer quantization of $`I_3`$ (varying $`k`$ at fixed $`\lvert k\rvert\sin h_0`$ and fixed $`e`$ changes $`I_3`$). At $`\alpha = 0`$ with $`d = \sin^2 h_0`$ and $`B_H = 1 + k^2 d`$, exact elliptic integrals give $`T = 4\sqrt{B_H}\,K(\sqrt{d})/\lvert k\rvert`$ and $`I_3 = -4\,\mathrm{sgn}(k)[K(\sqrt{d}) - \mathcal{E}(\sqrt{d})]`$. For every $`\alpha \ge 0`$ and $`k \neq 0`$, monotonicity of the energy-period relation gives $`T_e > 0`$; allowing transverse dependence $`h(t, y_1)`$ with wavenumber $`p`$ gives the exact linearized monodromy trace*

```math
\mathrm{tr}\,\mathcal{M}_p = 2 + p^2 T_e \int_0^T C_{\mathrm{fl}} v^2\,dt + O(p^4) > 2, \qquad C_{\mathrm{fl}} = 2 F'(D) B > 0,\quad v = \dot h,
```

   *proving transverse Floquet instability of the filled rocking cycle whenever sufficiently small nonzero $`p`$ are admitted (a small transverse torus can omit unstable $`p`$; this proof applies to the filled rocking cycle and does not transfer automatically to four-diagonal modes or $`H = 2`$). In addition, the static equator $`h = \pi/2`$ carries a steady current with no distinguished period.*
3. *(Planar null-wave vector-area transfer and three-way separation of diagnostics.) For any smooth planar null wave $`N = n(x - ct)`$ ($`c = \pm 1`$) equal to the vacuum pole $`e_3`$ outside a compact interval, $`M_{\mathrm{st}} = I, D = 1, f = 1, u = -c n'`$, giving exact*

```math
e = \lvert n'\rvert^2, \qquad p_x = c e, \qquad q = -c\,n \times n', \qquad j_x = c q, \qquad F_{xt} = 0, \qquad Q_{\mathrm{pulse}} = -c\oint n \times dn = -2c\int_{\mathcal{S}} n\,dS.
```

   *Thus scalar swept area of a single arrow, spacetime integral of $`F_{xt}`$, and vector Noether transfer $`Q_{\mathrm{pulse}}`$ are three distinct operations: attaching two equally oriented small circles around antipodal poles cancels vector area while adding scalar area (and rescaling length restores $`E`$), while taking $`N = (\sin h, 0, \cos h)`$ ($`h`$ smooth, even, compact) with $`N_t = \pm \kappa_0 h' e_2`$ ($`\lvert \kappa_0 h'\rvert < 1`$, real amplitude $`\kappa_0`$) varies instantaneous $`F_{xt} = \pm \kappa_0 h'^2`$ at identical $`E, P = 0, Q = 0`$ and zero initial axial current $`j_x^3 = 0`$.*

**Theorem 2.2 (Exact Finite-Time Planar Splitting, Global Rest-Start Smoothness at $`\alpha = 0`$, and 3D Four-Diagonal Frequency-Shift & Slow-Manifold Integrals).**
1. *(Exact finite-time planar splitting for all $`\alpha \ge 0`$.) On the quiet planar line (per unit transverse area) with initial derivatives supported in $`[L, R]`$, constant exterior limits, total energy $`E`$, and momentum $`P`$ ($`p = -\Pi \cdot N_x`$, positive for right-moving waves), set*

```math
t_* = \frac{R - L + E}{2}, \qquad x_* = \frac{R + L + P}{2}.
```

   *If a smooth solution with $`D > 0`$ exists up to $`t_*`$ inclusive, then for $`X = N_t + N_x`$, $`Y = N_t - N_x`$, $`D = 1 - X \cdot Y - \tfrac{1}{4}\lvert X \wedge Y\rvert^2`$, and $`\theta = (1 + 2\alpha)^{-1}`$, the energy-weighted linear system $`(1 + C)\nabla_t X + (C - 1)\nabla_x X = G`$ ($`C = \tfrac{1}{4}[\lvert Y\rvert^2 I - (1 - \theta) Y Y^{\mathsf{T}}]`$, $`\lvert G\rvert \le C_T\lvert X\rvert`$) forces $`X \equiv 0`$ to the right of the characteristic boundary $`r(t)`$ from $`R`$ moving at maximal eigenvalue speed $`(\lvert Y\rvert^2/4 - 1)/(\lvert Y\rvert^2/4 + 1)`$, and symmetrically $`Y \equiv 0`$ to the left of $`w(t)`$ from $`L`$. In the monotone energy-length coordinate*

```math
\xi(t, x) = x + \int_{-\infty}^x e(t, z)\,dz, \qquad \xi_x = 1 + e > 0, \qquad \xi_t = -p,
```

   *one has $`\xi(t, r(t)) = R + E - t`$ and $`\xi(t, w(t)) = L + t`$ **exactly**. The two boundaries meet at $`(t_*, x_*)`$: for all $`t \ge t_*`$, the solution continues smoothly as two free unidirectional null waves ($`N_t + N_x = 0`$ for $`x \ge x_* + (t - t_*)`$, $`N_t - N_x = 0`$ for $`x \le x_* - (t - t_*)`$) carrying $`E_R = (E + P)/2`$, $`E_L = (E - P)/2`$, $`Q_R = -\int_{x_*}^\infty N \times N_x\,dx`$, separated by an empty expanding vacuum gap $`\lvert x - x_*\rvert < t - t_*`$ with constant arrow $`n_*`$, $`D = 1`$, and $`e = p = q = j = 0`$. Thus $`t_*`$ is an exact upper bound for complete separation (excluding any eternally regular planar trapped remnant in vacuum, while permitting shifted constant vacuum orientation $`n_* \neq e_3`$; for $`\alpha > 0`$, smoothness up to $`t_*`$ is an explicit hypothesis).*
2. *(Global smoothness from pointwise rest at $`\alpha = 0`$.) For $`\alpha = 0`$ and $`\Pi(0, x) = 0`$ ($`N_t = 0`$), parameterizing the initial graph $`(X_0(\sigma), n_0(\sigma))`$ by arclength in $`\mathbb{R} \times S^2`$ gives $`c(\sigma) = X_0'(\sigma) = (1 + \lvert N_x\rvert^2)^{-1/2} \ge c_* > 0`$. The exact conformal graph representation*

```math
X(t, \sigma) = \frac{X_0(\sigma + t) + X_0(\sigma - t)}{2}, \qquad \nabla_+ n_- = \nabla_- n_+ = 0, \qquad \lvert n_\pm\rvert^2 = 1 - c(\sigma \pm t)^2,
```

   *preserves $`X_\sigma \ge c_* > 0`$ and $`D = (X_\sigma^2 + \lvert n_\sigma\rvert^2)^2 / X_\sigma^2 \ge c_*^2 > 0`$ on every finite time interval, proving global smoothness through $`t_*`$ (with graph length $`R - L + E`$ independently reproducing $`t_*`$). For a finite active segment $`h(0, x) = H`$ on $`\lvert x\rvert \le W`$ from rest, causality reproduces the exact periodic helix rocking inside $`\lvert x\rvert + t < W`$, transferring $`I_3(T)`$ into $`x > 0`$ before the edge signal arrives, after which all remaining charge escapes in the two outgoing profiles.*
3. *(3D four-diagonal quartic frequency shift and slow-manifold cycle integral.) For $`l > 0`$ and the exact single-scalar reduction $`N = (\sin h\cos lx, \sin h\sin lx, \cos h)`$ with $`h = h(t, y, z)`$, $`X_h = h_y^2 + h_z^2 - h_t^2`$, $`D = (1 + l^2\sin^2 h)(1 + X_h)`$, and $`h(0) = \epsilon\cos ly\cos lz, h_t(0) = 0`$ (four diagonals $`(l, \pm l, \pm l)`$, $`H = 0, P = Q = 0`$), the time integral over one fast period ($`T_{\mathrm{fast}} = 2\pi/(\sqrt{3}\,l)`$) of the cross-section-averaged axial flux is $`\mathcal{P}_x^3 = -\pi\epsilon^2/(4\sqrt{3}) + O(\epsilon^4)`$ (while the time-averaged mean axial flux has leading term $`-l\epsilon^2/8 + O(\epsilon^4)`$; both reverse sign by $`\mathrm{sgn}(l)`$ for $`l < 0`$), and averaging the quartic density $`L_4 = \tfrac{1}{6} l^2 h^4 - \tfrac{1}{2} l^2 h^2 X_h + \tfrac{1}{8}\theta(X_h + l^2 h^2)^2`$ gives the corrected secular frequency-shift coefficient (fixing an initial scale-factor omission in $`\langle h^2 X_h\rangle`$ hidden at $`l = 1`$; a secular prediction, not a periodic-orbit existence proof)*

```math
\omega^2 = 3 l^2 - B\epsilon^2 + O(\epsilon^4), \qquad B = \frac{9 l^2 + 9 l^4 + 69\theta l^4}{32}, \qquad \theta = \frac{1}{1 + 2\alpha}.
```

   *Leaving the single-scalar ansatz for the general 32-coefficient two-component four-diagonal slow-manifold reduction $`N_\perp = \epsilon h`$, $`N_3 = \sqrt{1 - \epsilon^2\lvert h\rvert^2}`$ ($`T = \sqrt{3} l t`$, $`h = x_0 h_0 - y_0 J h_0 + p h_1 - q J h_1`$ with $`h_0 = (U\cos T, V\sin T)`$, $`h_1 = (A\cos T, B_0\sin T)`$ formed by applying $`[[1, \tilde{d}], [-\tilde{d}, 1]]/\sqrt{1 + \tilde{d}}`$ for mode-mixing parameter $`\tilde{d} \in \{0, 1\}`$ to $`(L_0\cos lz, M_0\sin lz)`$ and $`(L_0\sin lz, M_0\cos lz)`$, $`L_0 = \cos lx\cos ly`$, $`M_0 = \sin lx\sin ly`$), define the slow coordinates $`r = (x_0, y_0, p, q)`$, $`S = \lvert r\rvert^2`$, $`\mathcal{X} = x_0 p + y_0 q`$, $`\mathcal{Y} = x_0 q - y_0 p`$, and $`\mathcal{Z} = (x_0^2 + y_0^2 - p^2 - q^2)/2`$. The averaged quartic Hamiltonian takes the exact form $`F = 8 A_4 = g S^2/4 + (u \mathcal{X}^2 - v \mathcal{Y}^2)/2`$ (where $`g, u, v`$ are exact rational functions of $`l^2`$ and $`\kappa = (1 + 4\alpha)/(1 + 2\alpha)`$ verified on both 5-node and 7-node quadratures in `shell.json`, with $`u > 0`$ for all $`l > 0, \kappa \in [1, 2)`$ and $`v > 0 \iff l^2 > 9/(49 - 15\kappa)`$); for $`l > 0`$, $`\tilde{d} = 1`$, and $`u, v > 0`$ on the rotating level $`u \mathcal{X}^2 - v \mathcal{Y}^2 < 0`$, the leading slow-cycle current integral per unit area is*

```math
I_{\mathrm{slow}} = -\frac{8\pi\sqrt{3}}{\sqrt{\bigl[(49 - 15\kappa) l^2 - 9\bigr]\bigl[(55 - 13\kappa) l^2 - 7\bigr]}},
```

   *which reverses sign under orientation reversal (or $`l \mapsto -l`$), vanishes on rocking levels $`u \mathcal{X}^2 - v \mathcal{Y}^2 > 0`$, and ceases to apply for $`l^2 \le 9/(49 - 15\kappa)`$ where $`v \le 0`$.*

### Tier II — Primary-Verified Data Tables (Package 202)

#### Table 1. Package 202: Periodic Neutral Helix Rocking Cycles (`cycles.json`), Finite-End Releases (`t = 24`), and Late-Time Vacuum Controls (`t = 30`)

| Series / Run (`packet_202/raw/`) | Parameters ($`\alpha, k, p`$ or Setup) | Period $`T`$ / Energy $`E`$ | Cyclic & Half-Line Current $`I_3`$ | Floquet Instability / Late-Window Remnant |
|---|---|---|---|---|
| `cycles` ($`\alpha = 0, k = 1, n = 512`$) | $`h_0 = 0.5`$, $`p = 0 / 0.01 / 0.02`$ | $`T = 7.430176`$, err $`I_3 = 3.715\mathrm{e}{-10}`$ | $`I_3 = -0.795106`$ | $`\mathrm{tr}\,\mathcal{M}_p - 2`$: `-1.695e-09` / `+0.000884351` / `+0.0035351`; $`c_{p^2} = 8.845447`$ |
| `cycles` ($`\alpha = 0.003095, k = 1, n = 512`$) | $`h_0 = 0.5`$, $`p = 0 / 0.01 / 0.02`$ | $`T = 7.428202`$, err $`I_3 = 3.723\mathrm{e}{-10}`$ | $`I_3 = -0.795271`$ | $`\mathrm{tr}\,\mathcal{M}_p - 2`$: `-1.688e-09` / `+0.000882649` / `+0.00352829`; $`c_{p^2} = 8.828430`$ |
| `cycles` ($`\alpha = 0.003095, k = 2, n = 512`$) | $`h_0 = 0.5`$, $`p = 0 / 0.01 / 0.02`$ | $`T = 4.638194`$, err $`I_3 = 2.111\mathrm{e}{-10}`$ | $`I_3 = -0.795813`$ | $`\mathrm{tr}\,\mathcal{M}_p - 2`$: `-5.656e-09` / `+0.000647474` / `+0.0025898`; $`c_{p^2} = 6.474892`$ |
| `bare0` / `bare1` / `bare2` ($`t = 24`$) | $`\lvert x\rvert \le 8, r = 2`$, $`\alpha = 0.003095`$ | $`E = 2.115285 / 2.115286 / 2.115286`$ | $`I_3(T) = -0.795271`$, $`I_3(24) = -1.045755`$ | $`E_{\mathrm{win}}`$: `1.267e-06` / `1.878e-09` / `1.902e-09`; $`Q_{3,\mathrm{win}}`$: `3.943e-09` (`bare1`) |
| `flip1` / `root1` ($`t = 24`$) | $`k = -1`$ / $`\alpha = 0`$ ($`m = 32`$) | $`E = 2.115286 / 2.114557`$ | $`I_3(T) = +0.795271 / -0.795106`$; $`I_3(24) = +1.045755 / -1.045540`$ | $`E_{\mathrm{win}}`$: `1.878e-09` / `1.889e-09`; $`Q_{3,\mathrm{win}}`$: `-3.943e-09` / `+4.049e-09` |
| `half0` / `half1` ($`t = 24`$) | steeper edge ($`m = 16 / 32`$) | $`E = 3.734717 / 3.734836`$ | $`I_3(24) = -1.046727 / -1.046461`$ | $`E_{\mathrm{win}}`$: `8.760e-03` / `2.068e-06`; $`Q_{3,\mathrm{win}}`$: `-8.641e-04` / `-3.495e-08` |
| `short1` / `skew1` / `wide1` ($`t = 24`$) | $`W = 4`$ / skew / $`r = 4`$ ($`m = 32`$) | $`E = 1.243110 / 2.218321 / 2.205175`$ | $`I_3(24) = -0.571496 / -1.098877 / -1.142914`$ | $`E_{\mathrm{win}}`$: `5.510e-11` / `2.709e-07` / `1.299e-03` (`wide1` transient tail) |
| `latebare0` / `latebare1` ($`t = 30`$) | $`m = 16 / 32`$, ends `[6, 14]`, grow $`\lvert x\rvert \le 14`$ | $`Q_{3,L} = +1.045755`$, $`Q_{3,R} = -1.045755`$ | $`\int\lvert q_3\rvert_{\mathrm{ends}}`$: `5.015e-06` / `1.142e-07` | $`E_{\mathrm{grow}}`$: `3.821e-07` / `2.498e-10`; $`1 - N_3(0) = 1.417\mathrm{e}{-05}`$ (`latebare1`) |
| `lateroot1` / `latewide1` ($`t = 30`$) | $`\alpha = 0`$ / $`r = 4`$ ($`m = 32`$) | $`Q_{3,R} = -1.045540 / -1.142914`$ | $`\int\lvert q_3\rvert_{\mathrm{ends}}`$: `1.152e-07` / `1.277e-09` | $`E_{\mathrm{grow}}`$: `2.508e-10` / `1.954e-14`; $`1 - N_3(0) = 1.417\mathrm{e}{-05} / 4.770\mathrm{e}{-06}`$ |
| `lateskew0` / `lateskew1` ($`t = 30`$) | asymmetric edge ($`m = 16 / 32`$) | $`Q_{3,R} = -1.098877 / -1.098878`$ | $`\int\lvert q_3\rvert_{\mathrm{ends}}`$: `1.252e-04` / `1.868e-05` | $`E_{\mathrm{grow}}`$: `1.788e-04` / `5.104e-06`; open-trapezoid miss $`Q`$: `1.622e-05` / `9.120e-07` |

#### Table 2. Package 202: Exact Finite-Time Planar Splitting (`split*`) and 3D Four-Diagonal Fast/Slow Verifications (`fast*`, `slow*`, `rev*`, `rock*`)

| Run / Pair (`packet_202/raw/`) | Parameters / Grid | Exact $`(t_*, x_*)`$ or Scale $`l^2`$ | Primary Splitting or Current Observable | Refinement Convergence / Asymptotic Comparison |
|---|---|---|---|---|
| `split00` / `split01` / `split02` | $`\alpha = 0`$, $`P = 0`$, $`m = 16 / 32 / 64`$ | $`E = 0.866996`$, $`t_* = 5.933498`$, $`x_* = 0.500000`$ | forbidden sq: `7.726e-08` / `6.348e-11` / `4.805e-15` | $`E_{\mathrm{gap}}`$: `3.312e-08` / `3.467e-11` / `3.556e-15`; free defect: `3.543e-04` / `1.431e-05` / `3.122e-07` |
| `split12` / `split22` | $`\alpha = 0.003095 / 0.04`$, $`P = 0`$, $`m = 64`$ | $`E = 0.867266 / 0.870244`$, $`t_* = 5.933633 / 5.935122`$ | forbidden sq: `4.745e-15` / `3.457e-15` | $`E_{\mathrm{gap}}`$: `3.456e-15` / `2.247e-15`; free defect: `3.121e-07` / `3.112e-07` |
| `split30` / `split31` / `split32` | $`\alpha = 0.04`$, $`P = 1.030493`$, $`m = 16 / 32 / 64`$ | $`E = 1.184014`$, $`t_* = 6.092007`$, $`x_* = 1.015246`$ | forbidden sq: `1.507e-07` / `1.190e-10` / `5.505e-15` | $`E_{\mathrm{gap}}`$: `8.317e-08` / `7.787e-11` / `6.544e-15`; free defect: `4.669e-04` / `1.830e-05` / `4.010e-07` |
| `fast00` / `fast01` (2-amp ext.) | $`l^2 = 1.00`$, $`n = 11 / 15`$, $`\epsilon = 0.1, 0.05`$ | linear $`I_3/\epsilon^2 = -0.453450`$ | extrapolated $`I_3/\epsilon^2 = -0.453446 / -0.453446`$ | $`B_{\mathrm{ext}} = 2.705595 / 2.705460`$ vs. $`B_{\mathrm{corr}} = 2.705485`$ ($`B_{\mathrm{orig}} = 2.705485`$) |
| `fast10` / `fast11` (2-amp ext.) | $`l^2 = 0.75`$, $`n = 11 / 15`$, $`\epsilon = 0.1, 0.05`$ | linear $`I_3/\epsilon^2 = -0.453450`$ | extrapolated $`I_3/\epsilon^2 = -0.453447 / -0.453447`$ | $`B_{\mathrm{ext}} = 1.574664 / 1.574563`$ vs. $`B_{\mathrm{corr}} = 1.574570`$ (rejects $`B_{\mathrm{orig}} = 1.627304`$) |
| `slow00` / `slow01` / `slow02` | $`l^2 = 1.00`$, $`n = 9/11/9`$, steps `80/96/160` | $`t/T_0`$: `137.39320` / `137.39197` / `137.39065` | $`I_3`$: `-1.501270` / `-1.501271` / `-1.501268` | asymptotic `-1.476034`; strobe `137`: $`(\delta N, \delta\Pi) = (0.11600, 0.19951)`$ (`slow01`) |
| `rev1` / `rock1` | $`l^2 = 1.00`$, $`n = 11`$, reversed / rocking | $`t/T_0`$: `137.39197` / `151.28026` | $`I_3`$: `+1.501271` / `+0.000499` | asymptotic `+1.476034` / `0.000000`; `rock1` strobe `151`: $`(0.04161, 0.08015)`$ |
| `slow10` / `slow11` | $`l^2 = 0.75`$, $`n = 9 / 11`$, steps `80 / 96` | $`t/T_0`$: `192.81797` / `192.81494` | $`I_3`$: `-2.204047` / `-2.204045` | asymptotic `-2.172303`; strobe `193`: $`(0.11378, 0.17020)`$, $`\sigma = 1.116\mathrm{e}{-05}`$ (`slow11`) |

---

<a id="p203"></a>
## 3. Order-Sensitive Neutral Wave Collisions, Linearly Invisible Vacuum Memory, and Local $`S^2`$ Controllability (Package 203)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Exact Linear Transmission Matrix, Word-Reduction Reconstruction Criterion, Nonlinear Transparency at $`\alpha = 0`$, and Order-Sensitive Circular-Polarization Bounds).**
*On the quiet planar line ($`H = 0`$, per unit transverse area) with null coordinates $`u = t - x`$, $`v = t + x`$, consider a right-moving small meridional probe $`A(u)`$ (angle $`\epsilon f(u)`$ along tangent $`b`$) colliding with a disjoint left-moving finite-amplitude neutral wave $`B(v)`$ consisting of $`m`$ sequential smooth back-and-forth meridional excursions along unit tangent axes $`t_i`$ with angles $`h_i(v)`$ (flat ends, $`w_i = \int h_i'^2\,dv`$, $`d_i = \beta w_i`$, $`\beta = 2\alpha/(1 + 2\alpha)`$, $`E_B = \sum_i w_i`$, $`Q_A = Q_B = 0`$, trivial holonomy along every segment). All $`\epsilon \to 0`$ asymptotics hold for fixed smooth profiles, finite $`\alpha`$, and finite train length (justified on a common finite post-separation slice by boosted symmetric-hyperbolic local well-posedness with Hamiltonian Hessian symmetrizer; no uniform $`\epsilon`$ bound over growing train length or gradients is claimed):*
1. *(Exact linear transmission and word-reduction criterion.) In the parallel frame along $`B`$, the first variation $`N = B + \epsilon Z + O(\epsilon^2)`$ satisfies $`\partial_v Z + (\lvert B'\rvert^2 I - \beta B' B'^{\mathsf{T}})\partial_u Z = 0`$. After subtracting the common scalar delay $`\sum_i (w_i - d_i/2)`$, the Fourier transmission operator on $`e^{i\omega u}`$ is*

```math
U(\omega) = U_m \cdots U_1, \qquad U_i = \exp\bigl(i\omega d_i S_i / 2\bigr), \qquad S_i = 2 P_i - I, \qquad P_i = t_i t_i^{\mathsf{T}}.
```

   *Reducing the word by merging adjacent parallel axes ($`d_i + d_{i+1}`$), canceling adjacent orthogonal axes ($`\lvert d_i - d_{i+1}\rvert`$, keeping the larger), and deleting zero weights yields three exact statements: (a) an empty reduced list gives a pure scalar translation for every linear probe, whereas any nonempty reduced list admits a compact linearly polarized probe with strictly nonzero $`\lim_{\epsilon\to 0} Q_{3,R}/\epsilon^2`$; (b) the full frequency matrix $`U(\omega)`$ uniquely determines the reduced list of axis lines $`P_i`$ and weights $`d_i`$ via the rank-one top exponential coefficient $`P_m \cdots P_1`$ (while remaining strictly blind to segment splittings, canceled blocks, and axis signs $`t_i \mapsto -t_i`$); (c) the minimal carrier with scalar first-order delay ($`\sum_i d_i S_i = 0`$) and nontrivial $`U(\omega)`$ has length $`m = 3`$ (since two nonzero terms with $`d_1 S_1 + d_2 S_2 = 0`$ must be equal and orthogonal, canceling identically).*
2. *(Nonlinear transparency at $`\alpha = 0`$.) For $`\alpha = 0`$, the energy-length coordinate $`\sigma = x + \int_{-\infty}^x e\,dx`$ is conformal for the graph, giving $`t - x = u_0 + \int_{-\infty}^{v_0}\lvert B'\rvert^2`$ and $`t + x = v_0 + \int_{-\infty}^{u_0}\lvert A'\rvert^2`$, regular whenever $`\sup\lvert A'\rvert\sup\lvert B'\rvert < 1`$. On each rectangle of two meridional excursions, spherical wave-map invariance under reparameterization of each null angle (including back-and-forth return to zero) ensures that both profiles emerge identically up to the pure scalar work delay of the opposing wave, with identically zero charge separation and zero vacuum shift (this proof applies to back-and-forth meridional segments, not to arbitrary non-retracing closed loops).*
3. *(Fifth-order vs. third-order axial charge and sharp circular-polarization supremum.) For three equal-work segments ($`d = \beta w`$) probed along the $`0^\circ`$ azimuth ($`b = e_1, \varphi = 0`$), ordering $`M = (+60^\circ, 0^\circ, -60^\circ)`$ vs. $`R = (-60^\circ, 0^\circ, +60^\circ)`$ vs. $`F = (0^\circ, +60^\circ, -60^\circ)`$ vs. $`B = (-60^\circ, +60^\circ, 0^\circ)`$ with $`C(s) = \int f(u) f(u + s)\,du`$ gives exact limiting axial charges $`q_* = \lim_{\epsilon\to 0} Q_{3,R}/\epsilon^2 = \int_0^\infty \omega H_c(\omega, \varphi)\,d\mu(\omega)`$ (with spectral measure $`d\mu(\omega) = 2\lvert\widehat{f}(\omega)\rvert^2\,d\omega/(2\pi)`$):*

```math
q_M = \frac{\sqrt{3}}{32}\bigl[5 C'(d) - 4 C'(2d) + C'(3d)\bigr] = -\frac{\sqrt{3}}{32}\,d^5 \|f'''\|_2^2 + O(d^7), \qquad q_R = -q_M,
```

```math
q_F = \frac{\sqrt{3}}{8}\bigl[C'(2d) - 2 C'(d)\bigr] = +\frac{\sqrt{3}}{8}\,d^3 \|f''\|_2^2 + O(d^5), \qquad q_B = q_F - q_M,
```

   *where $`d \to 0`$ is taken after $`\epsilon \to 0`$ at fixed $`f`$, and $`q_* = 0`$ if $`d`$ exceeds the support diameter of $`f`$. In frequency space, $`U_M = a I + b J - i h S_0`$ ($`a = c(1 + s^2/2)`$, $`b = \tfrac{\sqrt{3}}{2} c s^2`$, $`h = s^3`$, $`s = \sin(\omega d/2), c = \cos(\omega d/2)`$) gives monochromatic circular polarization $`H_c(\omega, \varphi) = -2h(a\sin 2\varphi + b\cos 2\varphi)`$ for general probe azimuth $`\varphi`$ (away from $`\varphi = 0`$, e.g. at $`\varphi = \pi/4`$, $`q_M(\pi/4)`$ drops to third order and $`q_R(\pi/4) = +q_M(\pi/4)`$ no longer flips sign), with maximum of $`\lvert H_c\rvert`$ equal to $`2\lvert h\rvert\sqrt{1 - h^2} \le 1`$, saturated at $`s = 2^{-1/6}`$, $`2\varphi = \mathrm{atan2}(a, b)`$. For any nonzero compactly supported $`f`$, strict saturation $`\lvert q_*\rvert = \int \omega\,d\mu`$ is impossible (analyticity of $`H_c`$ and $`H_c(0) = 0`$), while the supremum `1` is sharp along long smoothly windowed wave packets.*

**Theorem 3.2 (Symplectic-Form Quadratic Vacuum Memory and Exact Local $`S^2`$ Open-Disk Controllability at Identical Linear Transmission).**
*Under the setting of Theorem 3.1 ($`\alpha > 0`$, fixed smooth back-and-forth meridional profiles with identical initial and final parallel frames):*
1. *(Exact sphere-curvature memory formula.) Writing $`B_{\mathrm{out}} = B + \epsilon^2 Z(v) + O(\epsilon^3)`$ and post-separation gap arrow $`n_* = e_3 + \epsilon^2 Z_* + O(\epsilon^3)`$ ($`Z(-\infty) = 0, Z(+\infty) = Z_*`$), conservation of the canonical two-form $`\langle \nabla_1 \Pi, \delta_2 N\rangle - \langle \nabla_2 \Pi, \delta_1 N\rangle`$ between pre-collision and post-separation slices yields $`4\int \langle \nabla_v Z, V\rangle\,dv + 2\int g'(u)\cdot\partial_V g(u)\,du = 0`$ for every compact variation $`V`$ of $`B`$. Parallel transport of $`V`$ along $`B`$ induces frame rotation $`\xi' = \det(V, B')`$ via unit-sphere curvature, producing the exact memory shift and outgoing transverse charge*

```math
Z_* = -\beta \sum_i J t_i \int h_i h_i'^2 \left[\int (t_i \cdot g_v')(J t_i \cdot g_v')\,du\right] dv, \qquad Q_{R,\perp} = \epsilon^2 J Z_* + O(\epsilon^3),
```

   *where $`g_v(u)`$ is the linear probe at $`v`$ and $`h_i`$ is the signed angle (distinguishing $`t_i`$ from $`-t_i`$; vanishing identically on a flat target or at $`\alpha = 0`$). For two equal orthogonal meridians $`t_1 = (1, 1)/\sqrt{2}, t_2 = (1, -1)/\sqrt{2}`$ with symmetric positive $`h`$ and probe along $`e_1`$, setting $`C_1(s) = \int f'(u + s) f'(u)\,du`$ and $`D_1(v) = \beta\int_{-\infty}^v h'^2(s)\,ds`$ gives $`Z_* = \tfrac{1}{2}(s_1 J t_1 - s_2 J t_2) K`$ ($`K = \beta\int h h'^2 C_1(D_1)\,dv`$, strictly positive for every $`\alpha > 0`$ and sufficiently wide probe), yielding **four distinct vacuum directions** $`-e_1, +e_2, +e_1, -e_2`$ for $`(s_1, s_2) = (++, +-, --, -+)`$ with identical pointwise input $`T_{\mu\nu}`$, identical $`E, P, Q = 0`$, trivial holonomy, and identical full linear transmission $`U(\omega)`$.*
2. *(Exact local open-disk controllability and finite-$`\epsilon`$ erasure.) Combining two orthogonal pairs with unit tangent axes $`t_\theta = (\cos\theta, \sin\theta)`$ at angles $`(\theta, \theta - \pi/2)`$ and $`(\varphi, \varphi - \pi/2)`$ yields additive leading shift $`(n_*)_\perp/\epsilon^2 = z(\theta) + z(\varphi) + O(\epsilon)`$, $`z(\theta) = \tfrac{1}{2} K\sin(2\theta)(J t_\theta - J t_{\theta - \pi/2})`$. At $`(\theta, \varphi) = (0, \pi/2)`$, $`z(0) + z(\pi/2) = 0`$ and the Jacobian determinant is $`-2 K^2 \neq 0`$. Since $`(n_*)_\perp/\epsilon^2`$ extends smoothly to $`\epsilon = 0`$, the implicit function theorem guarantees $`r, \epsilon_0 > 0`$ such that for every $`0 < \lvert\epsilon\rvert < \epsilon_0`$ and every $`\lvert y\rvert < r\epsilon^2`$, there exist angles $`(\theta, \varphi)`$ achieving **exact** $`(n_*)_\perp = y`$ (including exact finite-$`\epsilon`$ erasure $`y = 0`$ with angle shifts $`O(\epsilon)`$) at identical input $`T_{\mu\nu}`$, $`E, P, Q = 0`$, and full linear transmission $`U(\omega)`$. Separately, the same theorem gives an open disk of $`Q_{R,\perp}`$ (simultaneous independent control of all four components of $`((n_*)_\perp, Q_{R,\perp})`$ is not proved). For each fixed $`\epsilon`$, boosting by $`P/E`$ moves all compared preparations into a common zero-momentum rest frame preserving $`n_*`$, $`Q_R`$, and identical linear transmission.*

### Tier II — Primary-Verified Data Tables (Package 203)

#### Table 3. Package 203: Linearly Invisible Four-Quadrant Vacuum Memory, Additive Writing/Erasure, Paired-Derivative Audit, and 2×2 Local Controllability

| Series / Run (`packet_203/raw/`) | Parameters / Quadrature Reference | Vacuum Shift $`Z = (n_*)_\perp/\epsilon^2`$ | Outgoing $`(Q_{R,2}, -Q_{R,1})/\epsilon^2`$ | Drift $`Z`$, Gap $`E`$, & Controllability Audit |
|---|---|---|---|---|
| `broad-quad` / `add-quad` / `wake-quad` | `n = 512`: `broad(4)`, `add(.04/.003095)`, `wake(4)` | $`K/\sqrt{2}`$: `0.091982` / `0.017780` / `0.001477` / `0.534226` | identical $`T_{\mu\nu}`$, $`E, P, Q = 0`$, and full $`U(\omega)`$ | all 4 sign quadrants share pure scalar linear delay |
| `broadbase1` / `broadother1` (`++` / `+-`) | $`\alpha = 0.04, m = 192, \epsilon = 0.016, \sigma = 2`$ | `(-0.091596, +0.000001)` / `(+0.000372, +0.091969)` | `(-0.091596, +0.000001)` / `(+0.000372, +0.091961)` | drift `3.221e-08 / 2.987e-08`; $`E_{\mathrm{gap}}`$: `4.591e-20 / 1.985e-20` |
| `broadboth1` / `broadlast1` (`--` / `-+`) | $`\alpha = 0.04, m = 192, \epsilon = 0.016, \sigma = 2`$ | `(+0.092336, -0.000002)` / `(+0.000367, -0.091969)` | `(+0.092336, -0.000002)` / `(+0.000368, -0.091961)` | drift `6.925e-08 / 4.527e-08`; $`E_{\mathrm{gap}}`$: `3.349e-19 / 6.168e-21` |
| `broadneg1` / `broadweak1` / `broadnarrow1` | $`\epsilon = -0.016`$ / $`0.008`$ / $`w = 3`$ ($`m = 192`$) | `(-0.092336, +0.000002)` / `(-0.091793, -0.000000)` / `(-0.079371, +0.000001)` | `(-0.092336, +0.000002)` / `(-0.091793, +0.000000)` / `(-0.079371, +0.000001)` | `broadnarrow` quad `0.079659`; $`E_{\mathrm{gap}} \le 2.728\mathrm{e}{-18}`$ |
| `broadquiet1` ($`\alpha = 0`$ null control) | $`\alpha = 0, m = 192, \epsilon = 0.016`$ | `(+0.000000, -0.000000)` (`2.283e-07`, `-1.517e-07`) | `(-0.000000, +0.000000)` (`-2.570e-09`, `2.646e-09`) | drift `6.149e-08`; $`E_{\mathrm{gap}} = 4.522\mathrm{e}{-19}`$ (transparency) |
| `addplus1` / `adderase1` / `addturn1` | 4 segments $`w = 1.35`$, $`\alpha = 0.04, m = 144`$ | `(-0.035473, -0.000005)` / `(+0.000084, -0.000005)` / `(-0.017695, +0.017775)` | `(-0.035475, +0.000000)` / `(+0.000083, -0.000000)` / `(-0.017696, +0.017778)` | $`2K/\sqrt{2} = 0.035560`$; $`E_{\mathrm{gap}} \le 6.675\mathrm{e}{-15}`$ |
| `pluspairplus1` / `erase1` / `turn1` | paired spatial derivative ($`m = 144`$) | `(-0.035475, +0.000000)` / `(+0.000083, -0.000000)` / `(-0.017696, +0.017780)` | `(-0.035475, +0.000000)` / `(+0.000083, -0.000000)` / `(-0.017696, +0.017778)` | drift `1.389e-08` (independent discretization confirms) |
| `lowplus1` ($`\alpha = 0.003095`$) | 4 segments $`w = 1.35, m = 144, \epsilon = 0.016`$ | `(-0.002949, -0.000001)` | `(-0.002948, +0.000000)` | predicted $`2K/\sqrt{2} = 0.002955`$; drift `3.173e-07` |
| `morebase1` / `moreother1` vs. `wort0/1` | narrow $`\sigma = 0.25`$: `m = 384` vs. failed `128/192` | `more`: `(-0.532290, -0.000484)` / `(-0.000203, +0.531607)` | `more`: `(-0.531863, -0.000030)` / `(+0.000232, +0.532055)` | `wort0/1` `Z_1`: `-0.439607 / -0.579550` (failed 2% gate) |
| `rank` Jacobian & `ranktrim0/1` | `m = 96 / 144`, $`\det = -0.00123961 / -0.00123958`$ | before: `3.365e-04 / 3.328e-04`; after: `7.152e-06 / 7.152e-06` | `ranktrim1` $`Q`$: `(+0.000004, -0.000001)` | 1-step reduction ratio `47.05` / `46.53` (open-loop transfer) |

#### Table 4. Package 203: Delay-Power Scaling (`spectral.json`), Axial-Charge & Circular-Polarization Releases, and Rejected Controls

| Series / Run (`packet_203/raw/`) | Parameters / Grid | Observed $`Q_{3,R}/\epsilon^2`$ vs. Linear Pred. | Polarization $`(\Omega Q_3/E_R, H_{\mathrm{win}}, H_{\mathrm{det}})`$ | Gate Status & Budget / Regularity Audit |
|---|---|---|---|---|
| `spectral.json` (`small`: `M`, `F`, `B`) | $`d/\sigma = 0.8 \to 0.025`$ | `M`: `-2.889e-02 -> -1.797e-09`; `F`: `+9.969e-02 -> +4.496e-06`; `B`: `+1.286e-01 -> +4.498e-06` | last log2 slopes: `M = 4.9898`, `F = 2.9983`, `B = 3.0000` | confirms exact $`d^5`$ (`M`) vs. $`d^3`$ (`F`, `B = F - M`) |
| `mid3` / `mid4` / `mid5` & `rev3` | $`\alpha = 0.04, m = 256/384/256, \epsilon = 0.004`$ | `mid`: `-0.029552 / -0.029552 / -0.029552` (pred `-0.028887`); `rev3`: `+0.029552` | exact sign flip under order reversal `M -> R` | `ok`: `mid5` $`\delta E = 5.50\mathrm{e}{-11}`$, $`\delta P = 1.90\mathrm{e}{-09}`$, $`\min D = 0.9309`$ |
| `first3` / `back3` ($`F`$ / $`B`$) | $`\alpha = 0.04, m = 256, \epsilon = 0.004`$ | `+0.098300` (pred `+0.099685`) / `+0.128857` (pred `+0.128572`) | same sign on reverse (`B` does not reverse `F`) | `ok`: $`\delta E \le 1.98\mathrm{e}{-09}`$, $`\delta P \le 3.36\mathrm{e}{-08}`$, $`\min D = 0.9234`$ |
| `root3` / `root4` ($`\alpha = 0`$) | $`\alpha = 0, m = 256 / 384, \epsilon = 0.004`$ | `-0.000004` / `-0.000002` (pred `0.000000`) | drops under grid refinement toward exact `0` | `ok`: $`\min D = 0.8993 / 0.8446`$, chord `0.0086 / 0.0069` |
| `pairlevel0` / `pairlevel1` | $`\alpha = 0.003095, m = 256/384, \epsilon = 0.001`$ | `-0.029165` / `-0.029165` (pred `-0.028887`) | paired derivative recovers low-$`\alpha`$ 5th-order $`M`$ | `ok`: $`\delta E = 3.09\mathrm{e}{-14}`$, $`\delta P = 3.39\mathrm{e}{-14}`$, $`\min D = 0.9692`$ (`1`) |
| `convert1` / `mirror1` ($`M`$ opt.) | $`\alpha = 0.04, m = 192, \epsilon = 0.002`$ | `-19.323166` / `+19.323166` (pred $`\mp 19.370213`$) | `(-0.990675, -0.992597, -0.992627)` / `(+0.990675, +0.992597, +0.992627)` | `ok`: lin $`H = \mp 0.994114`$; $`\delta E = 4.51\mathrm{e}{-12}`$, $`\min D = 0.9233`$ |
| `reverse1` / `p41` | reversed list / $`\epsilon = 0.004`$ ($`m = 192`$) | `-11.802827` (`-11.819534`) / `-19.182172` (`-19.370213`) | `(-0.605116, -0.606185, -0.606219)` / `(-0.983446, -0.988042, -0.988160)` | `ok`: lin $`H = -0.606600 / -0.994114`$; $`\min D = 0.9251 / 0.8517`$ |
| `cancel1` / `rootopt1` / `smallcarrier1` | orth. cancel / $`\alpha = 0`$ / carrier $`\epsilon = 0.0005`$ | `-0.023730` (`0`) / `0.000000` (`0`) / `+1.330996` (`+1.334361`) | `H_det`: `-0.001219` / `+0.000000` / `+0.300531` (lin `0.301133`) | `ok`: `smallcarrier1` $`\delta E = 1.64\mathrm{e}{-12}`$, $`\min D = 0.9738`$ |
| Rejected controls (`50/165` total) | `left0`, `mid1`, `e644`, `stretch0`, `pairbase0` | `left0`: $`\delta P = 0.997`$, ch `1.9171`; `mid1`: $`\delta P = 5.61\mathrm{e}{-03}`$ | `e644`: $`\delta P = 6.83\mathrm{e}{-03}`$; `pairbase0`: $`\delta P = 9.26\mathrm{e}{-02}`$ | `stretch0`: `w/9` input bug; all `50` explicitly excluded |

---

<a id="p204"></a>
## 4. Finite-Aperture 3D Decay, First-Moment Radiation Functional, and Exact Two-Ball Mixed-Tail Counterexample (Package 204)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Characteristic-Cone Inclusion, Retarded Planar-Source Surrogate Expansion, and General Cubic First-Moment Radiation Tail Functional).**
*Consider smooth solutions of the quiet determinantal $`S^2`$ action on $`\mathbb{R}^{1,3}`$ ($`H = 0, D > 0, \alpha \ge 0`$):*
1. *(Characteristic-cone inclusion and exact pre-contact planar agreement.) For $`G = \eta + dN^{\mathsf{T}} dN`$, $`B = dN`$, $`K = G^{-1}`$, and $`\delta = 2\alpha\sqrt{D}/(1 + 2\alpha\sqrt{D}) \in [0, 1)`$, the two exact characteristic polynomials of the principal symbol on $`T_N S^2`$ are $`K(\xi, \xi)`$ and $`(1 - \delta)K(\xi, \xi) + \delta\eta^{-1}(\xi, \xi)`$. On $`D > 0`$, $`I + B\eta^{-1} B^{\mathsf{T}} > 0`$ implies $`K \le \eta^{-1}`$, so every $`\eta`$-timelike covector is timelike for both cones. Consequently, for axisymmetric 3D finite-aperture data with radial cutoff $`C(\rho) \equiv 1`$ on $`\rho \le R`$ (smoothly tapering on $`[R, 1.5R]`$) and initial $`N_t = \pm\partial_x N`$ on each disjoint block ($`D = 1 + \theta_\rho^2, Q = 0`$), any smooth solution agrees **identically** with the planar problem on the axis $`\rho = 0`$ for $`t < R`$.*
2. *(Exact 3D retarded axial representation and testable planar-source surrogate.) Let $`w = \tfrac{1}{2}[N_\perp(+\epsilon) + N_\perp(-\epsilon)] - N_\perp(0)`$ be the even axial probe response and $`S = (\partial_{tt} - \Delta) w`$. Since $`w(0) = w_t(0) = 0`$, Kirchhoff's formula gives **exactly***

```math
w(t, 16, 0) = \frac{1}{2}\int_0^t dt'\int_{\lvert x - 16\rvert \le t - t'} S\Bigl(t', x, \sqrt{(t - t')^2 - (x - 16)^2}\Bigr)\,dx.
```

   *For the planar family $`w_c`$ scaled by amplitude factor $`c`$, $`S_c = (\partial_{tt} - \partial_{xx}) w_c`$ has compact support in time under regular planar separation ($`t_* \le (58 + E)/2`$, with $`x = 16`$ inside the empty gap at $`t = 38`$), with planar moments $`Z(c) = \tfrac{1}{2}\iint S_c`$ and $`M(c) = \tfrac{1}{2}\iint t' S_c = 38 Z(c) - \tfrac{1}{2}\int w_c(38, x)\,dx`$ (note that $`Z \approx 0`$ in the erased `e` mode does **not** force $`M = 0`$). Replacing $`S`$ by the testable surrogate $`S_{C(\rho)}`$ yields, as $`R \to \infty`$ for $`t/R`$ bounded between two positive constants — provided the planar sources $`S_c`$ share a common compact support and possess two uniformly bounded $`c`$-derivatives (with $`C' = O(R^{-1})`$ and $`\mathrm{Lip}(C') = O(R^{-2})`$) — $`w_{\mathrm{model}} = Z(C(t)) - \partial_t M(C(t)) + O(R^{-2})`$; quantitative mismatch between $`w_{\mathrm{model}}`$ and full 3D evolution directly measures true 3D source differences (diffraction plus nonlinear restructuring).*
3. *(General cubic first-moment radiation functional and finite-aperture transverse polarization.) For smooth compactly supported initial data near $`e_3`$ scaled by overall amplitude $`\eta`$, let the linearized wave satisfy $`w_1(T, r\omega) = r^{-1} F(T - r, \omega) + O(r^{-2})`$ ($`4\pi F(u, \omega) = \mathcal{R} g(-u, \omega) + \partial_u \mathcal{R} f(-u, \omega)`$, where $`\mathcal{R}`$ is the Radon transform). For each direction $`\omega \in S^2`$, $`u \mapsto F(u, \omega)`$ is a closed planar loop starting and ending at $`0`$. Extracting first the third-order Taylor coefficient $`w_3(t, x) = \frac{1}{3!}\partial_\eta^3 w(t, x)\big|_{\eta=0}`$ and then letting $`t \to \infty`$ at any fixed point $`x \in \mathbb{R}^3`$, the divergence currents of the cubic source decay as $`O(r^{-5})`$ along the past light cone while the sphere-curvature term $`F\partial_u\lvert F\rvert^2 / r^4`$ survives, proving*

```math
\lim_{t\to\infty} t^3 w_3(t, x) = -4\left\langle \oint \lvert F\rvert^2\,dF\right\rangle_\omega = -8 J\left\langle \int_{\mathbb{R}^2} y\,\mathrm{wind}_F(y)\,d^2 y\right\rangle_\omega,
```

   *where $`J(x, y) = (-y, x)`$ and $`\langle \cdot \rangle_\omega`$ is the unit-sphere average. By contrast, the quadratic axial charge is the **zeroth moment** $`\int d\omega \oint(F_1 dF_2 - F_2 dF_1)`$: hence zero total charge and zero net oriented radiation area do **not** eliminate the $`t^{-3}`$ tail (though single-meridian data give a straight line with both moments zero; the functional is not a new conserved charge). For the actual finite-aperture inputs, let $`H_\mu(u) = (4\pi)^{-1}\mathcal{R}(X(x) C(\rho))(u, \omega)`$ ($`\mu = \omega_x`$, even in $`u`$ and $`\mu`$), so that $`F_A = 0.12(1 + \mu) H'_\mu(u - 6\mu) e_1`$ and $`F_{B,i} = (1 - \mu) H'_\mu(u + x_i\mu) t_i`$; the even cubic $`e_1`$ integrand is an exact total derivative $`(F_{A,1}^2 F_{B,1})'`$ and vanishes identically, leaving a **purely transverse $`e_2`$ tail** with block coefficient $`0.12^2 t_{i,2} K(\Delta_x)`$ at block separation $`\Delta_x = x_i + 6`$, where*

```math
K(\Delta_x) = -4\int_0^1 (1 - \mu^2)\,d\mu \int \bigl(H'_\mu(u)\bigr)^2 H''_\mu(u + \Delta_x\mu)\,du
```

   *(well-defined even for the $`C^1`$ splice of $`C(\rho)`$ at $`\rho = R`$ as the dominated-convergence limit of smoothings, without implying global 3D regularity or $`\eta = 1`$ applicability).*

**Theorem 4.2 (Exact Two-Ball Mixed-Tail Counterexample: Magic-Angle Erasure, $`t^{-3}`$ Asymptotics, and Unique Sign Reversal on $`t \ge 10d`$ for All $`d > 2, \alpha \ge 0`$ ).**
*Consider two disjoint unit balls in $`\mathbb{R}^3`$ centered at $`0`$ and $`d n`$ ($`d > 2, \lvert n\rvert = 1`$) with radial profile $`g(r) = (1 - r^2)_+^8`$ ($`C^7`$ smooth, quiet exterior): ball 1 has $`N = e_3, \Pi = \lambda e_1 \partial_h g`$ ($`\lvert h\rvert = 1`$), and ball 2 has $`\Pi = 0, N = (0, \sin(\sigma g), \cos(\sigma g))`$. Each ball individually has $`Q = 0, P = 0, H = 0`$, and the total initial energy is strictly independent of $`h`$ and the signs of $`\lambda, \sigma`$. Let $`Y(t) = \frac{1}{2}\partial_\lambda^2\partial_\sigma N_2(t, 0)\big|_{\lambda=\sigma=0}`$ denote the mixed $`\lambda^2\sigma`$ Taylor coefficient of $`N_2(t, 0)`$ (after subtracting both single-ball evolutions).*
1. *(Exact Legendre factorization and late-time decay.) For every $`t > d + 3`$, $`d > 2`$, and $`\alpha \ge 0`$:*

```math
Y(t) = P_2(h \cdot n)\,Y_\parallel(t), \qquad P_2(c) = \frac{3 c^2 - 1}{2},
```

```math
Y_\parallel(t) = -\frac{B}{d^3 t^3} + O_d(t^{-5}), \qquad B = \frac{1}{2}\int_{-1}^1 u^2(1 - u^2)^{16}\,du \int_{-1}^1 v^2(1 - v^2)^8\,dv > 0.
```

   *The entire late-time cubic tail vanishes identically at the magic orientation $`(h \cdot n)^2 = 1/3`$ and in the neutral radial Laplacian control $`\Pi = \lambda e_1 \Delta g`$ (where $`\langle B_0\rangle = 0`$ kills the angular average without requiring the local source to vanish).*
2. *(Certified unique simple sign reversal on $`t \ge 10d`$ and $`\sqrt{346}`$ root limit.) Setting $`y = 1/t`$ and $`D_0(y) = d^3 t^3 Y_\parallel(t)`$, exact angular reduction expresses $`Y_\parallel(t)`$ as a one-dimensional integral over $`u \in [-1, 1]`$ of a rational polynomial in $`(u, 1/r)`$ at $`r = (t - u)/2`$, affine separately in $`d^2`$ and $`\kappa = 1 - \frac{1}{2(1 + 2\alpha)} \in [\tfrac{1}{2}, 1)`$. Rational-arithmetic series expansion through degree 18 with certified tail majorants on all four extreme corners $`(d, \kappa) \in \{2, \infty\} \times \{\tfrac{1}{2}, 1\}`$ proves $`D_0'(y)/(d^2 y) > 200 B`$ throughout $`0 < y \le 1/20`$ and $`D_0(0) = -B < 0`$, $`D_0(1/(10d)) > 0`$. Hence for **every** $`d > 2`$ and **every** $`\alpha \ge 0`$, $`Y_\parallel(t)`$ has **strictly one zero on $`t \ge 10d`$**, which is simple (crossing from $`+`$ to $`-`$), and*

```math
\lim_{d\to\infty} \frac{t_{\mathrm{zero}}(d, \alpha)}{d} = \sqrt{346}
```

   *(specific to $`g(r) = (1 - r^2)_+^8`$). By local symmetric-hyperbolic $`H^6`$ regularity around the vacuum, for each fixed $`d > 2`$ and non-magic angle $`c^2 \neq 1/3`$, the true nonlinear mixed response at sufficiently small nonzero amplitudes changes sign in finite time (global uniqueness on $`[10d, \infty)`$ at finite amplitude and interchange of limits $`(\lambda, \sigma) \to 0`$ vs. $`t \to \infty`$ are not claimed).*

### Tier II — Primary-Verified Data Tables (Package 204)

#### Table 5. Package 204: Finite-Aperture 3D Decay (`R = 40, 80`), Planar-Source Surrogate Failure, and Rejected Numerical Schemes

| Series / Run (`packet_204/raw/`) | Plateau $`t = 38`$ ($`\lVert w\rVert, \delta_{38}`$) | Edge Peak ($`t_{\mathrm{pk}}, \lVert w_{\mathrm{pk}}\rVert, \delta_{\mathrm{pk}}`$) | Late Window $`[T - 10, T]`$ & $`3\delta`$ Upper Bound | Surrogate Error / Cylinder Late Ratios / Gate |
|---|---|---|---|---|
| `b40x8y3d4p` (vs. `b40x6y2d4p`) | `0.000545049`, `6.921e-06` | `49`, `0.000980976`, `1.291e-05` | max `3.05658e-05` (`1.314e-05`), frac `0.031159`, $`\le 0.074265`$ | `E_cyl` ratio `4.098e-07`, `Q_cyl` `1.368e-03`; `srcp12` conv `1.79283` |
| `b40x8y3d4e` (vs. `b40x6y2d4e`) | `3.59135e-06`, `7.877e-06` | `49`, `0.0011579`, `7.287e-05` | max `1.75747e-05` (`1.504e-05`), frac `0.015178`, $`\le 0.066751`$ | `E_cyl` ratio `2.042e-07`, `Q_cyl` `8.966e-04`; `srce12` conv `2.25172` |
| `b80x6y2d4p` (vs. `b80x4y1d4p`) | `0.000550452`, `2.473e-06` | `98`, `0.000573431`, `1.439e-05` | max `1.13838e-05` (`4.731e-06`), frac `0.019852`, $`\le 0.048235`$ | `E_cyl` ratio `2.417e-08`, `Q_cyl` `6.379e-05`; `srcp12` conv `0.84707` |
| `b80x6y2d4e` (vs. `b80x4y1d4e`) | `1.44272e-07`, `7.082e-07` | `108`, `0.000304144`, `1.751e-05` | max `2.37986e-06` (`3.975e-06`), frac `0.007825`, $`\le 0.056858`$ | `E_cyl` ratio `5.448e-08`, `Q_cyl` `2.215e-05`; `srce12` conv `2.38669` |
| `b40x6y2d8p` / `b40x6y2d8e` ($`dt/2`$) | `0.000538569` (`1.884e-09`) / `1.11551e-05` (`1.071e-09`) | `49`: `0.00099364` / `0.00123043` | frac `0.030555 / 0.012136`, $`3\delta`$: $`\le 0.030596 / 0.012154`$ | time-step convergence confirmed (max diff `2.104e-08`, `< 2e-7`) |
| Planar `srcp12` / `srce12` (accepted) | $`Z_1 = -0.000550673 / -8.60599\mathrm{e}{-09}`$ | $`M_1 = -0.00939694 / +0.00317642`$ | $`\max \delta Z = 5.794\mathrm{e}{-10} / 5.635\mathrm{e}{-10}`$ | $`\max \delta M = 1.970\mathrm{e}{-08} / 1.906\mathrm{e}{-08}`$; `Z+M` err `p`: `1.50579–1.67462`, `e`: `1.10393–1.57670` |
| Planar `flatp8` / `flate8` (rejected) | $`Z_1 = -0.000550619 / -9.13467\mathrm{e}{-09}`$ | $`M_1 = -0.00939605 / +0.00317612`$ | $`\max \delta Z = 1.720\mathrm{e}{-04} / 1.720\mathrm{e}{-04}`$ | $`\max \delta M = 1.002\mathrm{e}{-02}`$ (periodic wraparound; rejected) |
| Rejected `r40x4y1d4pP` / `r40x6y2d4pP` | central stencil (`9/9` failed) | $`\delta E`$: `1.508e-01` / `2.880e+04` | $`\delta P`$: `1.192e+00` / `5.314e+02`; $`\delta Q`$: `2.957e-02` / `2.097e+04` | $`\min D = 1.946\mathrm{e}{-04} / 2.897\mathrm{e}{-17}`$, chord `1.99998 / 1.99999` |
| Rejected `b40x4y1d4pP` / `b40x4y1d4aP` | coarse adjoint (`4/42` failed $`Q`$) | $`\delta E`$: `1.179e-05` / `7.993e-06` | $`\delta Q`$: `8.091e-03` / `1.556e-02` ($`> 0.005`$ gate) | $`\min D = 0.8585 / 0.9996`$, chord `0.17285 / 0.02098` |

#### Table 6. Package 204: Exact Two-Ball Mixed $`t^3 Y(t)`$ Convergence, Certified Root Brackets (`tail.json`), and Finite-Aperture Weak Cubic Tail (`angular.json`)

| Certificate (`packet_204/raw/`) | Parameters ($`d, \alpha`$ or $`R, N, n, m`$) | Early / Mid Values ($`t = 32, 64, 128`$) or $`K(12), K(24)`$ | Late Value ($`t = 1024`$) or $`K(36), K(48)`$ | Exact Limit / Certified Root Bracket / Transverse Tail |
|---|---|---|---|---|
| `tail.json` (`d = 3, dip, n = 40`, $`\alpha = 0`$) | coaxial dipole, $`t^3 Y_\parallel(t)`$ | `+1.389179e-05`, `-1.949536e-06`, `-5.906046e-06` | `-7.203943e-06` (limit `-7.224544e-06`) | unique zero $`\in [54.689880, 54.689885]`$ (`54689880..54689885` $`\times 10^{-6}`$) |
| `tail.json` (`d = 3, dip, n = 40`, $`\alpha = 0.04`$) | coaxial dipole, $`t^3 Y_\parallel(t)`$ | `+1.387166e-05`, `-1.954713e-06`, `-5.907350e-06` | `-7.203964e-06` (limit `-7.224544e-06`) | unique zero $`\in [54.663137, 54.663141]`$ (`54663137..54663141` $`\times 10^{-6}`$) |
| `tail.json` (`d = 5, dip, n = 40`, $`\alpha = 0`$) | coaxial dipole, $`t^3 Y_\parallel(t)`$ | `+1.144581e-05`, `+1.688561e-06`, `-7.483931e-07` | `-1.547813e-06` (limit `-1.560501e-06`) | unique zero $`\in [92.341679, 92.341686]`$ (`92341679..92341686` $`\times 10^{-6}`$) |
| `tail.json` (`d = 5, dip, n = 40`, $`\alpha = 0.04`$) | coaxial dipole, $`t^3 Y_\parallel(t)`$ | `+1.144178e-05`, `+1.687462e-06`, `-7.486734e-07` | `-1.547817e-06` (limit `-1.560501e-06`) | unique zero $`\in [92.325842, 92.325849]`$ (`92325842..92325849` $`\times 10^{-6}`$) |
| `tail.json` (`d = 3 / 5, rad, n = 40`, $`\alpha = 0.04`$) | radial control $`\Pi = \lambda e_1 \Delta g`$ | `d = 3`: `+2.820e-15`, `+1.733e-15`, `-9.476e-15`; `d = 5`: `+1.542e-15`, `-1.624e-15`, `-8.570e-15` | `+3.015e-14` / `+4.971e-14` | exact zero limit (`0`), confirming angular-average cancellation |
| `angular.json` ($`R = 40`$, fine) | $`N = 4096, n = 384, m = 512`$ | $`K(12) = -2.167647`$, $`K(24) = -0.929049`$ | $`K(36) = -0.490007`$, $`K(48) = -0.288105`$ | total deriv `5.592e-10`; $`p_2 = -0.014668`$, $`e_2 = -0.010556`$ (pure $`e_2`$) |
| `angular.json` ($`R = 80`$, fine) | $`N = 4096, n = 384, m = 512`$ | $`K(12) = -8.035576`$, $`K(24) = -3.645385`$ | $`K(36) = -2.044590`$, $`K(48) = -1.278426`$ | total deriv `2.443e-11`; $`p_2 = -0.052504`$, $`e_2 = -0.036901`$ (pure $`e_2`$) |

---

<a id="p205"></a>
## 5. Transverse Degree-2 Global Minimizer, Positive Shear Stiffness, Collective Memory & Soft-Probe Transport, Secondary $`\bmod 4`$ Loop Barrier, and Double-Turn Erasure (Package 205)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Quiet-Sector $`\mathbb{R}^3`$ No-Go Bounds, Global Transverse Degree-2 $`H^1`$ Coercivity on the Fixed Eisenstein Torus, Unidirectional Reliability, and Strictly Positive Relaxed Shear Stiffness).**
1. *(Quiet-sector $`\mathbb{R}^3`$ no-go bounds.) For every $`\alpha \ge 0`$: (a) any smooth stationary static solution of the Euler–Lagrange equation lying in an open hemisphere $`e_3 \cdot N > 0`$ on a torus, or on $`\mathbb{R}^3`$ with $`N \to e_3`$ at infinity and finite energy (plus $`\nabla N \in L^2`$ when $`\alpha = 0`$), is constant (via the admissible test variation $`\delta N = e_3 - (e_3 \cdot N) N`$, yielding first variation $`-2\int (e_3 \cdot N) F'(D)(\lvert B\rvert^2 + 2\lvert \wedge^2 B\rvert^2) \le 0`$; boosts extend this to rigid translations with speed $`< 1`$); (b) if $`N \to e_3`$ on $`\mathbb{R}^3`$, Jensen's inequality along rays proves for every radius $`R > 0`$*

```math
E \ge \frac{R}{1 + 2\alpha}\int_{S^2} \left\{\frac{\lvert N(R\omega) - e_3\rvert^2}{\sqrt{1 + \lvert N(R\omega) - e_3\rvert^2 / R^2} + 1} + \alpha \lvert N(R\omega) - e_3\rvert^2\right\} d\omega,
```

   *excluding a nonzero rms deviation on a growing fraction of large spheres at finite $`E`$; (c) in a sufficiently small cap near $`e_3`$ with small first derivatives, the virial $`V = \int (x \cdot p - \Pi \cdot Y)`$ ($`Y = (e_3 \cdot N) N - e_3`$) satisfies $`V' \ge E/2`$, ruling out any nontrivial global solution with bounded second energy moment $`\sup_t \int \lvert x\rvert^2 e < \infty`$; (d) for any finite-energy smooth 3D lightlike profile $`w(x - t, b)`$ on $`\mathbb{R}^3`$, integrating $`\partial_t e + \mathrm{div}\,p = 0`$ over $`b`$ forces $`\int (e - p_x)\,d^2 b = 0`$, hence $`E = P_x`$ and $`N_y = N_z = 0`$, leaving only constants (correcting a preliminary 2D scaling overclaim).*
2. *(Transverse Bogomolny bound, global $`H^1`$ coercivity Theorem (G), and moving-orbit reliability.) On a transverse 2-torus of area $`A_0`$ in degree sector $`d = (4\pi)^{-1}\int j`$ ($`j = N \cdot (N_y \times N_z)`$),*

```math
I_\alpha[N] \ge \int \lvert j\rvert + \frac{\alpha}{1 + 2\alpha}\int j^2 \ge 4\pi\lvert d\rvert + \frac{\alpha(4\pi d)^2}{(1 + 2\alpha) A_0},
```

   *with equality at $`\alpha = 0`$ on holomorphic maps and strict inequality for $`\alpha > 0, d \neq 0`$ (a smooth torus cannot cover $`S^2`$ without branching). On the fixed Eisenstein torus ($`d = 2`$), the tetrahedral holomorphic double cover $`M`$ ($`\int j^2 M = 0, \int j^2 M M^{\mathsf{T}} = \tfrac{1}{3} I \int j^2`$) has an exact 8-dimensional real holomorphic kernel and continues smoothly for all $`0 < \alpha < \alpha_0`$ (dependent on the fixed torus; no explicit lower bound on $`\alpha_0`$ is computed) to a unique (modulo the 5-dimensional isometry orbit $`O_\alpha`$) stationary map $`M_\alpha`$ obeying the **global $`H^1`$ coercivity inequality** for every smooth degree-2 map $`N`$ on that fixed torus:*

```math
I_\alpha(N) - I_\alpha(M_\alpha) \ge c\alpha\,\mathrm{dist}_{H^1}(N, O_\alpha)^2 \qquad (0 < \alpha < \alpha_0,\ c > 0).
```

   *Consequently, under small initial total energy excess $`E(0) - E(M_\alpha)`$ and initial $`H^1`$ proximity, $`M_\alpha`$ extended constantly along $`x`$ is orbitally stable in $`H^1 \times L^2`$ on a fixed 3-torus up to the maximal time of smooth existence, with five exact gapless modes $`\omega^2 = k_x^2`$ and three $`O(\alpha)`$-gapped boost modes. On the open cylinder $`\mathbb{R} \times T^2`$ with degree 2 and zero radiation at spatial infinity, the shifted null densities $`e_0 = \int (e - p_x)\,db - I_*`$ and $`f_0 = \int (p_x - T_{xx})\,db - I_*`$ obey $`\partial_t e_0 + \partial_x f_0 = 0`$, $`e_0 - f_0 \ge \beta\int \lvert N_t + N_x\rvert^2\,db`$, and $`e_0 + f_0 \ge 2 c\alpha\,\mathrm{dist}_{H^1_b}(N, O_\alpha)^2`$, yielding conserved $`\Delta = \int e_0\,dx \ge 0`$ and exact reliability bounds (with proven sharpness of the linear-$`T`$ scaling via counter-propagating slow turns)*

```math
\|N(T, x_0 + T, \cdot) - N(0, x_0, \cdot)\|_{L^2_b}^2 \le \frac{T\Delta}{\beta}, \qquad \int_0^T \mathrm{dist}_{H^1_b}\bigl(N(t, x_0 - t), O_\alpha\bigr)^2\,dt \le \frac{\Delta}{2 c\alpha}.
```

3. *(Strictly positive relaxed shear stiffness at fixed area.) Parameterizing double covers near $`M`$ by $`\zeta^2 = P + t R`$ ($`P = w^4 + 2i\sqrt{3} w^2 + 1`$, $`R = w^4 - 2i\sqrt{3} w^2 + 1`$) gives $`G = \int j^2 = \frac{4}{A_0} I_+ I_-`$, with $`\partial_t\partial_{\bar t}\log I_+(0) \ge \tfrac{1}{4}`$ and $`\partial_t\partial_{\bar t}\log I_-(0) = -\lvert\tau'(0)\rvert^2 / [4(\mathrm{Im}\,\tau(0))^2]`$. From the hypergeometric Wronskian of $`K(z)`$ at $`z = e^{-i\pi/3}`$, $`\lvert\tau'(0)\rvert/\mathrm{Im}\,\tau(0) = \pi/(2\lvert K(z)\rvert^2) \le 8/(3\pi) < 1`$, proving strictly positive relaxed shear curvature*

```math
\partial_t\partial_{\bar t}\log G(0) \ge \frac{1}{4}\left(1 - \frac{64}{9\pi^2}\right) > 0, \qquad c_{\mathrm{sh}}^2 = \alpha\frac{3\Lambda}{4 I_0} + O(\alpha^2), \qquad c_{\mathrm{comp}}^2 = \alpha\frac{3\Lambda/4 + 2 G}{I_0} + O(\alpha^2)
```

   *(taking $`k \to 0`$ at fixed small $`\alpha > 0`$ first, then expanding in $`\alpha`$; $`I_0 = 8\pi`$, $`\Lambda`$ the common second derivative of relaxed $`G`$ with respect to $`\mathrm{Re}\,\tau, \mathrm{Im}\,\tau`$ at $`A_0 = \sqrt{3}/2`$). At free transverse area, $`\partial_{A_0}(I/I_0) = -\alpha G / A_0 + O(\alpha^2) < 0`$, so this static branch has no free-area or free-length equilibrium.*

**Theorem 5.2 (Exact Collective Neutral $`SO(3)`$ Memory, High-Frequency Ray Reading, Non-Commuting Soft-Probe Transport, Secondary $`\bmod 4`$ Loop Barrier, Stationary Helical Minimum, and Complete Double-Turn Erasure Instability).**
*On the cylinder $`\mathbb{R} \times T^2`$ or closed 3-torus $`S^1_L \times T^2`$ with fixed Eisenstein transverse torus ($`d = 2`$, $`M_\alpha`$ from Theorem 5.1):*
1. *(Exact collective $`SO(3)`$ memory and high-frequency ray shift.) Any smooth unidirectional rotation $`N = R(t \mp x) M_\alpha`$ or translation $`N = M_\alpha(b - Y(t \mp x))`$ is an exact solution with $`D = A`$, isotropic rotational inertia $`\mathcal{I} = \iota I_3`$ ($`\iota = 2 A_0/3`$ at $`\alpha = 0`$), vanishing cross-coupling $`C_i = 0`$, and per-strip budgets $`dQ = \iota\Omega\,dv`$, $`dP_b = 0`$, $`d(E - E_{\mathrm{bg}}) = \pm dP_x = \iota\lvert\Omega\rvert^2\,dv`$. Four equal-angle turns $`(a, b, -a, -b)`$ leave $`R_* = B^{-1} A^{-1} B A`$ with $`Q = 0`$ and equal per-strip energy; at $`\theta = 2\arcsin(2^{-1/4})`$, varying the angle between $`a, b`$ and overall axis orientation covers **all of $`SO(3)`$** at identical energy (and mirror-paired $`R(t - x)`$ on $`x \ge 0`$, $`R(t + x)`$ on $`x \le 0`$ produces a free Cauchy evolution with $`P = Q = 0`$ leaving $`N = R_* M_\alpha, \Pi = 0`$ on $`\lvert x\rvert < t`$, recoverable via $`3\int N_{\mathrm{after}} N_{\mathrm{before}}^{\mathsf{T}}/A_0 = R_*`$). For high-frequency null rays launched with $`b(0) = b_0`$ and zero initial transverse canonical momentum $`p(0) = 0`$ on $`v \in [0, 1]`$ crossing a small closed translation loop $`Y(v)`$ ($`Y(0) = Y(1) = 0`$) at $`\alpha = 0`$, comparing opposite orientations with synchronized $`\lvert Y'\rvert^2`$ yields the odd transverse shift*

```math
\frac{b_+(1) - b_-(1)}{2} = -\frac{\mathcal{A}_Y}{g} J\nabla\eta + O\bigl(\|Y\|_{C^1}^3\bigr), \qquad g = 1 + j(b_0), \quad \eta = \frac{j(b_0)}{g}, \quad \mathcal{A}_Y = \frac{1}{2}\oint (Y_1\,dY_2 - Y_2\,dY_1)
```

   *(distinct from the fixed-ray geometric angle $`\chi = \int j(b_0 - Y)\,d^2 Y`$, which survives at a maximum of $`j`$ where $`\nabla\eta = 0`$). For the flat null-train control of four axes $`(0, \pi/4, \pi/2, 3\pi/4)`$, $`U = 1 - 2\delta^2 J + O(\delta^3)`$ ($`\tfrac{1}{2}\mathrm{tr}\,U = 1 - 2\sin^4\delta`$), so $`N`$ repetitions retain $`\exp(-2 c^2 J)`$ at $`\delta = c/\sqrt{N}`$ (requiring $`O(\sqrt{N})`$ total work) and vanish at fixed total work $`\delta = c/N`$.*
2. *(Non-commuting soft-probe limits across closed $`\pi`$-turn sequences.) For a counter-propagating linear probe $`e^{i\omega u}`$ crossing a closed four-$`\pi`$-turn sequence $`R(v)`$ returning to $`R = I`$ ($`\partial_v z = i H z/(4\omega) - A_\Omega z - i\omega T z`$): at fixed small $`\alpha > 0`$ and $`\omega \to 0`$, elliptic gap elimination proves $`r' = \tfrac{1}{2}\widehat{\Omega}_{\mathrm{lab}} r`$ in laboratory axes, so $`(1, 2, -1, -2)`$ yields the exact $`120^\circ`$ rotation $`U_*`$ ($`U_*^2 \neq I`$ even for the contractible double cycle, while $`(1, -1, 2, -2)`$ gives $`I`$). At $`\alpha = 0`$, in the right-handed tetrahedral edge-midpoint frame the 3-dimensional shape-boost kernel couples to rotations through the strictly nonzero tetrahedral cubic moment $`\gamma = \tfrac{3}{2}\langle M_1 M_2 M_3\rangle`$ ($`0 < \lvert\gamma\rvert \le 1/(2\sqrt{3})`$), yielding for the initial pure-rotation probe $`a_{\mathrm{in}} = e_1, b_{\mathrm{in}} = 0`$ crossing $`(1, 2, -1, -2)`$ the exact shape output $`b_{2,\mathrm{out}} = -\gamma(\sin(\pi\rho_\gamma)/\rho_\gamma)^2 \neq 0`$ ($`\rho_\gamma = \sqrt{1/4 + \gamma^2}`$). In the joint scaling limit with unit turn duration ($`l = 1`$) and $`d_{\mathrm{joint}} = G\alpha/(A_0\omega)`$ fixed ($`O(\lvert\omega\rvert + \alpha + \alpha^2/\lvert\omega\rvert)`$ error on finite strips), adding $`i d_{\mathrm{joint}}`$ to the shape-boost block continuously bridges the two non-commuting limits.*
3. *(Secondary $`\bmod 2d`$ topological loop invariant, exact $`L \to \infty`$ energy gap vs. $`\alpha = 0`$ gap collapse, stationary helical local minimum, and complete double-turn erasure.) On $`S^1_L \times T^2`$ with primary fluxes $`(d, 0, 0)`$ ($`d = 2`$), matching $`U(1)`$ transition phases to the longitudinally uniform reference $`M_\alpha`$ defines a global 1-form $`A = \mathcal{A} - \mathcal{A}_0`$ ($`dA = F - F_0`$) and the smooth-homotopy invariant*

```math
\mathcal{K} = \int_{S^1_L \times T^2} A \wedge (F + F_0) \pmod{2d}.
```

   *For $`N = R(x) M_\alpha`$, $`\mathcal{K} = \epsilon d \bmod 2d`$ where the $`SU(2)`$ lift of $`R`$ ends at $`(-1)^\epsilon`$; hence interleaved $`\pi`$-turns $`(1, 2, -1, -2)`$ carry $`\mathcal{K} = 2 \bmod 4`$ whereas $`(1, -1, 2, -2)`$ carries $`\mathcal{K} = 0 \bmod 4`$ at identical $`(E, P, Q)`$. At fixed small $`\alpha > 0`$ where Theorem `(G)` holds,*

```math
\inf_{\mathcal{K} = 2 \bmod 4,\ P = Q = 0} E = L I_* + \frac{2\pi^2 \iota}{L} + o(L^{-1}) \qquad (L \to \infty),
```

   *whereas at $`\alpha = 0`$, the label $`\mathcal{K} = 2 \bmod 4`$ persists but the energy gap vanishes ($`\inf E = 8\pi L`$, unattained, via degree-preserving localization of the periodic $`SU(2)`$ factor into balls of radius $`r \to 0`$ at static cost $`O(r)`$). Moreover, for fixed small $`\alpha > 0`$ and all sufficiently large finite $`L`$ ($`q = 2\pi/L`$), minimizing the reduced static functional $`V_q(p) = \mathcal{I}_q(S_q(p)) = I_* + \tfrac{1}{2}\iota q^2 + O(q^4)`$ over the compact 5-orbit $`O_\alpha`$ produces a smooth stationary helical solution $`g R_{qx} S_q(p)`$ in $`\mathcal{K} = 2 \bmod 4`$ with strict $`H^1`$ coercivity transverse to the 7-dimensional reduced-parameter manifold $`Y(g, p) = g R_{qx} S_q(p)`$ (5 transverse-orbit coordinates at $`m = 0`$ plus 2 rigid rotations transverse to $`e_3`$ at $`m = 1`$), yielding $`H^1 \times L^2`$ orbital stability of the compact minimizer set $`\arg\min_{O_\alpha} V_q`$ under small initial total energy excess and initial $`H^1`$ proximity up to the maximal time of smooth existence. **However, doubling the period** (two identical turns, $`\mathcal{K} = 0 \bmod 4`$, $`\theta = qx \in [0, 4\pi]`$) opens an exact negative half-harmonic mode ($`m = 1/2`$: $`m^2 - m = -1/4 < 0`$, linear growth rate $`\lvert q\rvert/2 + O(\lvert q\rvert^3)`$) and an explicit smooth periodic erasure path with $`\Pi = P = Q = 0, D \ge 1, \mathcal{K} = 0`$:*

```math
N_t(\theta, b) = R_{e_3}(\theta/2)\,R_{n(t)}(\theta/2)\,S(b), \qquad n(t) = (\sin t, 0, \cos t),\ t \in [0, \pi],
```

```math
J(t) = I_\alpha(S) + \frac{1}{2} q^2 \iota \cos^2(t/2) + q^4 r_q(t), \qquad J'(t) < 0 \quad \forall t \in (0, \pi) \quad (\text{small } q > 0),
```

   *followed by a strictly decreasing radial segment from $`S`$ to $`p`$ on the 5-condition slice, erasing two identical helical turns to the uniform transverse minimum with **zero energy barrier**.*

### Tier II — Primary-Verified Data Tables (Package 205)

#### Table 7. Package 205: Transverse Exchange & Bloch-Pair Positivity, Relaxed Shear Stiffness, High-Frequency Ray Shift, and Neutral $`SO(3)`$ Memory

| Certificate (`packet_205/raw/`) | Setup / Grid / Parameters | Primary Stiffness / Observable | Secondary Observable / Ratio | Convergence / Control Audit |
|---|---|---|---|---|
| `exchange.json` vs. `wrong-phase.json` | $`n = 64`$, $`d = 2.000000`$, $`A_0 = \sqrt{3}/2`$ | `exchange`: $`G = 885.885036`$, min eig `296.041767` (`fd` `296.042003`) | `wrong-phase`: $`G = 1703.283367`$, min eig `-4623.614311` (`fd` `-4623.546331`) | center norm: `1.935e-16` (`exchange`) vs. `4.208e-01` (rejected) |
| `bloch.json` (`(1, 0)` & `(1, -1)`, $`L = 3, 8`$) | $`n = 32`$, full 16-mode paired characters | `L = 3`: min eig `218.286818` / `1244.335280` | `L = 8`: min eig `42.021730` / `143.730330` | `(1, 0)` $`\lambda_1/k^2`$: `37.3226` (`L = 3`), `51.0923` (`L = 8`) |
| `bloch.json` (`(1, 0)` & `(1, -1)`, $`L = 64`$) | $`n = 32`$, lowest 5 ratios $`\lambda/k^2`$ | `(1, 0)`: min eig `0.689133`, ratios `53.6247 / 57.4278 / 124.1752` | `(1, -1)`: min eig `2.071998`, ratios `53.7439 / 101.3013 / 124.0003` | matches Schur-relaxed shear `53.71851` & comp `124.21500` |
| `bloch.json` (`shapes`, $`n = 64`$) | $`h = 0.02 / 0.01 / 0.005`$ (Schur complement) | relaxed min/max: `1826.0683/1827.0405`, `1805.3135/1805.5541`, `1800.0946/1800.1546` | shear $`c_{\mathrm{sh}}^2/\alpha`$: `54.50722 / 53.87695 / 53.71851` | comp $`c_{\mathrm{comp}}^2/\alpha`$: `125.00371 / 124.37344 / 124.21500` |
| `probe.json` (`rays`, $`n = 256, b_0 = 1`$) | $`h = 0.125 / 0.03125 / 0.0078125`$ ($`/h^2`$) | odd shift: `0.897684 / 0.821668 / 0.794919` (lim $`\pi/4 \approx 0.7854`$) | $`p_1/h^2`$: `-15.43381 / -14.38012 / -14.16674`; $`\Delta u/h^2`$: `26.92854 / 27.71778 / 28.06916` | $`\chi/h^2`$: `2.459496 / 2.952045 / 3.092935`; on-axis $`\chi_0/h^2`$: `12.564070` (lim $`4\pi`$) |
| `probe.json` (`powers`, flat train) | $`N = 1, 16, 4096`$; $`\delta \propto N^{-1}`$ vs. $`N^{-1/2}`$ | $`N^{-1}`$ dist from $`I`$: `0.650111 / 0.044178 / 0.000173` | $`N^{-1/2}`$ dist from $`I`$: `0.650111 / 0.696230 / 0.699750` | `Re U_21` at `N = 4096`: `-0.000122` (`N^{-1}`) vs. `-0.479387` (`N^{-1/2}`) |
| `neutral.json` (`[1, 2, -1, -2]`, $`n = 128`$) | $`\theta = 0.5 / 0.0625 / 1.997875`$ | $`E/\iota`$: `2.857143 / 0.044643 / 45.617190` | $`R_{21}`$: `-0.229849 / -0.003901 / -0.828427`; read: `0.055483 / 0.000015 / 0.970563` | $`\lVert Q\rVert/\iota \le 1.637\mathrm{e}{-16}`$; ODE err `6.336e-10 / 1.029e-11 / 1.657e-08` |

#### Table 8. Package 205: Soft-Probe Transport (`soft.json`), Joint-Limit Crossover (`ratio.json`), Secondary Loop Label (`loop.json`), and Double-Turn Erasure (`erase.json`)

| Certificate (`packet_205/raw/`) | Path / Regime / Grid | Rotation & Shape-Boost Output or Label $`\mathcal{K}`$ | Norm² Transfer / Path Energy / Seam Defect | Convergence / Exact Analytical Check |
|---|---|---|---|---|
| `soft.json` (`moments` & $`\gamma = 0`$, $`n = 128`$) | $`\gamma = -0.0702927199`$ (`n = 32, 64`); $`\gamma = 0`$ limit | `[1, 2, -1, -2]`: $`r = (0, -1, 0)`$; `[1, -1, 2, -2]`: $`(1, 0, 0)`$; `[2, 1, -2, -1]` & double: $`(0, 0, -1)`$ | shape $`b_2 = 0.000000`$ on all four paths | ODE err $`\le 2.666\mathrm{e}{-09}`$; matches exact $`U_*, I, U_*^{\mathsf{T}}, U_*^2`$ |
| `soft.json` ($`\gamma = -0.0702927`$, $`n = 128`$) | $`\alpha = 0`$ tetrahedral cubic coupling | `[1, 2, -1, -2]`: $`r = (+0.015681, -0.961008, +0.015058)`$, $`b_2 = +0.275656`$ | `[2, 1, -2, -1]`: $`b_2 = -0.008450`$; double: $`b_2 = +0.008709`$; `[1, -1, 2, -2]`: $`b_2 = 0.000000`$ | matches exact $`-\gamma(\sin(\pi\rho_\gamma)/\rho_\gamma)^2`$; ODE err $`\le 3.173\mathrm{e}{-09}`$ |
| `ratio.json` (`[1, 2, -1, -2]`, $`n = 512`$) | joint parameter $`d_{\mathrm{joint}} = 0 / 2 / 8 / 32`$ | shape norm²: `0.075990526 / 0.026826222 / 0.030959884 / 1.0241779e-06` | unitarity defect: `7.546e-13 / 7.481e-13 / 5.773e-13 / 2.713e-11` | bridges $`\alpha = 0`$ (`7.60%`) to $`\omega \to 0`$ (`0%`) |
| `ratio.json` (`[1, -1, 2, -2]`, $`n = 512`$) | joint parameter $`d_{\mathrm{joint}} = 0 / 2 / 8 / 32`$ | shape norm²: `3.6226265e-33 / 0.054008142 / 0.032058024 / 1.8708948e-06` | unitarity defect: `7.871e-13 / 7.822e-13 / 5.796e-13 / 2.594e-11` | ordering flips at $`d_{\mathrm{joint}} = 2`$ (`0.0540` vs. `0.0268`) |
| `loop.json` (`n = 64`, $`d = 2.000000`$) | `[1, 2, -1, -2]`, `[2, 1, -2, -1]`, `[3, 3]`, `[-3, -3]` | $`\mathcal{K}_{\mathrm{Fourier}} = 2`$, $`\mathcal{K}_{\mathrm{direct}} = 2`$ | `[1, -1, 2, -2]` & double `[1, 2, -1, -2]^2`: $`\mathcal{K} = 0`$ (`-2.206e-19`, `4.807e-17`) | curvature defect `1.426e-13`, lift defect `0.0` |
| `erase.json` (`turn = 1`, $`n = 16 / 64`$) | single turn ($`\mathcal{K} = 2 \bmod 4`$) | path cost start/mid/end: `0.987215 / 0.496002 / 5.797e-32` (`16`); `0.999197 / 0.499749 / 2.175e-30` (`64`) | mid seam defect `2.82843` ($`\sqrt{8}`$, inadmissible!) | $`m = 1`$ minus mode: `0.000e+00` (rigid rotation); $`m = 1/2`$ forbidden |
| `erase.json` (`turn = 2`, $`n = 16 / 64`$) | double turn ($`\mathcal{K} = 0 \bmod 4`$) | path cost start/mid/end: `0.987215 / 0.496002 / 1.433e-31` (`16`); `0.999197 / 0.499749 / 2.221e-30` (`64`) | mid seam defect `4.899e-16` (exact periodic closure!) | $`m = 1/2`$ minus mode: `-0.244332` (`16`) / `-0.249644` (`64`, lim `-0.25`) |

---

## 6. Tier III — Exclusions, Rejected Controls, and Consolidated `OPEN` Ledger

In accordance with the strict preregistered negative-control discipline of Packages **202–205**, the following artifacts, bugs, and over-interpretations are explicitly excluded:
- **Package 202 (`packet_202/REJECTED.md`):** Zero average charge density does not imply zero spatial current (the rest start $`\Pi = 0`$ already carries nonzero spatial current). Section arrow return, slow-envelope rotation, and full $`(N, \Pi)`$ phase-space return are distinct; neither integer quantization nor self-selected period follows. The short $`t = 24`$ record of `wide` still contained a measurable outgoing front (`1.299e-03`), resolved by extending to $`t = 30`$ (`1.954e-14`), and the coarse-grid energy tail of `half0` (`8.760e-03`) dropped to `2.068e-06` on `half1` (no positive retention allowed). The initial `BLIND.md` quartic frequency-shift formula for free $`l`$ was rejected after missing a factor of $`l^2`$ hidden at $`l = 1`$ (`1.627304` vs. corrected `1.574570` and measured `1.574563`). On `lateskew0` (`dx = 1/16`), open-trapezoid half-interval summation missed endpoint weights by `1.622e-05` (`> 1e-6`, dropping to `9.120e-07` on `lateskew1`), controlled analytically by $`\sqrt{\delta E^2 + 2\,dx\,\delta E}`$ while full-period budgets passed. An early debugging version of `cycle.py` omitted the $`\cos y`$ Jacobian (fixed before all archived runs). Planar separation is not a no-go theorem for arbitrary 3D geometries.
- **Package 203 (`packet_203/REJECTED.md`):** Of 165 V100 FP64 releases, 50 failed basic budget or preparation gates and are excluded from positive conclusions (`left0` at `m = 64` suffered catastrophic momentum loss even on a single exact left-moving pulse; `mid1/2` at `m = 128` failed even at halved `dt`; `e644` failed `P` at `m = 384`; `scaled/long/level` failed centered-stencil `P` at low $`\alpha`$; `stretch0/1` had an input bug dividing instead of multiplying by $`\sqrt{3}`$, reducing `w` by a factor of 9; `pairbase/pairother/pairM/pairlow` failed even with the paired derivative). Single-node stage-integrated current is not an exact discrete flux across spatial stencil links (diverging from small charges on `mid4` and `smallcarrier0`). Initial narrow-probe orthogonal runs `wort0/1` and `wakeother0/1` failed the 2% vector convergence gate on `m = 128, 192` (resolved on `morebase/moreother` at `m = 256, 384` and on broad probes `broad*`). One-step trimming in `ranktrim` verifies finite sensitivity (`47.05x`/`46.53x`), not exact numerical zero or multi-step convergence; exact small-$`\epsilon`$ reachability is a continuum theorem. Full-frequency linear transmission cannot recover segment signs, profiles, or canceled blocks, and strict circular-polarization saturation `1` is unattained on any compact probe.
- **Package 204 (`packet_204/REJECTED.md`):** All 9 central-stencil axisymmetric runs (`r*`) failed (`E, P, Q, D, chord` blowup on strong blocks; $`Q`$ drift on `r40x4y1d4aP`), and 4 of 42 adjoint-stencil runs (`b40x4y1d4pP/pM/pO/aP`) failed the `0.005` $`Q`$-drift gate and were replaced by `x6y2`/`x8y3` refinements. Initial planar-source extraction `flat*` suffered periodic-wraparound artifact sources (`max dM = 1.002e-02`, rejected and replaced by `src*` with `max dM <= 1.970e-08`), and all three planar-source approximations failed the quantitative 3D comparison (`L²` error `0.85–2.39`). Late small cylinder energy (`< 10^{-6}` of peak) lies below the local balance error and does not prove exact zero orientation; vanishing of the two-ball cubic coefficient at the magic angle $`c^2 = 1/3`$ does not imply vanishing of fifth or higher nonlinear orders; and the first-moment radiation functional is not a conserved charge.
- **Package 205 (internal negative controls & `EXCHANGE.md` / `ERASE.md` / `OPEN.md`):** A preliminary 2D scaling overclaim against lightlike profiles in `FIRST` was retracted and replaced by the exact center-of-energy proof for finite-energy 3D lightlike profiles in $`\mathbb{R}^3`$. An initial elliptic representative with wrong modular phase (`wrong-phase.json`, `center = 0.4208`, negative curvature `-4623.6`) is non-stationary under Möbius boosts and rejected; `restricted.json` omits independent imaginary coefficients of conjugate Bloch character pairs and is excluded from full holomorphic-kernel positivity. The double-turn erasure path `ERASE` lowers open-curve cost on a single turn too, but violates periodic closure with Frobenius seam defect $`\sqrt{8}\lvert\sin t\rvert`$ (`2.82843` at midpoint) and is inadmissible on one turn. Complete field return behind a front is compatible with nonzero soft-probe rotation (even for a contractible double cycle), so probe readout alone cannot uniquely recover $`\mathcal{K}`$, and absolute orientation of an isolated region without a reference frame is unobservable. Fixed-torus stability and positive fixed-area shear stiffness do not imply stability under period doubling or free-metric equilibrium.

#### Table 9. Consolidated `OPEN` Ledger Across Packages 202–205

| ID | Topic / Package | Established Boundary (Tier I / II) | Remaining `OPEN` Problem | Primary Archive Path |
|---|---|---|---|---|
| `202-O1` | Global smoothness up to $`t_*`$ for $`\alpha > 0`$ (202) | Planar splitting at $`t_* = (R - L + E)/2`$ proved under $`D > 0`$ smoothness; global smoothness proved at $`\alpha = 0`$ from rest (`split02/12/22/32`). | Proving or refuting global smoothness up to $`t_*`$ at arbitrary finite amplitude for $`\alpha > 0`$ on the planar line remains open. | `packet_202/OPEN.md`, `packet_202/ENDS.md` |
| `202-O2` | Autonomous 3D receiver & inhomogeneous backgrounds (202) | Planar vacuum trapping is excluded and filled helix rocking is transversely Floquet-unstable at small $`p`$ (`cycles.json`, `late*`). | Existence or general prohibition of an autonomous localized 3D receiver in pure $`S^2`$, localization on inhomogeneous filled media, and transverse-layer delay vs. retention remain open. | `packet_202/OPEN.md`, `packet_202/RESULT.md` |
| `202-O3` | Four-diagonal full return & $`H = 2`$ transport benchmark (202) | Corrected quartic $`B`$ (`fast11`) and slow-cycle $`I_3`$ (`slow01/11`) verified; strobed $`(\delta N, \delta\Pi) \approx (0.116, 0.200)`$ leaves return open. | Exact $`(N, \Pi)`$ return, general-envelope stability, multi-cycle continuation, uniform $`(l, \epsilon)`$ error bounds for four diagonals, and $`H = 2`$ transport (plus Paper LV `OPEN 201`) remain open. | `packet_202/OPEN.md`, `packet_202/TABLES.md` |
| `202-O4` | Non-quiet exteriors & 3D returning waves (202) | All numerical edge releases used a quiet vacuum exterior without returning incoming waves from outside. | Behavior under non-quiet exterior backgrounds and returning waves in full 3D dynamics remains open. | `packet_202/OPEN.md`, `packet_202/REJECTED.md` |
| `203-O1` | 3D persistence of vacuum orientation after lateral contact (203) | Planar local open-disk controllability proved for $`\alpha > 0`$; 3D causal realization holds only before lateral contact. | Persistence vs. decay of a transversely localized vacuum shift after lateral wave entry and stability to arbitrary 3D perturbations remain open (tested for axisymmetric $`R = 40, 80`$ in 204). | `packet_203/OPEN.md`, `packet_203/CONTROL.md` |
| `203-O2` | Joint 4-component $`(n_*, Q_{R,\perp})`$ rank & higher-order charge (203) | At $`O(\epsilon^2)`$, $`Q_{R,\perp} = \epsilon^2 J Z_*`$ rigidly locks shift and charge; each 2-vector separately covers an open disk (`ranktrim`). | Whether higher-order transverse charge survives exact orientation erasure, joint 4-component rank on larger block trains, and non-retracing closed loops remain open. | `packet_203/OPEN.md`, `packet_203/MEMORY.md` |
| `203-O3` | Joint $`(\epsilon, \alpha) \to 0`$ scaling & arbitrary-amplitude regularity (203) | Small-$`\epsilon`$ expansions at fixed $`\alpha > 0`$ and $`\alpha = 0`$ transparency ($`\sup\lvert A'\rvert\sup\lvert B'\rvert < 1`$) proved (`pairlevel`, `broadquiet`). | Joint limit behavior as $`\epsilon, \alpha \to 0`$ outside tested smoothings and continuation up to $`t_*`$ at arbitrary finite amplitude remain open. | `packet_203/OPEN.md`, `packet_203/SCATTER.md` |
| `203-O4` | Discretization stability on steep strong single waves (203) | 50/165 releases failed basic gates (including `left0`, `mid1/2`, `e644`, `pairbase`) due to steep-gradient grid instability. | Identifying a provably stable high-order discretization for steep finite-amplitude neutral waves without in-flight filtering remains open. | `packet_203/OPEN.md`, `packet_203/REJECTED.md` |
| `204-O1` | Infinite-time persistence & $`C^\infty`$ vs. $`C^1`$ aperture regularity (204) | Axisymmetric 3D response decays to `0.8%–3.2%` of peak (`< 7.5%` with $`3\delta`$) by $`T = 112, 192`$ (`b40/b80`), with $`C^1`$ cutoff at $`\rho = R`$. | Infinite-time persistence/decay at finite amplitude, global 3D smoothness, comparison with $`C^\infty`$ cutoffs, and non-axisymmetric perturbations remain open. | `packet_204/OPEN.md`, `packet_204/APERTURE.md` |
| `204-O2` | Separating pre-collision diffraction from nonlinear restructuring (204) | All three planar-source retarded surrogates fail (`L²` error `0.85–2.39`), and late cylinder energy (`< 10^{-6}`) lies below balance error. | Quantitative separation of pre-collision diffraction vs. post-collision nonlinear source, lifetime scaling beyond two radii, and final orientation sign remain open. | `packet_204/OPEN.md`, `packet_204/RADIATION.md` |
| `204-O3` | Fifth-order survival of magic-angle two-ball erasure (204) | Exact cubic two-ball tail vanishes identically at $`(h \cdot n)^2 = 1/3`$ for all $`d > 2, \alpha \ge 0`$ with unique simple zero on $`t \ge 10d`$ (`tail.json`). | Whether magic-angle cancellation survives at fifth order in $`(\lambda, \sigma)`$ in full non-axisymmetric 3D evolution remains open. | `packet_204/OPEN.md`, `packet_204/TAIL.md` |
| `204-O4` | Applicability of weak cubic tail to $`\eta = 1`$ finite apertures (204) | Weak cubic functional predicts pure transverse $`e_2`$ tail (`angular.json`: `p₂ = -0.0525`, `e₂ = -0.0369` at $`R = 80`$). | Quantifying when the $`\eta \to 0`$ first-moment $`t^{-3}`$ tail governs full finite-amplitude ($`\eta = 1`$) 3D aperture evolutions remains open. | `packet_204/OPEN.md`, `packet_204/README.md` |
| `205-O1` | Spontaneous assembly from quiet $`\mathbb{R}^3`$ (205) | Smooth evolution on a fixed torus cannot change primary degree $`d`$ or $`\mathcal{K}`$, and quiet open-hemisphere/lightlike $`\mathbb{R}^3`$ states are excluded. | Whether any finite-energy dynamical channel can assemble a stable volumetric carrier (or paired opposite local sectors at zero global flux) from quiet $`\mathbb{R}^3`$ remains open. | `packet_205/OPEN.md`, `packet_205/STABILITY.md` |
| `205-O2` | Free-metric equilibrium, explicit $`\alpha_0`$, & global helical minimality (205) | Theorem `(G)`, positive fixed-area shear stiffness (`bloch.json`), and single-turn helical local minimum (`HELIX`) hold for $`0 < \alpha < \alpha_0`$ on a fixed torus; double turn is unstable. | States simultaneously selecting free area and length while staying stable under repetition, explicit lower bounds on $`\alpha_0`$ (to certify `0.003095`/`0.04`), full Bloch zone coverage, finite-$`q`$ minimizing axes, and global minimality on $`T^3`$ remain open. | `packet_205/OPEN.md`, `packet_205/SHEAR.md`, `packet_205/HELIX.md` |
| `205-O3` | Nonlinear fate of double-turn erasure & $`\alpha = 0`$ gapless dynamics (205) | Double-turn $`m = 1/2`$ growth rate $`\lvert q\rvert/2`$ and zero-barrier decreasing path (`erase.json`) are proved; at $`\alpha = 0`$, static gap vanishes in $`\mathcal{K} = 2 \bmod 4`$. | Global smoothness during nonlinear double-turn decay, energy partition between outgoing radiation and residual modes, and dynamical decay vs. persistence at $`\alpha = 0`$ remain open. | `packet_205/OPEN.md`, `packet_205/ERASE.md`, `packet_205/LOOP.md` |
| `205-O4` | Nonlinear finite-frequency probe back-reaction (205) | High-frequency ray shifts (`probe.json`), soft-probe transport (`soft.json`), and joint-limit crossover (`ratio.json`) are established in linear/asymptotic regimes. | Nonlinear back-reaction of a finite-energy counter-propagating probe on the carrier at finite frequency in full 3D PDE evolution remains open. | `packet_205/OPEN.md`, `packet_205/SOFT.md`, `packet_205/WRITE.md` |

---

## 7. Primary Archive Provenance and Independent Verification

> [Line omitted in this extract.]

```sh
shasum -a 256 -c SHA256SUMS_PAPER_LVI.txt
PYTHONDONTWRITEBYTECODE=1 python3 -B verify_paper_lvi.py
PYTHONDONTWRITEBYTECODE=1 python3 -B -O verify_paper_lvi.py --self-test-tamper
```
