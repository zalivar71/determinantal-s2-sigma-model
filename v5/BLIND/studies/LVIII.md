# Study LVIII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, and Verification Architecture

All dynamical, variational, spectral, and topological results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$) specialized to the quiet uniform vacuum ($`a_{\mathrm{vac}} = 0, b_{\mathrm{vac}} = 1`$):

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(1)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad N(t, x, y, z) \in S^2 \subset \mathbb{R}^3,
```

with parameter $`\alpha \ge 0`$ and spacetime determinant $`D = \det(I + \sum_{i=1}^3 B_i B_i^{\mathsf{T}} - u_{\mathrm{vel}} u_{\mathrm{vel}}^{\mathsf{T}}) > 0`$ ($`B_i = \partial_i N`$, $`u_{\mathrm{vel}} = \partial_t N`$). Canonical momentum, Noether $`SO(3)`$ charge density and spatial currents, energy density, momentum density, and pullback area two-form on $`D > 0`$ are

```math
\Pi = 2 F'_\alpha(D)\,\mathrm{adj}(M_{\mathrm{st}})\,u_{\mathrm{vel}}, \qquad q_{\mathrm{vec}} = N \times \Pi, \qquad J_i^{\mathrm{cur}} = N \times \mathcal{L}_{N_i}, \qquad \mathcal{E} = \Pi \cdot u_{\mathrm{vel}} - \mathcal{L}_\alpha, \qquad p_i = -\Pi \cdot B_i, \qquad \mathcal{F}_{\mu\nu} = N \cdot (N_\mu \times N_\nu).
```

Across all four Packages **210–213**, the background medium is a degree-two periodic texture on a transverse square 2-torus $`T^2_L`$ of side $`L`$ carrying uniform null rotation at rate $`a \neq 0`$ around the unit axis $`e = e_2`$ (in the coordinate convention of Package 209; cyclic permutation $`(3, 1, 2)`$ places $`e`$ on the third axis):

```math
N_{\mathrm{bg}}(t, x, y, z) = R_e\bigl(a(t - z)\bigr)\,m_\alpha(x, y), \qquad w(\zeta) = \frac{\wp\bigl((x + i y)/L\bigr)}{\wp(1/2)}, \qquad m = \frac{(2\Re w,\, 2\Im w,\, 1 - \lvert w\rvert^2)}{1 + \lvert w\rvert^2},
```

where $`m`$ is the exact square-lattice degree-two holomorphic map ($`m_y = J m_x`$, $`J V = m \times V`$, $`j = \lvert m_x\rvert^2`$, $`M = \langle j\rangle = 8\pi/L^2`$, $`Z = e \cdot m`$, $`X = e \times m`$, $`C = J X = e - Z m`$, $`I = \langle 1 - Z^2\rangle`$, and $`\langle\cdot\rangle`$ denotes the cross-sectional average over $`T^2_L`$) and $`m_\alpha = m + O(\alpha)`$ is its true smooth stationary continuation for sufficiently small $`\alpha > 0`$. Because several classical letters (`u, b, d, t, v`) recur in distinct roles across the four packages, local notation is explicitly declared inside every theorem and disambiguated with subscripts whenever two meanings appear together.

Throughout this monograph:
- **Tier I (Continuum Theorems):** Exact algebraic identities, determinant factorizations, elliptic continuation theorems, Ward/Carleman obstructions, nodal-gap and saddle theorems, and directional-inertia laws derived strictly from the unmodified action with complete hypotheses.
- **Tier II (Verified Certificates, Tables 1–8):** Every numeric token in every row and column of Tables 1–8 is sign-sensitively bound by `verify_paper_lviii.py` directly against primary JSON certificates inside `PAPER_LVIII_PRIMARY_INPUTS.zip`, with strict outward-only rounding (`floor` on lower bounds, `ceil` on upper bounds) for certified interval enclosures. (Note on curated provenance: each package's internal `COMPARE.md` note is omitted from `PAPER_LVIII_PRIMARY_INPUTS.zip` solely for internal-path and privacy hygiene, while every independently derived formula underlying `cross.json`, `axis.json`, `tilt.json`, and `oblique.json` is stated self-containedly in this monograph and re-verified from scratch against the verbatim primary JSONs by `verify_paper_lviii.py`.)
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 9):** Every rejected numerical control, falsified preliminary formula, and remaining open PDE/variational question across Packages 210–213 is documented explicitly with verified `packet_210..213/` archive provenance.

---

<a id="p210"></a>
## 2. Moving Null-Rotating Square Cells, Unfrozen Area-Form Readout, Hidden Transverse Growth, and Joint Long-Wave Resonance (Package 210)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Exact Null-Rotation Continuation, Unfrozen Bloch-Fourier Pencil, Four-Mode Soft Dispersion, Unique Slope-Matching Side $`L_*`$, and Area-Form Readout Ranks).**
*Consider the unmodified determinantal $`S^2`$ action on $`T^2_L \times \mathbb{R}_z`$ (or a longitudinal torus compatible with $`a`$) with null coordinates $`u = t - z`$, $`v = t + z`$, and rotating ansatz $`N = R_e(a u)\,n(u, v, x, y)`$:*
1. *(Exact null-rotation determinant and budgets for all $`\alpha \ge 0`$.) Setting $`B_{\mathrm{sp}} = I + n_x n_x^{\mathsf{T}} + n_y n_y^{\mathsf{T}}`$, $`A_0 = \det B_{\mathrm{sp}}`$, $`g_{\mathrm{sp}} = B_{\mathrm{sp}}^{-1}`$, $`Y = n_u + a(e \times n)`$, and $`W = n_v`$, the spacetime determinant factors identically as*

```math
D = A_0\bigl[1 - 4 g_{\mathrm{sp}}(W, Y) - 4\lvert W \wedge Y\rvert_{g_{\mathrm{sp}}}^2\bigr].
```

   *In particular, for $`W = 0`$ ($`n_v = 0`$), solving the static cross-sectional Euler–Lagrange equation at every $`u`$ is both necessary and sufficient for solving the full 3+1D PDE for every $`\alpha \ge 0`$ without closing the admissibility domain $`D > 0`$ as $`a`$ grows (on a longitudinal torus the path $`u \mapsto n(u, \cdot)`$ must close; on $`\mathbb{R}_z`$ any finite-support smooth path of static solutions is exact). With $`K = 2 A_0 F'_\alpha(A_0) g_{\mathrm{sp}}`$, exact fields are $`\Pi = R_e K Y`$, $`\mathcal{E} = F_\alpha(A_0) - F_\alpha(1) + Y \cdot K Y`$, $`p_z = Y \cdot K Y`$, $`p_i = -n_i \cdot K Y`$ ($`i = x, y`$), and $`q_{\mathrm{vec}} = J_z^{\mathrm{cur}} = R_e(n \times K Y)`$. At $`\alpha = 0`$ on $`n = m`$ ($`K = I`$, $`D = (1 + j)^2`$), pointwise area-form components are $`\mathcal{F}_{xy} = j(x, y)`$ and $`\mathcal{F}_{ti} = -\mathcal{F}_{zi} = a\partial_i Z`$ ($`i = x, y`$), while the cross-sectional averages are*

```math
\langle\mathcal{E}\rangle = M + a^2 I, \qquad \langle \mathbf{p}\rangle = a^2 I\,\hat z, \qquad \langle q_{\mathrm{vec}}\rangle = \langle J_z^{\mathrm{cur}}\rangle = a I e, \qquad \langle J_{x,y}^{\mathrm{cur}}\rangle = 0, \qquad \langle\mathcal{F}_{xy}\rangle = M, \qquad \langle\mathcal{F}_{ti}\rangle = \langle\mathcal{F}_{zi}\rangle = 0.
```

   *The exact lower bound $`\langle\mathcal{E} - p_z\rangle \ge M`$ is saturated identically along the whole family (providing no distance control along it); reversing $`a \mapsto -a`$ reverses $`\langle q_{\mathrm{vec}}\rangle`$ while reflecting $`z \mapsto -z`$ reverses $`\langle p_z\rangle`$ without flipping $`q_{\mathrm{vec}}`$; under a longitudinal Lorentz boost with factor $`\eta = \sqrt{(1 - \beta)/(1 + \beta)}`$, $`a' = \eta a`$ (the null rotation admits no rest frame).*
2. *(Exact unfrozen quadratic pencil and Jordan-block obstruction.) Around any stationary cross-section $`m`$ with transverse Hessian $`H`$, operator $`\mathcal{A} V = \nabla_V(K X)`$, skew part $`G = \mathcal{A} - \mathcal{A}^\dagger`$, and $`U[w, w] = 2 A_0 F'_\alpha\lvert w \wedge X\rvert_{g_{\mathrm{sp}}}^2 - 4 A_0^2 F''_\alpha g_{\mathrm{sp}}(w, X)^2 \ge 0`$, the exact Bloch-Fourier spectral pencil for modes $`e^{i(p \cdot x_\perp + k z - \omega t)}`$ ($`d = \omega - k`$, $`\sigma = \omega + k`$) is*

```math
H_p - d\sigma K - a^2 d^2 U - i a d G_p.
```

   *Whenever $`H_p \ge 0`$, every eigenvalue $`d`$ is strictly real (ruling out exponential growth while permitting a Jordan block of length 2). At $`\alpha = 0`$, $`H_p = \mathcal{D}_p^\dagger (1 + j)^{-1} \mathcal{D}_p`$ ($`\mathcal{D}_p = \nabla_x + J\nabla_y + i(p_x + J p_y)`$, $`\mathcal{D}_p \mathcal{D}_p^\dagger = -(\nabla^p)^2 + j > 0`$) has trivial cokernel and smooth 8-dimensional kernel $`P_p`$ for every $`p`$. The sheet $`d = 0`$ is exact for every $`p`$; for $`d \neq 0`$, eliminating the orthogonal complement at small $`(d, k)`$ and dividing by $`-d`$ gives on $`P_p`$*

```math
2 k + i a P_p G_p P_p + d\bigl[1 + a^2 P_p(U + G_p^\dagger H_p^+ G_p) P_p\bigr] + O(d^2 + \lvert k\rvert d^2), \qquad P_p G_p P_p = 2 P_p Z J P_p.
```

   *Whenever $`2 k + i a P_p G_p P_p = 0`$ on a nonzero $`V \in \ker H_p`$, a secular linear-in-time Jordan chain of length 2 arises, while strict positivity of the $`d`$-coefficient rules out any Jordan chain of length 3 (this is an exact condition on $`k`$, not an assertion that a prescribed finite longitudinal torus hits the resonance).*
3. *(Four slow counter-propagating coordinates, relaxed inertia $`B`$, and unique slope-matching side $`L_*`$.) At $`\alpha = 0`$, fixed $`a \neq 0`$, and $`\varepsilon = \lvert p\rvert + \lvert k\rvert \to 0`$ (nonuniform as $`a \to 0`$), the gyroscopic form $`P_0 G_0 P_0`$ has rank 4 on the 8D kernel. Eliminating those four modes leaves the four-dimensional slow subspace $`V = u_1 T + u_2 J T + r X + c C`$ with metric $`\mathrm{diag}(M, M, I, I)`$, exact $`O(p)`$ cross-coupling block $`-i I [p, \mathcal{J} p]`$ ($`\mathcal{J}(p_x, p_y) = (-p_y, p_x)`$, requiring the unfrozen transverse section), and fully relaxed internal inertia*

```math
B = \left\langle\frac{(1 - Z^2)^2}{1 + j} + \frac{1 + j}{j}\left\lvert f - \frac{(\partial_+ Z)^2}{1 + j}\right\rvert^2\right\rangle = B_0 + L^2 B_2, \qquad f = -\partial_+^2 \Delta^{-1}\bigl(Z^2 - \langle Z^2\rangle\bigr),
```

   *where $`B_0 = \langle\lvert f - (\partial_+ Z)^2/j\rvert^2\rangle_1 > 0`$ and $`B_2 = \langle \lvert f\rvert^2/j\rangle_1 > 0`$ (evaluated on the unit square; dropping the stiff $`H^+`$ relaxation retains only the first term of the first sum, `0.063660` vs. `0.373172` at $`L = 1`$). With $`h = a^2 I/M`$, $`g = a^2 B/I`$, $`D_T = \sigma + h d`$, and $`D_C = \sigma + g d`$, the leading counter-propagating dispersion at $`p \neq 0`$ is*

```math
D_T D_C = h \lvert p\rvert^2, \qquad \omega_\pm = \frac{(h g - 1) k \pm \sqrt{(h - g)^2 k^2 + h(1 + h)(1 + g)\lvert p\rvert^2}}{(1 + h)(1 + g)} + O(\varepsilon^2),
```

   *carrying **two** polarizations per branch in the leading symbol (never three independent amplitudes). By the periodic Poincaré inequality and sphere-measure bounds ($`B_2 \le 1/(2\pi^3) < (1 - 1/\pi)^2/(8\pi) \le I^2/(8\pi)`$ and $`B_0 > 0`$), there exists a **unique** square side*

```math
L_* = \sqrt{\frac{B_0}{I^2/(8\pi) - B_2}}
```

   *at which $`h = g`$ for every $`a \neq 0`$ (strictly incompatible with the isotropic side $`L_{\mathrm{iso}}`$ where $`h = 1/2, g = 2`$; no energy-minimization mechanism selects $`L_*`$).*
4. *(Area-form readout ranks, boost invariance of $`E_z`$, spacelike zero-invariant tilt, and nonlinear control.) Along any variation $`V`$, $`\delta\mathcal{F}_{\mu\nu} = \partial_\mu \kappa_\nu - \partial_\nu \kappa_\mu`$ ($`\kappa_\mu = N \cdot (V \times N_\mu)`$) yields the exact identity (for every $`p`$ and every $`\alpha \ge 0`$)*

```math
\delta\langle\mathcal{F}_{tz}\rangle = -i a d\,\delta\langle Z\rangle,
```

   *which vanishes identically on $`d = 0`$ and is invariant under longitudinal boosts ($`d' t_*' = d t_*`$). Writing $`E_i = \delta\langle\mathcal{F}_{ti}\rangle/i`$ and $`B_i = \tfrac12\epsilon_{ijk}\delta\langle\mathcal{F}_{jk}\rangle/i`$, the full readout on the $`d \neq 0, P > 0`$ branch has **rank 2** (not 3): for any single real wave covector $`E \cdot B = 0`$ identically, while the first variation of the product of averages with the background equals $`i M E_z \neq 0`$ on the conformal-height ($`b_1`$) row. At $`h = g = 1, \omega = \pm P/2`$ and $`k/\omega > 1`$, the real polarization tilt $`b_2^2/b_1^2 = 2\omega(k - \omega)/(3\omega^2 + k^2)`$ makes both $`\lvert E\rvert^2 - \lvert B\rvert^2`$ and $`E \cdot B`$ vanish at a spacelike wave covector (so zero signal invariants do not imply unit speed). Nonlinearly at $`\alpha = 0`$, any smooth conformal height path $`\lambda(u)`$ and cross-section translation $`(f(u), g(u))`$ give exact $`\langle p_z\rangle = (a^2 + \lambda'^2) I_\lambda + M(f'^2 + g'^2)`$, $`\langle q_e\rangle = a I_\lambda`$, $`\langle\mathcal{F}_{t\perp}\rangle = M(-g', f')`$, and $`\mathcal{F}_{tz} = 0`$ (a pure $`\lambda(u)`$ pulse transfers energy and shifts average tilt with zero averaged area-form signal).*

**Theorem 2.2 (Hidden Long-Wave Transverse Growth for Small $`\alpha > 0`$, Second-Moment Observability, and Joint Long-Wave Limit $`\alpha = \lambda\varepsilon^2`$):**
1. *(Exact parity separation and loss of $`O(\varepsilon)`$ third readout.) Fix $`a \neq 0`$ and sufficiently small $`\alpha > 0`$ (no explicit numerical radius established; threshold may depend on $`L`$) on the true stationary branch $`m_\alpha = m + O(\alpha)`$ continued to $`N_{\mathrm{bg}} = R_e(a u) m_\alpha`$ on $`T^2_L \times \mathbb{R}_z`$ (or compatible period). The product of the two half-shifts with a $`\pi`$-rotation around $`e`$ is an exact involution on Bloch amplitudes. In the odd sector at $`p = 0`$, only $`X_{b_\pm}`$ ($`b_\pm = (1, 0, \pm 1)/\sqrt{2}`$ up to axis convention) remain null while all other modes are gapped, and for **every** odd amplitude the averaged linear area form $`\delta\langle\mathcal{F}\rangle`$ and axial current vanish **identically** at every $`p`$. In the even sector, only $`T, J T, X`$ remain null at $`p = 0`$, forcing $`\delta\langle\mathcal{F}_{tz}\rangle = O_\alpha(\varepsilon^2)`$ on soft bounded-norm branches (losing the $`O(\varepsilon)`$ third readout that $`C`$ supplied at $`\alpha = 0`$).*
2. *(Fully relaxed twist stiffnesses, hidden exponential instability along the square side, and second-moment observability.) For each $`X_{b_\pm}`$, the linear static forcing of the Bloch correction lies in the odd-under-inversion, nontrivial-half-shift-character block, which has **zero kernel even at $`\alpha = 0`$**. Hence the optimal Bloch correction is smooth in $`\alpha`$, and evaluating $`U_b = \langle j_t^2\rangle`$ along the exact centered holomorphic twisted family yields the fully relaxed Schur stiffnesses at angle $`\theta`$ from the $`x`$-axis:*

```math
c_\pm(n) = c_\pm(x)\cos^2\theta + c_\mp(x)\sin^2\theta, \qquad c_\pm(x) = \frac{\alpha A_\pm}{L^2} + O(\alpha^2), \qquad -19.617 < A_+ < -19.604, \quad 179.977 < A_- < 179.990.
```

   *Eliminating the gapped complement in the odd sector at $`k = O(\lvert p\rvert)`$ and $`d = O_\alpha(\lvert p\rvert^2)`$ gives*

```math
(\omega - k)^2 = \frac{c_+(n)\,c_-(n)}{a^2 g_*^2}\,\lvert p\rvert^4 + o_\alpha(\lvert p\rvert^4), \qquad \lvert g_*\rvert = 2\langle Z^2\rangle + O(\alpha) > 0.
```

   *Hence along the square side ($`\theta = 0`$, and for all $`\lvert\theta\rvert < \theta_c`$ with $`\tan^2\theta_c = -A_+/A_-`$), the rotating square cell possesses an **exponentially growing mode** at arbitrarily long transverse wavelength with*

```math
\lim_{\alpha \downarrow 0}\lim_{\lvert p\rvert \downarrow 0} \frac{\lvert a\rvert\,\mathrm{Im}\,\omega_{\mathrm{grow}}}{\alpha\lvert p\rvert^2} = \frac{\sqrt{-A_+ A_-}}{2\langle Z^2\rangle L^2},
```

   *whereas along the diagonal ($`\theta = \pi/4`$) the pair is real (which does not prove stability of the whole map; the boundary $`\theta = \theta_c`$ requires the next order, and late nonlinear evolution is open). Although the linear averaged area form is identically silent on this growing mode, the intrinsic second-moment tensor $`S = \langle N N^{\mathsf{T}}\rangle = v I + (u_Z - v) e e^{\mathsf{T}}`$ ($`u_Z = \langle Z^2\rangle \le 1/\pi < 1/3 < v = (1 - u_Z)/2`$) detects both transverse tilt coordinates without external axes via $`\delta S = (u_Z - v)[(b \times e) e^{\mathsf{T}} + e (b \times e)^{\mathsf{T}}]`$, $`\lVert\delta S\rVert_{\mathrm{F}}^2 = 2(v - u_Z)^2 \lvert b\rvert^2 > 0`$ (identifying the axis line, though not serving as the full moving inertia matrix).*
3. *(Joint long-wave limit $`\alpha = \lambda\varepsilon^2`$ and leading-symbol resonance splitting.) In the even sector under $`\varepsilon = \lvert\mathbf{k}\rvert \to 0`$ with $`\alpha = \lambda\varepsilon^2`$ ($`\lambda`$ bounded), $`w = \omega/\varepsilon`$, $`k = k_z/\varepsilon`$, $`P = \lvert p\rvert/\varepsilon`$, and $`d = w - k`$, the height mode $`C`$ acquires static stiffness $`\ell = \lambda G_C/I`$ ($`G_C = 4\langle j^2(5 Z^2 - 1)\rangle > 0`$), giving the leading cubic dispersion (while $`X`$ retains $`\ell = 0`$)*

```math
d(D_T D_C - h P^2) - \ell D_T = 0.
```

   *At the isotropic root geometry $`h = 1/2, g = 2`$ with $`\mu^2 = \lambda G_C/(3 I)`$, this simplifies to $`(w - k)(w^2 - 1/9) - \mu^2(w + k/3) = 0`$, the characteristic polynomial of a real symmetric tridiagonal $`3 \times 3`$ matrix (simple roots whenever $`P\mu \neq 0`$). At $`k = 1/3`$, the crossing splits sequentially ($`\varepsilon \to 0`$ then $`\mu \downarrow 0`$) as $`w_\pm = 1/3 \pm \sqrt{2/3}\,\mu + O(\mu^2)`$ (physical half-splitting $`\sqrt{2 G_C \alpha/(9 I)}`$ when next-order detuning is negligible), and as $`d \to 0`$ for every $`\ell > 0, k \neq 0`$ ($`D_T \to 2 k \neq 0`$), the full height-source resolvent column $`(-\sqrt{h}\,P, D_T)^{\mathsf{T}}/[d(D_T D_C - h P^2) - \ell D_T]`$ approaches $`(\sqrt{h}\,P/(2 k \ell),\, -1/\ell)^{\mathsf{T}}`$, so its second (height) component approaches the finite leading-symbol limit $`-1/\ell`$ (limits $`\lambda \to 0`$ and $`d \to 0`$ do not commute; exact finite-$`\varepsilon`$ resolvent regularity at $`d = 0`$ remains open).*

### Tier II — Primary-Verified Data Tables (Package 210)

#### Table 1. Package 210: Square-Cell Quadrature Convergence (`cell.json`), Outward-Rounded Twist-Stiffness Enclosures (`first.json`, `second.json`), and Meromorphic Bloch Cross-Derivative (`bloch.json`)

| Certificate / Grid (`packet_210/raw/`) | Parameters / Direction | Degree / Residuals | Relaxed vs. Frozen Inertia / Bounds | Bloch Cross-Derivative / Growth Scale |
|---|---|---|---|---|
| `cell.json` ($`n = 16`$) | $`L = 1`$, $`\alpha = 0`$ | deg `1.999999995`, axis `3.142e-16`, `dxy = 2.971e-04` | $`I = 0.791199823`$, $`B_0 = 0.370266055`$, $`B_2 = 0.00290436299`$ | $`B = 0.373170418`$, frozen `0.061887214`, `aux = 3.378e-04` |
| `cell.json` ($`n = 32`$) | $`L = 1`$, $`\alpha = 0`$ | deg `2.000000000`, axis `2.847e-16`, `dxy = 2.072e-09` | $`I = 0.791199822`$, $`B_0 = 0.370268085`$, $`B_2 = 0.00290432231`$ | $`B = 0.373172407`$, frozen `0.063620813`, `aux = 3.601e-09` |
| `cell.json` ($`n = 64`$) | $`L = 1`$, $`\alpha = 0`$ | deg `2.000000000`, axis `2.998e-16`, `dxy = 2.263e-14` | $`I = 0.791199822`$, $`B_0 = 0.370268085`$, $`B_2 = 0.00290432231`$ | $`B = 0.373172407`$, frozen `0.063659634`, `aux = 3.623e-15` |
| `cell.json` ($`n = 128`$) | $`L = 1`$, $`\alpha = 0`$ | deg `2.000000000`, axis `2.996e-16`, `dxy = 4.860e-14` | $`I = 0.791199822`$, $`B_0 = 0.370268085`$, $`B_2 = 0.00290432231`$ | $`B = 0.373172407`$, frozen `0.063659653`, `aux = 7.208e-15` |
| `cell.json` ($`n = 256`$) | $`L = 1`$, $`\alpha = 0`$ | deg `2.000000000`, axis `3.000e-16`, `dxy = 8.997e-14` | $`I = 0.791199822`$, $`B_0 = 0.370268085`$, $`B_2 = 0.00290432231`$ | $`B = 0.373172407`$, frozen `0.063659653`, `aux = 1.524e-14` |
| `first.json` / `second.json` ($`n = 64`$) | certified outward brackets | $`\delta = 1\mathrm{e}{-14}`$, err `0.006016139` | $`A_+ \in [-19.616995, -19.604962]`$, $`A_- \in [179.977102, 179.989136]`$ | $`L_* = 4.1021742`$, $`\theta_c = 18.267594^\circ`$, rate `142.267159` |
| `bloch.json` ($`n = 64`$, $`(1, 0)`$) | $`P = 0.25 / 0.125 / 0.0625 / 0.03125`$ | Re: `9.992e-16` / `-2.293e-15` / `-1.055e-14` / `-9.871e-15` | Im: `-0.789589` / `-0.790797` / `-0.791099` / `-0.791175` | $`\lambda_+/P`$: `0.177293` / `0.177395` / `0.177420` / `0.177426` |
| `bloch.json` ($`n = 64`$, $`(0.6, 0.8)`$) | $`P = 0.25 / 0.125 / 0.0625 / 0.03125`$ | Re: `0.631414` / `0.632573` / `0.632863` / `0.632936` | Im: `-0.473410` / `-0.474392` / `-0.474638` / `-0.474699` | $`\lambda_+/P`$: `0.177200` / `0.177371` / `0.177414` / `0.177425` |

#### Table 2. Package 210: Leading-Symbol Dispersion & Area-Form Readout (`signal.json`, $`a = 1/2`$) and Isotropic Joint-Limit Cubic Splitting (`cross.json`, $`k = 1/3`$)

| Series / Mode (`packet_210/raw/`) | Geometry / Parameters | Frequency $`\omega`$ or Split Roots $`(w_1, w_2, w_3)`$ | Slopes $`(h, g)`$ or Isotropic Constants | Area-Form Readout $`(E_2^{(r)}, E_1^{(c)}, E_z^{(c)})`$ or $`\alpha/\varepsilon^2`$ |
|---|---|---|---|---|
| `signal.json` ($`L = 1`$, $`P = 0, k = 1`$) | sheet $`+1 / -1`$ | $`\omega = -0.789047 / -0.984382`$ | $`h = 0.007870210`$, $`g = 0.117913451`$ | longitudinal pure modes (transverse $`P = 0`$) |
| `signal.json` ($`L = 1`$, $`P = 1, k = 0`$) | sheet $`+1 / -1`$ | $`\omega = +0.083577 / -0.083577`$ | $`h = 0.007870210`$, $`g = 0.117913451`$ | $`E_2^{(r)} = 0.392511`$, $`E_1^{(c)} = 0.003089`$, $`E_z^{(c)} = -0.033063 / +0.033063`$ |
| `signal.json` ($`L = 1`$, $`P = 0.6, k = 0.8`$) | sheet $`+1 / -1`$ | $`\omega = -0.616530 / -0.802214`$ | $`h = 0.007870210`$, $`g = 0.117913451`$ | $`(-0.849225, +1.086585, +0.560379)`$ / `(+12.845511, -12.608151, +0.633836)` |
| `signal.json` ($`L = 1`$, $`P = 0.8, k = 0.6`$) | sheet $`+1 / -1`$ | $`\omega = -0.443122 / -0.620936`$ | $`h = 0.007870210`$, $`g = 0.117913451`$ | $`(-0.943299, +1.259779, +0.412659)`$ / `(+6.433541, -6.117061, +0.483002)` |
| `signal.json` ($`L_* = 4.102174`$, $`P = 0, k = 1`$) | sheet $`+1 / -1`$ | $`\omega = -0.766100 / -0.766100`$ | $`h = 0.132438584`$, $`g = 0.132438584`$ | matched longitudinal slopes ($`h = g`$) |
| `signal.json` ($`L_* = 4.102174`$, $`P = 1, k = 0`$) | sheet $`+1 / -1`$ | $`\omega = +0.321361 / -0.321361`$ | $`h = 0.132438584`$, $`g = 0.132438584`$ | $`E_2^{(r)} = 0.349335`$, $`E_1^{(c)} = 0.046265`$, $`E_z^{(c)} = -0.127130 / +0.127130`$ |
| `signal.json` ($`L_* = 4.102174`$, $`P = 0.6, k = 0.8`$) | sheet $`+1 / -1`$ | $`\omega = -0.420064 / -0.805697`$ | $`h = 0.132438584`$, $`g = 0.132438584`$ | $`(-0.456630, +0.693990, +0.482657)`$ / `(+0.875831, -0.638471, +0.635213)` |
| `signal.json` ($`L_* = 4.102174`$, $`P = 0.8, k = 0.6`$) | sheet $`+1 / -1`$ | $`\omega = -0.202572 / -0.716749`$ | $`h = 0.132438584`$, $`g = 0.132438584`$ | $`(-0.220205, +0.536685, +0.317497)`$ / `(+0.779140, -0.462661, +0.520906)` |
| `cross.json` (`cell`, $`n = 128`$) | isotropic $`h = 1/2, g = 2`$ | $`L_{\mathrm{iso}} = 1.95652784`$, $`a_{\mathrm{iso}} = 2.03692862`$ | $`G_C = 264.176562`$, $`G_C/(3I) = 111.297869`$ | $`Q'' = -2.029321`$, cubic coupling `-0.183957067` |
| `cross.json` ($`k = 1/3`$, $`\mu = 0 / 0.001 / 0.01`$) | height-cubic crossing | `(-0.333333, 0.333333, 0.333333)` / `(-0.333334, 0.332517, 0.334150)` / `(-0.333383, 0.325194, 0.341523)` | $`\mu = 0.001`$: half-split / $`\mu = \sqrt{2/3}`$ | $`\alpha/\varepsilon^2`$: `0` / `8.984898e-09` / `8.984898e-07` |
| `cross.json` ($`k = 1/3`$, $`\mu = 0.1 / 1`$) | strong-detuning cubic | `(-0.338370, 0.254470, 0.417234)` / `(-0.859340, -0.068356, 1.261029)` | simple roots for all $`P\mu \neq 0`$ | $`\alpha/\varepsilon^2`$: `8.984898e-05` / `8.984898e-03` |

---

<a id="p211"></a>
## 3. Nonlinear Longitudinal Exchange, Exact 3+1D Solitary-Pulse Continuation, Budgets & Compensation, and Integrable Slow Dynamics (Package 211)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Nonlinear Slow Longitudinal System, Exact Continuation to Smooth 3+1D PDE Solutions, Exact Rest/Boosted Budgets, Compensation Obstruction vs. Free Cauchy Closure, and Opposite First Area Moment).**
*Consider the unmodified determinantal $`S^2`$ action on $`T^2_L \times \mathbb{R}_z`$ in the quarter-turn-with-shift invariant subspace (preserving $`X`$ and $`C`$ out of the 8 static zeros; criticality inside this finite symmetry subspace implies full Euler–Lagrange criticality by averaging, without implying stability):*
1. *(Unfrozen slow longitudinal Lagrangian and canonical densities.) Setting $`\alpha = \lambda\epsilon^2`$, $`T = \epsilon t`$, $`S = \epsilon z`$, $`D_\pm = \partial_T \pm \partial_S`$, phase $`\epsilon r`$, conformal height $`\epsilon c`$, and unfrozen normal corrector $`\epsilon^2 h = -a H^+ G(X D_+ r + C D_+ c)`$ yields at order $`\epsilon^4`$ (divided by $`I\epsilon^4`$)*

```math
\mathscr{L} = \frac{1}{2}\sum_{w=r,c} D_+ w (D_- + g D_+) w - A c^2 D_+ r - \frac{1}{2} m_0^2 c^2, \qquad U = \langle (1 - Z^2)(1 - 3 Z^2)\rangle > 0, \quad A = \frac{a U}{I}, \quad m_0^2 = \frac{\lambda G_c}{I},
```

   *with full relaxed $`g = a^2 B_*/I`$ ($`B_* = \langle(1 - Z^2)^2/(1 + j)\rangle + \langle G X, H^+ G X\rangle`$; the second term cannot be dropped even at arbitrarily long wavelength). Background-subtracted canonical densities (minus the $`m_\alpha`$ background at identical $`a`$, up to $`O(\epsilon)`$ in scaled units) are*

```math
\frac{\Delta\langle q\rangle}{\epsilon^2 I} = r_T + g D_+ r - A c^2, \qquad \frac{\Delta\langle J^z\rangle}{\epsilon^2 I} = -r_S + g D_+ r - A c^2, \qquad \frac{\Delta\langle p\rangle}{\epsilon^2 I} = \frac{\Delta\langle E\rangle}{\epsilon^2 I} = a\bigl[(D_- + g D_+) r - A c^2\bigr],
```

   *and $`\langle\mathcal{F}_{tz}\rangle = \epsilon^2 a I D_+ c + O(\epsilon^3)`$. Reversing $`c \mapsto -c`$ reverses $`\langle\mathcal{F}_{tz}\rangle`$ while preserving $`q, J^z, p, E`$.*
2. *(Exact continuation to smooth solitary-pulse solutions of the unmodified 3+1D PDE.) For **every** fixed square side $`L > 0`$ and $`\lambda > 0`$, sufficiently small fixed $`0 < \lvert a\rvert`$, and then sufficiently small $`\epsilon > 0`$ with $`\alpha = \lambda\epsilon^2`$ (no explicit numerical existence radius computed), there exist **exact smooth solutions** of the full unmodified 3+1D PDE on $`T^2_L \times \mathbb{R}_z`$ of the form*

```math
N(t, x, y, z) = R_e\bigl(a(t - z) + \epsilon r(\epsilon z)\bigr)\,n(\epsilon z, x, y)
```

   *with cross-sectional degree 2, $`D > 0`$ everywhere, exponential decay $`n(s, \cdot) \to m_\alpha`$ as $`s = \epsilon z \to \pm\infty`$, and distinct asymptotic phase angles $`\Delta\phi = \epsilon\int l\,ds = \epsilon\Delta r_0 + O(\epsilon^2) \neq 0`$, continuing the leading critical profile ($`d_0 = 1 - g > 0`$)*

```math
l_0 = -\frac{A c_0^2}{d_0}, \qquad c_0(s) = \pm\frac{m_0\sqrt{d_0}}{\lvert A\rvert}\,\mathrm{sech}\!\left(\frac{m_0 s}{\sqrt{d_0}}\right), \qquad \Delta r_0 = -\frac{2 m_0\sqrt{d_0}}{A}.
```

   *Eliminating singular normal forcing via $`n = M(\epsilon c, w_\alpha(\epsilon c) + \epsilon^2 h)`$ ($`h \perp X, C`$), retaining $`D_s = \epsilon\partial_s`$ in the uniformly coercive operator $`B_\epsilon`$ under $`\lVert Y\rVert_\epsilon^2 = \lVert c\rVert_{H^1_s}^2 + \lVert l\rVert_{L^2_s}^2 + \lVert h\rVert^2 + \lVert\nabla_\perp h\rVert^2 + \lVert D_s h\rVert^2`$ and exponentially weighted higher norms ($`e^{\delta\sqrt{1 + s^2}}, j \ge 4`$), uniform invertibility of the bordered linearization follows from compactness of the cubic Hessian plus exact Pöschl–Teller factorization of $`-\partial_y^2 + 1 - 6\,\mathrm{sech}^2 y`$ (one negative eigenvalue and one translation kernel), closing by contraction with Lagrange multiplier $`\nu = 0`$ by shift invariance. Stability is **not** proved, and longitudinal localization does not make the infinite background energy finite.*
3. *(Exact budgets, subluminal boosts, phase-step obstruction vs. Cauchy closure, and opposite first area moment.) On the exact rest-frame branch, $`\Delta\langle J^z\rangle = \Delta\langle p\rangle = 0`$ on every $`z`$-slice ($`P = 0`$ exact), and the boundary-adjusted action $`\mathcal{R} = \int(-\Delta\langle\mathcal{L}\rangle)\,dz + a I_\alpha\Delta\phi`$ ($`I_\alpha = \langle K X, X\rangle_{m_\alpha}`$) satisfies exact $`\mathcal{R} = E - a Q + a I_\alpha\Delta\phi`$, $`\partial_a\mathcal{R} = -Q + I_\alpha\Delta\phi`$, and $`E = \mathcal{R} - a\partial_a\mathcal{R}`$, yielding*

```math
\mathcal{R} = \epsilon^3 R_* + O(\epsilon^4), \quad R_* = \frac{2 I m_0^3 (1 - g)^{3/2}}{3 A^2}, \qquad E = \epsilon^3\frac{3 R_*}{1 - g} + O(\epsilon^4), \qquad Q - I_\alpha\Delta\phi = \frac{\epsilon^3 R_*}{a}\frac{2 + g}{1 - g} + O(\epsilon^4),
```

   *while $`Q = \epsilon I\Delta r_0 + O(\epsilon^2)`$ is first-order; all four quantities are **exactly** invariant under $`c \mapsto -c`$. Boosting to any fixed subluminal speed $`\lvert V\rvert < 1`$ (after reducing $`\lvert a\rvert`$ if needed so $`\lvert a_*\rvert = \lvert a\rvert\sqrt{(1 - V)/(1 + V)}`$ lies in the existence interval) gives exact $`Q = Q_*`$, $`\Delta\phi = \Delta\phi_*`$, $`E = \gamma E_*`$, and $`P = V E`$ (since $`a_*`$ varies with $`V`$, $`E^2 - P^2`$ is not constant along fixed lab $`a`$). Any finite collection of separated pure null phase waves $`R_e(a u + f(u)) m_\alpha`$ obeys $`Q_f = -I_\alpha J`$, $`E_f = P_f = -2 a I_\alpha J + I_\alpha\int f_u^2\,dz`$, making simultaneous closure of $`\Delta\phi`$ and $`Q`$ **impossible** in that class, whereas free compactly supported Cauchy data formed by the smoothly truncated pulse core plus three disjoint compensator intervals simultaneously achieve $`\Delta\phi = 0, Q = 0, P = 0`$ with excess energy upper bound $`E - P \in [E_{\mathrm{core}} - P_{\mathrm{core}}, E_{\mathrm{core}} - P_{\mathrm{core}} + O(\epsilon^3) + o(1)]`$ (upper bound only, not optimality or long-time dynamics). On the exact constant-$`V`$ branch, $`\mathcal{F}_{tz} = a(1 - V)\partial_z(e \cdot N)`$ integrates to **exact zero** along $`z`$ for every $`(x, y)`$, yet its first spatial moment*

```math
\int (z - z_0)\langle\mathcal{F}_{tz}\rangle\,dz = -a(1 - V)\int \langle Z - Z_{\mathrm{bg}}\rangle\,dz = \mp\frac{\pi a(1 - V) I(1 - g_*)}{\gamma\lvert A_*\rvert} + O(\epsilon)
```

   *remains **finite and opposite** for the two mirror branches as $`\epsilon \downarrow 0`$ (at the cost of diverging width, not in a fixed window).*

**Theorem 3.2 (Exact Sine-Gordon Integrability of the Slow System, Phase-Step Positivity, Kink-Antikink & Breather Solutions, and Folded Two-Phase Slow Solutions).**
*All statements below are exact for the leading nonlinear slow system of Theorem 3.1 (persistence in the full PDE at finite $`\epsilon`$ over long times is open):*
1. *(Characteristic reduction to sine-Gordon and phase-step positivity.) In local coordinates $`x_{\mathrm{ch}} = (T - S)/2`$, $`y_{\mathrm{ch}} = (T + S - g(T - S))/2`$, the slow equations are $`r_{x_{\mathrm{ch}}} = A c^2 + F(x_{\mathrm{ch}})`$, $`c_{x_{\mathrm{ch}} y_{\mathrm{ch}}} = -(m_0^2 + 2 A r_{y_{\mathrm{ch}}}) c`$. Setting $`H_{\mathrm{sg}} = m_0^2 + 2 A r_{y_{\mathrm{ch}}}`$ and $`K_{\mathrm{sg}} = 2 A c_{y_{\mathrm{ch}}}`$ gives $`H_{\mathrm{sg}}^2 + K_{\mathrm{sg}}^2 = R(y_{\mathrm{ch}})^2`$. On $`R > 0`$, writing $`H_{\mathrm{sg}} + i K_{\mathrm{sg}} = R e^{i\theta}`$ yields $`c = -\theta_{x_{\mathrm{ch}}}/(2 A)`$, $`\theta_{x_{\mathrm{ch}} y_{\mathrm{ch}}} = -R(y_{\mathrm{ch}})\sin\theta`$, and $`r_{y_{\mathrm{ch}}} = (R\cos\theta - m_0^2)/(2 A)`$. For $`F = 0`$ and $`R = m_0^2 > 0`$ in $`\tau = m_0(x_{\mathrm{ch}} + y_{\mathrm{ch}})`$, $`\xi = m_0(y_{\mathrm{ch}} - x_{\mathrm{ch}})`$, one obtains $`\theta_{\tau\tau} - \theta_{\xi\xi} + \sin\theta = 0`$, and every smooth localized history with vacuum ends obeys*

```math
\Delta r = -\frac{m_0}{4 A}\bigl(\mathcal{E}_s + \mathcal{P}_s\bigr), \qquad \mathcal{E}_s = \int \left[\frac{1}{2}(\theta_\tau^2 + \theta_\xi^2) + 1 - \cos\theta\right] d\xi, \qquad \mathcal{P}_s = -\int \theta_\tau \theta_\xi\,d\xi.
```

   *Hence vanishing total $`\theta`$-winding does **not** force $`\Delta r = 0`$, and exact spatial phase return ($`\Delta r = 0`$ at $`F = 0, R = m_0^2`$) forces the trivial solution.*
2. *(Exact kink-antikink collision and localized breather.) For $`0 < b_{\mathrm{sg}} < 1`$ ($`\gamma_b = (1 - b_{\mathrm{sg}}^2)^{-1/2}`$), $`\theta = 4\arctan[\sinh(\gamma_b b_{\mathrm{sg}}\tau)/(b_{\mathrm{sg}}\cosh(\gamma_b\xi))]`$ has zero total winding, $`\mathcal{E}_s = 16\gamma_b, \mathcal{P}_s = 0`$, $`\Delta r = -4 m_0\gamma_b/A`$, vanishing $`\theta`$ and area signal at $`\tau = 0`$ while $`c, q \neq 0`$, and slow lab velocity $`V(v) = [g + (2 - g)v]/[2 + g - g v]`$ (counter-propagating in $`S`$ for $`g < 1, b_{\mathrm{sg}} > g/(2 - g)`$). For $`0 < \Omega < 1`$ ($`\eta = \sqrt{1 - \Omega^2}`$), the breather $`\theta = 4\arctan[\eta\sin(\Omega\tau)/(\Omega\cosh(\eta\xi))]`$ has $`\mathcal{E}_s = 16\eta, \mathcal{P}_s = 0`$, nonvanishing step $`-4 m_0\eta/A`$, and slow period shift $`(2 + g, g)\pi/(m_0\Omega)`$ (full-PDE persistence at finite $`\epsilon`$ is open).*
3. *(Folded two-phase nonlinear slow solutions and rational two-step resonant coefficients.) In the normalized slow system $`c_{xy} + (1 + 2 r_y) c = 0`$, $`r_{xy} - 2 c c_y = 0`$, the explicit family $`z = Y(y) - x`$, $`Y(y) = y + b_{\mathrm{w}}\tanh y`$, $`c = \mathrm{sech}(z)`$, $`r = -\tanh z + \tfrac12 b_{\mathrm{w}}\tanh y + 0.3\sin x`$ is an exact solution both when $`Y'(y) > 0`$ ($`b_{\mathrm{w}} = 0.4`$) and when the phase argument folds with $`Y'(y) < 0`$ ($`b_{\mathrm{w}} = -2`$), confirming that argument folding alone implies neither irreversibility nor post-exit gain. Independently, the two-step resonant rational sums yield exact diagonal sum `0` (`-1/32, -1/32, +1/32, +1/32`) and off-diagonal coupling `-1/16` (`-1/32, -1/32`, rate `1/32`).*

### Tier II — Primary-Verified Data Tables (Package 211)

#### Table 3. Package 211: Solitary-Pulse Rest & Boosted Budgets ($`\lambda = 1, a = 1/2`$, $`n = 512`$) and Sine-Gordon Collision / Breather Checks (`slow.json`)

| Mode / Geometry (`packet_211/raw/slow.json`) | Parameters ($`L, V`$ or $`\tau`$) | Rest Rate $`a_*`$ / $`g_*`$ or $`(\mathcal{E}_s, \mathcal{P}_s)`$ | Phase Step / Charge ($`\Delta\phi/\epsilon, Q/\epsilon`$ or $`A\Delta r/m_0`$) | Budgets ($`E/\epsilon^3, P/\epsilon^3, (Q - I_\alpha\Delta\phi)/\epsilon^3`$) or Peak / Residual |
|---|---|---|---|---|
| `cells` ($`n = 128`$) | $`L = 1`$, $`L_{\mathrm{iso}} = 1.95652784`$ | $`I = 0.791199822`$, $`U = 0.498132622`$ | $`G_c = 3871.13585`$ | $`B_0 = 0.370268085`$, $`B_2 = 0.00290432231`$ |
| `pulses` ($`L = 1, V = 0`$) | $`a = +0.5`$, `+` branch | $`a_* = 0.500000`$, $`g_* = 0.117913451`$ | $`\Delta\phi/\epsilon = -417.381220`$, $`Q/\epsilon = -330.231947`$ | $`E = 5132660.15`$, $`P = 0.00`$, offset `7247019.98`, moment `-2704.776101` |
| `pulses` ($`L = 1, V = -1/3`$) | $`a = +0.5`$, `+` branch | $`a_* = 0.707107`$, $`g_* = 0.235826903`$ | $`\Delta\phi/\epsilon = -274.699696`$, $`Q/\epsilon = -217.342350`$ | $`E = 2533547.48`$, $`P = -844515.83`$, offset `2517588.27` |
| `pulses` ($`L = 1, V = +1/3`$) | $`a = +0.5`$, `+` branch | $`a_* = 0.353553`$, $`g_* = 0.058956726`$ | $`\Delta\phi/\epsilon = -609.673193`$, $`Q/\epsilon = -482.373322`$ | $`E = 11245997.01`$, $`P = +3748665.67`$, offset `20582241.04` |
| `pulses` ($`L_{\mathrm{iso}}, V = 0`$) | $`a = +0.5`$, `+` branch | $`a_* = 0.500000`$, $`g_* = 0.120508696`$ | $`\Delta\phi/\epsilon = -108.873207`$, $`Q/\epsilon = -86.140462`$ | $`E = 91366.40`$, $`P = 0.00`$, offset `129162.16`, moment `-184.581084` |
| `pulses` ($`L_{\mathrm{iso}}, V = -1/3`$) | $`a = +0.5`$, `+` branch | $`a_* = 0.707107`$, $`g_* = 0.241017391`$ | $`\Delta\phi/\epsilon = -71.516484`$, $`Q/\epsilon = -56.583829`$ | $`E = 45012.48`$, $`P = -15004.16`$, offset `44832.77` |
| `pulses` ($`L_{\mathrm{iso}}, V = +1/3`$) | $`a = +0.5`$, `+` branch | $`a_* = 0.353553`$, $`g_* = 0.060254348`$ | $`\Delta\phi/\epsilon = -159.156874`$, $`Q/\epsilon = -125.924890`$ | $`E = 200346.67`$, $`P = +66782.22`$, offset `366902.32` |
| `waves` (`pair`, $`n = 1024`$) | $`\tau = 0 / 1 / 6 / 7.853982`$ | $`\mathcal{E}_s = 20.000000`$, $`\mathcal{P}_s = 0`$ | $`A\Delta r/m_0 = -5.000000`$ | peak height: `2.497023` / `2.141783` / `1.999731` / `1.999981`; res `.005`: `1.529e-05` ($`\tau = 1`$) |
| `waves` (`osc`, $`n = 1024`$) | $`\tau = 0 / 1 / 6 / 7.853982`$ | $`\mathcal{E}_s = 9.600000`$, $`\mathcal{P}_s = 0`$ | $`A\Delta r/m_0 = -2.400000`$ | peak height: `1.199670` / `0.827738` / `0.413583` / `1.199670`; res `.005`: `1.066e-10` ($`\tau = 2.5\pi`$) |

#### Table 4. Package 211: Full-Determinant Normal-Corrector vs. Frozen Audit (`normal.json`) and Two-Phase Folded Slow Solutions (`axis.json`)

| Certificate / Run (`packet_211/raw/`) | Parameters / Corrector | Charge / Curvature or $`Y'(y)`$ | Momentum $`p`$ or Step Residuals | Admissibility $`\min D`$ or Resonant Sums |
|---|---|---|---|---|
| `normal.json` ($`n = 32 / 64 / 96`$) | spectral eq residual | `eq = 1.427e-08` / `1.008e-11` / `1.008e-11` | $`g = 0.117913451`$ vs. frozen $`g_0 = 0.020114910`$ (`n = 96`) | $`\lambda = 2.296118\mathrm{e}{-05}`$, $`l = -0.356876218`$ |
| `normal.json` ($`n = 64, \epsilon = 0.025`$) | `correct = False / True` | $`q = -0.321884 / -0.356769`$, curv `0.979507 / 0.881831` | $`p = +3.485\mathrm{e}{-02} / -5.195\mathrm{e}{-05}`$ | $`\min D = 1.192778 / 1.192791`$ (accepted pair) |
| `normal.json` ($`n = 96, \epsilon = 0.1`$) | `correct = False / True` | $`q = -0.320536 / -0.355171`$, curv `0.973856 / 0.878012` | $`p = +3.406\mathrm{e}{-02} / -8.261\mathrm{e}{-04}`$ | $`\min D = 1.079222 / 1.079307`$ |
| `normal.json` ($`n = 96, \epsilon = 0.025`$) | `correct = False / True` | $`q = -0.321884 / -0.356769`$, curv `0.979507 / 0.881831` | $`p = +3.485\mathrm{e}{-02} / -5.195\mathrm{e}{-05}`$ | $`\min D = 1.083458 / 1.083463`$ (matches $`n = 64`$ to $`10^{-6}`$) |
| `normal.json` ($`n = 96, \epsilon = 0.0125`$) | `correct = False / True` | $`q = -0.321952 / -0.356849`$, curv `0.979791 / 0.882030` | $`p = +3.489\mathrm{e}{-02} / -1.299\mathrm{e}{-05}`$ | $`\min D = 1.083673 / 1.083675`$ (cancellation control) |
| `normal.json` ($`n = 96, \epsilon = 0.00625`$) | `correct = False / True` | $`q = -0.321969 / -0.356870`$, curv `0.979912 / 0.882175` | $`p = +3.490\mathrm{e}{-02} / -3.248\mathrm{e}{-06}`$ | $`\min D = 1.083728 / 1.083728`$ (cancellation control) |
| `axis.json` (isotropic & rational) | $`b_{\mathrm{iso}} = 0.85495519`$, $`\Delta/\epsilon = 10.5497805`$ | diag sum `0` (`-1/32, -1/32, 1/32, 1/32`) | off-diag sum `-1/16` (`-1/32, -1/32`) | resonant rate `1/32` |
| `axis.json` ($`b_{\mathrm{w}} = 0.4`$, 3 pts) | $`(x, y) = (0.4, -1.2) / (0.8, 0.1) / (0.2, 1.4)`$ | $`Y' = 1.122008 / 1.396027 / 1.086461`$ | max res (`0.005`): `4.890e-06` / `2.711e-05` / `6.557e-06` | `4x` refinement per halving (`0.02 -> 0.01 -> 0.005`) |
| `axis.json` ($`b_{\mathrm{w}} = -2.0`$, 3 pts) | $`(x, y) = (0.4, -1.2) / (0.8, 0.1) / (0.2, 1.4)`$ | $`Y' = +0.389960 / -0.980133 / +0.567695`$ | max res (`0.005`): `7.805e-06` / `1.410e-05` / `7.297e-06` | folded phase ($`Y' < 0`$) exact in slow PDE |

---

<a id="p212"></a>
## 4. Exact Fourth Moment, 3D Full-Return Obstruction, Elliptic Wake Positivity, Odd-Plane Carleman Prohibition, and Aperture-Independent Local Combination (Package 212)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Exact Square-Torus Moment Recursion, 8:3:−1 Axial-Inertia Form, Exact Ward Identity on Full-Return Histories, and 3D Full-Return No-Go).**
1. *(Exact fourth moment and 8:3:−1 static kernel signature.) On the degree-two square-torus map $`m`$ with $`Z = e \cdot m`$, $`u_Z = \langle Z^2\rangle`$, and $`v_4 = \langle Z^4\rangle`$, the sphere-measure weight $`[Z^2 + m_1^2 m_3^2]^{-1/2}`$ has longitude average $`\rho(z) = J_0(1, z^2) = F(z^4)`$ satisfying $`[z(1 - z^4)\rho']' = 4 z^3\rho`$. Two integrations by parts establish the exact moment recursion*

```math
\langle \lvert Z\rvert^{r+4}\rangle = \frac{(r + 1)^2}{(r + 3)^2}\,\langle\lvert Z\rvert^r\rangle \qquad (r > -1),
```

   *yielding $`v_4 = 1/9`$ **exactly**, $`u_Z < 1/3`$, and $`D_* = (1 - 3 u_Z)/6 > 0`$. Across all 8 static zero modes ($`U, r, c, b, d`$) at $`\alpha = 0`$, the second variation of the static axial-current coefficient $`\mathcal{I}(n) = \langle K X, X\rangle`$ has exact $`L`$-independent signature*

```math
\mathcal{I}(0) - \mathcal{I} = D_*\bigl(8 c^2 + 3\lvert b\rvert^2 - \lvert d\rvert^2\bigr) + O(3),
```

   *demonstrating that transverse conformal shifts $`d`$ enter with opposite sign and can compensate height loss on a single slice.*
2. *(Exact Ward identity on fast-return histories.) Consider any smooth small-amplitude exact solution $`N = R_e(a(t - z))\exp_{m_\alpha}(w)`$ over $`N_{\mathrm{bg}}`$ with $`D`$ bounded away from zero, envelope velocity $`v`$ ($`v_z \neq 1`$), and fast spatial return (annular Cesàro decay $`R^{-1}\overline{\int_{R < \lvert\mathbf{x} - v t\rvert < 2R}(\lvert w\rvert + \lvert\partial w\rvert)} \to 0`$ and vanishing annular $`L^1`$ axial-current excess so $`\overline{\int\Delta(j^z - v_z q)} = 0`$, which excludes general dipole wakes). Solving the single-period elliptic problem $`H_\alpha h_\alpha = \mathcal{I}_\alpha'(m_\alpha)`$ (uniformly invertible for small $`\alpha \ge 0`$) and forming $`B[n] = j^z - v_z q - a(1 - v_z)\mathcal{V}_{h_\alpha}`$ ($`\mathcal{V}_{h_\alpha}`$ the first variation of $`-\mathcal{L}`$ along $`h_\alpha`$) eliminates the linear term after integration by parts (making the remaining pointwise linear coefficient vanish identically), giving the exact first-jet bound*

```math
\left\lvert\overline{\int \frac{1}{2} B''[w, w]}\right\rvert \le C \lVert w, \partial w\rVert_\infty\,\overline{\int (\lvert w\rvert^2 + \lvert\partial w\rvert^2)},
```

   *which forces $`8\lVert c\rVert^2 + 3\lVert b\rVert^2 = \lVert d\rVert^2`$ on leading slow kernel amplitudes (for arbitrary sign changes of $`c`$; omitting $`h_\alpha`$ is illegal).*
3. *(Three-dimensional localized full-return obstruction.) Fix $`L > 0`$, $`a \neq 0`$, and $`\alpha = O(\epsilon^2) \ge 0`$. Suppose a family of **exact smooth solutions** satisfies the fast-return averaging hypotheses of part 2 at velocity $`v`$ ($`v_z \neq 1`$), admits a leading profile $`w(t, \mathbf{x}) = \epsilon W(T, X, \zeta) + o(\epsilon)`$ in spatial $`L^2(d^3 X)`$ together with physical first derivatives (including the long-time Cesàro average, with $`W`$ localized in $`X - v T`$ and periodic in $`T`$), and obeys $`\lVert w, \partial w\rVert_\infty = O(\epsilon)`$ on compact slow windows — together with first-jet remainder $`o(\epsilon^{3/2})`$ on compact slow windows **solely** to rule out a pure solenoidal translation at the exceptional speed $`v = (0, 0, (h - 1)/(h + 1))`$ (not needed for $`c = 0`$ at any speed). Then **$`W \equiv 0`$**: first-order $`a P G P(\partial_T + \partial_{X_z}) W = 0`$ transports $`(b, d)`$ along $`\hat z`$ at speed 1, forcing $`b = d = 0`$ in $`L^2`$; the Ward identity then forces $`c = 0`$; finally, testing against the three exact symmetry currents $`(n_x, n_y, e \times n)`$ with $`H_0^+`$-adjusted test probes yields $`P_+(T_h U - \frac{a I}{M}\nabla_\perp r) = 0`$, $`P_+(C_g r - a\,\mathrm{div}_\perp U) = 0`$ (plus $`a P_+\,\mathrm{curl}_\perp U = 0`$ at the exceptional speed), forcing $`U = r = 0`$. This theorem does **not** exclude phase steps (Package 211), uncompensated dipole wakes, lightlike speed $`v_z = 1`$, finite-time transients, or multi-scale evolutions.*

**Theorem 4.2 (Necessary Elliptic Positivity $`K > 0`$, Unavoidable Non-$`L^1`$ Dipole Wake, Odd-Plane Carleman Prohibition on $`h > 1 > g`$, and Aperture-Independent Local Combination).**
1. *(4-mode slow system, $`K > 0`$ necessity, and non-$`L^1`$ dipole wake.) In the full even 4-mode slow system ($`U, r, c`$ with $`L^2`$-gradient tails permitted, $`f = \overline{c^2} \in L^1, f \ge 0, \int f > 0`$), eliminating $`P_+`$ yields*

```math
T_h U = \frac{a I}{M}(\nabla_\perp r + J_\perp \nabla_\perp c), \qquad C_g r = a\,\mathrm{div}_\perp U + A f, \qquad K(k)\,\widehat r = i A (\mathbf{t}_w \cdot k)\widehat f, \qquad K(k)\,\widehat{\mathrm{div}\,U} = -\frac{a I}{M} A \lvert k_\perp\rvert^2 \widehat f,
```

   *where $`\mathbf{t}_w = (h - 1)\hat z - (1 + h)\mathbf{v}`$, $`\mathbf{l}_w = (g - 1)\hat z - (1 + g)\mathbf{v}`$, and $`K(k) = h\lvert k_\perp\rvert^2 - (\mathbf{t}_w \cdot k)(\mathbf{l}_w \cdot k)`$. Finite $`L^2`$-gradients of $`(U, r)`$ require **$`K`$ strictly positive definite** (ruling out indefinite and semidefinite $`K`$, including every small-$`a`$ rest-frame lattice $`h, g < 1`$ and the isotropic boundary $`v_z = 1/3`$ at $`h = 1/2, g = 2`$). Whenever $`K > 0`$, $`\widehat{\mathrm{div}\,U}`$ has direction-dependent limits at $`k = 0`$, so the leading physical densities $`p_2^z = a^2 I\,\mathrm{div}\,U`$ and $`E_2 = M(1 + h)\,\mathrm{div}\,U`$ are **never in $`L^1`$** (and $`q_2 = I(r_{X_z} + a\,\mathrm{div}\,U)`$ is in $`L^1`$ solely at the exceptional speed $`v = g\hat z/(1 + g)`$, where $`q_2 = -I A f`$).*
2. *(Stationary elliptic regimes, zero longitudinal lines, and odd-plane Carleman prohibition.) In the rest frame of an axial traveling profile ($`\lvert v_z\rvert < 1`$, boosting $`h, g`$ by $`(1 - v_z)/(1 + v_z)`$) with finite-energy decay ($`c \in H^1(\mathbb{R}^3)`$, $`\nabla r, \nabla U \in L^2(\mathbb{R}^3)`$, $`m_0 > 0`$), stationary elimination $`U_z = \frac{a I}{M(h - 1)}(\nabla_\perp r + J_\perp \nabla_\perp c)`$ (a saddle elimination, **not** minimization when $`h > 1`$) gives transverse energy $`\frac{h}{2(h - 1)}\int(\lvert\nabla_\perp r\rvert^2 + \lvert\nabla_\perp c\rvert^2)`$ and forces zero longitudinal lines $`\widehat c(k_\perp, 0) = 0`$ (ruling out every single-signed $`c \in L^1`$). In $`g > 1 > h`$, $`H_{\mathrm{el}} = -(1 - g)\partial_z^2 - \frac{h}{h - 1}\Delta_\perp < 0`$ violates the exact virial identity $`K_{\mathrm{el}} = 3 m`$. In the sole remaining elliptic regime **$`h > 1 > g`$** (possible only for $`L > L_*`$), any smooth finite-energy decaying solution $`(c, r)`$ ($`c \in H^1(\mathbb{R}^3)`$, $`\nabla r, \nabla U \in L^2(\mathbb{R}^3)`$) with $`c`$ odd across a $`z`$-plane (or sharing any common plane of constant $`r`$ and $`c = 0`$) obeys exact $`z`$-slice stress conservation*

```math
\int_{\mathbb{R}^2}\left[\frac{1 - g}{2}(c_z^2 + r_z^2) - \frac{h}{2(h - 1)}(\lvert\nabla_\perp c\rvert^2 + \lvert\nabla_\perp r\rvert^2) - \frac{1}{2} m_0^2 c^2\right] dx\,dy = 0,
```

   *forcing $`c_z = r_z = 0`$ on that plane, whence extending $`c`$ by zero across the plane, linearly rescaling $`H_{\mathrm{el}}`$ to $`-\Delta`$, and applying the radial Carleman inequality $`\lVert r^{-\tau} r^2 \Delta w\rVert_{L^2(d\log r\,d\Omega)} \ge (\tau/2)\lVert r^{-\tau} w\rVert_{L^2(d\log r\,d\Omega)}`$ (on compactly supported punctured-ball test functions $`w \in C_c^\infty(B_R \setminus \{0\})`$ for large half-integer $`\tau`$) forces $`c \equiv 0`$ (general sign-changing profiles without an odd mirror plane remain open).*
3. *(Aperture-independent local combination and window-induced charge sign flip.) Pointwise before imposing the slow field equations, the three original order-$`\epsilon^2`$ densities obey*

```math
(g - 1) q_2 - (g + 1) j_2^z + \frac{p_2^z}{a} = I A c^2 \qquad (a \neq 0),
```

   *requiring the full normal-relaxed $`g`$ (not a new conservation law, and valid only when the combination is formed locally before removing the window boundary). On expanding ellipsoidal windows $`(R, R, \beta R)`$ in rescaled coordinates $`y`$, the dipole-wake shares $`(Z_\infty, S_\infty)`$ vary continuously with aspect $`\beta`$ (`0.472800`, `0.666667`, `0.826436` for $`\beta = 0.5, 1, 2`$), and for the tilted isotropic velocity $`v = (4/15, 0, 0)`$ ($`h = 1/2, g = 2`$) changing the box $`z`$-half-axis from `1` to `0.25` flips the sign of windowed $`Q_2`$ from `-0.925926` to `+0.366052` while the local combination remains identically `1`.*

### Tier II — Primary-Verified Data Tables (Package 212)

#### Table 5. Package 212: Exact Fourth-Moment & 8:3:−1 Kernel Derivatives (`cell.json`), Wake Positivity Classification (`wake.json:test`), and Gaussian Ellipsoidal Aperture Weights (`wake.json:rows`)

| Certificate / Regime (`packet_212/raw/`) | Parameters / Velocity $`v`$ | Moments / Kernel Parameters | Measured Derivatives or $`K`$ Eigenvalues | Exact $`D_*`$ or Surface/Volume Aperture Shares |
|---|---|---|---|---|
| `cell.json` ($`n = 16 / 32 / 128`$) | step `0.00625` | $`u_Z = 0.208800178`$, $`v_4 = 0.111111111`$ (`n = 128`) | height `0.498124`, tilt `0.186797`, other `-0.062266` | $`D_* = 0.062266578`$ (exact ratio `8 : 3 : -1`) |
| `wake.json` (`small`, $`L = 1, a = 0.5`$) | $`v = (0, 0, 0) / (0.1, 0, 0) / (0, 0, -1/3)`$ | $`h = 0.007870`$, $`g = 0.117913`$ | $`\lambda_{\min}(K)`$: `-0.875144` / `-0.886448` / `-0.334287` | indefinite ($`K \not> 0`$, excludes $`L^2`$ wake) |
| `wake.json` (`iso`, $`L_{\mathrm{iso}}, a_{\mathrm{iso}}`$) | $`v = (0, 0, 0) / (0, 0, 0.2) / (0.2, 0, 0)`$ | $`h = 0.500000`$, $`g = 2.000000`$ | $`\lambda_{\min}(K)`$: `+0.500000` / `+0.320000` / `+0.320000` | $`K > 0`$ (virial excludes stationary $`g > 1 > h`$) |
| `wake.json` (`iso`, boundary & super) | $`v = (0.4, 0, 0) / (0, 0, 1/3)`$ | $`h = 0.500000`$, $`g = 2.000000`$ | $`\lambda_{\min}(K)`$: `-0.220000` / `0` (`-2.220e-16` roundoff) | indefinite / semidefinite boundary excluded |
| `wake.json` (`wide`, $`L = 10, a = 0.976197`$) | $`v = (0, 0, 0) / (0, 0, 0.2)`$ | $`h = 3.000000`$, $`g = 0.795780`$ | $`\lambda(K)`$: `(0.408439, 3, 3)` / `(0.676051, 3, 3)` | strictly elliptic ($`h > 1 > g`$, $`K > 0`$) |
| `wake.json` (`wide`, tilted & $`s = 1`$) | $`v = (0.1, 0, 0) / (0, 0, 0.443139)`$ | $`h = 3.000000`$, $`g = 0.795780`$ | $`\lambda(K)`$: `(0.400824, 2.935784, 3)` / `(0.227444, 3, 3)` | $`v_z = g/(1 + g)`$: $`q_2`$ wake-free, $`K > 0`$ |
| `wake.json` (Gaussian $`R = 16, n = 16`$) | $`\beta = 0.5 / 1 / 2`$ (coarse control) | $`Z_{\mathrm{vol}}`$: `0.527182` / `0.333197` / `0.172041` | $`S_{\mathrm{vol}}`$: `0.472654` / `0.666394` / `0.826350` | $`Z_{\mathrm{surf}}`$: `0.527200` / `0.333333` / `0.173564` |
| `wake.json` (Gaussian $`R = 16, n = 64`$) | $`\beta = 0.5 / 1 / 2`$ (converged) | $`Z_{\mathrm{vol}}`$: `0.527200` / `0.333333` / `0.173564` | $`S_{\mathrm{vol}}`$: `0.472800` / `0.666667` / `0.826436` | exact match to $`S_{\mathrm{surf}}`$: `0.472800` / `0.666667` / `0.826436` |

#### Table 6. Package 212: Direct 4D-Determinant Mixed-Jet Audit (`jet.json`, $`\epsilon = 0.01, 0.005`$ Extrapolation) and Tilted-Window Sign Flip (`tilt.json`, $`n = 64`$)

| Certificate / Run (`packet_212/raw/`) | Parameters / Corrector | Axial Charge & Current $`(q_2, j_2^z)`$ | Momentum & Energy $`(p_2^z, E_2)`$ | Local Combination / $`\min D`$ or Matrix Error |
|---|---|---|---|---|
| `jet.json` ($`n = 32, a = +0.5`$) | `correct = False / True` | `(+0.071390, -0.126410)` / `(+0.090737, -0.107063)` | `(+0.095035, 8.891494)` / `(+0.104708, 8.901168)` | comb `0.268413` / `0.249066` ($`= a U`$), $`\min D = 1.874824`$ |
| `jet.json` ($`n = 32, a = -0.5`$) | `correct = False / True` | `(+0.569523, +0.371723)` / `(+0.588870, +0.391070)` | `(-0.344101, 8.452358)` / `(-0.353775, 8.442685)` | comb `-0.229719` / `-0.249066` ($`= a U`$), $`\min D = 1.874839`$ |
| `jet.json` ($`n = 64, a = +0.5`$) | `correct = False / True` | `(+0.071392, -0.126408)` / `(+0.090737, -0.107063)` | `(+0.095036, 8.891496)` / `(+0.104708, 8.901168)` | comb `0.268411` / `0.249066`, $`\min D = 1.193147`$ |
| `jet.json` ($`n = 64, a = -0.5`$) | `correct = False / True` | `(+0.569525, +0.371725)` / `(+0.588870, +0.391070)` | `(-0.344102, 8.452357)` / `(-0.353775, 8.442685)` | comb `-0.229722` / `-0.249066`, $`\min D = 1.193160`$ |
| `tilt.json` ($`n = 64`$, box $`z = 1.0`$) | $`h = 1/2, g = 2`$, $`v = (4/15, 0, 0)`$ | $`Q_2 = -0.925926`$, $`J_2 = -1.061728`$ | $`P_2 = -1.259259`$, $`E_2 = -3.777778`$ | comb `1.000000`, $`\max\lvert K - \tfrac92 H\rvert = 2.78\mathrm{e}{-17}`$ |
| `tilt.json` ($`n = 64`$, box $`z = 0.25`$) | $`h = 1/2, g = 2`$, $`v = (4/15, 0, 0)`$ | $`Q_2 = +0.366052`$ (sign flip!), $`J_2 = -0.349484`$ | $`P_2 = -0.414505`$, $`E_2 = -1.243514`$ | comb `1.000000`, $`\max\lvert K - \tfrac92 H\rvert = 2.78\mathrm{e}{-17}`$ |

---

<a id="p213"></a>
## 5. Exact Background-Subtracted Noether Identities, Nodal Action Gap, Universal Saddle Structure, and Axial / Oblique Directional Inertia Criteria (Package 213)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Exact Background-Subtracted Traveling-Wave Identities Without Long-Wave Limit, Nodal Action Gap, and Universal Two-Direction Saddle).**
1. *(Exact full-PDE identities without long-wave limit.) On $`D > 0`$ for any fixed $`(L, a, \alpha)`$, $`w, \partial w \in L^2(\mathbb{R}^3)`$ (admitting $`r^{-2}`$ dipole wakes), define the background-subtracted Lagrangian $`l_* = l - l(0) - Dl(0)[w]`$ ($`d^t = d^z = a K X(m_\alpha)`$). Its exact Noether densities $`p_* = p - a q + \partial_z(d^t \cdot w)`$ and $`e_* = \Delta(E - a q) + \sum_{i=x,y,z}\partial_i(d^i \cdot w)`$ are quadratically bounded and absolutely integrable, defining finite conserved integrals $`(\mathcal{E}, \mathcal{P})`$ (coinciding with $`\Delta(E - a Q), \Delta(P - a Q)`$ on compactly supported evolutions, without isolating $`E, P, Q`$ separately on open tails). For any smooth traveling profile $`n(x, y, z - v t)`$ ($`\lvert v\rvert < 1`$, $`b_v = 1 - v`$, $`u_v = (1 + v)/b_v`$, $`\xi = (z - v t)/b_v`$, $`Y = n_\xi`$), the determinant*

```math
D = D_0\bigl[1 + u_v\lvert Y\rvert_B^2 - 2 a (X, Y)_B - a^2\lvert X \wedge Y\rvert_B^2\bigr]
```

   *is **affine in $`u_v`$** at fixed profile in $`\xi`$, and $`W(v) = \mathcal{E} - v\mathcal{P} = b_v S(u_v)`$ ($`S = -\int l_*\,dx\,dy\,d\xi`$). At any smooth critical point (admitting scaling variations), exact*

```math
W' = -\mathcal{P}, \qquad \mathcal{E} - \mathcal{P} = W + b_v W' = 2 S' = 2\int D_0 F'_\alpha(D)\lvert Y\rvert_B^2\,dx\,dy\,d\xi > 0
```

   *(independently checked by pointwise $`E - 2 p + T^{zz} = 2 D_0 F'_\alpha(D)\lvert V + Z\rvert_B^2`$). At frozen profile, $`S_{uu} = \int F''_\alpha(D) D_0^2\lvert Y\rvert_B^4 < 0`$ for every finite $`\alpha \ge 0`$ and $`Y \neq 0`$; along a smooth critical branch $`w(u_v)`$ with Hessian $`H_\xi`$ in $`\xi`$-coordinates,*

```math
\frac{d\mathcal{P}}{dv} = -\frac{4}{b_v^3}\,\frac{d^2 S}{du_v^2}, \qquad \frac{d^2 S}{du_v^2} = S_{uu} - H_\xi[w', w'].
```

   *Thus every unconstrained minimum of $`S`$ ($`H_\xi \ge 0`$) must have $`d\mathcal{P}/dv > 0`$, whereas any branch with $`d\mathcal{P}/dv < 0`$ exhibits an explicit negative Hessian direction $`w'`$ (and $`\mathcal{E} - \mathcal{P} > 0`$ is completely compatible with $`d\mathcal{P}/dv < 0`$; stability under conserved integrals requires a separate analysis).*
2. *(Zero-line density vs. diverging shift cost, strict nodal action gap, and universal two-direction saddle.) For the dimensionless reduced equation $`(-\Delta + 1) F = F\mathcal{R}(F^2)`$ on $`H^1(\mathbb{R}^3)`$ ($`\widehat{\mathcal{R}}(k) = k_3^2/\lvert k\rvert^2`$, $`A_1(F) = \lVert F\rVert_{H^1}^2`$, $`D_4(F) = \langle F^2, \mathcal{R} F^2\rangle`$, $`C_* = \sup_{A_1 = 1} D_4 \in (0, \infty)`$, $`J_* = 1/(4 C_*)`$):*
   - *(A) Unattained infimum and diverging shift recovery:* Smooth compact zero-line test functions ($`\int F\,dy_3 = 0`$) are dense in $`H^1(\mathbb{R}^3)`$ — so their infimum of $`A_1^2/(4 D_4)`$ equals $`J_*`$ — yet it is **never attained**: concentration-compactness ($`L^2/L^6 \to L^{10/3}`$ interpolation + Brezis–Lieb splitting) plus bootstrap regularity and the strictly positive kernel $`(-\Delta + 1 + K)^{-1}`$ prove that every maximizer of $`D_4`$ is smooth, exponentially decaying, and strictly single-signed, violating zero lines. For $`F_L = e^{-\lvert y_\perp\rvert^2/2}(\phi(z) - L^{-1}\phi(z/L))`$, the $`H^1`$ compensation patch squared costs $`\frac{\sqrt{\pi}}{2 L}(2 + \frac{1}{2 L^2}) = O(L^{-1})`$, while the vortical shift $`L^2`$-norm squared diverges linearly as $`\sqrt{\pi}[\sqrt{2(1 + L^2)} - 1 - L] = O(L)`$.
   - *(B) Universal strict nodal action gap:* There exists a universal constant $`\delta > 0`$ (no explicit numerical value claimed; vacuous if no such solution exists) such that **every sign-changing solution** of $`(-\Delta + 1) F = F\mathcal{R}(F^2)`$ — in particular every admissible nontrivial zero-line solution — satisfies*

```math
J(F) = \int_{\mathbb{R}^3} F^2\,dy \ge (1 + \delta) J_*,
```

*proved by contradiction via compactness to a positive limit $`G > 0`$ and testing against the normalized negative part $`Y_n = F_n^-/\lVert F_n^-\rVert_{H^1}`$ (requiring neither a mirror plane nor any size bound).*
   - *(C) At least two strictly negative Hessian directions:* Every sign-changing solution possesses **at least two strictly negative directions** of $`J''[Y, Y] = \lVert Y\rVert_{H^1}^2 - \int V Y^2 - 2\langle F Y, \mathcal{R}(F Y)\rangle`$ (spanned by $`F^+, F^-`$, approximable by compact smooth zero-line perturbations with finite shift recovery) even **after** stationary elimination of $`(r, U)`$; any single scalar linear constraint leaves a negative direction. (Additionally, the full slow functional carries an infinite-dimensional negative shift subspace $`-M b_v t_w \int\lvert\delta U_z\rvert^2`$ already present on the background. Neither Hessian negativity nor $`d\mathcal{P}/dv < 0`$ alone proves dynamical growth in the Cauchy problem.)*

**Theorem 5.2 (Shape-Independent Negative Axial Inertia — Both Canonical and Windowed — Local Two-Sign Sensors, and Oblique Directional Inertia Criteria).**
1. *(Shape-independent canonical axial inertia.) On the elliptic axial velocity interval $`g < u_v = (1 + v)/(1 - v) < h`$ ($`h > 1 > g > 0`$, $`b_v = 1 - v`$, $`s_v = b_v(u_v - g)`$, $`t_w = b_v(h - u_v)`$, $`d_v = b_v s_v`$, $`B_v = b_v h/t_w`$), rescaling $`y_\perp = m_0 X_\perp/\sqrt{B_v}`$, $`y_3 = m_0 z/\sqrt{d_v}`$, and $`c = \frac{m_0\sqrt{d_v}}{\sqrt{2}\lvert A\rvert b_v} F(y)`$ reduces the stationary 4-mode system to $`(-\Delta + 1) F = F\mathcal{R}(F^2)`$ with zero lines ($`\lambda = 0`$ forces $`F = 0`$). Virial identities $`K = 3 N, J = N`$ make $`N = \int F^2`$ constant along any differentiable connected branch of critical forms, yielding (with linear $`m_0^1`$ volume scaling)*

```math
\mathcal{N} = \int c^2 = \frac{h N}{2 m_0 A^2}\,b_v f(u_v), \qquad W_{\mathrm{sl}} = I m_0^2 \mathcal{N} = C b_v f(u_v), \qquad C = \frac{I m_0 h N}{2 A^2} > 0, \qquad f(u_v) = \frac{(u_v - g)^{3/2}}{h - u_v},
```

```math
\mathcal{P}_{\mathrm{sl}} = -W_{\mathrm{sl}}' = C\bigl[f - (1 + u_v) f'\bigr] < 0, \qquad \frac{d\mathcal{P}_{\mathrm{sl}}}{dv} = -\frac{4 C f''}{b_v^3} < 0, \qquad \mathcal{E}_{\mathrm{sl}} - \mathcal{P}_{\mathrm{sl}} = 2 C f' > 0,
```

   *completely **independent of the unknown profile $`F`$** and of the sign of $`c`$. Transferring $`(\mathcal{E} - v\mathcal{P}, \mathcal{P}) = \epsilon(W_{\mathrm{sl}}, \mathcal{P}_{\mathrm{sl}}) + o(\epsilon)`$ to exact full-PDE families requires stronger multi-scale remainder control ($`o(\epsilon^4)`$ in $`L^1`$ slow measure plus $`v`$-derivatives; not automatic from first-order proximity alone).*
2. *(Universal negative windowed momentum derivative and local two-sign sensors.) Taking the order-$`\epsilon^2`$ physical wake first and then expanding any fixed centered window $`\chi(X/R)`$ whose cross-sectional weight $`B_n(u) = \int_{n \cdot X = u}\chi(X)\,d^2 X`$ achieves its maximum at $`u = 0`$ in every direction (including all centered tilted ellipsoids, $`d\mu = \frac{\lvert\det L_{\mathrm{ax}}\rvert}{4\pi\lvert L_{\mathrm{ax}}^{\mathsf{T}} n\rvert^3}\,d\Omega`$) yields a nonnegative directional measure of mass 1, $`0 < \bar S < 1`$, $`\mathrm{sgn}\,Q_2 = -\mathrm{sgn}\,a`$, $`P_2 = -I a A \mathcal{N}\bar S < 0`$ (total integral order $`\epsilon^{-1}`$, distinct from $`\epsilon`$ in part 1), and*

```math
\frac{dP_2}{dv} < 0,
```

   *proved directly from $`L_0 = \partial_v\log\mathcal{N} > 0`$ and $`L_0 - \partial_v\log D_v > 0`$ ($`D_v = t_w s_v > 0`$; $`E_2^{\mathrm{int}\,'} = \frac{1 + h}{h} P_2' \neq v P_2'`$). Outside the core, $`Z_{\mathrm{far}} = \frac{\mathcal{N}}{4\pi h\sqrt{D_v}}\frac{1 - 3\cos^2\theta}{\lvert Y\rvert^3}`$ gives opposite local $`q_2`$ signs at equatorial vs. axial sensors on a single wake whenever $`s_v \neq 1`$ (vanishing at $`s_v = 1, v = g/(1 + g)`$), while flipping $`c \mapsto -c`$ preserves $`(q_2, j_2, p_2, E_2)`$ pointwise and reverses $`\mathcal{F}_{tz, 2} = a I b_v c_z`$ and $`(\mathbf{j}_2^\perp)_{\mathrm{odd}} = -I(1 + v) J\nabla c/t_w`$ (both integrating to zero). Non-centered far window bumps can flip $`Q_2`$ for $`s_v \neq 1`$.*
3. *(Oblique wake matrices, charge-numerator sign flip, and tangent directional inertia criterion.) For $`h \neq g`$, parameterizing oblique velocities $`\mathbf{v} = (v_\perp, 0, v_z)`$ ($`v_\perp > 0`$) inside $`K(\mathbf{v}) > 0`$ by $`(\ell, r)`$ ($`r^2/\ell \in (0, 1)`$, $`d_{\mathrm{ob}} = \sqrt{\ell - r^2} > 0`$) as $`(v_\perp, v_z) = (2\sqrt{h}\,r,\, g - 1 + (h - 1)\ell)/(1 + g + (1 + h)\ell)`$, let $`\mathbf{t}_w = (h - 1)\hat z - (1 + h)\mathbf{v} = (-(1 + h)v_\perp, 0, t_z)^{\mathsf{T}}`$ with scalar $`z`$-component $`t_z = h - 1 - (1 + h) v_z = 2(h - g)/(1 + g + (1 + h)\ell)`$. Exact matrix identities give $`\det K = (h t_z d_{\mathrm{ob}})^2 > 0`$, $`\mathbf{t}_w^{\mathsf{T}} K^{-1} \mathbf{t}_w = d_{\mathrm{ob}}^{-2}`$, $`Z_{\mathrm{ob}} = \kappa_{\mathrm{ob}} e^{i\theta_{\mathrm{ob}}} = \frac{1 + d_{\mathrm{ob}}^2 - r^2}{h - g} + i\frac{2 r d_{\mathrm{ob}}}{\lvert h - g\rvert}`$, and charge-numerator eigenvalues $`\frac{1}{2}(h + t_z \mp \sqrt{(h - t_z)^2 + (1 + h)^2 v_\perp^2})`$ (which become negative even for $`h > g`$, e.g. `-0.003340` at $`h = 1.5, \ell = 6, r^2/\ell = 0.99`$, and throughout $`h = 1/2, g = 2`$). Conditionally on the existence of a smooth oblique profile with finite $`H^1`$/$`L^2`$-gradient norms and vanishing resonant-surface radiation along fixed-angle curves $`Z_{\mathrm{ob}} \mapsto Z_{\mathrm{ob}} e^s`$ ($`W_{\mathrm{ob}} = \lvert t_z\rvert d_{\mathrm{ob}}^3\sqrt{\kappa_{\mathrm{ob}}}\,\Phi(\theta_{\mathrm{ob}})`$), the tangent directional Hessian $`H_{\mathrm{dir}} = -\dot{\mathcal{P}}_{\mathrm{sl}} \cdot \dot{\mathbf{v}} = \ddot W_{\mathrm{ob}} + \mathcal{P}_{\mathrm{sl}} \cdot \ddot{\mathbf{v}}`$ equals*

```math
H_{\mathrm{dir}} = H_{\mathrm{base}} W_{\mathrm{ob}} - \frac{1}{2} t_z n_{\mathrm{ob}}\,\mathrm{null}, \qquad H_{\mathrm{base}} = \frac{3(2\ell^2 + 5\ell - 4 r^2 + 4)}{4\ell^2} > 0, \qquad n_{\mathrm{ob}} = -\frac{\ell^2 - 3\ell + 2 r^2}{2\ell^2},
```

   *where $`\mathrm{null} = W_{\mathrm{ob}} + (1 - v_z)\partial_{v_z} W_{\mathrm{ob}} - v_\perp\partial_{v_\perp} W_{\mathrm{ob}} > 0`$. Hence **$`n_{\mathrm{ob}} t_z \le 0`$** unconditionally guarantees $`H_{\mathrm{dir}} > 0`$ (strictly negative tangent directional inertia $`\dot{\mathcal{P}}_{\mathrm{sl}} \cdot \dot{\mathbf{v}} < 0`$) without knowing $`\Phi(\theta_{\mathrm{ob}})`$, whereas $`n_{\mathrm{ob}} t_z > 0`$, the second independent eigenvalue, and oblique profile existence with zero resonant-surface radiation remain **OPEN**.*

### Tier II — Primary-Verified Data Tables (Package 213)

#### Table 7. Package 213: Shape-Independent Axial Canonical Inertia, Ellipsoidal Windowed Physical Wake (`branch.json`, $`L = 10, h = 3, g = 0.795780452, a = 0.976196996`$, $`n = 128`$), and Exact 4D-Determinant Traveling-Jet Audit (`jet.json`, $`a = +0.8`$)

| Series / Velocity (`packet_213/raw/`) | Aspect $`\beta`$ or $`(\alpha, v)`$ | Canonical $`(W, \mathcal{P}, \mathcal{E} - \mathcal{P}, d\mathcal{P}/dv)`$ (units $`C`$) or $`D`$ | Windowed $`(\bar S, P_2, dP_2/dv)`$ or $`(E - 2p + T^{zz}, p - a q)`$ | Windowed $`(Q_2, J_2)`$, Far Dipole $`(\mathrm{eq}, \mathrm{ax})`$ or $`S_{uu}`$ |
|---|---|---|---|---|
| `branch.json` ($`v = -0.08`$) | $`\beta = 0.5 / 1 / 2`$ | `(0.006675, -0.305347, 0.336450, -5.179154)` | `S`: `0.852055 / 0.937823 / 0.977123`; `dP₂/dv`: `-0.244539 / -0.278494 / -0.295124` | `P₂ = -0.006260`, `Q₂ = -0.013114`, `J₂ = -0.005712` ($`\beta = 1`$); eq/ax `-0.103556 / +0.207113` |
| `branch.json` ($`v = 0`$) | $`\beta = 0.5 / 1 / 2`$ | `(0.046144, -0.677860, 0.724004, -4.767278)` | `S`: `0.743523 / 0.877096 / 0.950100`; `dP₂/dv`: `-0.466821 / -0.571615 / -0.633089` | `P₂ = -0.040473`, `Q₂ = -0.068243`, `J₂ = -0.040473` ($`\beta = 1`$); eq/ax `-0.179809 / +0.359618` |
| `branch.json` ($`v = 0.2`$) | $`\beta = 0.5 / 1 / 2`$ | `(0.315182, -2.360596, 2.203658, -16.132241)` | `S`: `0.680401 / 0.835977 / 0.929599`; `dP₂/dv`: `-1.612184 / -1.977546 / -2.196561` | `P₂ = -0.263485`, `Q₂ = -0.355248`, `J₂ = -0.281837` ($`\beta = 1`$); eq/ax `-0.244270 / +0.488541` |
| `branch.json` ($`v = 0.443139`$, $`s_v = 1`$) | $`\beta = 0.5 / 1 / 2`$ | `(3.280948, -63.593114, 38.693469, -2226.213622)` | `S`: `0.807713 / 0.914495 / 0.967216`; `dP₂/dv`: `-56.556337 / -61.005595 / -62.755540` | `P₂ = -3.000412`, `Q₂ = -3.280948` (all $`\beta`$), `J₂ = -3.124728` ($`\beta = 1`$); eq/ax `0 / 0` |
| `branch.json` ($`v = 0.48`$) | $`\beta = 0.5 / 1 / 2`$ | `(9.923529, -511.705743, 276.010515, -51134.299195)` | `S`: `0.889732 / 0.956048 / 0.984423`; `dP₂/dv`: `-487.564152 / -504.198153 / -509.567482` | `P₂ = -9.487373`, `Q₂ = -9.896450`, `J₂ = -9.683730` ($`\beta = 1`$); eq/ax `+0.616098 / -1.232195` |
| `jet.json` ($`\alpha = 0`$) | $`v = -0.1 / 0 / +0.4`$ | $`D`$: `4.211045` / `4.243225` / `4.479218` | $`E - 2p + T^{zz}`$: `0.086251` / `0.085924` / `0.083629`; $`p - a q`$: `-0.095706` / `-0.097065` / `-0.064535` | $`S_{uu}`$: `-0.000906` / `-0.000896` / `-0.000826` (all $`< 0`$) |
| `jet.json` ($`\alpha = 0.04`$) | $`v = -0.1 / 0 / +0.4`$ | $`D`$: `4.211045` / `4.243225` / `4.479218` | $`E - 2p + T^{zz}`$: `0.092973` / `0.092670` / `0.090545`; $`p - a q`$: `-0.103164` / `-0.104686` / `-0.069871` | $`S_{uu}`$: `-0.000839` / `-0.000830` / `-0.000765` (all $`< 0`$) |

#### Table 8. Package 213: Zero-Line Compensation Cost vs. Diverging Shift Norm (`rows.json`), Axial Volume-Factor Scaling (`scale.json`, $`v = 0`$), and Oblique Wake / Directional Inertia Matrix Probes (`oblique.json`)

| Certificate / Probe (`packet_213/raw/`) | Parameters | Patch / Coeff or Velocity $`(v_\perp, v_z)`$ | Shift Norm / Jacobian or $`(\kappa_{\mathrm{ob}}, \theta_{\mathrm{ob}})`$ | Row Integral / $`W/N`$ or $`(\lambda_{\min}(K), \lambda_{\min}(Q_{\mathrm{num}}))`$ & Guarantee |
|---|---|---|---|---|
| `rows.json` ($`L = 2 / 4 / 8, n = 256`$) | compensation width $`L`$ | $`H^1`$ patch: `0.941616` / `0.450037` / `0.222422` | shift $`L^2`$: `0.287630` / `1.472824` / `4.256999` | row integral: `1.471e-14` / `4.648e-14` / `9.031e-14` |
| `rows.json` ($`L = 16 / 32 / 64, n = 256`$) | wide compensation $`L`$ | $`H^1`$ patch: `0.110887` / `0.055403` / `0.027696` | shift $`L^2`$: `10.052593` / `21.760284` / `45.234291` | row integral: `1.390e-13` / `2.235e-13` / `4.146e-13` (`n = 64` at `L = 64` fails: `4.087e-03`) |
| `scale.json` ($`v = 0, m_0 = 0.5 / 1 / 2`$) | linear $`m_0^1`$ check | $`c`$-factor: `0.259961` / `0.519921` / `1.039842` | Jacobian: `5.422879` / `0.677860` / `0.084732` | $`\int c^2/N`$: `0.366475` / `0.183238` / `0.091619`; $`W/N`$: `0.072489` / `0.144978` / `0.289955` |
| `oblique.json` ($`h = 3, g = 0.795780`$, $`\ell = 0.5`$) | $`r^2/\ell = 0.25 / 0.99`$ | `(0.322660, 0.209649)` / `(0.642084, 0.209649)` | `(0.600156, 0.333473)` / `(0.235737, 0.192675)` | `(0.673504, +0.957518)` / `(0.029605, +0.501400)` (`OPEN` / `OPEN`) |
| `oblique.json` ($`h = 3, g = 0.795780`$, $`\ell = 2`$) | $`r^2/\ell = 0.25 / 0.99`$ | `(0.250056, 0.387491)` / `(0.497604, 0.387491)` | `(1.200312, 0.713724)` / `(0.471473, 2.748582)` | `(0.349698, +0.355458)` / `(0.007506, +0.107605)` (`OPEN` / `yes`) |
| `oblique.json` ($`h = 3, g = 0.795780`$, $`\ell = 6`$) | $`r^2/\ell = 0.25 / 0.99`$ | `(0.164470, 0.457276)` / `(0.327292, 0.457276)` | `(2.974948, 0.914743)` / `(2.279239, 2.901638)` | `(0.138724, +0.133155)` / `(0.002187, +0.026784)` (`yes` / `yes`) |
| `oblique.json` ($`h = 1.5, g = 0.397890`$, $`\ell = 6`$) | $`r^2/\ell = 0.25 / 0.99`$ | `(0.182950, 0.146232)` / `(0.364067, 0.146232)` | `(5.949896, 0.914743)` / `(4.558478, 2.901638)` | `(0.086832, +0.097141)` / `(0.001422, -0.003340)` (sign flip!; `yes` / `yes`) |
| `oblique.json` ($`h = 0.5, g = 2`$, $`\ell = 0.5`$) | $`r^2/\ell = 0.25 / 0.99`$ | `(0.133333, 0.200000)` / `(0.265330, 0.200000)` | `(0.881917, 2.808119)` / `(0.346410, 2.948917)` | `(0.240000, -0.807647)` / `(0.003200, -0.829779)` (`yes` / `yes`) |
| `oblique.json` ($`h = 0.5, g = 2`$, $`\ell = 2 / 6`$) | $`r^2/\ell = 0.25`$ / `0.99` ($`\ell = 6`$) | `(0.166667, 0.000000)` / `(0.287228, -0.166667)` | `(1.763834, 2.427868)` / `(3.349295, 0.239955)` | `(0.375000, -0.515388)` (`yes`) / `(0.003750, -0.307471)` (`OPEN`) |

---

## 6. Tier III — Explicit Exclusions, Rejected Controls, and Consolidated `OPEN` Ledger

Every falsified preliminary calculation, rejected numerical control, and open analytical/dynamical frontier recorded in `REJECTED.md` and `OPEN.md` across Packages 210–213 is preserved explicitly:

- **Package 210 exclusions (`packet_210/REJECTED.md`):** Initial quarter-turn index convention produced RMS `1.027` before fixing the argument sign to $`-i\zeta + i/2`$; frozen internal inertia (`0.06366`) fails to match relaxed $`B = 0.37317`$ by more than a factor of 5; equal longitudinal slopes ($`L_*`$) and isotropy ($`L_{\mathrm{iso}}`$) are mutually incompatible; a single measured frequency on $`d \neq 0, P > 0`$ gives rank 2 (not 3 free polarizations); vanishing signal invariants do not imply unit speed; static descent alone does not establish instability under rotation without both relaxed stiffness signs and the dynamic pencil; and leading-symbol finiteness at $`d \to 0`$ in `CROSS.md` does not prove finite-$`\varepsilon`$ resolvent regularity.
- **Package 211 exclusions (`packet_211/REJECTED.md`):** The envelope's canonical momentum is not the full field's canonical momentum (dropping boundary derivatives falsifies the first nonzero order); flipping height $`c \mapsto -c`$ reverses $`\mathcal{F}_{tz}`$ without flipping axial charge $`Q`$; simultaneous phase and charge closure by pure null phase waves is impossible; omitting the normal corrector alters both $`q`$ and curvature limits; direct work subtraction loses $`10^{-6}`$ inter-grid precision at $`\epsilon = 0.0125, 0.00625`$ (retained as cancellation controls; $`\epsilon = 0.025`$ accepted); zero area signal at collision ($`\tau = 0`$) does not mean the excitation vanished; phase-argument folding ($`Y' < 0`$) does not prove irreversibility or gain; and numerical tables at $`a = 1/2`$ illustrate asymptotic coefficients without proving that $`a = 1/2`$ lies inside the unquantified existence radius.
- **Package 212 exclusions (`packet_212/REJECTED.md`):** Transverse conformal shifts cannot be discarded by sign (their `−1` contribution opposes height loss on a slice); `WARD`'s single-period $`H_\alpha^+`$ does not restrict variations on large coverings; shift equations cannot assign arbitrary constants behind a missing front; negative transverse energy alone does not prove dynamical decay; an odd double-lobe height violates $`z`$-slice stress balance; a single window's charge sign does not determine global charge; coarse 16-node volume quadrature (`0.0015` mismatch with surface) is retained as an under-resolution control; and `-2.22e-16` at isotropic $`v_z = 1/3`$ is exact zero (not a negative eigenvalue).
- **Package 213 exclusions (`packet_213/REJECTED.md`):** Eliminating $`U`$ by stationarity does not make the reduced functional a minimum (shift variations carry an infinite-dimensional negative subspace, and sign-changing heights retain at least two negative directions); exact zero longitudinal lines on a test profile do not imply proximity to a solution (wide $`O(L^{-1})`$ patches inflate shift norm as $`O(L)`$); neither the sign of $`c`$ nor a far dipole sensor determines global axial charge; canonical inertia (`BRANCH`, order $`\epsilon`$) and windowed wake inertia (`WINDOW`, order $`\epsilon^{-1}`$) are distinct quantities; positive $`\mathcal{E} - \mathcal{P} > 0`$ does not imply $`d\mathcal{P}/dv > 0`$; neither Hessian negativity nor $`d\mathcal{P}/dv < 0`$ alone proves dynamical growth; coarse `n = 64` quadrature at `L = 64` fails the zero-row gate (`4.087e-03`) and is retained as a resolution control; and earlier preliminary typos (oblique inverse-map coefficient swap and $`m_0^3`$ vs. $`m_0^1`$ volume factor) were caught and audited in `scale.json` and `oblique.json`.

#### Table 9. Consolidated Tier III `OPEN` Ledger Across Packages 210–213 (16 Explicit Open Problems)

| ID | Package | Open Mathematical / Dynamical Frontier | Status | Primary Archive Provenance (`PAPER_LVIII_PRIMARY_INPUTS.zip`) |
|---|---|---|---|---|
| `210-O1` | 210 | Finite-$`\varepsilon`$ multiplicity, exact detuning, linear-regime duration, nonlinear fate of the length-2 Jordan secular growth, and longitudinal-torus resonance hit remain open. | `open` | `packet_210/OPEN.md`, `packet_210/PENCIL.md`, `packet_210/SOFT.md` |
| `210-O2` | 210 | Explicit numerical existence radius in $`\alpha`$ for the hidden transverse instability, next-order behavior on the critical angle boundary $`\theta = \theta_c`$, and full stability along the diagonal remain open. | `open` | `packet_210/OPEN.md`, `packet_210/LIFT.md`, `packet_210/raw/first.json` |
| `210-O3` | 210 | Exact finite-$`\varepsilon`$ resolvent regularity at $`d = 0`$, possible residual poles, nonlinear input frequency detuning, and finite-duration two-packet transfer in the joint limit remain open. | `open` | `packet_210/OPEN.md`, `packet_210/CROSS.md`, `packet_210/raw/cross.json` |
| `210-O4` | 210 | Free finite-probe scattering off the grown transverse modulation, late nonlinear saturation/period selection, and lattice-free scale selection remain open. | `open` | `packet_210/OPEN.md`, `packet_210/LIFT.md`, `packet_210/REJECTED.md` |
| `211-O1` | 211 | Explicit numerical existence radii in $`a_*`$ and $`\epsilon`$ for the exact `LIFT` solitary-pulse branch, and any 3D localized excitation decaying along all three coordinates, remain open. | `open` | `packet_211/OPEN.md`, `packet_211/LIFT.md`, `packet_211/PLAN.md` |
| `211-O2` | 211 | Dynamical stability of the solitary pulse on the base square $`T^2_L`$ and its decay rate on large transverse coverings (competing with Package 210's hidden background growth) remain open. | `open` | `packet_211/OPEN.md`, `packet_211/LIFT.md`, `packet_211/BUDGET.md` |
| `211-O3` | 211 | Long-time full-PDE error bounds for kink-antikink collisions, sine-Gordon breathers, radiation losses over many periods, and phase-warp persistence at finite $`\epsilon`$ remain open. | `open` | `packet_211/OPEN.md`, `packet_211/COLLISION.md`, `packet_211/raw/slow.json` |
| `211-O4` | 211 | Optimal correlated phase/charge/momentum compensators, their dynamical evolution after meeting the pulse, and full-PDE frequency selection beyond the continuous slow family remain open. | `open` | `packet_211/OPEN.md`, `packet_211/BUDGET.md`, `packet_211/REJECTED.md` |
| `212-O1` | 212 | Global 3D non-existence beyond the small-amplitude single-scale constant-velocity fast-return class (phase steps, dipole tails, $`v_z = 1`$, multi-scale or transient states) remains open. | `open` | `packet_212/OPEN.md`, `packet_212/LIMIT.md`, `packet_212/WARD.md` |
| `212-O2` | 212 | Existence, full shift recovery, and stability of non-odd sign-changing profiles in the wide-lattice elliptic regime $`h > 1 > g`$ (and resonant-surface constraints for oblique motion) remain open. | `open` | `packet_212/OPEN.md`, `packet_212/AXIS.md`, `packet_212/WAKE.md` |
| `212-O3` | 212 | Uniform-in-$`\epsilon`$ global spatial decay of higher-order wake corrections and coupled front-plus-wake accounting in compact finite-time 3D evolutions remain open. | `open` | `packet_212/OPEN.md`, `packet_212/METER.md`, `packet_212/raw/wake.json` |
| `212-O4` | 212 | Actual 3D reorganization timescales, competition with background transverse instability, and long-time decay of Package 211 breathers under transverse perturbations remain open (no heavy 3D PDE evolution run). | `open` | `packet_212/OPEN.md`, `packet_212/REJECTED.md`, `packet_212/PLAN.md` |
| `213-O1` | 213 | Existence of even a single non-odd sign-changing solution of $`(-\Delta + 1) F = F\mathcal{R}(F^2)`$ with zero longitudinal lines, and any explicit numerical lower bound for the gap $`\delta > 0`$, remain open. | `open` | `packet_213/OPEN.md`, `packet_213/GAP.md`, `packet_213/raw/rows.json` |
| `213-O2` | 213 | Construction of an oblique profile with zero resonant-surface radiation, sign of tangent inertia where $`n_{\mathrm{ob}} t_z > 0`$, sign of the second independent eigenvalue, and oblique windowed momentum derivatives remain open. | `open` | `packet_213/OPEN.md`, `packet_213/raw/oblique.json`, `packet_213/TABLES.md` |
| `213-O3` | 213 | Uniform transfer of the leading action and two velocity derivatives from `BRANCH` to exact small-$`\alpha`$ full-PDE families, dynamical stability, front-selected windows, and alternative scale hierarchies remain open. | `open` | `packet_213/OPEN.md`, `packet_213/FIELD.md`, `packet_213/BRANCH.md` |
| `213-O4` | 213 | General-time compact 3D evolution measurements (absolute mass, dispersion speed, and net charge outside the small-$`\epsilon`$ single-scale window) remain open. | `open` | `packet_213/OPEN.md`, `packet_213/WINDOW.md`, `packet_213/REJECTED.md` |

---
