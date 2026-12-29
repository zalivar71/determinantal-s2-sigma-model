# Study LXIX

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, and Verification Architecture

All dynamical, variational, spectral, and topological results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$) with fixed parameter $`\alpha \ge 0`$:

```math
\mathcal{L}_\alpha(N, \partial N) = F_\alpha(1) - F_\alpha(D), \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad d = 1 + 2\alpha,
```

where $`N(t, x, y, z) \in S^2 \subset \mathbb{R}^3`$ and the tangent-plane determinant is

```math
D = \det_{\tan}\!\left(I + \sum_{j=1}^3 N_j N_j^{\mathsf{T}} - N_t N_t^{\mathsf{T}}\right) > 0.
```

In Section 4 (rotating-support tensor balance relative to a homogeneous equatorial rotor of angular rate $`\lvert a\rvert < 1`$, $`b = 1 - a^2 = s^2 > 0`$), subtracting the rotor reference constant replaces $`F_\alpha(1)`$ by $`F_\alpha(b)`$, shifting the diagonal of the spatial stress tensor by $`p_b = F_\alpha(1) - F_\alpha(b)`$ (kept explicit everywhere so absolute and relative normalizations are never conflated). Throughout the four sections:
- The canonical momentum, Noether $`SO(3)`$ charge density, spatial angular current, work density, momentum density, and stress tensor are

```math
\Pi = \partial_{N_t}\mathcal{L}_\alpha, \qquad q = N \times \Pi, \qquad j_i = N \times \mathcal{L}_{N_i}, \qquad w = \Pi \cdot N_t - \mathcal{L}_\alpha, \qquad p_i = -\Pi \cdot N_i, \qquad T_{ij} = \delta_{ij}\mathcal{L}_\alpha - \mathcal{L}_{N_i} \cdot N_j,
```

satisfying exact local conservation $`\partial_t q + \partial_i j_i = 0`$ and $`\partial_t p_j + \partial_i T_{ij} = 0`$ on every smooth solution, while the pullback of the unit-sphere area 2-form $`\omega = \frac{1}{2} N \cdot (d N \times d N)`$ ($`\int_{S^2}\omega = 4\pi`$) gives the exact closed 2-form $`B = N^*\omega`$ ($`B_{ij} = N \cdot (N_i \times N_j)`$, $`E_i = B_{ti} = N \cdot (N_t \times N_i)`$, $`\mathrm{div}\,B = 0`$ identically).
- **Tier I (Continuum Theorems, Theorems 2.1–5.2):** Exact symmetry selection proofs, Koszul normal-coordinate second-variation obstructions, shifted-contour exponential-trace bounds, closed-surface topological and stress–holding theorems, rotating-support tensor balance and fibre-shear rigidity theorems, superunit constrained-descent and helical-phase proofs, exact supporting-plane inequalities, lightcone expansion ceilings, and implicit-function-theorem fixed-$`\beta`$ double-matching proofs derived strictly from the unmodified action with complete hypotheses and explicit limit orders.
> [Line omitted in this extract.]
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 18):** Every rejected attempt, negative control, and remaining open mathematical/PDE question across Packages 254–257 is documented explicitly with verified `packet_254..257/` archive paths inside `PAPER_LXIX_PRIMARY_INPUTS.zip`.

---

<a id="p254"></a>
## 2. Charged Outgoing Traces, Equal-Mass Kinematic Cancellation, Shifted-Contour Certificates, and Exact Lightlike Loops (Package 254)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Symmetry Selection for Charged Periodic Cores, Equal-Mass Second-Variation Obstruction, Normal-Coordinate Rotational-Vertex Identity, and Shifted-Contour / Tilted-Ray Trace Certificates).**
*Consider the unmodified determinantal $`S^2`$ action ($`\alpha \ge 0`$) on a periodic primitive transverse torus $`X`$ and open axis $`z \in \mathbb{R}`$ with static non-zero-degree cross-section $`m : X \to S^2`$, cross-sectional average $`\langle \cdot \rangle`$ divided by physical area, $`G = I + m_x m_x^{\mathsf{T}} + m_y m_y^{\mathsf{T}}`$, kinetic form $`K = 2 F'(\det G)\,\mathrm{adj}\,G > 0`$, and kinetically conjugated transverse Hessian $`H`$ possessing exact zero modes $`V_b = K^{1/2}(b \times m)`$ ($`b \in \mathbb{R}^3 \setminus \{0\}`$, giving open channels $`\lvert k\rvert = \omega`$ for every $`\omega > 0`$):*

1. *(General symmetry protection boundary and circular-edge harmonics.) Suppose there exists a non-trivial localized periodic oscillation of period $`2\pi/\Omega`$ with integrable non-zero total charge $`Q = \int q\,dz \neq 0`$ (or non-zero period-averaged $`Q`$ in a group-invariant window) and decay sufficient for charge conservation and axial centering (reducing axial isometries to $`z \mapsto \pm z`$). Because no non-zero transverse translation $`v`$ can satisfy $`v \cdot \nabla m = b \times m`$ (since for independent $`w`$, $`m \cdot (\partial_v m \times \partial_w m) = \partial_w(b \cdot m)`$ integrates to $`0`$, contradicting non-zero transverse degree), the spatial-target stabilizer of $`m`$ after centering is finite. Hence the time-shift subgroup with $`\sigma = +1`$ modulo $`2\pi/\Omega`$ is finite of order $`n`$, and every combined symmetry $`g N(t) = N(\sigma t + \tau)`$ ($`\sigma = \pm 1`$, target orthogonal action $`U`$, $`g m = m`$) satisfies*

```math
\det(U)\,U Q = \sigma Q, \qquad g V_Q = \sigma V_Q.
```

   *Therefore, for every positive multiple $`h`$ of $`n`$, the open standing test wave*

```math
V_Q \sin(h\Omega t)\cos(h\Omega z)
```

   *respects **all** space, target, and time-reversal symmetries simultaneously (showing that symmetry representation theory alone cannot forbid all continuous-spectrum projections of the nonlinear source; it does NOT prove non-zero nonlinear matrix elements). On the triangular torus with half-turns $`H_i`$, mirror $`M`$ ($`s P`$ on the lower triplet $`A`$, central inversion $`\beta = \pm 1`$), and circular edge $`A \propto (1, i, 0)`$, $`B \propto (0, 0, i)`$, the generator $`G = H_1 M`$ satisfies $`G A = i s A`$, $`G B = -B`$, $`G^2 = H_3`$, with $`H_1`$ paired with time reversal: harmonic $`h`$ ($`e^{-i h\Omega t}`$) carries $`G`$-eigenvalue $`(i s)^h`$ and inversion parity $`\beta^h`$. At $`2\Omega`$, only trivial character ($`M = -1`$) and character 3 ($`M = +1`$) survive: the sum-of-squares scalar vanishes identically (and for a simple $`M`$-even trivial-character line such as 43, exact $`G`$-symmetry forbids projection to **all orders** along the symmetric continuation), whereas the $`M`$-odd doublet line and mixed character-3 input $`A_1 A_2 \propto i`$ remain symmetry-allowed, orthogonal in cross-section (powers add, with $`\lvert s_A\rvert^2 = \lvert A\rvert^4 - \lvert A \cdot A\rvert^2 \le 4\sum_{i < j}\lvert A_i A_j\rvert^2`$, $`s_A = -i\bar A \times A`$). Along $`Q \parallel e_3`$, $`V_{e_3}`$ has $`G = +1, H_1 = -1`$, placing the first symmetry-allowed rotational harmonic at $`h = 4`$ ($`4\Omega`$, imaginary amplitude; $`A_1 A_2(A_1^2 - A_2^2)`$ in the input algebra), while transverse translations are forbidden at all harmonics and orthogonal rotations $`1, 2`$ require odd $`h`$ and $`\beta = +1`$ (forbidden for $`\beta = -1`$).*

2. *(Exact equal-mass free-pair second-variation obstruction, rotational-vertex identity, and coordinate-invariant axial reduction.) Up to cubic order around static $`m`$, the Lagrangian is $`\frac{1}{2}\mathcal{G}_n(n_t, n_t) - \frac{1}{2}\mathcal{G}_n(n_z, n_z) - V(n)`$ ($`\mathcal{G}_n(v, w) = \langle v \cdot K(n) w\rangle`$, $`V(n) = \langle F(\det G(n)) - F(1)\rangle`$). Eliminating the first metric derivative on the jet at $`m`$ via the Koszul quadratic change $`x = y - \Gamma(y, y)/2`$ ($`2\mathcal{G}(\Gamma(f, g), h) = \mathcal{G}'_f(g, h) + \mathcal{G}'_g(f, h) - \mathcal{G}'_h(f, g)`$) puts the mixed second variation of two labelled free modes $`f, g`$ into normal-coordinate form*

```math
(\Box + M_c^2) w_c = -\mathcal{C}_{cij} f g, \qquad \Box = \partial_t^2 - \partial_z^2, \qquad \mathcal{C} = (\nabla^3 V)_m.
```

   *For two future-timelike 2-vectors $`P, R`$ of masses $`M_i, M_j`$ ($`E_j(p) = \sqrt{M_j^2 + p^2}`$), $`(P \pm R)^2 = (M_i \pm M_j)^2 \pm 2 M_i M_j(\cosh(u - v) - 1)`$. For **equal masses** $`M_i = M_j = m`$, $`(P + R)^2 \ge 4 m^2`$ and $`(P - R)^2 \le 0`$, giving uniform positive detuning*

```math
d(p, k) = E_m(p) + E_m(k - p) - E_\mu(k) \ge \sqrt{4 m^2 + k^2} - \sqrt{\mu^2 + k^2} =: d_* > 0
```

   *for every output mass $`\mu = M_c \in (0, 2m)`$ (and $`\mu = 0, k \neq 0`$). Consequently, for Schwartz axial spectra, the full-flight ($`t \in (-\infty, +\infty)`$) second-variation projection into **every** channel $`\mu \in (0, 2m)`$ vanishes identically (Gaussian-weighted amplitude $`\le C T e^{-T^2 d_*^2/2}`$ for weight $`e^{-t^2/(2 T^2)}`$; non-normal coordinates differ by a free-operator action on a local quadratic term whose boundary terms vanish by dispersion). Conversely, half-flight evolution on $`[0, \infty)`$ starting from $`w_c(0) = \partial_t w_c(0) = 0`$ in normal coordinates retains the strictly non-zero boundary term proportional to $`\int H(p, k)\,dp/(i d(p, k))`$; likewise, a localized periodic bound core with a single clock frequency $`\Omega`$ is NOT covered by the free-pair dispersion relation. Furthermore, differentiating $`dV(Z_b) = 0`$ twice at $`m`$ ($`Z_b = b \times n`$, $`D_{ij} = \mathcal{G}(\nabla_i Z_b, V_j) = -D_{ji}`$) yields the exact rotational-vertex identity*

```math
\mathcal{C}(Z_b, V_i, V_j) = (M_i^2 - M_j^2) D_{ij}.
```

   *Hence inside any degenerate mass multiplet ($`M_i = M_j`$), the rotational channel has **exact zero local quadratic source** in normal coordinates, while two distinct orthonormal modes $`f, g`$ carry conserved quadratic Noether charge and current*

```math
q_b^{(2)} = D_{ij}(f g_t - g f_t), \qquad j_b^{(2)} = -D_{ij}(f g_z - g f_z),
```

   *without emitting a separate soft rotational wave at second order. For unequal masses $`2m`$ and $`m`$, difference-frequency matching into $`0 \le \mu < m`$ opens kinematically at $`\cosh(u - v) = (5 m^2 - \mu^2)/(4 m^2)`$ ($`\lvert u - v\rvert = \log 2`$ at $`\mu = 0`$). Under quadratic cross-section reparameterizations with unit linear part, an axial cubic vertex $`C + d p^2`$ on output shell $`k^2 = 4\Omega^2 - M^2`$ decomposes as $`C + d p^2 = C_n + d(D_+ + D_-)/2`$ with coordinate-invariant core $`C_n = C - d\Delta`$ ($`\Delta = m^2 - M^2/4`$, $`D_\pm = m^2 + (k/2 \pm p)^2 - \Omega^2`$), while along an axial bound profile $`a'' = a - a b`$ ($`\Omega = m - \lambda`$, $`x = \sqrt{2 m\lambda}\,z`$, $`P = k/\sqrt{2 m\lambda}`$) the off-shell piece transfers to next order as $`(C_n - d\lambda^2)\widehat{a^2}(P) + 2 m\lambda d\,\widehat{a^2 b}(P)`$ without losing a power of $`\lambda`$ ($`2 m\lambda\widehat{a^2 b}/\widehat{a^2} \ge \Delta + \lambda^2`$ for non-negative Fourier profile $`\hat{a} \ge 0`$ (positive convolution)).*

3. *(Shifted-contour exponential-trace certificate, beyond-all-orders real-axis ambiguity, and tilted-ray current diagnostic.) In coordinates $`N = \exp_m(K^{-1/2} u)`$, the exact PDE $`P u = \mathcal{B}[u]`$ ($`P = \partial_t^2 - \partial_z^2 + H`$) projects on periodic harmonic $`\nu = h\Omega > 0`$, $`k = \sqrt{\nu^2 - M_j^2} > 0`$ to $`(-\partial_z^2 - k^2) u_{jh} = f`$ with outgoing traces $`F^\pm = \int_{\mathbb{R}} e^{\mp i k z} f(z)\,dz`$ (vanishing for genuine localized periodic solutions), and in the Cauchy problem to $`c_j(t_1, k) - c_j(t_0, k) = -\frac{1}{2 i\nu}\int_{t_0}^{t_1}\int e^{i\nu t - i k z}\mathcal{B}_j[u]\,dz\,dt`$. If the source difference $`e = f - f_*`$ is analytic on the strip $`-s \le \Im z \le 0`$ with vanishing side integrals and $`\int\lvert e(x - i s)\rvert dx \le B_s`$, then*

```math
\left\lvert F^+ - e^{-k s}\int e^{-i k x} f_*(x - i s)\,dx\right\rvert \le e^{-k s} B_s, \qquad \lvert c_j(+\infty, k)\rvert \ge \bigl(\lvert c_*\rvert - b_0 - b_1 - e^{-k s} B_s / (2\nu)\bigr)_+,
```

   *with $`B_s \le C(\lVert u_*\rVert_{2, s} + \lVert u - u_*\rVert_{2, s})\lVert u - u_*\rVert_{2, s}`$ on a regular complex strip away from $`D = 0`$. Conversely, on the real axis, for $`f_l = \varepsilon^l\,\mathrm{sech}^l(\varepsilon z)`$ the exact identity $`(-\partial_z^2 - k^2) f_l = -(k^2 + l^2\varepsilon^2) f_l + l(l + 1) f_{l+2}`$ yields*

```math
F_4 = \frac{\pi k(k^2 + 4\varepsilon^2)}{6\sinh(\pi k/(2\varepsilon))} > 0, \qquad F_6 = \frac{k^2 + 16\varepsilon^2}{20} F_4,
```

   *so $`f_4 - 20 f_6/(k^2 + 16\varepsilon^2)`$ (zero trace) and $`f_4 - 40 f_6/(k^2 + 16\varepsilon^2)`$ (opposite-sign trace) agree with $`f_4`$ up to $`O(\varepsilon^2)`$ in every slow Sobolev norm on $`\mathbb{R}`$ (and adding $`-F_4\chi`$ or $`-2 F_4\chi`$ with $`\widehat{\chi}(k) = 1`$ agrees to all powers of $`\varepsilon`$ on $`\mathbb{R}`$). Independently, for any smooth field with continuity residual $`r = q_t + j_z`$, the tilted-ray integral $`U_\sigma(\tau, R) = \int_{-R}^R (q - \sigma j)(\tau + \sigma z, z)\,dz`$ ($`\sigma = \pm 1`$, $`\tau = t - \sigma z`$) obeys*

```math
\partial_\tau U_\sigma(\tau, R) = \int_{-R}^R r(\tau + \sigma z, z)\,dz - j(\tau + \sigma R, R) + j(\tau - \sigma R, -R),
```

   *forcing $`U_\sigma(\tau, \infty) \equiv Q`$ for every localized periodic exact solution; however, on a localized periodic approximation with PDE residual $`R = P u - \mathcal{B}[u]`$,*

```math
\int e^{-i\sigma\nu z}\langle V_b, \mathcal{B}[u]\rangle_h dz = i\nu\,b \cdot U_{\sigma, h} + \int e^{-i\sigma\nu z}\langle Z_b(u) - V_b, R\rangle_h dz,
```

   *showing that even exact constancy of $`U_\sigma`$ on an approximate profile cannot certify zero rotational projection without shifted-strip control of the residual term.*

**Theorem 2.2 (Exact Lightlike Energy–Momentum Deficit Identity and Dual-Sign Closed-Loop Transport).**
*For any smooth Cauchy slice on the cross-section $`X \times \mathbb{R}_z`$ with $`u = N_t`$, $`w = N_z`$, $`u_* = -\sigma w`$ ($`\sigma = \pm 1`$), and $`L_{uu} = 2 F'(D) A - 4 F''(D)(A u)(A u)^{\mathsf{T}} > 0`$ on the admissible velocity ellipse $`D > 0`$, the exact excess-energy minus momentum deficit is*

```math
E - \sigma P_z = \int\bigl[V(n(z)) - V(m)\bigr]\,dz + \int\left\langle\int_0^1 (1 - s)(u_* - u)^{\mathsf{T}} L_{uu}\bigl(u + s(u_* - u)\bigr)(u_* - u)\,ds\right\rangle dz,
```

*whose second term is strictly bounded below by $`\frac{\alpha}{1 + 2\alpha}\int\langle\lvert u + \sigma w\rvert^2\rangle dz`$ for $`\alpha > 0`$ (and strictly positive for $`\alpha = 0`$ on bounded jets). Whenever every slice satisfies $`V(n) \ge V(m)`$, exact saturation $`E = \sigma P_z`$ forces $`N_t = -\sigma N_z`$ and $`V(n(z)) = V(m)`$ for all times, admitting exact unidirectional solutions $`N = U(t - \sigma z) m`$ ($`U \in SO(3)`$, $`U = I`$ outside a compact interval, $`\omega = \mathrm{ax}(U' U^{-1})`$). On a static support possessing scalar isotropic rotational inertia $`I > 0`$, vanishing static axial current, and rotation–translation orthogonality (e.g., the triangular support by half-turns and cyclic symmetry), these unidirectional orbit waves satisfy $`q = I\omega`$, $`j = \sigma q`$, $`\Delta E_{\mathrm{density}} = I\lvert\omega\rvert^2`$, $`p_z = \sigma\Delta E_{\mathrm{density}}`$, and $`P_\perp = 0`$. On the five-segment smooth closed $`SO(3)`$ rectangle $`U = R_1(f) R_2(g)`$, $`(0, 0) \to (h, 0) \to (h, d) \to (-h, d) \to (-h, 0) \to (0, 0)`$ with segment width $`W`$ and normalized bump speed $`b`$,*

```math
Q = 2 I d \sin h\,e_3, \qquad E = \lvert P_z\rvert = I(6 h^2 + 2 d^2)\frac{1}{W}\int_0^1 b^2(x)\,dx.
```

*Reversing $`d \mapsto -d`$ flips the sign of $`Q`$ at identical $`E, P_z`$ and zero separate wake in the co-moving frame; however, the entire wave and charge exit every fixed spatial window (so this does NOT construct a stationary non-radiating core; along the co-moving ray $`U_\sigma \equiv 0`$ while across the counter-moving ray $`U_{-\sigma} = Q`$, with $`E \ge \lvert Q\rvert^2/(I l)`$ on support length $`l`$).*

### Tier II — Primary-JSON Verified Certificates (Package 254)

**Table 1.** Real Rotational Symmetry Dimensions After Circular-Edge Selection (`packet_254/raw/symmetry.json`: all 4 sign combinations $`(s, \beta) \in \{-1, +1\}^2`$, showing `all rotations / along Q` for even axial test functions at $`h = 1, \dots, 8`$; verified exact invariants across all 4 rows: `spin` = `[0, 0, 2]`, `total` = `0`, `mixed` = `1`, `fourth` = `2`, `errA` = `errB` = `0`).

| $`s`$ | $`\beta`$ | $`h = 1`$ | $`h = 2`$ | $`h = 3`$ | $`h = 4`$ | $`h = 5`$ | $`h = 6`$ | $`h = 7`$ | $`h = 8`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `-1` | `-1` | `0/0` | `0/0` | `0/0` | `1/1` | `0/0` | `0/0` | `0/0` | `1/1` |
| `-1` | `1` | `1/0` | `0/0` | `1/0` | `1/1` | `1/0` | `0/0` | `1/0` | `1/1` |
| `1` | `-1` | `0/0` | `0/0` | `0/0` | `1/1` | `0/0` | `0/0` | `0/0` | `1/1` |
| `1` | `1` | `1/0` | `0/0` | `1/0` | `1/1` | `1/0` | `0/0` | `1/0` | `1/1` |

**Table 2.** Equal-Mass Two-Wave Kinematic Detuning Bounds (`packet_254/raw/mass.json`, `bounds`, units $`m = 1`$, $`\mu \in \{0.5, 1, 1.5, 2, 2.5\}`$, $`k \in \{0.5, 1, 2\}`$: strict positive minimum detuning $`d_* = \sqrt{4 + k^2} - \sqrt{\mu^2 + k^2} > 0`$ throughout $`0 < \mu < 2`$, tangent threshold $`d_* = 0`$ at $`\mu = 2`$, negative below threshold for $`\mu > 2`$, and exact $`2m - m`$ difference matching $`5 m^2 - 4 m^2\cosh(u - v) = \mu^2`$ for $`\mu \le 1`$).

| $`\mu`$ | $`k`$ | Min Detuning $`d_*`$ | Equal-Mass Vel. Diff. | Diff. $`2m - m`$ Match $`\mu^2`$ |
|---:|---:|---:|---:|---:|
| `0.5` | `0.5` | `1.354446032` | `0` | `0.25` |
| `0.5` | `1` | `1.118033989` | `0` | `0.25` |
| `0.5` | `2` | `0.7668743119` | `0` | `0.25` |
| `1` | `0.5` | `0.9435188241` | `0` | `1` |
| `1` | `1` | `0.8218544151` | `0` | `1` |
| `1` | `2` | `0.5923591472` | `0` | `1` |
| `1.5` | `0.5` | `0.4804139827` | `0` | `None` |
| `1.5` | `1` | `0.4332923398` | `0` | `None` |
| `1.5` | `2` | `0.3284271247` | `0` | `None` |
| `2` | `0.5` | `0` | `0` | `None` |
| `2` | `1` | `0` | `0` | `None` |
| `2` | `2` | `0` | `0` | `None` |
| `2.5` | `0.5` | `-0.487956944` | `0` | `None` |
| `2.5` | `1` | `-0.4565144261` | `0` | `None` |
| `2.5` | `2` | `-0.373134994` | `0` | `None` |

**Table 3.** Full-Flight Gaussian-Windowed vs. Half-Flight Free-Pair Quadrature (`packet_254/raw/mass.json`, `packet`, $`m = \mu = k = 1`$, Gaussian time window $`e^{-t^2/(2 T^2)}`$ on $`\lvert p - 1/2\rvert \le 9, \lvert t\rvert \le 10 T`$, $`n \in \{12, 24\}`$ Legendre nodes per unit panel: direct-vs-spectral max error $`\le 2.221 \times 10^{-16}`$, rapid Gaussian decay as $`T`$ grows, contrasted with the constant non-zero half-flight residue `1.312227733`).

| Nodes $`n`$ | Window $`T`$ | Direct Integral | Spectral Convolution | $`\lvert\Delta\rvert`$ | Half-Flight $`[0, \infty)`$ |
|---:|---:|---:|---:|---:|---:|
| `12` | `1` | `1.8665129` | `1.8665129` | `0` | `1.312227733` |
| `12` | `2` | `0.9325315077` | `0.9325315077` | `2.220446049e-16` | `1.312227733` |
| `12` | `4` | `0.01884559495` | `0.01884559495` | `9.714451465e-17` | `1.312227733` |
| `12` | `8` | `1.812787167e-09` | `1.812787007e-09` | `1.596652072e-16` | `1.312227733` |
| `24` | `1` | `1.8665129` | `1.8665129` | `0` | `1.312227733` |
| `24` | `2` | `0.9325315077` | `0.9325315077` | `0` | `1.312227733` |
| `24` | `4` | `0.01884559495` | `0.01884559495` | `2.775557562e-17` | `1.312227733` |
| `24` | `8` | `1.812786748e-09` | `1.812786713e-09` | `3.513755605e-17` | `1.312227733` |

**Table 4.** Shifted-Contour Exponential-Trace Verification (`packet_254/raw/contour.json`, $`k = 1`$, $`1/\varepsilon \in \{4, \dots, 512\}`$, rescaled by $`e^{\pi/(2\varepsilon)}`$: columns 3–5 at shift $`b = 1, n = 64`$; columns 6–8 give maximum absolute error across all 4 sources, both shifts $`b \in \{1, 1.5\}`$, and both directions — GL16 fails $`10^{-8}`$ with max error $`\le 1.781 \times 10^{-8}`$, whereas GL32 achieves $`\le 2.390 \times 10^{-11}`$ and GL64 achieves $`\le 4.090 \times 10^{-11}`$, reaching $`\log_{10} F_4 = -349.2603113`$ below FP64 underflow).

| $`1/\varepsilon`$ | $`\log_{10} F_4`$ | Rescaled $`F_4`$ | Cancelled | Doubled | Max Err GL16 | Max Err GL32 | Max Err GL64 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `4` | `-2.611812562` | `1.309001504` | `2.575717417e-13` | `-1.309001504` | `8.902623305e-09` | `2.913226388e-13` | `5.340173042e-13` |
| `8` | `-5.411147859` | `1.112647398` | `4.720668301e-13` | `-1.112647398` | `1.424451224e-08` | `8.384408826e-13` | `9.58344855e-13` |
| `16` | `-10.88824883` | `1.063560013` | `-2.717825964e-13` | `-1.063560013` | `1.675766681e-08` | `1.403988037e-12` | `5.357948666e-13` |
| `32` | `-21.80829989` | `1.051288167` | `6.519229601e-13` | `-1.051288167` | `1.753561318e-08` | `3.794742299e-13` | `1.318723623e-12` |
| `64` | `-43.6395908` | `1.048220205` | `1.159516927e-12` | `-1.048220205` | `1.773344316e-08` | `2.120748122e-12` | `2.319255977e-12` |
| `128` | `-87.29995201` | `1.047453215` | `-1.418198892e-12` | `-1.047453215` | `1.779192083e-08` | `1.021249752e-11` | `2.800648602e-12` |
| `256` | `-174.6201182` | `1.047261467` | `2.17514895e-12` | `-1.047261467` | `1.780037917e-08` | `1.218403158e-11` | `4.62363481e-12` |
| `512` | `-349.2603113` | `1.04721353` | `2.0265567e-11` | `-1.04721353` | `1.779110304e-08` | `2.389044519e-11` | `4.089817374e-11` |

**Table 5.** Exact Lightlike Closed-Loop Dual-Sign Transport (`packet_254/raw/null.json`, $`h = \pi/6`$, $`d = \pi/3`$, units $`I = 1`$, smooth bump $`\propto \exp(-1/[x(1-x)])`$, $`n \in \{48, 96, 192\}`$ Legendre nodes per segment: exact $`Q_3 = \pm 2 d \sin h = \pm\pi/3 \approx \pm 1.047197551`$, $`E = \lvert P_z\rvert \propto 1/W`$, and $`\lvert Q_\perp\rvert = 0`$).

| Nodes $`n`$ | Width $`W`$ | Orientation | Direction $`\sigma`$ | $`Q_3`$ | $`E`$ | $`P_z`$ | $`\lvert Q_\perp\rvert`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `48` | `1` | `1` | `1` | `1.047197551` | `7.532585081` | `7.532585081` | `0` |
| `48` | `2` | `1` | `1` | `1.047197551` | `3.76629254` | `3.76629254` | `0` |
| `96` | `1` | `1` | `1` | `1.047197551` | `7.532585081` | `7.532585081` | `0` |
| `96` | `2` | `1` | `1` | `1.047197551` | `3.76629254` | `3.76629254` | `0` |
| `192` | `1` | `-1` | `-1` | `-1.047197551` | `7.532585081` | `-7.532585081` | `0` |
| `192` | `1` | `-1` | `1` | `-1.047197551` | `7.532585081` | `7.532585081` | `0` |
| `192` | `1` | `1` | `-1` | `1.047197551` | `7.532585081` | `-7.532585081` | `0` |
| `192` | `1` | `1` | `1` | `1.047197551` | `7.532585081` | `7.532585081` | `0` |
| `192` | `2` | `-1` | `-1` | `-1.047197551` | `3.76629254` | `-3.76629254` | `0` |
| `192` | `2` | `-1` | `1` | `-1.047197551` | `3.76629254` | `3.76629254` | `0` |
| `192` | `2` | `1` | `-1` | `1.047197551` | `3.76629254` | `-3.76629254` | `0` |
| `192` | `2` | `1` | `1` | `1.047197551` | `3.76629254` | `3.76629254` | `0` |

---

<a id="p255"></a>
## 3. Closed-Surface Signs, Descending Erasure of Resolved Ends, Stress-Holding Threshold, Surface History, and Defect-Free Apparent Flux (Package 255)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Closed-Sphere Vanishing, Resolved-Arrow Degree Cost, Smooth Connected $`H = -s n`$ Paired-Return Family, and Monotone Erasure for $`\alpha > 0`$ ).**
*On the smooth branch $`D > 0`$ of $`\mathcal{L}_\alpha`$ ($`\alpha \ge 0`$) with area 2-form $`B = N^*\omega`$:*

1. *(Closed-sphere obstruction.) On any closed oriented surface $`\Sigma = \partial B`$ bounding a smooth ball, $`\int_\Sigma B = 0`$ unconditionally ($`d B = 0`$; identical for any smooth weighted target 2-form). Every discrete observable continuous on the full space of smooth extendable collar traces (including arbitrary derivatives and velocities) is constant across all Hopf indices $`H \in \mathbb{Z}`$ (by linear velocity damping inside the convex ellipse $`D > 0`$ and radial contraction inside the ball). Even a nowhere-vanishing normalized dual vector $`*_3 B / \lvert *_3 B\rvert`$ (or $`N \times \Pi / \lvert N \times \Pi\rvert`$) has degree $`0`$ on $`\Sigma`$ because $`N^* T S^2`$ is trivial over the ball, furnishing a global nowhere-vanishing orthogonal section that homotopes the unit normal to its antipode.*

2. *(Degeneracy breaking and universal resolution cost.) Pointwise, dropping the normal derivative yields $`D_0 = 1 + A + B_\Sigma^2`$ ($`A = \lvert\nabla_\Sigma N\rvert^2 \ge 2\lvert B_\Sigma\rvert`$) and*

```math
w \ge V_\Sigma = F_\alpha(D_0) - F_\alpha(1) \ge \lvert B_\Sigma\rvert + \frac{\alpha}{1 + 2\alpha} B_\Sigma^2, \qquad V_\Sigma \ge \frac{\sqrt{1 + A} - 1 + \alpha A}{1 + 2\alpha}.
```

   *Hence any separating sphere partitioned into opposite unit-degree caps with cap-closure area error $`\le \delta`$ requires $`\int_\Sigma \lvert B_\Sigma\rvert \ge 2(4\pi\lvert d\rvert - \delta)`$, forcing $`\ge 8\pi`$ per unit thickness (and $`\ge 8\pi(L - 2 r_0)`$ across disjoint concentric shells around two centers separated by $`L`$). Without prescribing a partition, defining the aperture-free spherical arrow average ($`0 < \ell \le r`$)*

```math
M_\ell(x) = \frac{\int_{\mathrm{dist}(x, y) < \ell} N(y)\,dS_y}{\int_{\mathrm{dist}(x, y) < \ell}dS_y}, \qquad n_\ell = \frac{M_\ell}{\lvert M_\ell\rvert}, \qquad d_\ell = \deg n_\ell,
```

   *whenever $`\inf_\Sigma \lvert M_\ell\rvert \ge \eta > 0`$, the rotation-generator Jensen inequality and boundary-transport bound $`\lvert\nabla M_\ell\rvert^2 \le 8/\ell^2`$ yield the universal lower bound*

```math
\int_\Sigma w\,dS \ge \frac{8\pi\eta^2\lvert d_\ell\rvert}{1 + 2\alpha}\!\left(\alpha + \frac{1}{1 + \sqrt{1 + 8/\ell^2}}\right).
```

   *As $`\ell \downarrow 0`$ for any fixed smooth map, $`d_\ell = 0`$ is restored, forcing an exact zero of $`M_\ell`$ along every continuous deformation between $`d_\ell \neq 0`$ and $`d_\ell = 0`$ (and these absolute-work inequalities do NOT automatically survive background subtraction on a filled medium).*

3. *(Smooth connected paired-return $`H = -s n`$ map and monotone erasure.) In cylindrical coordinates $`(r, \phi, z)`$, let $`p(t) = 2\arctan e^t`$ smoothly cut off between $`\lvert t\rvert = K`$ and $`K + 1`$ via $`S(x) = e^{-1/x}/(e^{-1/x} + e^{-1/(1-x)})`$ ($`b = e^{K+1}`$, $`R_2 = 256 b^3 R`$, $`1 \le c \le 128 b`$), $`f(r) = p(\log(r/(c R))) - p(\log(r/R_2))`$ (vanishing outside $`\lvert z\rvert \le L/2 + w_c`$ with fixed end width $`w_c > 0`$), $`\delta(z) = 2\pi n S(z/w_t + 1/2)`$ ($`n \in \mathbb{Z}`$, $`0 < w_t < L`$), and $`\Phi = s\phi + \delta(z)`$ on the inner sheet, $`\Phi = s\phi`$ outside ($`s = \pm 1`$, $`u = 0, Q = P = 0`$). The global smooth primitive $`A = s(1 - \cos f)\,d\phi + (-1 - \cos f)\,d\delta`$ yields exact Hopf index*

```math
H = \frac{1}{16\pi^2}\int A \wedge B = -s n
```

   *while fixing $`n = 0`$ produces the exact same surface readouts at $`H = 0`$. On spheres of radii $`r_0 \le r \le L/2`$ around $`z = \pm L/2`$ with fixed resolution $`\ell = 4 b R`$: at $`c = 1`$, the deviation of $`M_\ell`$ from the outer-sheet reference is $`\le 1/2 + 6\ell/R_2 < 1`$, yielding opposite stable degrees $`(d_\ell^{\mathrm{left}}, d_\ell^{\mathrm{right}}) = (-s, s)`$; upon expanding the inner sheet to $`c = 128 b`$ (with $`w_t > 16\pi(1 + \lvert n\rvert)\ell`$), $`\lVert M_\ell - N\rVert_\infty \le 6/32 + 1/4 < 1`$, erasing both degrees to $`(0, 0)`$ with $`H, Q, P`$ and both full sheets preserved. The single-sheet work per length $`e(y)`$ ($`y = a^{-2}`$) approaches $`4\pi`$ as $`K \to \infty, y \to 0`$ (total paired central cost $`W(c)/L \to 8\pi`$), and satisfies*

```math
(1 + 2\alpha) e'(y) \ge \alpha\int J^2 - \frac{1}{8}\int(A^2 - 4 J^2) =: D_K.
```

   *For every $`\alpha > 0`$, $`D_K > 0`$ for sufficiently large $`K`$, making total energy $`W(c) = L[e((c R)^{-2}) + e(R_2^{-2})] + C(c)`$ **strictly decreasing** along the entire erasure path $`c \in [1, 128 b]`$ for sufficiently large $`L`$ (with optional distant antipodal kinetic deposit preserving exact $`W, P, Q`$ without external sinks); at $`\alpha = 0`$, $`e'(y)`$ has the opposite weak sign by concavity while $`\sup_c W(c)/L \to 8\pi`$ still holds.*

**Theorem 3.2 (Axial Stress–Holding Threshold, Surface-History Topological Integer, Rotating-Support Excess Floor, and Defect-Free Apparent Mixed-Area Flux).**
*Under the unmodified action $`\mathcal{L}_\alpha`$ ($`\alpha \ge 0`$):*

1. *(Exact axial stress identity and finite holding time.) With $`v = N_z, u = N_t, C = \lvert u \times v\rvert^2`$, $`G = I + N_x N_x^{\mathsf{T}} + N_y N_y^{\mathsf{T}}`$, $`A = \mathrm{adj}\,G`$, and $`D = D_0 + v^{\mathsf{T}} A v - u^{\mathsf{T}} A u - C`$, pointwise*

```math
\frac{w - T^{zz}}{2} = V_\perp + \frac{(\sqrt{D} - \sqrt{D_0})^2}{2(1 + 2\alpha)\sqrt{D}} + F'_\alpha(D) C \ge V_\perp, \qquad \lvert p_z\rvert \le w.
```

   *Whenever a finite-work ($`W < \infty`$) localized history carries $`\int\lvert B_{xy}\rvert dx\,dy \ge 8\pi`$ on every slice $`z \in [z_0, z_0 + l]`$, one has $`\int_{\mathrm{slab}} w \ge 8\pi l`$ and $`\int_{\mathrm{slab}} T^{zz} \le W - 16\pi l`$, forcing the exact finite-time holding bound*

```math
T_{\mathrm{hold}} \le \frac{l W}{16\pi l - W} \qquad (W < 16\pi l)
```

   *(with half the numerator from a resting $`p_z = 0`$ start). Indefinite holding without inflow therefore requires at least **double** the static floor ($`W \ge 16\pi l`$; for a unidirectional wave $`U(t - \sigma z) m`$, $`T^{zz} = -V_\perp + \Delta w`$ achieves $`T^{zz} = 0`$ only at $`\Delta w = V_\perp`$, again doubling the energy).*

2. *(Surface-history integer and $`\alpha > 0`$ repetition cap.) On a closed sphere $`\Sigma = \partial B`$ whose boundary field returns to itself ($`N(t_1, \cdot) = N(t_0, \cdot)`$), all periods of $`B`$ on $`S^1 \times \Sigma`$ vanish by Theorem 3.1(1); taking $`d A = B`$, the gauge-invariant surface-history integer*

```math
\mathcal{T} = \frac{1}{16\pi^2}\int_{S^1 \times \Sigma} A \wedge B = H_{\mathrm{closed}}(t_1) - H_{\mathrm{closed}}(t_0) \in \mathbb{Z}
```

   *measures the exact change of closed relative Hopf index (invariant under target orientation reversal, sign-reversing under space or time reflection; identically $`0`$ for a stationary interior $`H = 1`$ and for any full-cycle unidirectional angular-momentum wave $`U(t - \sigma z) m`$ leaving a ball). At $`\alpha > 0`$ with finite conserved work $`W`$ and exterior cap work $`W_c`$ inside radius $`R`$, the curl-inverse $`L^1`$ kernel bound gives*

```math
\lvert H_{\mathrm{closed}}\rvert \le \frac{2 R}{16\pi^2}\frac{1 + 2\alpha}{\alpha}(W + W_c),
```

   *capping unilateral repetition of $`\mathcal{T}`$ at twice this bound (unavailable at $`\alpha = 0`$, where scale-shrinking a smooth compact $`H = 1`$ insertion of size $`\lambda`$ costs $`O(\lambda)`$).*

3. *(Routhian excess floor over a co-rotating cross-section.) For any co-rotating frame rate $`\lvert a\rvert < 1`$ ($`s = \sqrt{1 - a^2}`$, $`c = \sqrt{s^2 + a^2 N_3^2}`$, $`\bar c = \frac{1}{2}(1 + s^2\,\mathrm{arsinh}(\lvert a\rvert/s)/\lvert a\rvert)`$), minimizing pointwise over velocities at $`u = a(e_3 \times N)`$ yields*

```math
w - a q_3 \ge \frac{c - 1 + \lvert B\rvert + \alpha(c^2 - 1 + 2 c\lvert B\rvert + B^2)}{1 + 2\alpha}.
```

   *Over a homogeneous rotating equator, opposite full sheets cost $`\ge 8\pi l(1 + 2\alpha s)/(1 + 2\alpha)`$; over a degree-$`d \ge 0`$ cross-section of area $`S`$, mean density $`\bar B = 4\pi d/S`$, background work density $`W_0`$, and reversed area $`U = \int(-B)_+`$,*

```math
W_{\mathrm{lb}} = \frac{s - 1 + \bar B + \alpha(s^2 - 1 + 2\bar c\bar B + \bar B^2)}{1 + 2\alpha}, \qquad \Delta\mathcal{W} \ge \frac{2 U\bigl[1 + 2\alpha(s + \bar B)\bigr] + 4\alpha U^2 / S}{1 + 2\alpha} - S(W_0 - W_{\mathrm{lb}}).
```

   *Over a static conformal $`\alpha = 0`$ column ($`W_0 = \bar B`$), this reduces to $`\Delta\mathcal{W} \ge 2 U`$ independent of $`S`$, whereas any positive gap $`W_0 - W_{\mathrm{lb}} > 0`$ causes the lower bound for a fixed reversal $`U = 4\pi`$ to lose positivity on sufficiently large covers $`S`$ (without implying reduced actual cost).*

4. *(Pure-PDE converse — arbitrary apparent mixed-area flux without interior defect.) On any smooth transversely periodic non-zero-degree column $`m`$ with $`u_0 = a e_3 \times m`$ ($`D > 0`$) and velocity Hessian $`M = \partial_u\Pi\big|_{u_0} > 0`$, let $`J v = m \times v`$, $`l = -J(n_x m_x + n_y m_y)`$ ($`E_n = u \cdot l`$), and project $`l`$ orthogonally to the five null-budget generators $`h_1, h_2, h_3 = e_j \times m`$, $`h_4 = m_x`$, $`h_5 = m_y`$ via $`g = l - \sum (C^{-1} b)_j M h_j`$ ($`C_{ij} = \int_{S_r} h_i \cdot M h_j`$, invertible at large $`r`$ by non-zero degree). Then $`A_r = \int_{S_r} g \cdot M^{-1} g = c_* r^2 + O(r)`$ with*

```math
c_* = \frac{4\pi}{3}\bigl\langle J m_x \cdot M^{-1} J m_x + J m_y \cdot M^{-1} J m_y\bigr\rangle > 0
```

   *(bounded below by $`\frac{8\pi}{3}\langle B_{xy}\rangle^2/\mathcal{I}_f`$ on an isotropic square column with frozen shift inertia $`\mathcal{I}_f`$). For **any** smooth compactly supported profile $`\varphi(r)`$ on $`r > R`$ (for sufficiently large $`R`$), the exact canonical perturbation $`p = \lambda(r) g`$ ($`\lambda = \varphi/A_r + O(\varphi^2/r^4)`$) realizes simultaneously*

```math
\Phi(r) = \int_{S_r}(E_i - E_{i, 0}) n_i\,dS = \varphi(r), \qquad \Delta\mathbf{Q}(B_r) = \Delta\mathbf{P}(B_r) = 0, \qquad \Delta N = 0,
```

   *with zero interior modification in $`r \le R`$ and exact leading energy cost*

```math
\Delta W = \Delta E = \int_R^\infty \left[\frac{\varphi(r)^2}{2 c_* r^2} + O\!\left(\frac{\varphi(r)^2}{r^3} + \frac{\lvert\varphi(r)\rvert^3}{r^4}\right)\right] dr,
```

   *asymptotically optimal for small $`p`$ at fixed $`N`$ (yielding $`\Phi^2(1/R - 1/L)/(2 c_*) + O(R^{-2})`$ on a plateau $`[R, L]`$, and arbitrarily small cost on a thin shell at fixed $`R`$). Thus an inverse-square mixed-area flux and $`1/R`$ cost of either sign exist already in defect-free Cauchy data (without establishing dynamical persistence).*

### Tier II — Primary-JSON Verified Certificates (Package 255)

**Table 6.** Single-Sheet Quadrature Convergence and Dilatation-Descent Discriminant $`D_K`$ (`packet_255/raw/sheets.json`, all 16 $`(K, n)`$ rows: note $`K = 6, n = 32`$ fails the $`10^{-8}`$ area-error tolerance and is preserved honestly alongside passing $`n = 64, 128, 256`$; $`D_K(0.003095)`$ turns strictly positive at $`K = 4, 6`$, while $`D_K(0.04)`$ is positive already at $`K = 3, 4, 6`$; all 6 $`(s, \mathrm{twist})`$ combinations verify $`(\mathrm{left}, \mathrm{right}, H) = (-s, s, -s n)`$).

| $`K`$ | Nodes $`n`$ | Area Error | Twist Error | $`\int J^2`$ | Defect $`\frac{1}{8}\int(A^2 - 4 J^2)`$ | $`D_K(0.003095)`$ | $`D_K(0.04)`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `2` | `32` | `3.585509667e-11` | `1.227503876e-09` | `17.18688596` | `1.217215039` | `-1.164021627` | `-0.5297396008` |
| `2` | `64` | `3.996802889e-15` | `4.440892099e-15` | `17.18688596` | `1.217215039` | `-1.164021627` | `-0.5297396009` |
| `2` | `128` | `4.218847494e-15` | `5.329070518e-15` | `17.18688596` | `1.217215039` | `-1.164021627` | `-0.5297396009` |
| `2` | `256` | `2.597921878e-14` | `3.15303339e-14` | `17.18688596` | `1.217215039` | `-1.164021627` | `-0.5297396009` |
| `3` | `32` | `4.135802811e-12` | `1.227503876e-09` | `16.81507705` | `0.1669878648` | `-0.1149452014` | `0.5056152171` |
| `3` | `64` | `4.662936703e-15` | `4.440892099e-15` | `16.81507705` | `0.1669878648` | `-0.1149452014` | `0.5056152171` |
| `3` | `128` | `5.107025913e-15` | `5.329070518e-15` | `16.81507705` | `0.1669878648` | `-0.1149452014` | `0.5056152171` |
| `3` | `256` | `3.086420008e-14` | `3.15303339e-14` | `16.81507705` | `0.1669878648` | `-0.1149452014` | `0.5056152171` |
| `4` | `32` | `1.437960973e-09` | `1.227503876e-09` | `16.76329822` | `0.02264137831` | `0.02924102968` | `0.6478905505` |
| `4` | `64` | `4.884981308e-15` | `4.440892099e-15` | `16.76329754` | `0.02264137831` | `0.02924102759` | `0.6478905235` |
| `4` | `128` | `5.551115123e-15` | `5.329070518e-15` | `16.76329754` | `0.02264137831` | `0.02924102759` | `0.6478905235` |
| `4` | `256` | `3.197442311e-14` | `3.15303339e-14` | `16.76329754` | `0.02264137831` | `0.02924102759` | `0.6478905235` |
| `6` | `32` | `3.230697876e-06` | `1.227503876e-09` | `16.75600768` | `0.0004148098658` | `0.0514450339` | `0.6698254973` |
| `6` | `64` | `4.038991364e-13` | `4.440892099e-15` | `16.75530993` | `0.0004148098658` | `0.05144287436` | `0.6697975872` |
| `6` | `128` | `5.551115123e-15` | `5.329070518e-15` | `16.75530993` | `0.0004148098658` | `0.05144287436` | `0.6697975872` |
| `6` | `256` | `3.241851232e-14` | `3.15303339e-14` | `16.75530993` | `0.0004148098658` | `0.05144287436` | `0.6697975872` |

**Table 7.** Paired-Sheet Central Work Per Unit Length Before vs. After Inner Expansion at $`K = 6`$ (`packet_255/raw/sheets.json`, $`n \in \{128, 256\}`$, $`\alpha \in \{0, 0.003095, 0.04\}`$, $`R \in \{1, 4, 16\}`$, excluding fixed end-cap and twist costs: strict descent `after < before` across all $`\alpha > 0`$ rows, reverse weak sign `after > before` at $`\alpha = 0`$, and asymptotic approach to $`8\pi \approx 25.13274123`$ within `0.0001933390`).

| Nodes $`n`$ | $`\alpha`$ | $`R`$ | Before Expansion | After Expansion | After $`- 8\pi`$ |
|---:|---:|---:|---:|---:|---:|
| `128` | `0` | `1` | `25.13289452` | `25.13293457` | `0.0001933388738` |
| `128` | `0` | `4` | `25.1329194` | `25.13293457` | `0.0001933388738` |
| `128` | `0` | `16` | `25.13293302` | `25.13293457` | `0.0001933388738` |
| `128` | `0.003095` | `1` | `25.18443343` | `25.13293457` | `0.0001933388764` |
| `128` | `0.003095` | `4` | `25.13614066` | `25.13293457` | `0.000193338874` |
| `128` | `0.003095` | `16` | `25.13313435` | `25.13293457` | `0.0001933388739` |
| `128` | `0.04` | `1` | `25.75346452` | `25.13293457` | `0.0001933389053` |
| `128` | `0.04` | `4` | `25.17170596` | `25.13293457` | `0.0001933388758` |
| `128` | `0.04` | `16` | `25.13535723` | `25.13293457` | `0.000193338874` |
| `256` | `0` | `1` | `25.13289452` | `25.13293457` | `0.0001933388748` |
| `256` | `0` | `4` | `25.1329194` | `25.13293457` | `0.0001933388748` |
| `256` | `0` | `16` | `25.13293302` | `25.13293457` | `0.0001933388748` |
| `256` | `0.003095` | `1` | `25.18443343` | `25.13293457` | `0.0001933388774` |
| `256` | `0.003095` | `4` | `25.13614066` | `25.13293457` | `0.000193338875` |
| `256` | `0.003095` | `16` | `25.13313435` | `25.13293457` | `0.0001933388748` |
| `256` | `0.04` | `1` | `25.75346452` | `25.13293457` | `0.0001933389063` |
| `256` | `0.04` | `4` | `25.17170596` | `25.13293457` | `0.0001933388768` |
| `256` | `0.04` | `16` | `25.13535723` | `25.13293457` | `0.0001933388749` |

**Table 8.** Spherical-Triangle Solid-Angle Degree Certificate (`packet_255/raw/triangles.json`, all 12 $`(K, n)`$ rows across both orientations $`s = \pm 1`$ and inner/outer sheets: maximum degree error $`\le 2.221 \times 10^{-16}`$, strictly positive hemisphere margin $`> 0.95`$ across every mesh).

| $`K`$ | Subdivisions $`n`$ | Max Degree Error | Max Chord | Min Hemisphere Margin |
|---:|---:|---:|---:|---:|
| `2` | `32` | `1.110223025e-16` | `0.2690951552` | `0.989557363` |
| `2` | `64` | `0` | `0.135445081` | `0.997374788` |
| `2` | `128` | `0` | `0.0678358244` | `0.999342777` |
| `3` | `32` | `0` | `0.3133237298` | `0.9842182088` |
| `3` | `64` | `0` | `0.1583657532` | `0.9960080012` |
| `3` | `128` | `0` | `0.07939957331` | `0.9989990616` |
| `4` | `32` | `0` | `0.3611936344` | `0.9767861177` |
| `4` | `64` | `2.220446049e-16` | `0.1835274415` | `0.9940791907` |
| `4` | `128` | `0` | `0.09214003637` | `0.9985123086` |
| `6` | `32` | `0` | `0.4607249695` | `0.9577745205` |
| `6` | `64` | `2.220446049e-16` | `0.2373190639` | `0.9889902` |
| `6` | `128` | `0` | `0.1195754953` | `0.9972177745` |

**Table 9.** Pointwise Axial Stress-Identity Jet Verification (`packet_255/raw/stress.json`, transverse columns `(.7, .3)` and `(-.2, .9)`, $`D_0 = 2.9061`$, all 12 valid rows across $`\alpha \in \{0, 0.003095, 0.04\}`$: exact saturation $`w - T^{zz} = 2 V_\perp`$ on `static`, `right`, and `left`, strictly positive remainder on `tilt`, $`\lvert p_z\rvert \le w`$, and rejection of all 3 superluminal `outside` jets with `invalid: true`).

| $`\alpha`$ | Jet Tag | $`D`$ | Work $`w`$ | Momentum $`p_z`$ | Stress $`T^{zz}`$ |
|---:|---|---:|---:|---:|---:|
| `0` | `static` | `2.9061` | `0.7047287174` | `0` | `-0.7047287174` |
| `0` | `right` | `2.9061` | `1.34090032` | `0.6361716025` | `-0.06855711491` |
| `0` | `left` | `2.9061` | `1.34090032` | `-0.6361716025` | `-0.06855711491` |
| `0` | `tilt` | `2.7163` | `1.421304066` | `0.3099895373` | `-0.1605343276` |
| `0.003095` | `static` | `2.9061` | `0.70625637` | `0` | `-0.70625637` |
| `0.003095` | `right` | `2.9061` | `1.345186053` | `0.6389296828` | `-0.06732668722` |
| `0.003095` | `left` | `2.9061` | `1.345186053` | `-0.6389296828` | `-0.06732668722` |
| `0.003095` | `tilt` | `2.7163` | `1.425678979` | `0.3112255223` | `-0.1598823206` |
| `0.04` | `static` | `2.9061` | `0.7231228865` | `0` | `-0.7231228865` |
| `0.04` | `right` | `2.9061` | `1.392504` | `0.6693811134` | `-0.05374177307` |
| `0.04` | `left` | `2.9061` | `1.392504` | `-0.6693811134` | `-0.05374177307` |
| `0.04` | `tilt` | `2.7163` | `1.473981543` | `0.3248717938` | `-0.1526836367` |

---

<a id="p256"></a>
## 4. Rotating-Support Tensor Balance, Fibre-Shear Rigidity, Free Junctions, and Superunit / Phase-Gradient Descent Obstructions (Package 256)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Exact Tensor Balance Identity, Concentration Threshold, Frozen-Map Affine Stiffness, Smooth-Axis Coplanarity, Fibre-Shear Rigidity, and Ideal-Junction Obstructions).**
*Work relative to the homogeneous equatorial rotor $`b = 1 - a^2 = s^2 > 0`$ ($`L = F_\alpha(b) - F_\alpha(D)`$, $`r = \sqrt{D}`$, $`f = 2 F'_\alpha(D)`$, $`U = F_\alpha(D) - F_\alpha(b)`$, $`G = V^{\mathsf{T}} V - E E^{\mathsf{T}}`$, $`X = \mathrm{tr}\,G`$, $`Y = \lvert B\rvert^2`$, $`Z = 2 U - f(X + Y) = (r - s)^2/(d r) + f(a^2 - \lvert u\rvert^2)`$):*

1. *(Pointwise tensor balance and spatial concentration threshold.) Before any averaging, every admissible jet obeys*

```math
T = f(G + Y I - B B^{\mathsf{T}}) - U I, \qquad f B B^{\mathsf{T}} = f G + Z I + (\mathrm{tr}\,T) I - T.
```

   *On any co-rotating solution $`N = R_3(a t) m(x)`$ ($`u = a h`$, $`p_i = a j_i`$, $`U = w - a q \ge 0`$, $`Z \ge 0`$) with isotropic average stress $`\langle T\rangle = p I`$ ($`p = 0`$ for a finite-work localized state in the rotor background or a volume-free periodic torus at zero relative pressure; $`p = -p_b`$ at zero absolute pressure),*

```math
\langle f B B^{\mathsf{T}}\rangle = \langle f G\rangle + (\langle Z\rangle + 2 p) I.
```

   *At $`p = 0`$, no non-trivial co-rotating support can have $`B`$ confined to a plane ($`\langle f(B \cdot n)^2\rangle \ge b\langle f\lvert\partial_n N\rvert^2\rangle + \langle Z\rangle`$ for every unit $`n`$; for genuinely time-dependent evolutions with vanishing momentum-moment boundary terms, spacetime averaging yields $`\langle f(B \cdot n)^2 + f(E \cdot n)^2 + f\lvert u\rvert^2\rangle = \langle f\lvert\partial_n N\rvert^2 + (r - s)^2/(d r) + f a^2\rangle`$, so fast motion can replace part of the area budget). Moreover, pointwise in co-rotating rest ($`x = r - s \ge 0`$, $`\delta = c^2 - b \ge 0`$)*

```math
d\,\mathrm{tr}\,T = \frac{X + 2 Y}{r} - 3 x + \alpha(Y - X - 3\delta) \le -x + \alpha x(x - 2 s).
```

   *Hence at $`\alpha = 0`$, no non-trivial finite or zero-relative-pressure periodic co-rotating support exists; at $`\alpha > 0`$, zero relative pressure forces $`\langle x^2\rangle/\langle x\rangle \ge 2 s + \alpha^{-1}`$ — and strictly requires a region with $`\sqrt{D} > 3 s + 1/\alpha`$ for smooth $`a \neq 0`$ (since equality demands simultaneous $`m_3 = 0`$ and rank 2, impossible on the equator). From $`\mathrm{tr}\,T \le U`$, if a subdomain carries $`\int\mathrm{tr}\,T = -A < 0`$, the remainder of a zero-relative-pressure co-rotating map must carry at least $`A`$ of Routhian work.*

2. *(Frozen-map affine deformation Hessian.) Along a symmetric homogeneous strain generator $`l = \mathrm{diag}(l_1, l_2, l_3)`$ ($`L = \sum l_i`$, $`y_i = L - 2 l_i`$, $`X_i = G_{ii}`$, $`Y_i = B_i^2`$), the second derivative of the transported Routhian work is*

```math
\mathcal{A}(l) = \frac{1}{2} Z L^2 + \frac{1}{2} f\sum_i (X_i + Y_i) y_i^2 - \frac{\bigl[\sum_i (X_i l_i + Y_i(L - l_i))\bigr]^2}{d r^3},
```

   *satisfying pointwise $`\mathcal{A}(1) \ge U`$ (strict log-scale convexity at fixed pattern) and $`\mathcal{A}(l) \ge f\sum_i (X_i + Y_i) l_i^2`$ for isochoric $`L = 0`$. Holding total axial charge $`Q`$ fixed adds the positive rank-one term $`I_{xa} I_{ax}/(-I_{aa})`$ while relaxing internal modes subtracts $`I_{lm} H^+ I_{ml}`$ on the positive complement of exact symmetries.*

3. *(Smooth-axis coplanarity, exact fibre-shear identity, quantitative turn bound, and free-junction rigidity.) On a flat 3-torus, if constant-coefficient local averages $`\overline{B} = \rho n`$, $`\overline{T} = p I - \tau n n^{\mathsf{T}}`$ ($`\rho, \tau > 0`$) satisfy $`\mathrm{div}\,\overline{T} = 0`$ and $`\mathrm{div}\,\overline{B} = 0`$, then $`\mathrm{div}\,n = 0`$ and $`(n \cdot \nabla) n = 0`$ ($`n \in C^1`$), forcing all directions $`n`$ to lie in a **single plane** or be constant (by torus orbit-closure intersection of lifted straight lines; hence $`\langle n n^{\mathsf{T}}\rangle`$ has a zero eigenvalue and operator distance to isotropy is $`\ge \tau/3`$, sharp on $`n = (\cos z, \sin z, 0)`$, persisting under uniformly $`C^1`$-bounded limits on a fixed torus). Independently, for any smooth unit field $`n`$ on a torus with transverse gradient $`A = \mathsf{P}(\nabla n)\mathsf{P} = (\theta/2)\mathsf{P} + S + \Omega`$ ($`\mathsf{P} = I - n n^{\mathsf{T}}`$, $`\theta = \mathrm{div}\,n`$, $`S = S^{\mathsf{T}}`$, $`\mathrm{tr}\,S = 0`$, $`\Omega = -\Omega^{\mathsf{T}}`$),*

```math
\mathrm{div}\bigl[n\theta - (n \cdot \nabla) n\bigr] = \frac{\theta^2}{2} + \lvert\Omega\rvert^2 - \lvert S\rvert^2, \qquad \int \lvert S\rvert^2 = \int\!\left(\frac{\theta^2}{2} + \lvert\Omega\rvert^2\right),
```

   *and directly along fibres of $`N`$ ($`n = B/\lvert B\rvert`$, $`\partial_n N = 0`$, parallel transverse frame $`P`$ with $`P' = -P A`$),*

```math
S = -\frac{1}{2}\bigl[P^{-1}(P P^{\mathsf{T}})' P^{-\mathsf{T}}\bigr]_{\mathrm{traceless}}.
```

   *Therefore, if the transverse target ellipse $`P P^{\mathsf{T}}`$ changes only by scale ($`S = 0`$) on a dense regular set and $`n`$ extends smoothly across zeros (even as an unoriented line field via double cover), then $`A = 0`$ and $`n`$ is **constant**. Quantitatively, for a $`C^2`$-extended axis with $`m_* = \langle Z\rangle + 2 p > 0`$, $`W_* = \langle f Y\rangle`$, $`\gamma = (2 m_*/W_*)^{1/2} \in (0, \sqrt{2/3}]`$, cover diameter $`D_t`$, $`l = D_t/\gamma`$, $`K = \lVert\nabla n\rVert_\infty`$, $`K_2 = \lVert\nabla A\rVert_\infty`$, $`c_0 = \frac{\gamma}{2 l} e^{-K l}`$, and $`r_0 = \min(\mathrm{inj}/2, c_0/(2 K_2))`$,*

```math
\int \lvert S\rvert^2 \ge \frac{\pi c_0^2 r_0^3}{6} > 0.
```

   *Allowing variable density $`\rho`$ along an isotropic branch ($`p = \rho e' - e`$, $`\tau = \rho e'`$, $`b_v = \rho n`$, $`h_v = e' n`$) gives $`\mathrm{div}\,\overline{T} = -(\mathrm{curl}\,h_v) \times b_v`$, hence $`\mathrm{curl}\,h_v = \lambda b_v`$ ($`b_v \cdot \nabla\lambda = 0`$), which for $`\lambda = 0`$ and $`e' > 0, e'' > 0`$ forces constant $`(\rho, n)`$ on the torus by the strict positivity of $`(e'_1 - e'_2)(\rho_1 - \rho_2) + (e'_1\rho_2 + e'_2\rho_1)(1 - n_1 \cdot n_2)`$. Across an ideal planar junction of normal $`k`$ ($`[\overline{T}] k = 0, [b_v] \cdot k = 0`$, $`J = b_v \cdot k`$),*

```math
[p] k = J [h_v]
```

   *forbids any axis turn with $`J \neq 0`$ on a strictly compressible branch (or between identical-state domains), allowing only tangential contact $`J = 0, [p] = 0`$ with zero oriented-area transfer and obstructing smooth tangential wrapping of a sphere.*

**Theorem 4.2 (Infinite-Index Superunit Constrained Local Descent and Long-Wavelength Helical-Phase Obstructions).**
*Under the unmodified action $`\mathcal{L}_\alpha`$ ($`\alpha \ge 0`$) on a 3-torus:*

1. *(Constrained local descent above unit arrow speed.) Let $`N = R_3(\Omega t) m(x)`$ be a smooth relative equilibrium with $`D > 0`$ (with absolute reference $`F_\alpha(1)`$) satisfying the 6-budget regularity condition*

```math
\sum_{i=1}^3 v_i d_i = b_* \times N \quad \text{identically in space} \quad \Longrightarrow \quad (d, b_*) = 0
```

   *(automatically satisfied in an open $`C^1`$-neighborhood of any assembly containing two non-parallel non-zero-degree columns or two opposite helical wavenumbers $`\pm k`$, whereas a single straight helical column violates it via $`v_z = -k h`$, $`P_z = k Q_3`$). If $`U = \lvert\Omega\rvert\lvert e_3 \times m\rvert > 1`$ at any point, expressing the tangent rows along and perpendicular to $`u`$ as $`\xi, \eta`$ ($`D = (1 - U^2 + \lvert\xi\rvert^2)(1 + \lvert\eta\rvert^2) - (\xi \cdot \eta)^2`$, forcing $`\xi \neq 0`$) and perturbing $`\eta \mapsto \eta + t\xi`$ gives*

```math
\frac{1}{2}\bigl(F_\alpha(D(t))\bigr)''\Big|_0 = F'_\alpha(D)(1 - U^2)\lvert\xi\rvert^2 + 2 F''_\alpha(D)(1 - U^2)^2(\xi \cdot \eta)^2 < 0
```

   *for **every** $`\alpha \ge 0`$ (exact zero at $`U = 1`$, strictly positive for $`U < 1`$). High-frequency localized perturbations on arbitrarily many disjoint balls intersect the 6-budget kernel in an infinite-dimensional negative subspace, and by the invertible 6-by-6 Gram matrix lift to exact level-set curves preserving all six total budgets $`(\mathbf{Q}, \mathbf{P})`$ and all topological indices. Hence no regular assembly containing an equatorial band at common frequency $`\lvert\Omega\rvert > 1`$ is a local minimum of total energy (without implying loss of hyperbolicity or dynamical instability).*

2. *(Long-wavelength helical-phase second variation.) On a boosted helical column $`N = R_3(\Omega t - k z + \psi(z)) m(x, y)`$ ($`\Omega^2 - k^2 = a^2`$, $`t = h^{\mathsf{T}}\mathrm{adj}(I + X X^{\mathsf{T}} + Y Y^{\mathsf{T}}) h`$, $`I(a) = \langle 2 F'(D_a) t\rangle = q(a)/a`$, $`J(a) = \langle -4 F''(D_a) t^2\rangle`$), expanding the Routhian work at fixed $`\Omega`$ yields*

```math
-k I\psi' + \frac{1}{2}(I - k^2 J)(\psi')^2 + O(\lvert\psi'\rvert^3),
```

   *which turns strictly negative for arbitrarily slow zero-winding phase modulations whenever $`k^2 J > I`$ (and extends via wide transverse cutoffs to seven disjoint probes lifting to exact 6-budget level curves in a regular multi-column assembly). By non-negativity of $`\partial_{a^2}^2 I`$ on any fixed map, $`J(a) \ge J_* = 2[I(a) - I(a/2)]/(a^2 - a^2/4)`$ gives the derivative-free upper stability cap $`u_k = k^2 I \le I^2/J_*`$ alongside the equatorial superunit cap $`u_k \le (1 - a^2) I`$ from part 1.*

### Tier II — Primary-JSON Verified Certificates (Package 256)

**Table 10.** Smooth-Axis 3-Torus Geometry and Balance Residual (`packet_256/raw/axis.json`, $`n = (\cos f\cos z, \cos f\sin z, \sin f)`$, $`f = \mathrm{amp}\cdot\sin x`$, $`n \in \{16, 32, 64\}`$ Fourier grid: exact torus identity $`\langle\lvert S\rvert^2\rangle = \frac{1}{2}\langle\theta^2\rangle + \langle\lvert\Omega\rvert^2\rangle`$ holds at both amplitudes; at `amp = 0`, balance residual is `0` with planar rank 2 and zero minimum moment eigenvalue; at `amp = 0.4`, full 3D rank `0.07685632362` incurs strictly positive balance residual `0.108074729`).

| Grid $`n`$ | Amplitude | Min Moment Eig. | Shear $`\langle\lvert S\rvert^2\rangle`$ | Expansion $`\frac{1}{2}\langle\theta^2\rangle`$ | Twist $`\langle\lvert\Omega\rvert^2\rangle`$ | Bend $`\langle\lvert(n\cdot\nabla)n\rvert^2\rangle`$ | Balance Residual |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `16` | `0` | `0` | `0.5` | `0` | `0.5` | `0` | `0` |
| `16` | `0.4` | `0.07685632362` | `0.4483134225` | `0.0007789488476` | `0.4475344737` | `0.1065168313` | `0.108074729` |
| `32` | `0` | `0` | `0.5` | `0` | `0.5` | `0` | `0` |
| `32` | `0.4` | `0.07685632362` | `0.4483134225` | `0.0007789488476` | `0.4475344737` | `0.1065168313` | `0.108074729` |
| `64` | `0` | `0` | `0.5` | `0` | `0.5` | `0` | `0` |
| `64` | `0.4` | `0.07685632362` | `0.4483134225` | `0.0007789488476` | `0.4475344737` | `0.1065168313` | `0.108074729` |

**Table 11.** Ideal Planar Junction Jump Control $`e_x \to e_y`$ (`packet_256/raw/jump.json`, unit flux and tension: tangential normal `z` transfers zero flux at zero traction jump; normal `x` violates both flux and traction; diagonal normal `(x + y) / sqrt(2)` cancels flux jump `0` yet leaves non-zero traction jump `±0.7071067812`).

| Normal $`k`$ | Flux Jump $`[B]\cdot k`$ | Traction $`x`$ | Traction $`y`$ | Traction $`z`$ |
|---|---:|---:|---:|---:|
| `z` | `0` | `0` | `0` | `0` |
| `x` | `-1` | `1` | `0` | `0` |
| `(x + y) / sqrt(2)` | `0` | `0.7071067812` | `-0.7071067812` | `0` |

**Table 12.** Pointwise Co-Rotating Jets, Trace Threshold $`r - s = 2 s + 1/\alpha`$, and Extrapolated Affine Stiffness (`packet_256/raw/jets.json`, 15 stationary rows at $`a = 0.45, \chi = 0`$; all 120 jets across $`a \in \{0, \pm 0.45, 0.95\}, \chi \in \{0, 0.6\}`$ independently verified in `verify_paper_lxix.py`: trace turns from negative at ratio `0.8` through exact zero at `1` to positive at `1.2`, with $`\mathcal{A}(1,1,1) \ge U`$ and isochoric $`\mathcal{A}(1,-1,0) \ge f\sum(X_i + Y_i) l_i^2`$ everywhere).

| $`\alpha`$ | Case | $`\sqrt{D}`$ | $`\mathrm{tr}\,T`$ | Scale $`\mathcal{A}(1,1,1)`$ | Shear $`\mathcal{A}(1,-1,0)`$ | Mixed $`\mathcal{A}(0.3,-0.8,1.2)`$ |
|---:|---|---:|---:|---:|---:|---:|
| `0` | `empty` | `0.893028555` | `0` | `0` | `0` | `0` |
| `0` | `line` | `1.299038106` | `-0.5329063327` | `0.552258092` | `0.723612337` | `0.3783781865` |
| `0` | `skew` | `1.885530429` | `-1.010777883` | `1.03080509` | `1.826603781` | `2.234456801` |
| `0.003095` | `empty` | `0.893028555` | `0` | `0` | `0` | `0` |
| `0.003095` | `line` | `1.299038106` | `-0.53236554` | `0.5515982486` | `0.7256817667` | `0.3799166081` |
| `0.003095` | `skew` | `1.885530429` | `-1.007194295` | `1.032946312` | `1.836556948` | `2.24567154` |
| `0.003095` | `0.8` | `260.8032959` | `-51.94784513` | `467.5306065` | `9.249604612` | `977.3395799` |
| `0.003095` | `1` | `325.7808627` | `-1.136868377e-13` | `649.3480656` | `10.67993689` | `1409.069239` |
| `0.003095` | `1.2` | `390.7584296` | `77.9217677` | `857.1394462` | `12.10946086` | `1915.863293` |
| `0.04` | `empty` | `0.893028555` | `0` | `0` | `0` | `0` |
| `0.04` | `line` | `1.299038106` | `-0.5263947525` | `0.5443130479` | `0.7485299416` | `0.3969020245` |
| `0.04` | `skew` | `1.885530429` | `-0.9676285955` | `1.05658712` | `1.946447945` | `2.369491306` |
| `0.04` | `0.8` | `22.32187424` | `-4.251809514` | `38.26628564` | `8.845285027` | `82.4396452` |
| `0.04` | `1` | `27.67908566` | `2.842170943e-14` | `53.14761893` | `10.28841963` | `118.1768419` |
| `0.04` | `1.2` | `33.03629709` | `6.377714271` | `70.15485707` | `11.72324812` | `160.0553907` |

**Table 13.** Local Rank-One Superunit Curvature Sign Reversal (`packet_256/raw/fast.json`, rows `(.7, -.2, -1.2)` and `(.3, .9, -.5)` with $`u = (U, 0)`$, full second derivative $`(F(D(t)))''\big|_0`$: strictly positive at $`U = 0.9`$, algebraically zero at $`U = 1`$ up to finite-difference rounding, strictly negative at $`U = 1.1`$ across all three $`\alpha`$, with $`\min D > 3.38 > 0`$ throughout).

| $`\alpha`$ | $`U`$ | $`\min D`$ | Central $`h = 0.002`$ | Central $`h = 0.001`$ | Extrapolated Curvature |
|---:|---:|---:|---:|---:|---:|
| `0` | `0.9` | `4.246622697` | `0.1799871268` | `0.1799871376` | `0.1799871413` |
| `0.003095` | `0.9` | `4.246622697` | `0.181182524` | `0.1811825348` | `0.1811825383` |
| `0.04` | `0.9` | `4.246622697` | `0.1943806729` | `0.1943806827` | `0.1943806859` |
| `0` | `1` | `3.8386` | `0` | `-2.220446049e-10` | `-2.960594732e-10` |
| `0.003095` | `1` | `3.8386` | `0` | `-2.220446049e-10` | `-2.960594732e-10` |
| `0.04` | `1` | `3.8386` | `0` | `-4.440892099e-10` | `-5.921189465e-10` |
| `0` | `1.1` | `3.386569145` | `-0.2275950695` | `-0.2275950473` | `-0.2275950399` |
| `0.003095` | `1.1` | `3.386569145` | `-0.2287399721` | `-0.2287399499` | `-0.2287399425` |
| `0.04` | `1.1` | `3.386569145` | `-0.2413806198` | `-0.2413805993` | `-0.2413805924` |

---

<a id="p257"></a>
## 5. Rotor-Average Supporting Planes, Finite Expansion Ceiling, Rapid-Branch Matching, Hidden Spatial-Gradient State, and Fixed-$`\beta`$ Double Matching (Package 257)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Exact Supporting-Plane Pressure Bounds, Slow-Branch Uniqueness Against Free Effective $`\beta`$, and Finite-Expansion Ceiling in the Future Lightcone).**
*In local orthonormal frames with resting vacuum normalization $`L = F_\alpha(1) - F_\alpha(D)`$, $`C = I + V V^{\mathsf{T}}`$, $`T = \det C`$, $`t = T - 1`$, $`D = r^2 = T - u^{\mathsf{T}}\mathrm{adj}(C) u > 0`$, $`f(r) = (1/r + 2\alpha)/d`$, $`Y = \det(V V^{\mathsf{T}})`$, and $`M_i = N \cdot (u \times V_i)`$, the energy, vector charge, and isotropic pressure ($`\frac{1}{3}\mathrm{tr}\,T`$) densities are $`e = e_0(r) + f t`$, $`p = p_0(r) + f\Delta/3`$ ($`\Delta = r^2 - 1 + Y + \lvert u\rvert^2`$, $`e_0(r) = [1/r - 1 + \alpha(1 - r^2)]/d`$, $`p_0(r) = [1 - r + \alpha(1 - r^2)]/d`$). Along the homogeneous equatorial rotor curve ($`s = \sqrt{1 - a^2}`$, $`E_a = e_0(s)`$, $`P_a = p_0(s)`$, $`q_a = a f(s)`$, $`c = d P_a/d E_a = s^2(1 + 2\alpha s)/(1 + 2\alpha s^3)`$, strictly concave $`p_\alpha(E)`$):*

1. *(Pointwise energy and supporting-plane bounds.) For every admissible jet ($`D > 0`$, including $`\lvert u\rvert > 1`$), every unit axis $`b`$, and every comparison speed $`a \in [0, 1)`$,*

```math
e - a b \cdot J \ge -P_a, \qquad \begin{cases} p \le P_a + c(e - E_a), & c \ge 1/3, \\ p + a\lvert J\rvert + c f t \le P_a + a q_a + (1 + c)(e - E_a), & c < 1/3. \end{cases}
```

   *For any normalized positive average ($`q = \lvert\overline{J}\rvert`$, $`\mathcal{E} = \bar e`$, $`p_m = \bar p`$), hidden energy satisfies $`\delta = \mathcal{E} - E_\alpha(q) \ge 0`$ (with equality on a connected spatial slice only for homogeneous rotor data).*

2. *(Slow-branch uniqueness against arbitrary effective $`\beta \ge 0`$.) For $`q > 0`$, $`\partial_\beta E_\beta(q) = (1 - s_\beta)^2/(1 + 2\beta)^2 > 0`$, with $`E_0(q) = \sqrt{1 + q^2} - 1 \le E_\beta(q) \le q^2/2`$ for $`q \le 1`$ and $`E_\beta(q) \le q - 1/2`$ for $`q > 1`$, so matching $`(\mathcal{E}, q)`$ with $`\delta > 0`$ requires $`\beta > \alpha`$. Eliminating $`\beta`$ gives $`p_\beta(\mathcal{E}) = (1 - s_\beta^2 + \mathcal{E} s_\beta)/(2 + s_\beta)`$, whose minimum on $`[0, s]`$ lies at the endpoints ($`P_a < 1/2`$ vs. $`1/2`$). Hence whenever $`c(\mathcal{E}) \ge 1/3`$ at the true $`\alpha`$, $`p_\beta(\mathcal{E}) > P_a \ge p_m`$ strictly for every $`\beta > \alpha`$: exact single-slice matching of $`(\mathcal{E}, q, p_m)`$ to **any** homogeneous rotor $`\beta \ge 0`$ forces exact homogeneity with $`\beta = \alpha`$. In the fast-rotor regime where $`c < s/(2 + s)`$ (strictly inside $`c < 1/3`$ for $`s < 1`$), $`\partial_\beta p_\beta(\mathcal{E})\big|_{\beta = \alpha} = \frac{(1 - s)^2}{d^2}\bigl[-1 + c(2 + s)/s\bigr] < 0`$ turns negative, allowing single-slice matching.*

3. *(Future-lightcone conservation and finite expansion ceiling.) In the Milne foliation of flat Minkowski space ($`t = \tau\cosh\chi, \lvert x\rvert = \tau\sinh\chi`$, inertial observers at fixed $`\chi, \Omega`$, $`' = \tau\partial_\tau = \partial_x`$, $`x = \log(\tau/\tau_i)`$), covariant conservation in a comoving volume $`\tau^3 V_0`$ yields $`(\overline{J})' = -3\overline{J} - \mathcal{B}_J`$, $`\mathcal{E}' = -3(\mathcal{E} + p_m) - \mathcal{B}_E`$. Whenever the boundary fluxes vanish ($`\mathcal{B}_J = \mathcal{B}_E = 0`$) on a smooth interval (realized locally by a homogeneous collar), selecting $`q_a = q`$ gives $`\delta' = -3[\delta + p_m - P_a]`$, hence*

```math
\delta' \ge -3(1 + c)\delta \ge -6\delta \quad (c \ge 1/3), \qquad \delta' \ge -3(2 + c)\delta + 3 c\overline{f t} \ge -7\delta \quad (c < 1/3).
```

   *In particular, $`\delta/q^2`$ is non-decreasing once $`c(q) \ge 1/3`$. Starting at $`\tau_i`$ inside $`c \ge 1/3`$, matching even $`(\mathcal{E}, q)`$ to **any** moving effective rotor $`\beta(\tau) \ge 0`$ forces $`\delta_i(\tau_i/\tau)^6 \le \delta(\tau) \le q^2/2 - \sqrt{1 + q^2} + 1 \le q^4/8`$, giving the unconditional finite expansion ceiling*

```math
\frac{\tau}{\tau_i} \le \left(\frac{q_i^4}{8\delta_i}\right)^{1/6}, \qquad \beta' = \frac{3\bigl[p_\beta(\mathcal{E}) - p_m\bigr]}{(1 - s_\beta)^2 / (1 + 2\beta)^2}.
```

   *(A fast start enters $`c \ge 1/3`$ with $`\delta_i \ge \delta_{\mathrm{start}}(\tau_{\mathrm{start}}/\tau_i)^7`$; nonzero boundary leakage can lift this ceiling, and the bound does NOT prove global smoothness up to the ceiling.)*

**Theorem 5.2 (Rapid-Branch Matching, Identical-Distribution Hidden-Length Divergence, and Phase-Sensitive Fixed-$`\beta`$ Double Matching with Opposite Intervening Pressure Errors).**
*In the comoving ball of the future lightcone (volume fraction $`y = (\sinh(2\chi) - 2\chi)/(\sinh 2 - 2) \in [0, 1]`$, symmetric bump $`w(y) = x\exp(1 - 1/(1 - x^2))`$ for $`\lvert x\rvert < 1, x = 4 y - 2`$, $`m_2 = \overline{w^2} > 0`$):*

1. *(Rapid single-slice matching and immediate slope departure.) For $`\alpha = 0`$ and $`0 < s \le 1/3`$ ($`a = \sqrt{1 - s^2}`$, $`\mathcal{E} = 1/s - 1`$, $`j = a/s`$; extending by continuity to small $`\alpha > 0`$), purely temporal initial data $`N \equiv e_3`$, $`e(y) = \mathcal{E} + A w(y)`$, $`J(y) = j_\alpha(e(y))(\cos(B w), \sin(B w), 0)`$ match all single-slice averages ($`\mathcal{E}, \overline{J}, \overline{T}, \overline{P}, \overline{j}`$) of the effective rotor $`\beta = \alpha + \eta`$ at small $`\eta > 0`$ via the implicit function theorem with $`X = m_2 A^2, Z = m_2 B^2`$,*

```math
X'(0) = \frac{(1 - s)^2(1 - 2 s - s^2)}{s^3} > 0, \qquad \frac{j}{2} Z'(0) = \frac{(1 - s)^2(1 + 2 s - s^2)}{2 a^3} > 0.
```

   *Yet at the first log-scale derivative ($`K_\alpha(e) = c(e)(e + p_\alpha(e))`$, $`p_m' = -3\overline{K_\alpha(e)}`$, $`p_{\mathrm{rotor}}' = -3 K_\beta(\mathcal{E})`$),*

```math
\overline{K_0(e)} - K_\eta(\mathcal{E}) = \eta\bigl[s^3(1 - 6 s^2) X'(0) - \partial_\beta K_\beta\big|_0\bigr] + O(\eta^2) > 0,
```

   *so the inhomogeneous pressure drops strictly faster than the matched rotor ($`p_m' < p_{\mathrm{rotor}}'`$, forcing $`\beta''(0) > 0`$).*

2. *(Identical 1-point distribution with $`O(m^2)`$ hidden spatial-gradient divergence.) Holding local speed $`v`$ constant ($`\sigma = \sqrt{1 - v^2}`$) with angular modulation $`B w_m(y)`$ ($`w_m = 0`$ on $`y < 1/2`$, $`w_m(y) = w(\{m(2 y - 1)\})`$ on $`y \ge 1/2`$, $`m \in \mathbb{Z}_{\ge 1}`$) gives identical joint 1-point distributions of $`(N, u, V, \Pi)`$ and identical first derivatives of all averages for every $`m \ge 1`$, yet for $`h = \tau - \tau_i`$ yields*

```math
p_\alpha(\mathcal{E}(\tau)) - p_m(\tau) = h^2 f(\sigma)\!\left(c - \frac{\sigma^2}{3}\right)\overline{\lvert\nabla_{\mathrm{phys}} u_i\rvert^2} + O(h^3),
```

   *where $`\tau_i^2\overline{\lvert\nabla_{\mathrm{phys}} u_i\rvert^2} = v^2 B^2\int_{1/2}^1 (2 m)^2 w'(\{m(2 y - 1)\})^2 y'(\chi(y))^2\,dy`$ grows strictly like $`m^2`$ (unbounded at fixed initial averages and fixed $`\delta`$, proving that $`\delta`$ alone does not close the averaged dynamics).*

3. *(Exact mixed-gradient contact, fixed-$`\beta`$ double matching, cubic intervening sign reversal, and rank-2 lift.) Releasing the initial map $`N`$ near purely temporal data adds to $`p_m'`$ the exact linear-in-$`V`$ mixed correlation*

```math
\overline{f(s_v)\bigl[U(v) V_\parallel \cdot \nabla_H v + W(v) V_\perp \cdot (D_H u)_\perp\bigr]}, \qquad U = 2(1/3 - c) - v\frac{dc}{dv}, \qquad W = 2(s_v^2/3 - c).
```

   *Using the $`n`$-fold repeated bump $`w_n = w(\{n y\})`$ ($`G_n = \overline{\lvert\nabla_H w_n\rvert^2} \asymp n^2`$) with initial map shift $`\varepsilon (z/G_n) w_n`$ along $`b'`$ ($`\varepsilon^2 = \eta = \beta - \alpha`$), velocity angle $`\varepsilon B_1 w_n`$, and energy $`e_0(s_v) = \mathcal{E} + \varepsilon A_1 w_n + \varepsilon^2 d_1`$, the fourth residual receives $`f(s) W(a) a B_1 z`$, yielding exact first-order pressure contact $`R(0) = R'(0) = 0`$ ($`\beta' = \beta'' = 0`$) at sufficiently large finite $`n`$ and small $`\varepsilon > 0`$, with leading second derivative governed by*

```math
\lim_{\varepsilon \to 0}\frac{R''(0)}{\varepsilon^2} = f(s) G_n\,\frac{s^3(1 - s)^2}{m_2 a^2}\,b(s) + O(1), \qquad b(s) = \left(\frac{8}{3} - 4 s^2\right)(1 - 2 s - s^2) - \frac{4}{3}(1 + 2 s - s^2).
```

   *Since $`b(1/10) > 0 > b(1/5)`$ with a simple root on $`[1/10, 1/5]`$, freeing $`s`$ around this root and solving the two finite-interval matching equations ($`R_b(x) = p_m(x) - p_\beta(E_\beta(q(x)))`$, $`D_b' = -3(D_b + R_b)`$)*

```math
R_b(h) = 0, \qquad \int_0^h e^{3 x} R_b(x)\,dx = 0
```

   *via the implicit function theorem (using symmetric hyperbolicity in $`(u, V)`$) yields, for every sufficiently small fixed $`h > 0`$ (at $`\alpha = 0`$ and sufficiently small $`\alpha > 0`$, on any fixed finite $`\tau_i`$, and surviving small non-radial cubic-symmetric $`\sum_i \hat x_i^4`$ perturbations of spatial rank 2), smooth Cauchy data matching **one and the same** homogeneous rotor history at **one fixed** $`\beta = \alpha + \varepsilon^2`$ at both $`x = 0`$ and $`x = h`$. Adding a compactly supported collar latitude perturbation $`Y = (\gamma/M) g(\chi)\cos(M\chi)`$, $`Y_x = \sigma\gamma g(\chi)\cos(M\chi)`$ ($`\gamma = M^{-5/4}`$, $`\sigma = \pm 1`$, large finite $`M`$) shifts*

```math
\bigl[R_b'''(0)\bigr] = -8\sigma f(s_v)(s_v^2/3 - c_v) s_v^2 M^3\gamma^2\,\overline{g^2\sin^2(M\chi)} + O(M^2\gamma^2 + M^3\gamma^3 + \gamma),
```

   *selecting either sign of $`D_3 = R_b'''(0) \neq 0`$ and enforcing the exact cubic intervening pressure error*

```math
R_b(h t) = \frac{D_3 h^3}{6}\,t\!\left(t - \frac{1}{2}\right)(t - 1) + o(h^3) \qquad (0 \le t \le 1),
```

   *which takes strictly opposite signs at $`t = 1/4`$ and $`t = 3/4`$ (phase-sensitive local existence theorem; no explicit numerical interval for $`h`$ at $`\alpha = 0.003095`$ is certified, and fast-phase averaging is not claimed).*

### Tier II — Primary-JSON Verified Certificates (Package 257)

**Table 14.** Pointwise Supporting-Plane Jet Verification Summary (`packet_257/raw/jets.json`, all 108 jets — 36 per $`\alpha \in \{0, 0.003095, 1\}`$, $`(\lambda, \mu) \in \{(1,1), (2,1), (4,2), (5,5)\}`$, $`h \in \{0, 0.6, 0.98\}`$, $`\theta \in \{0, 0.7, \pi/2\}`$: every jet verified independently against both supporting planes and the energy bound across all four comparison values $`s \in \{1, 0.7, 0.2, 0.05\}`$ in `verify_paper_lxix.py`).

| $`\alpha`$ | Jets | $`\min D`$ | $`\max D`$ | $`\max e`$ | $`\max q`$ | $`\min p`$ | $`\max p`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `36` | `0.0396` | `25` | `24.125945381` | `11.011931087` | `-1.3333333333` | `6.9705946478` |
| `0.003095` | `36` | `0.0396` | `25` | `24.125201335` | `11.011591513` | `-1.3169282144` | `6.9703797737` |
| `1` | `36` | `0.0396` | `25` | `24.045315127` | `10.975132422` | `-0.3277497187` | `6.9473093271` |

**Table 15.** Rapid-Branch Single-Slice Rotor Matching vs. First Pressure Derivative (`packet_257/raw/match.json`, $`s = 1/5`$, $`\alpha \in \{0, 0.003095\}`$, $`\beta - \alpha \in \{10^{-4}, 10^{-5}, 10^{-6}\}`$, Gauss nodes $`n \in \{96, 192\}`$: exact slice matching error $`\le 8.882 \times 10^{-16}`$, strictly positive $`\min D > 0.0378`$, and strict slope departure $`p_m' < p_{\mathrm{rotor}}'`$ on all 12 rows).

| $`\alpha`$ | $`\beta - \alpha`$ | Nodes $`n`$ | $`A`$ | $`B`$ | $`\min D`$ | $`q`$ | $`p`$ | Match Error | $`p_m'`$ | Rotor $`p_{\mathrm{rotor}}'`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0.0001` | `96` | `0.39805031873` | `0.025855986235` | `0.037808161032` | `4.8989141768` | `0.79996416428` | `0` | `-0.57608168176` | `-0.57585564295` |
| `0` | `0.0001` | `192` | `0.39805031873` | `0.025855986235` | `0.037808161032` | `4.8989141768` | `0.79996416428` | `0` | `-0.57608168176` | `-0.57585564295` |
| `0` | `1e-05` | `96` | `0.12591595604` | `0.0081763762116` | `0.039286480398` | `4.8989729537` | `0.79999641604` | `0` | `-0.57600817119` | `-0.57598556187` |
| `0` | `1e-05` | `192` | `0.12591595604` | `0.0081763762115` | `0.039286480398` | `4.8989729537` | `0.79999641604` | `0` | `-0.57600817119` | `-0.57598556187` |
| `0` | `1e-06` | `96` | `0.039819431086` | `0.0025855970251` | `0.039772270557` | `4.8989788324` | `0.7999996416` | `0` | `-0.57600081715` | `-0.57599855616` |
| `0` | `1e-06` | `192` | `0.039819431079` | `0.0025855970245` | `0.039772270557` | `4.8989788324` | `0.7999996416` | `0` | `-0.57600081715` | `-0.57599855616` |
| `0.003095` | `0.0001` | `96` | `0.39386839116` | `0.025774498166` | `0.037817466328` | `4.8748044754` | `0.79799602259` | `0` | `-0.57392744593` | `-0.57370346141` |
| `0.003095` | `0.0001` | `192` | `0.39386839116` | `0.025774498166` | `0.037817466328` | `4.8748044754` | `0.79799602259` | `0` | `-0.57392744593` | `-0.57370346141` |
| `0.003095` | `1e-05` | `96` | `0.12459275695` | `0.0081506096853` | `0.039289600667` | `4.8748625314` | `0.79802784903` | `0` | `-0.57385446891` | `-0.57383206513` |
| `0.003095` | `1e-05` | `192` | `0.12459275695` | `0.0081506096855` | `0.039289600667` | `4.8748625314` | `0.79802784903` | `0` | `-0.57385446891` | `-0.57383206513` |
| `0.003095` | `1e-06` | `96` | `0.039400974826` | `0.0025774490091` | `0.039773275783` | `4.874868338` | `0.79803103205` | `8.881784197e-16` | `-0.57384716829` | `-0.57384492786` |
| `0.003095` | `1e-06` | `192` | `0.039400974825` | `0.0025774490063` | `0.039773275783` | `4.874868338` | `0.79803103205` | `0` | `-0.57384716829` | `-0.57384492786` |

**Table 16.** Identical 1-Point Distribution at Distinct Spatial Lengths (`packet_257/raw/length.json`, $`v = 1/2`$, $`\alpha = 0.003095`$, angular amplitude `0.1`, outer-half repetitions $`m \in \{1, 4\}`$, $`n \in \{96, 192\}`$: identical $`\mathcal{E}, q, p, \beta, \delta`$ and conditional ceiling `2.964925602`, while the $`\tau_i^2`$-scaled quadratic pressure-departure coefficient of $`(h/\tau_i)^2`$ jumps by $`> 16.17\times`$ from `0.11978667082` to `1.9377555465`).

| Nodes $`n`$ | $`m`$ | $`\mathcal{E}`$ | $`q`$ | $`p`$ | $`\beta`$ | $`\delta`$ | Scale Ceiling | $`\tau_i^2\overline{\lvert\nabla u_i\rvert^2}`$ | $`\tau_i^2`$ Quad. Coeff. |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `96` | `1` | `0.15451782305` | `0.57683367185` | `0.13391938522` | `0.0042463910726` | `2.037181046e-05` | `2.964925602` | `0.20723281945` | `0.11978667082` |
| `96` | `4` | `0.15451782305` | `0.57683367185` | `0.13391938522` | `0.0042463910726` | `2.037181046e-05` | `2.964925602` | `3.3523474904` | `1.9377555465` |
| `192` | `1` | `0.15451782305` | `0.57683367185` | `0.13391938522` | `0.0042463910726` | `2.037181046e-05` | `2.964925602` | `0.20723281945` | `0.11978667082` |
| `192` | `4` | `0.15451782305` | `0.57683367185` | `0.13391938522` | `0.0042463910726` | `2.037181046e-05` | `2.964925602` | `3.3523474904` | `1.9377555465` |

**Table 17.** Mixed Transverse-Gradient Pressure-Slope Derivative (`packet_257/raw/mixed.json`, unit template gradient at $`w = 0`$, $`s = 1/5`$, amplitude $`B`$ from $`n = 192`$ in Table 15, central-difference steps `0.0001` and `0.00005`: strictly negative across all 6 rows and matching analytical $`2 j B(s^2/3 - c)`$ within $`< 10^{-7}`$).

| $`\alpha`$ | $`\beta - \alpha`$ | Step $`0.0001`$ | Step $`0.00005`$ |
|---:|---:|---:|---:|
| `0` | `0.0001` | `-0.0067556237269` | `-0.0067556237776` |
| `0` | `1e-05` | `-0.0021363146094` | `-0.0021363146254` |
| `0` | `1e-06` | `-0.00067556195489` | `-0.00067556195996` |
| `0.003095` | `0.0001` | `-0.0067131351078` | `-0.0067131351583` |
| `0.003095` | `1e-05` | `-0.0021228791217` | `-0.0021228791377` |
| `0.003095` | `1e-06` | `-0.00067131329973` | `-0.00067131330478` |

---

## 6. Tier III — Explicit Exclusions, Negative Controls, and `OPEN` Ledger

Every negative control, rejected inference, and strict scope boundary across Packages **254–257** is preserved explicitly:
- **Package 254 exclusions (`packet_254/REJECTED.md`, `packet_254/SMALL.md`, `packet_254/RAYS.md`):** Annulling the sum-of-squares scalar does NOT close orthogonal mixed channels (`A_1 A_2`), whose powers add without cancellation; a symmetry-allowed channel does NOT guarantee excitation (a non-zero cubic vertex is compatible with exact kinematic vanishing for a full-flight equal-mass pair, while conversely free-pair vanishing does NOT govern a single-clock bound core); small real-axis PDE residuals or exact constancy of $`U_\sigma`$ on an approximate profile do NOT certify exponentially small traces without shifted-strip control; absence of a separate wake in the co-moving frame of Theorem 2.2 does NOT provide resting confinement in a fixed window; and coarse GL16 contour quadrature failed the $`10^{-8}`$ threshold (preserved honestly alongside passing GL32/GL64 in Table 4).
- **Package 255 exclusions (`packet_255/REJECTED.md`, `packet_255/FILL.md`):** Summing sub-patch area fluxes never yields a non-zero closed-sphere integral $`\int_\Sigma B`$; target reflection reverses $`s`$ and $`n`$ jointly, keeping $`H = -s n`$ invariant; $`n = 0`$ reproduces the exact same opposite resolved degrees at $`H = 0`$; resolved degree $`d_\ell`$ does NOT agree with $`\ell \to 0`$ and is erased along a strictly descending energy path at $`\alpha > 0`$ without changing $`H, Q, P`$; $`K = 2, 3`$ fail the sufficient dilatation criterion $`D_K > 0`$ at $`\alpha = 0.003095`$ and $`K = 6, n = 32`$ failed $`10^{-8}`$ area precision (preserved honestly in Table 6); energy descent along a data family does NOT prescribe dynamical evolution; a negative Routhian excess bound on large covers does NOT prove reversed orientation is energetically favored; and defect-free Cauchy data already reproduce $`1/R`$ mixed-area flux cost without static inter-body forces.
- **Package 256 exclusions (`packet_256/REJECTED.md`, `packet_256/FAST.md`, `packet_256/JUNCTION.md`):** Matching ensemble-averaged orientation fractions does NOT produce a stationary single-field equilibrium (tilting `amp = 0.4` in Table 10 restores rank 3 only by violating local balance); permitted averaged balances do NOT guarantee lift to $`S^2`$ (diagonal junction in Table 11 matches flux yet leaves non-zero traction jump); zero relative rotor pressure, zero absolute pressure, and fixed-volume scalar pressure are inequivalent; log-scale convexity at frozen pattern does NOT prove relaxed stability; superunit arrow speed $`U > 1`$ can keep $`D > 0`$, and the resulting infinite-index constrained energy descent does NOT imply loss of hyperbolicity or exponential growth (and the 6-budget regularity condition is violated on a single straight helical column).
- **Package 257 exclusions (`packet_257/BOUNDS.md`, `packet_257/MATCH.md`, `packet_257/SCALE.md`, `packet_257/TWICE.md`, `packet_257/BETWEEN.md`):** Fixing a single speed from $`q`$ misses hidden energy $`\delta`$; replacing $`\lvert\overline{J}\rvert`$ by $`\overline{\lvert J\rvert}`$ fails on `match.json` (`mean_norm > q`); slow-branch uniqueness ($`c \ge 1/3`$) fails on the rapid branch ($`c < 1/3`$), where single-slice matching holds exactly; single-crossing obstructions for phase-averaged adiabatic actions do NOT transfer to general unaveraged initial data (refuted by Theorem 5.2(3)); zero relative pressure at both endpoints of an interval does NOT forbid opposite-sign intervening errors; the finite expansion ceiling requires zero net boundary fluxes and is NOT a dynamical breakup time; and no explicit numerical interval for $`h`$ at $`\alpha = 0.003095`$ is certified for fixed-$`\beta`$ double matching.

**Table 18.** Complete `OPEN` Problem Ledger (Packages 254–257; all `15` items remain explicitly `open`, with every cited archive path verified inside `PAPER_LXIX_PRIMARY_INPUTS.zip`).

| ID | Pkg | Open Mathematical / PDE Problem | Status | Archive Provenance |
|---|---:|---|---|---|
| **O-254.1** | 254 | Decisive stationary-branch test: continue all harmonics jointly at fixed frequency $`\Omega`$, evaluate shifted-strip contour bounds at distance $`O(1)`$ from the nearest complex singularity with frequency-shift control, and cross-check the $`4\Omega`$ rotational channel via both trace projection and tilted-ray current | `open` | `packet_254/OPEN.md`, `packet_254/TRACE.md`, `packet_254/RAYS.md` |
| **O-254.2** | 254 | Remaining outgoing channels beyond the second-variation equal-mass theorem: upper-minus-lower difference pairs, parity/projection checks in degenerate multiplets, oblique waves on finite transverse covers, and nonlinear asymptotic completeness | `open` | `packet_254/OPEN.md`, `packet_254/MASS.md`, `packet_254/SIGN.md` |
| **O-254.3** | 254 | Full Cauchy separation of co-moving core spectrum from distant radiation with controlled initial/late remainders, lifetime bounds, collective finite-amplitude cancellation at $`E > \lvert P_z\rvert`$, neutral reachability, and cross-section stability | `open` | `packet_254/OPEN.md`, `packet_254/NULL.md`, `packet_254/TRACE.md` |
| **O-255.1** | 255 | Discriminating dynamical test on a rotating column comparing empty center vs. compact relative $`H = 1`$ insertion at identical initial mixed-area flux across nested spheres, tracking post-wave $`B_{ti}`$, mean latitude gradient, surface return, and relative $`H`$ | `open` | `packet_255/OPEN.md`, `packet_255/HISTORY.md` |
| **O-255.2** | 255 | Local excess cost over a rotating periodic minimizer with controlled soft rotations and translations (eliminating the cover-area gap $`S(W_0 - W_{\mathrm{lb}})`$ and tying concrete defects to reversed area $`U`$) | `open` | `packet_255/OPEN.md`, `packet_255/FILL.md` |
| **O-255.3** | 255 | Actual energy of a dynamically held opposite-end pair, attainability of the $`16\pi l`$ holding threshold, stability against non-axial rearrangements, dynamical fate from cheap slices, and absolute barrier at $`\alpha = 0`$ | `open` | `packet_255/OPEN.md`, `packet_255/STRESS.md`, `packet_255/PAIR.md` |
| **O-255.4** | 255 | Derivation of any unavoidable long-range force, 3D medium polarizations under free junction matching, identification of localized sign carriers, and static interior $`H`$ determination without initial anchoring | `open` | `packet_255/OPEN.md`, `packet_255/BOUND.md`, `packet_255/HISTORY.md` |
| **O-256.1** | 256 | Decisive full-3D periodic search for a non-helical equilibrium ($`\lvert\Omega\rvert < 1`$, variable transverse ellipses) measuring tensor balance, local stress/current divergence, fibre shear $`S`$, singular-cut boundary terms, and period-doubled relaxed stability | `open` | `packet_256/OPEN.md`, `packet_256/BALANCE.md`, `packet_256/AXIS.md`, `packet_256/TURN.md` |
| **O-256.2** | 256 | Simultaneous rising transverse stiffness and non-zero curl twist $`\lambda \neq 0`$ transferring oriented area between domains, single-branch average law derivation on curved regions, and upgrading the geometric $`\int\lvert S\rvert^2`$ bound to an energetic barrier | `open` | `packet_256/OPEN.md`, `packet_256/JUNCTION.md`, `packet_256/TURN.md` |
| **O-256.3** | 256 | Non-co-rotating time-dependent budget closing the mixed-component identity with verified field/momentum return, dynamical consequences of superunit negative curvature under inter-domain exchange, and singular constraint level of a single helix | `open` | `packet_256/OPEN.md`, `packet_256/BALANCE.md`, `packet_256/FAST.md` |
| **O-256.4** | 256 | Smoothness and existence of a finite-volume relative minimizer above the concentration threshold $`\sqrt{D} > 3 s + 1/\alpha`$ at $`\alpha > 0`$, relaxed compressibility, mixed scale-shape Hessian, and long waves in a true 3D periodic medium | `open` | `packet_256/OPEN.md`, `packet_256/AFFINE.md`, `packet_256/BALANCE.md` |
| **O-257.1** | 257 | Discriminating comparison of instantaneous mixed-gradient sign vs. multi-cycle fast-phase averages at small relative scale change (tracking pressure error, boundary flux, mixed correlation, wave actions, and provable smoothness window) | `open` | `packet_257/OPEN.md`, `packet_257/BETWEEN.md`, `packet_257/CONTACT.md` |
| **O-257.2** | 257 | Explicit certified numerical intervals for $`(h, \varepsilon, \alpha, n)`$ in fixed-$`\beta`$ double matching, possibility of open-interval matching up to the expansion ceiling, and stability of tangency without constraint re-tuning | `open` | `packet_257/OPEN.md`, `packet_257/TWICE.md`, `packet_257/SCALE.md` |
| **O-257.3** | 257 | General finite-domain sign and integral control of boundary fluxes $`\mathcal{B}_J, \mathcal{B}_E`$, extension to laboratory-time averaging or arbitrary anisotropic volume deformation, and optical/internal-mode softening diagnostics | `open` | `packet_257/OPEN.md`, `packet_257/SCALE.md` |
| **O-257.4** | 257 | Non-zero global topological index, long-lived spatial order, dynamical self-generation of mixed-gradient correlations beyond small-image hemisphere data, and classification of hidden states beyond the quadratic gradient moment | `open` | `packet_257/OPEN.md`, `packet_257/MATCH.md`, `packet_257/TWICE.md` |

---

## 7. Archival Provenance, Verification, and Series Links

> [Line omitted in this extract.]
> [Line omitted in this extract.]
> [Line omitted in this extract.]
- **Deterministic Verification:** Run `shasum -a 256 -c SHA256SUMS_PAPER_LXIX.txt` and `PYTHONDONTWRITEBYTECODE=1 python3 -B -O verify_paper_lxix.py --self-test-tamper` (pure Python stdlib, zero `ast.Assert`, runtime `< 20 s`).
