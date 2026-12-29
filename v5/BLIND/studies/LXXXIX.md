# Study LXXXIX

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Backgrounds, Symbol Conventions, and Verification Architecture

All continuum theorems and numerical controls in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (flat metric $`\eta = \mathrm{diag}(-1, 1, 1, 1)`$, $`c = 1`$) at its pure root branch $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N, \qquad D = -\det(g) = \det(I + Y^{\mathsf{T}} Y)\bigl[1 - V^{\mathsf{T}}(I + Y Y^{\mathsf{T}})^{-1} V\bigr] > 0,
```

where $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ is a smooth unit-vector field ($`\lvert N\rvert = 1`$), $`V = N_t`$, $`Y = (N_1, \dots, N_d)`$ is the spatial-gradient column matrix (written $`Y = N_x`$ in $`d = 1`$), $`\Pi = \partial \mathcal{L}_0 / \partial V`$, $`h = (1 + \lvert Y\rvert^2)/\sqrt{D}`$ in $`d = 1`$ (or in general $`h = \det(I + Y^{\mathsf{T}} Y)/\sqrt{D}`$, obeying the exact Legendre identity $`h^2 = \det(I + Y^{\mathsf{T}} Y) + \lvert\Pi\rvert^2 + \lvert\mathbf{p}\rvert^2`$ with momentum density $`\mathbf{p} = -Y^{\mathsf{T}}\Pi`$ and spatial flux $`S_i = -\Pi \cdot N_i`$), and for any fixed target axis $`e \in S^2`$ the Noether current is $`\mathbf{q} = N \times \Pi`$, $`\mathbf{j}_i = N \times (\partial\mathcal{L}_0/\partial N_i)`$, with axial components $`q = (N \times \Pi)_3`$, $`j_i = (N \times (\partial\mathcal{L}_0/\partial N_i))_3`$ obeying $`\partial_t q + \partial_i j_i = 0`$.

Two exact backgrounds are studied across Sections 2–5:
- **Uniform equatorial rotating background (Sections 2 and 3; Packages 334–335):** $`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`h_0 = 1/s`$, $`q_b = a/s`$, $`N_\infty(t) = (\cos at, \sin at, 0)`$, $`\Pi_\infty(t) = q_b(-\sin at, \cos at, 0)`$, with nonnegative excess work density $`w = h - s - aq \ge 0`$ and work flux $`F = p - aj`$ ($`F_i = p_i - a j_i`$), both vanishing identically on the uniform rotor.
- **Quiet square-torus background with degree-two elliptic section (Sections 4 and 5; Packages 336–337):** flat square torus $`T^2 = \mathbb{R}^2/(\mathbb{Z} + i\mathbb{Z})`$ in transverse coordinates $`\zeta = x + iy`$ times the longitudinal line $`\mathbb{R}_z`$, static degree-two section $`m_{p_0}`$ outside the waves ($`\alpha = 0`$), energy density $`e`$ measured relative to the quiet constant map, and exact transverse harmonic map $`m_p(\zeta) = N(e^p w_0(\zeta))`$ where $`w_0(\zeta) = \wp(\zeta)/\wp(1/2)`$ and $`p = b + i\phi \in \mathbb{C}`$.

To prevent symbol collisions across Sections 1–6, section-local notations are explicitly disambiguated:
- **Global:** $`D_{\det} = -\det(\eta + dN^{\mathsf{T}} dN) > 0`$ (written $`D`$ in Sections 1–4 and $`D_{\det}`$ in Section 5 whenever $`D_X`$ denotes the complex second-variation path integral), $`V = N_t`$, $`\Pi = \mathcal{L}_V`$, axial Noether current $`(q, j)`$, rotor parameters $`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`h_0 = 1/s`$, $`q_b = a/s`$, and excess work $`(w, F)`$.
- **Section 2 (Package 334):** 1D spatial derivative $`Y = N_x`$ (or column matrix $`Y = (N_1, \dots, N_d)`$ in $`d \in \{2, 3\}`$), pointwise maximum axial charge $`q_* = \frac{1}{2}(D_+ + D_-)`$ and flux $`j_*`$, Riemann invariants $`A = (1 + p)/h`$, $`B = (1 - p)/h`$, $`C_i = \sqrt{1 - i^2}`$, conformal coordinates $`(T, X)`$, split work currents $`(w_0, F_0)`$ and $`(w_1, F_1)`$, breather parameters $`0 < k < 1`$, $`\omega = \sqrt{1 - k^2}`$, Theorem 2.1 breather variables $`b = \tanh(kX)`$, $`g = (k/\omega)\sin(\omega T)`$, $`f = 4\arctan e^{kX}`$, $`I = (n \times n_T)_3`$, $`M_1`$, $`W_1 = 4a/k`$, incident free-wave primitives $`(R, U)`$ with $`R(+\infty) = J`$, $`U(+\infty) = U_f`$, window half-width $`L`$, and Theorem 2.2 multi-dimensional identity matrix $`I_d`$ (written $`I`$ where unambiguous), cofactor matrices $`C = \mathrm{cof}(I + Y^{\mathsf{T}} Y) - I`$ and $`C_2 = (\mathrm{tr}\,G_2)I - G_2`$, and radial profile functions $`f_{\mathrm{rad}}(r)`$, $`b_{\mathrm{rad}}(r)`$ (written $`f(r), b(r)`$ locally inside Theorem 2.2(1)).
- **Section 3 (Package 335):** hyperbolic-rapidity inputs $`A = \tanh b(u)`$, $`B = \tanh c(v)`$ ($`b, c > 0`$, background $`b_0 = \mathrm{artanh}\,s`$), internal breather period $`\mathcal{P} = 2\pi/\omega`$, finite-strip intrinsic action $`\mathcal{S}_R`$ and full-line limit $`\mathcal{S}_\infty`$, characteristic integrals $`L_i = \int_0^{\mathcal{P}}\cosh b_i`$, $`S_i = \int_0^{\mathcal{P}}\sinh b_i`$ ($`i \in \{A, B\}`$), first-return duration $`\tau = (L_A + L_B)/2`$, signed single-cycle throughput $`J = (L_B - L_A)/2`$, and asymptotic phase-match integer $`\ell \in \mathbb{Z}`$.
- **Section 4 (Package 336):** complex transverse coordinate $`\zeta = x + iy`$, normalized Weierstrass elliptic function $`w_0(\zeta) = \wp(\zeta)/\wp(1/2)`$ ($`e_1 = \wp(1/2)`$), complex parameter $`p = b + i\phi`$, slow characteristic variables $`u = h(t - z)`$, $`v = h(t + z)`$, Jacobian density $`j = N\cdot(N_x \times N_y)`$ (distinct from axial current $`\mathbf{j}_z`$), torus susceptibility $`I(b) = \int_{T^2}(1 - m_{p,3}^2)`$, mean height $`M_3(b) = \int_{T^2} m_{p,3}`$, logarithmic derivative $`f(b) = I'(b)/(2I(b))`$, regular colour $`w_c = e^{r + i\psi}`$, critical points $`p_m = r + i(\psi + m\pi)`$, summed winding number $`\nu(r, \psi)`$, probe rotation angle $`\gamma`$, readout functional $`\mathcal{R}`$, rectangular loop parameters $`(B, L)`$, and independent sign switches $`(\sigma, \tau, \lambda) \in \{-1, +1\}^3`$.
- **Section 5 (Package 337):** right-moving closed loop $`X(u)`$, left-moving small closed loop $`\varepsilon Y(v)`$ with oriented area $`S_Y`$, parallel-transport factor $`P_X(u)`$, complex second-variation integral $`D_X = \int_X f'(b)\overline{P_X}\,dX`$, curvature slope $`c = f'(0) < 0`$, rectangle generator $`R(B, l)`$, loop blocks $`A, C`$ with $`L = -\pi/(2 f(B))`$, reorderings $`X_+, X_-, X_0`$, asymptotic coefficient $`C_* = -8 L c > 0`$, constant plateau remnant of the limiting characteristic problem $`p_* = b_* + i\phi_*`$, late slice $`t_0 = T_0/h`$, susceptibility ratio $`\mathcal{I}`$, and signed conformal readout $`\mathcal{B}`$.

Three epistemic tiers are strictly separated throughout this monograph:
> [Line omitted in this extract.]
> [Line omitted in this extract.]
- **Tier III (Exclusions, Negative Controls, Sealed Mid-Run Corrections, and `OPEN` Ledger, Section 6 & Table 13):** Every rejected claim from `packet_334..337/REJECTED.md`, both sealed mid-run corrections (`packet_334/CORRECTION.md` and `packet_337/CORRECTION.md`), the coarse-grid quadrature artifact (`packet_335/REJECTED.md`), and all `12` open items verbatim from `packet_334..337/OPEN.md` are recorded transparently in Section 6 and Table 13.

---

<a id="p334"></a>
## 2. Exact 1D Dual Work-Current Splitting, Complete Label Turnover with Local Return, and Short-Time Multi-Dimensional Visibility Obstructions (Package 334)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Exact 1D Dual Work-Current Splitting, Conformal Wave-Map Reduction, and Complete Label Turnover with Local Return and Internal Retention):**
*Work in $`1 + 1`$ active dimensions (two transverse coordinates homogeneous; all integrals per unit transverse area) of unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ over the uniform equatorial rotor $`N_\infty(t) = (\cos at, \sin at, 0)`$ ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`h_0 = 1/s`$, $`q_b = a/s`$), with $`Y = N_x`$, $`V = N_t`$, $`D = (1 + Y^2)(1 - V^2) + (Y \cdot V)^2 > 0`$, $`h = (1 + Y^2)/\sqrt{D}`$, $`\Pi = \mathcal{L}_V`$, $`p = -\Pi \cdot Y`$, $`q = (N \times \Pi)_3`$, $`j = (N \times \mathcal{L}_Y)_3`$, excess work $`w = h - s - aq`$, and work flux $`F = p - aj`$.*

1. *(Pointwise maximum axial charge, exact 1D second conservation law, and conformal wave-map reduction.) For any state with fixed $`(h, p)`$, the exact Legendre identity $`h^2 = 1 + \lvert\Pi\rvert^2 + \lvert Y\rvert^2 + p^2`$ yields $`\lvert\Pi \pm Y\rvert = D_\pm = \sqrt{h^2 - (1 \pm p)^2}`$. Projecting onto $`K = e_3 \times N`$ bounds the axial charge pointwise by*

```math
q \le q_* = \frac{1}{2}\bigl(D_+ + D_-\bigr), \qquad D_\pm = \sqrt{h^2 - (1 \pm p)^2},
```

   *with equality attained pointwise when $`N`$ lies on the equator and $`\Pi \pm Y`$ align with $`K`$. Define*

```math
A = \frac{1 + p}{h}, \qquad B = \frac{1 - p}{h}, \qquad C_i = \sqrt{1 - i^2}, \qquad j_* = \frac{A C_B - B C_A}{A + B},
```

   *and suppose $`0 < A, B < 1`$ uniformly bounded away from the endpoints. From energy-momentum conservation $`h_t + p_x = 0`$ and $`p_t + [(p^2 - 1)/h]_x = 0`$, introducing $`d\sigma = h\,dx - p\,dt`$ gives $`x_\sigma = 1/h`$, $`x_t = p/h`$, and $`x_{tt} = x_{\sigma\sigma}`$; hence along $`\xi = t + \sigma`$, $`\zeta = t - \sigma`$, the Riemann invariants satisfy $`A = A(\xi)`$, $`B = B(\zeta)`$, and*

```math
dx = \frac{A\,d\xi - B\,d\zeta}{2}, \qquad q_*\,dx - j_*\,dt = \frac{C_A\,d\xi - C_B\,d\zeta}{2} = dX, \qquad dT = \frac{C_A\,d\xi + C_B\,d\zeta}{2}.
```

   *Therefore $`(q_*, j_*)`$ obeys an exact 1D conservation law independently of $`N`$, splitting total excess work into **two separately conserved nonnegative observable currents**:*

```math
w_0 = h - s - a q_*, \qquad F_0 = p - a j_*, \qquad w_1 = a(q_* - q), \qquad F_1 = a(j_* - j),
```

   *where $`w_i = (l_A + l_B)/(A + B) \ge 0`$ and $`F_i = (-B l_A + A l_B)/(A + B)`$ with nonnegative weights $`(l_A, l_B) = (1 - sA - aC_A, 1 - sB - aC_B)`$ for $`i = 0`$ and $`(aC_A(1 - K\cdot u_+), aC_B(1 - K\cdot u_-))`$ for $`i = 1`$ ($`u_\pm = (\Pi \pm Y)/D_\pm`$), so both currents propagate at causal velocities inside $`[-B, A]`$. Moreover, changing variables to $`(T, X)`$ reduces the full nonlinear Euler–Lagrange equation identically to the exact unit-speed $`S^2`$ wave map*

```math
N = n(T, X), \qquad n_{TT} - n_{XX} \parallel n, \qquad \lvert n_T \pm n_X\rvert = 1,
```

   *with $`w_1\,dx - F_1\,dt = a[(1 - I)\,dX - K_1\,dT]`$, $`I = (n \times n_T)_3`$, $`K_1 = (n \times n_X)_3`$, and $`\lvert K_1\rvert \le 1 - I`$ (while $`N_0 = (\cos T, \sin T, 0)`$ realizes the exact equatorial solution with identical $`(h, p)`$ and $`w_1 \equiv 0`$). Any such smooth $`A(\xi), B(\zeta)`$ and smooth wave map $`n(T, X)`$ satisfying both unit-speed constraints generates a smooth solution of unmodified $`\mathcal{L}_0`$ with $`\sqrt{D} = (1 + Y^2)/h > 0`$.*

2. *(Exact breather primitive, compact free finite-work wave, complete total-work label turnover with exact local return, and internal retention bound.) Take the exact internal breather $`0 < k < 1`$, $`\omega = \sqrt{1 - k^2}`$, $`b = \tanh(kX)`$, $`g = (k/\omega)\sin(\omega T)`$, $`\theta = 2\arctan(g\,\mathrm{sech}(kX))`$ in positive orthonormal frame $`(n, e, H)`$ ($`n_T = \cos\theta\,e`$, $`n_X = \sin\theta\,H`$, $`e_T = -\cos\theta\,n + \theta_X H`$, $`e_X = \theta_T H`$; at $`T = 0`$, $`n = e_1`$, $`e = (0, \cos f, \sin f)`$, $`f = 4\arctan e^{kX}`$), which returns identically up to a global $`2\pi/\omega`$ target rotation as $`T \mapsto T + 2\pi/\omega`$. Using $`H_3 = b^2\cos\theta - (1 - b^2)`$ and $`e_3 = -b\theta_T/k`$, the internal work current admits the exact closed primitive (valid also inside any passing free wave)*

```math
M_1(T, X) = \frac{2a}{k}\left(1 + \frac{b}{1 + g^2(1 - b^2)}\right), \qquad dM_1 = w_1\,dx - F_1\,dt, \qquad W_1 = \frac{4a}{k}.
```

   *Couple this breather to a smooth compactly supported right-moving free wave $`A = s`$, $`B = \cos(\beta + \delta(\zeta))`$ ($`\cos\beta = s`$, $`\sin\beta = a`$, $`0 < \beta + \delta < \pi/2`$) with primitives $`R' = (1 - \cos\delta)/2`$, $`U' = \sin\delta/2`$ from $`-\infty`$ ($`R(+\infty) = J`$, $`U(+\infty) = U_f`$). Direct integration gives*

```math
x = s(t - \zeta) + sR + aU, \qquad T = at - aR + sU, \qquad X = \frac{ax - U}{s}, \qquad \left.x_\zeta\right|_t = -\frac{s + B}{2},
```

   *with $`w_0 = (1 - \cos\delta)/(s + B)`$, $`F_0 = s w_0`$, $`M_0 = J - R(\zeta)`$, and exact global wave budgets and shifts*

```math
Q_{3,0} = \frac{U_f}{s}, \qquad E = J + \frac{a U_f}{s}, \qquad P = sE, \qquad \Delta x_{\mathrm{center}} = \frac{U_f}{a}, \qquad \Delta T = -aJ + s U_f,
```

   *while the breather contributes $`Q_{3,1} = -4/k`$ and zero transverse charges (showing that identical $`(h, p)`$ everywhere and identical asymptotic free-wave inputs do not distinguish the breather from an equatorial control $`w_1 \equiv 0`$, nor from a spatially shifted breather $`X \mapsto X - X_0`$ which shares all three global integrals $`E, P, Q`$). Now choose any nonzero smooth odd-symmetric compact profile $`\delta`$ so $`U_f = 0`$, set $`\omega = 1/2`$, $`k = \sqrt{3}/2`$, and scale the support length so $`J = 4\pi/a`$. Then*

```math
J > W_1, \qquad \Delta T = -4\pi.
```

   *Placing the wave support strictly left of a fixed finite window $`[-L, L]`$ at $`t = 0`$, after passage at $`t_f = 4\pi m/a`$ ($`m \in \mathbb{Z}_{>0}`$ sufficiently large so the wave lies strictly right of $`[-L, L]`$), inside $`[-L, L]`$ we have $`T \equiv 0 \pmod{4\pi}`$, $`X = ax/s`$, and $`A = B = s`$: **every local state $`(N, \Pi)`$ and every local derivative returns identically** (and subsequent window evolution matches the unperturbed breather), $`M_1`$ returns identically at every cross-section, while $`M_0`$ shifts by $`-J`$. For the total work label $`M = M_0 + M_1`$, the old and new label intervals of $`[-L, L]`$ are **completely disjoint** (label gap $`J - W_{\mathrm{win}} > 0`$, where $`W_{\mathrm{win}} = M_1(0, aL/s) - M_1(0, -aL/s) < W_1 < J`$), even for arbitrarily wide pre-selected $`L`$. Simultaneously, whenever $`\lvert U\rvert \le u < aL`$ throughout passage (which can be made arbitrarily small at fixed $`J`$ by concatenating $`m`$ narrow odd-symmetric copies), the fraction of internal work $`w_1`$ retained continuously inside $`[-L, L]`$ obeys the strict lower bound*

```math
\frac{1}{W_1}\int_{-L}^L w_1\,dx \ge \frac{b_*}{1 + (k/\omega)^2(1 - b_*^2)}, \qquad b_* = \tanh\!\left(\frac{k(aL - u)}{s}\right).
```

   *Hence label turnover depends strictly on which conserved current is tracked: total work labels turn over completely, while an explicitly bounded core of $`w_1`$ labels never leaves $`[-L, L]`$.*

---

**Theorem 2.2 (Multi-Dimensional Breakdown of Separate Work Conservation and Exact Two-Order Short-Time Visibility Dichotomy for Compact Uniform-Stress-Energy Preparations):**
*Work in spatial dimension $`d \in \{2, 3\}`$ on $`\mathbb{R}^d`$ for unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ over the uniform equatorial rotor ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`h_0 = 1/s`$, $`q_b = a/s`$). At any point, $`h^2 = \det(I + Y^{\mathsf{T}} Y) + \lvert\Pi\rvert^2 + \lvert\mathbf{p}\rvert^2`$ ($`\mathbf{p} = -Y^{\mathsf{T}}\Pi`$), and the pointwise maximum axial charge $`q_*`$ retains the exact formula of Theorem 2.1 with $`p = \lvert\mathbf{p}\rvert`$, so $`w = w_0 + w_1`$ ($`w_0 = h - s - a q_* \ge 0`$, $`w_1 = a(q_* - q) \ge 0`$) remains pointwise nonnegative. Suppose a nontrivial smooth Cauchy slice at $`t = 0`$ coincides with the uniform rotor outside a ball $`B_R \subset \mathbb{R}^d`$, satisfies initially uniform background stress-energy densities $`h(0) \equiv h_0`$ and $`\mathbf{p}(0) \equiv 0`$ **everywhere** (so $`W_0(0) = 0`$ and all excess work initially resides in $`W_1(0) > 0`$), and launches a smooth local evolution with $`D > 0`$. Then for sufficiently small $`t \neq 0`$,*

```math
W_0(t) > 0, \qquad W_1(t) = W_1(0) - W_0(t) < W_1(0),
```

*ruling out any universal separate conservation law for $`w_1`$ with vanishing boundary flux on uniform exteriors, with **exactly two strict leading visibility orders**:*

1. *(Nonzero initial spatial gradient $`Y(0) \not\equiv 0`$: strict $`O(t^2)`$ onset.) Let $`G = Y^{\mathsf{T}} Y`$, $`M = I + G`$, and $`C = \mathrm{cof}\,M - I`$. The momentum flux tensor (constant subtracted) is $`\mathcal{T} = (\mathbf{p}\mathbf{p}^{\mathsf{T}} - \mathrm{cof}\,M)/h`$ on every slice, giving $`\mathbf{p}_t = \mathrm{div}\,C / h_0`$ at $`t = 0`$. Because the eigenvalues of $`C`$ are $`\prod_{j \neq i}(1 + \lambda_j(G)) - 1 \ge 0`$ with $`\mathrm{tr}\,C \ge (d - 1)\lvert Y\rvert^2`$, integration by parts against $`x`$ (centered at $`B_R`$) and Cauchy–Schwarz enforce the universal lower bound*

```math
\|\mathrm{div}\,C\|_2^2 \ge \frac{\bigl(\int_{B_R}\mathrm{tr}\,C\,d^d x\bigr)^2}{\int_{B_R}\lvert x\rvert^2\,d^d x} > 0.
```

   *Expanding $`w_0 = \frac{a}{2 q_b^3}\bigl[(h - h_0)^2 + h_0^2\lvert\mathbf{p}\rvert^2\bigr] + O\bigl((\lvert h - h_0\rvert + \lvert\mathbf{p}\rvert)^3\bigr)`$ around $`(h_0, 0)`$ (where the linear term vanishes by $`a h_0/q_b = 1`$) and using $`h_t = -\mathrm{div}\,\mathbf{p}`$ yields*

```math
W_0(t) = \frac{a t^2}{2 q_b^3}\|\mathrm{div}\,C(0)\|_2^2 + O(t^3) > 0.
```

   *In particular, for the radial ring slice $`N(0) = (\cos f(r), 0, \sin f(r))`$, $`\Pi(0) = b(r) e_2`$ with $`b^2 = h_0^2 - 1 - f'^2`$ ($`f`$ smooth, compactly supported in an annulus, $`\lvert f'\rvert < a/s`$), $`\mathbf{p}_t = -\frac{(d - 1)f'^2}{h_0 r} e_r`$ and*

```math
\left.\frac{d^2}{dt^2}\int_{\mathbb{R}^d} w_1\,d^d x\right|_{t=0} = -\frac{a(d - 1)^2}{(h_0^2 - 1)^{3/2}}\int_{\mathbb{R}^d}\frac{f'^4}{r^2}\,d^d x < 0 \qquad (d \ge 2),
```

   *which vanishes identically in $`d = 1`$ (as required by Theorem 2.1). Note that even when $`Y`$ has rank $`1`$ pointwise, spatial rotation of its direction across $`d \ge 2`$ triggers strict $`O(t^2)`$ leakage.*
2. *(Uniform initial field $`Y(0) \equiv 0`$, non-uniform velocity $`V(0) = V_0(x)`$ with $`\lvert V_0\rvert = a`$: strict $`O(t^6)`$ onset.) If $`N(0) \equiv e_1`$ and $`V_0(x)`$ varies smoothly in tangent direction inside $`B_R`$ at fixed length $`\lvert V_0\rvert = a`$, set $`G_2 = (\nabla V_0)^{\mathsf{T}}\nabla V_0`$ and $`C_2 = (\mathrm{tr}\,G_2)I - G_2`$ (with $`\mathrm{tr}\,C_2 = (d - 1)\lvert\nabla V_0\rvert^2`$). Then $`Y = t\nabla V_0 + O(t^2)`$, $`C = t^2 C_2 + O(t^3)`$, $`\mathbf{p}_t = h_t = \mathbf{p}_{tt} = h_{tt} = 0`$ at $`t = 0`$, and*

```math
\mathbf{p} = \frac{t^3}{3 h_0}\mathrm{div}\,C_2 + O(t^4), \qquad h - h_0 = O(t^4), \qquad W_0(t) = \frac{a t^6}{18 q_b^3}\|\mathrm{div}\,C_2\|_2^2 + O(t^7) > 0,
```

   *with strict positivity again enforced by the Cauchy–Schwarz bound applied to $`C_2`$ whenever $`\nabla V_0 \not\equiv 0`$. (This compact-support $`\mathbb{R}^d`$ obstruction does not transfer directly to a periodic torus where integration by parts against $`x`$ leaves a boundary term, nor does it predict long-time radiation or permanent decay of a central 1D cylinder prior to boundary-signal arrival.)*

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Tables 1–3)

All benchmarks in Tables 1–3 are bound to `packet_334/raw/data.json` inside `PAPER_LXXXIX_PRIMARY_INPUTS.zip` and independently recomputed from scratch in pure stdlib Python by `verify_paper_lxxxix.py` (rotor $`a = 0.8`$, $`s = 0.6`$, breather $`\omega = 0.5`$, $`k = \sqrt{3}/2`$, $`W_1 = 4a/k \approx 3.6950417228`$, $`J = 4\pi/a = 5\pi \approx 15.7079632679`$, window $`[-4, 4]`$, `64`-cell smooth odd incident train $`\delta(y) = 0.5\sin^5(2\pi y)`$).

**Table 1.** Window turnover, peak transverse shift $`\max\lvert U\rvert`$, internal retention lower bound, initial window work $`W_{\mathrm{win}}`$, and total-work label gap $`J - W_{\mathrm{win}}`$ across Simpson resolutions $`n \in \{96, 192, 384\}`$ per cell (`packet_334/raw/data.json`, `steps`; exact return-time periodicity residual `0`, $`M_1`$ return residual `0`, incident work residual $`\le 1.777 \times 10^{-15}`$, net charge neutrality $`\lvert U_f\rvert \le 1.047 \times 10^{-14}`$, midpoint-quadrature scale residual $`\le 7.106 \times 10^{-15}`$ and peak $`U`$ residual $`\le 1.262 \times 10^{-10}`$).

| $`n`$ | Return time $`t_f`$ | $`\max\lvert U\rvert`$ | Retention lower bound | Initial $`W_{\mathrm{win}}`$ | Label gap $`J - W_{\mathrm{win}}`$ |
|---|---|---|---|---|---|
| `96` | `1052.43353895` | `0.670506158695` | `0.990648895008` | `3.69432266054` | `12.0136406074` |
| `192` | `1052.43353895` | `0.670506158571` | `0.990648895011` | `3.69432266054` | `12.0136406074` |
| `384` | `1052.43353895` | `0.670506158569` | `0.990648895011` | `3.69432266054` | `12.0136406074` |

**Table 2.** Cross-section integrated work, internal work, and axial-charge fluxes over the full passage window across $`n \in \{96, 192, 384\}`$ and $`x \in \{-4, 0, 4\}`$ (`packet_334/raw/data.json`, `sections`; all pointwise orthonormal-frame jet identities absolute residual $`\le 3.676 \times 10^{-15}`$, energy flux $`\lvert\int p\,dt - J\rvert \le 1.208 \times 10^{-13}`$, strict $`O(n^{-4})`$ convergence from $`n = 96`$ to $`n = 384`$ reaching $`\le 9.016 \times 10^{-9}`$ on $`F, F_1`$ and $`\le 1.127 \times 10^{-8}`$ on $`j`$; minimum sampled $`D > 0.1566`$ everywhere).

| $`n`$ | $`x`$ | $`\min D`$ | $`\int F\,dt - \Delta M_1`$ | $`\int F_1\,dt - \Delta M_1`$ | $`\int j\,dt + \Delta M_1/a`$ |
|---|---|---|---|---|---|
| `96` | `-4` | `0.1571526183` | `15.70796325` | `-1.676e-08` | `2.095e-08` |
| `96` | `0` | `0.1566007168` | `15.70796566` | `2.389e-06` | `-2.986e-06` |
| `96` | `4` | `0.1608016698` | `15.70796315` | `-1.146e-07` | `1.433e-07` |
| `192` | `-4` | `0.1571526183` | `15.70796327` | `-1.047e-09` | `1.308e-09` |
| `192` | `0` | `0.1566007168` | `15.70796341` | `1.443e-07` | `-1.804e-07` |
| `192` | `4` | `0.1608016698` | `15.70796326` | `-7.159e-09` | `8.948e-09` |
| `384` | `-4` | `0.1571526183` | `15.70796327` | `-6.540e-11` | `8.176e-11` |
| `384` | `0` | `0.1566007168` | `15.70796328` | `9.015e-09` | `-1.127e-08` |
| `384` | `4` | `0.1608016698` | `15.70796327` | `-4.473e-10` | `5.591e-10` |

**Table 3.** Multi-dimensional radial curvature control $`\left.\frac{d^2}{dt^2}\int w_1\,d^d x\right|_0`$ across $`d \in \{1, 2, 3\}`$ and $`n \in \{96, 192, 384\}`$ for $`f'(r) = -2(r - 2)[1 - (r - 2)^2]^4`$ on $`r \in [1, 3]`$ (`packet_334/raw/data.json`, `bend`; $`d = 1`$ exact-zero control absolute residual $`\le 2.108 \times 10^{-28}`$, $`d \in \{2, 3\}`$ absolute discrepancy vs. 80-digit exact analytical integral $`\le 4.219 \times 10^{-15}`$, pointwise stress-divergence residual $`\le 1.081 \times 10^{-14}`$; by contrast, the rejected pre-correction preparation `packet_334/CORRECTION.md` recorded in `rejected` fails the $`d = 1`$ zero control at $`-0.08364286294`$ with stress error $`0.2969`$).

| $`d`$ | $`n`$ | Stress-divergence quadrature | 80-digit analytical integral | Absolute error $`\lvert\mathrm{val} - \mathrm{ref}\rvert`$ | Max stress residual |
|---|---|---|---|---|---|
| `1` | `96` | `-1.349691705e-29` | `0` | `1.350e-29` | `2.665e-15` |
| `2` | `96` | `-0.01758924154` | `-0.01758924154` | `4.753e-16` | `2.741e-15` |
| `3` | `96` | `-0.2723067827` | `-0.2723067827` | `4.219e-15` | `2.818e-15` |
| `1` | `192` | `-4.881076851e-29` | `0` | `4.881e-29` | `5.329e-15` |
| `2` | `192` | `-0.01758924154` | `-0.01758924154` | `3.574e-16` | `5.385e-15` |
| `3` | `192` | `-0.2723067827` | `-0.2723067827` | `3.331e-15` | `5.440e-15` |
| `1` | `384` | `-2.107737731e-28` | `0` | `2.108e-28` | `1.066e-14` |
| `2` | `384` | `-0.01758924154` | `-0.01758924154` | `2.151e-16` | `1.073e-14` |
| `3` | `384` | `-0.2723067827` | `-0.2723067827` | `2.831e-15` | `1.080e-14` |

---

<a id="p335"></a>
## 3. Intrinsic Breather Cycle Action, Isolated Edge Throughput Bounds, and Reversible Signed-Throughput Pairs (Package 335)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Coordinate-Invariant Intrinsic Cycle Action, Action-Period Work Law, Zero Closed-Cycle Axial Flux, and Isolated Throughput Edge Bound):**
*Work in the exact 1D conformal class of Theorem 2.1 over the uniform equatorial rotor ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$) parameterized by positive characteristic rapidities $`A = \tanh b(u)`$, $`B = \tanh c(v)`$ (deviating from background $`b_0 = \mathrm{artanh}\,s`$ on compact intervals) via $`du = \sqrt{1 - A^2}\,d(t + \sigma)`$, $`dv = \sqrt{1 - B^2}\,d(t - \sigma)`$, $`T = (u + v)/2`$, $`X = (u - v)/2`$, so that*

```math
2\,dt = \cosh b\,du + \cosh c\,dv, \qquad 2\,dx = \sinh b\,du - \sinh c\,dv, \qquad 2\,d\sigma = \cosh b\,du - \cosh c\,dv,
```

*with exact breather $`n(T, X)`$ ($`0 < k < 1`$, $`\omega = \sqrt{1 - k^2}`$, period $`\mathcal{P} = 2\pi/\omega`$; literal laboratory return requires $`\mathcal{P} = 2\pi n_0`$, integer $`n_0 \ge 2`$). Along $`X = 0`$, the local complex invariant $`1 - 2\lvert n_X\rvert^2 + 2i\,n\cdot(n_T \times n_X) = e^{2i\theta}`$ returns to $`1`$ only at $`\sin(\omega T) = 0`$ (since $`\lvert\theta\rvert < \pi`$), while at $`\sin(\omega T) = 0`$ the half-period flips the sign of $`e_3 = -2\tanh(kX)\cos(\omega T)\mathrm{sech}(kX)`$ in $`\Pi`$, uniquely identifying the first full cycle without external clocks.*

1. *(Input-independent intrinsic cycle action and exact action-period work law.) For any smooth positive inputs $`(b, c)`$, the induced metric in $`(T, X)`$ coordinates is $`[\sinh^2((b + c)/2) + \lvert n_X\rvert^2](-dT^2 + dX^2)`$, with Jacobian $`\lvert\partial(t, x)/\partial(T, X)\rvert = \frac{1}{2}\sinh(b + c) = \sinh((b + c)/2)\cosh((b + c)/2)`$ and strict positivity $`\sqrt{D} \ge \tanh((b + c)/2) > 0`$. Comparing against the equatorial control $`N_0 = (\cos T, \sin T, 0)`$ with the **same** $`(b, c)`$ (identical $`(h, p)`$ everywhere) eliminates both the unit constant and all dependence on the passing free waves $`(b, c)`$, giving*

```math
\mathcal{S}_R = \int_{\{0 < T < \mathcal{P},\,\lvert X\rvert < R\}}\bigl[\mathcal{L}_0(N) - \mathcal{L}_0(N_0)\bigr]\,dt\,dx = -\int_{-R}^R\int_0^{\mathcal{P}} \lvert n_X\rvert^2\,dT\,dX = -4\mathcal{P}k\,\frac{\omega\tanh(kR)}{\sqrt{1 - k^2\tanh^2(kR)}},
```

```math
\mathcal{S}_\infty = -4\sqrt{\mathcal{P}^2 - 4\pi^2}, \qquad W_1 = \frac{4a}{k} = -a\,\frac{d\mathcal{S}_\infty}{d\mathcal{P}},
```

   *where the derivative is taken along the continuous family of relative cycles at fixed $`a`$ (not with respect to laboratory transit duration $`\tau`$; neither $`\mathcal{S}_\infty`$ nor $`W_1`$ is quantized across continuous $`k`$, and the equatorial control gives identically $`0`$). In addition, the closed vector current 1-form $`\mathbf{q}\,dx - \mathbf{j}\,dt = (n \times n_T)\,dX + (n \times n_X)\,dT`$ has identically zero integral along any $`X = \mathrm{const}`$ line over a literal period (by exponential decay as $`X \to \infty`$ and return of top/bottom slices), and hence over any fixed laboratory cross-section starting and ending on background plateaus at the same $`X`$ with $`\Delta T = \mathcal{P}`$.*
2. *(Exact single-pass throughput, asymptotic phase-match quantization, and sharp geometric edge bound.) Perturb $`b, c`$ smoothly on $`(0, \mathcal{P})`$ with background collars near the endpoints, setting $`L_i = \int_0^{\mathcal{P}}\cosh b_i(y)\,dy`$, $`S_i = \int_0^{\mathcal{P}}\sinh b_i(y)\,dy`$ ($`(b_A, b_B) = (b, c)`$). Placing $`t = x = 0`$ at $`u = v = 0`$, the center trajectory $`X = 0`$ returns to $`x = 0`$ if and only if $`S_A = S_B = S`$, at time $`\tau = (L_A + L_B)/2`$, which, for a literal period $`\mathcal{P} = 2\pi n_0`$, is the **first** return of a common stationary window around $`x = 0`$ in $`(N, \Pi)`$. Indeed, a return forces $`h=h_0, p=0`$ there, so $`T`$ is spatially constant and $`X=ax/s+\mathrm{const}`$. A spatially constant $`N`$ requires $`\sin(\omega T)=0`$. Equality of the $`w_1`$ profiles, proportional to $`\mathrm{sech}^2(kX)`$ on these slices, fixes the shift in $`X`$. The half-period reverses the third component of $`\Pi`$ off the center, and $`T`$ increases strictly at fixed $`x`$. Through every fixed cross-section of this window,*

```math
J = \int_0^\tau (p - aj)\,dt = -\Delta\sigma = \frac{L_B - L_A}{2}, \qquad \int_0^\tau j\,dt = 0,
```

   *with zero integrated transfer of $`w_1`$. If only this single pair of inputs is present on the line, global budgets relative to the rotor are*

```math
E = \tau - \frac{S}{s}, \qquad P_x = sJ, \qquad \mathbf{Q} = \left(0, 0, \mathcal{P} - \frac{aS}{s} - \frac{4}{k}\right), \qquad W = E - a Q_3,
```

   *and the asymptotic rotor phase offsets relative to $`at`$ at $`\pm\infty`$ are $`(\mathcal{P} - a L_A)/2`$ and $`(\mathcal{P} - a L_B)/2`$. Matching the two far-field rotors enforces*

```math
aJ = 2\pi\ell, \qquad \ell \in \mathbb{Z}
```

   *(and also matching the initial central-window phase requires $`\mathcal{P} - a\tau \pm aJ \in 4\pi\mathbb{Z}`$, i.e., $`n_0 - m \equiv \ell \pmod 2`$ when $`\mathcal{P} = 2\pi n_0`$, $`a\tau = 2\pi m`$). By strict convexity of $`y \mapsto \sqrt{1 + y^2}`$ applied to $`y = \sinh b_i > 0`$, $`\sqrt{\mathcal{P}^2 + S^2} \le L_i < \mathcal{P} + S`$, yielding the sharp geometric throughput bounds*

```math
\lvert J\rvert \le \tau - \sqrt{\mathcal{P}^2 + S^2}, \qquad \lvert J\rvert < \mathcal{P} + S - \tau, \qquad \lvert J\rvert < \frac{\mathcal{P}(\tau - \mathcal{P})}{2\tau - \mathcal{P}} < \frac{\mathcal{P}}{2},
```

   *with every strict interior pair smoothly realizable using background collars of positive width. Consequently, at $`\mathcal{P} = 4\pi`$ any isolated single pass with matched far rotors forces $`J = 0`$ for every $`0 < a < 1`$ (since $`\lvert aJ\rvert < 2\pi a < 2\pi`$), whereas longer cycles admit $`\ell \neq 0`$ — for example $`n_0 = 4`$, $`a = 4/5`$, $`m = 11`$, $`\ell = 1`$, $`S/(2\pi) = 23/2`$ ($`\tau = 55\pi/2`$, $`J = 5\pi/2`$, carrying nonzero momentum $`P_x = sJ > 0`$, whereas $`P_x = 0`$ forbids any $`J \neq 0`$ in the single-pair class even without phase matching).*

---

**Theorem 3.2 (Two-Consecutive-Cycle Reversible Full-Turnover Family at Identical Global Neutral Zero-Momentum Budgets):**
*Fix $`k = \sqrt{3}/2`$, $`\mathcal{P} = 4\pi`$, $`a = 5/13`$, $`s = 12/13`$ in the 1D conformal class of Theorem 3.1. On two consecutive characteristic intervals of length $`\mathcal{P}`$ in $`u`$ and $`v`$ (prepared smoothly on the entire initial slice at $`t = 0`$ with no mid-evolution intervention), assign*

```math
\tau = \frac{\mathcal{P}}{a}, \qquad S = \frac{s}{a}\left(\mathcal{P} - \frac{2}{k}\right), \qquad L_A = \tau - J, \qquad L_B = \tau + J, \qquad \lvert J\rvert \le \frac{\mathcal{P}}{5}
```

*on the first interval, and repeat the second interval with $`A`$ and $`B`$ swapped (identical $`S`$ on all four pieces). Because $`S/\mathcal{P} = (12/5)(1 - 1/(\pi\sqrt{3})) \in (1.95, 1.97)`$, we have strict interior feasibility $`\sqrt{1 + (S/\mathcal{P})^2} < 2.4 \le L_i/\mathcal{P} \le 2.8 < 1 + S/\mathcal{P}`$. Then across the entire continuous family $`\lvert J\rvert \le \mathcal{P}/5`$:*
1. *At $`t = 0, \tau, 2\tau`$, a common nondegenerate stationary window around $`x = 0`$ returns identically in $`(N, \Pi)`$ (with identical initial breather slice across the family), while both far-field rotor phase offsets vanish identically as real numbers ($`(2\mathcal{P} - 2a\tau)/2 = 0`$). Note that the external rotor completes two full revolutions per internal cycle here, so external-rotor count alone does not measure internal cycles.*
2. *Every member of the family shares the **exact same global conserved budgets** and the **exact same intrinsic cycle action** $`\mathcal{S}_\infty`$ on both consecutive cycle strips:*

```math
P_x = 0, \qquad \mathbf{Q} = 0, \qquad E = W = \frac{4}{ak}.
```

3. *Yet the signed throughput across any fixed cross-section of the common window equals $`+J`$ during cycle $`1`$ and $`-J`$ during cycle $`2`$ (with zero axial charge flux per cycle). Because $`W_1 = 4a/k < \mathcal{P}/5`$, varying $`J`$ continuously across $`[-\mathcal{P}/5, +\mathcal{P}/5]`$ tunes first-cycle work throughput continuously from zero to **reversible complete label turnover** (exceeding the window weight in cycle 1 and returning the original label interval in cycle 2), refuting any universal $`2\pi/a`$ local-cycle quantization.*

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Tables 4–6)

All benchmarks in Tables 4–6 are bound to `packet_335/raw/data.json` inside `PAPER_LXXXIX_PRIMARY_INPUTS.zip` and independently recomputed from scratch in pure stdlib Python by `verify_paper_lxxxix.py` (exact `9`-panel smooth $`C^2`$ shoulder profiles matched by bisection and integrated via Gauss–Legendre quadratures).

**Table 4.** Single-cycle cross-section integrals ($`n = 256`$ Gauss–Legendre nodes per panel) across all five paired members ($`a = 5/13`$, $`\mathcal{P} = 4\pi`$, $`J/\mathcal{P} \in \{-0.2, -0.1, 0, 0.1, 0.2\}`$) and the isolated $`\ell = 1`$ pass ($`a = 4/5`$, $`\mathcal{P} = 8\pi`$, $`J = 5\pi/2`$) (`packet_335/raw/data.json`, `sections`; all pointwise jet identities $`\le 2.416 \times 10^{-12}`$, duration/energy residuals $`\le 4.752 \times 10^{-14}`$, exact $`J \mapsto -J`$ reversal residual `0`, paired momentum `0`, paired energy/phase/charge residuals $`\le 2.221 \times 10^{-14}`$, isolated integer and edge-phase residuals $`\le 2.665 \times 10^{-15}`$, exact center-minimum formula match $`\le 3.010 \times 10^{-16}`$).

| Case | Target $`J`$ | Energy flux $`\int p\,dt`$ | Axial flux $`\int j\,dt`$ | Work flux $`\int F\,dt`$ | Analytic center $`\min D`$ | Sampled node $`\min D`$ |
|---|---|---|---|---|---|---|
| Paired ($`J/\mathcal{P} = -0.2`$) | `-2.513274123` | `-2.513274123` | `-2.047e-15` | `-2.513274123` | `0.002272974571` | `0.004910347929` |
| Paired ($`J/\mathcal{P} = -0.1`$) | `-1.256637061` | `-1.256637061` | `-2.248e-15` | `-1.256637061` | `0.001641967348` | `0.004641733668` |
| Paired ($`J/\mathcal{P} = 0`$) | `0` | `0` | `0` | `0` | `0.00149553571` | `0.004628998174` |
| Paired ($`J/\mathcal{P} = 0.1`$) | `1.256637061` | `1.256637061` | `2.248e-15` | `1.256637061` | `0.001641967348` | `0.004641733668` |
| Paired ($`J/\mathcal{P} = 0.2`$) | `2.513274123` | `2.513274123` | `2.047e-15` | `2.513274123` | `0.002272974571` | `0.004910347929` |
| Isolated ($`\ell = 1`$) | `7.853981634` | `7.853981634` | `3.603e-14` | `7.853981634` | `0.01837137805` | `0.02689889829` |

**Table 5.** Gauss–Legendre panel refinement across $`n \in \{16, 32, 64, 128, 256\}`$ (`packet_335/raw/data.json`, `sections`; documents that the coarse $`n = 16`$ spurious axial-charge residual $`0.1592`$ and overestimated node $`\min D`$ collapse cleanly under spectral refinement to $`\le 3.604 \times 10^{-14}`$ while the exact analytic center $`\min D`$ remains stable throughout).

| $`n`$ | Max $`\max(\lvert\int j\,dt\rvert, \lvert\int F\,dt - J\rvert)`$ | Node $`\min D`$ ($`J = 0`$) | Analytic center $`\min D`$ ($`J = 0`$) |
|---|---|---|---|
| `16` | `1.592e-01` | `0.8520710223` | `0.001495535831` |
| `32` | `1.859e-03` | `0.852071007` | `0.00149553571` |
| `64` | `1.270e-07` | `0.2488471746` | `0.00149553571` |
| `128` | `8.760e-14` | `0.02416746154` | `0.00149553571` |
| `256` | `3.603e-14` | `0.004628998174` | `0.00149553571` |

**Table 6.** Intrinsic cycle action $`\mathcal{S}_{R=3}`$ (evaluated with non-constant oscillatory inputs $`b = 1 + 0.25\sin(\omega(T + X))`$, $`c = 1 + 0.20\cos(\omega(T - X))`$) and action-period work identity $`-d\mathcal{S}_\infty/d\mathcal{P} = W_1/a = 4/k`$ at $`n = 64`$ across $`\omega \in \{0.25, 0.5, 0.82\}`$ (`packet_335/raw/data.json`, `action`; pointwise integrand match $`\lvert(\sqrt{D_0} - \sqrt{D}) J_{\mathrm{jac}} + \sin^2\theta\rvert \le 1.111 \times 10^{-15}`$, $`n = 64`$ quadrature absolute error $`\le 1.279 \times 10^{-13}`$, $`W_1/a`$ quadrature error $`\le 8.882 \times 10^{-16}`$, fourth-order derivative-law residual $`\le 2.479 \times 10^{-12}`$).

| $`\omega`$ | 2D quadrature $`\mathcal{S}_{R=3}`$ | Exact formula $`\mathcal{S}_{R=3}`$ | $`-d\mathcal{S}_\infty/d\mathcal{P}`$ | $`W_1/a`$ quadrature | Absolute error $`\lvert\mathrm{quad} - \mathrm{exact}\rvert`$ |
|---|---|---|---|---|---|
| `0.25` | `-89.1145043117` | `-89.1145043117` | `4.13118223596` | `4.13118223595` | `1.279e-13` |
| `0.5` | `-41.7030638402` | `-41.7030638402` | `4.61880215352` | `4.61880215352` | `0` |
| `0.82` | `-15.9819320765` | `-15.9819320765` | `6.98856557815` | `6.98856557815` | `1.776e-15` |

---

<a id="p336"></a>
## 4. Degree-Two Elliptic Torus Waves, Winding-Parity Sheet Exchange, Adiabatic Probe Rotation, and Three Independent Binary Signs (Package 336)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Exact Degree-Two Elliptic Torus Waves, Winding-Parity Sheet Exchange, Non-Numerical Colour-Density Signs, and Adiabatic Counter-Propagating Probe Rotation):**
*Work on $`T^2 \times \mathbb{R}_z`$ (flat square torus periods $`1, i`$, quiet background, $`\alpha = 0`$) with $`\zeta = x + iy`$, $`w_0(\zeta) = \wp(\zeta)/\wp(1/2)`$ ($`e_1 = \wp(1/2) = \Gamma(1/4)^4/(8\pi)`$, $`(w_0')^2 = 4 e_1 w_0(w_0^2 - 1)`$, branch values $`\{0, \infty, 1, -1\}`$), and stereographic map*

```math
m_p(\zeta) = N\bigl(e^p w_0(\zeta)\bigr), \qquad p = b + i\phi \in \mathbb{C}, \qquad N(w) = \frac{(2\Re w,\, 2\Im w,\, 1 - \lvert w\rvert^2)}{1 + \lvert w\rvert^2}.
```

1. *(Exact one-way torus waves and conserved integrals.) For any $`h > 0`$ and any smooth closed loop $`\Gamma : u \mapsto p(u) = b(u) + i\phi(u)`$ ($`u = h(t - z)`$, constant $`p_0`$ outside a compact interval, returning to the exact real phase $`\phi`$), $`N = m_{p(u)}`$ solves the full nonlinear Euler–Lagrange equation of unmodified $`\mathcal{L}_0`$ **identically** for every $`h > 0`$: in tangent axes $`M = I + \sum_i N_i N_i^{\mathsf{T}} - N_t N_t^{\mathsf{T}} = (1 + j) I`$ where $`j = N \cdot (N_x \times N_y) = \lvert N_x\rvert^2 = \lvert N_y\rvert^2 \ge 0`$, hence $`D = (1 + j)^2 \ge 1`$, $`\sqrt{D} M^{-1} = I`$, $`\Pi = N_t`$, and $`\int_{T^2} j = 8\pi`$. Defining $`I(b) = \int_{T^2}(1 - m_{p,3}^2)`$ and $`M_3(b) = \int_{T^2} m_{p,3}`$ (both independent of $`\phi`$), $`\partial_\phi m_p = m_p \times \partial_b m_p`$ and the joint symmetry $`\zeta \mapsto i\zeta`$, $`w \mapsto -w`$ yield*

```math
M_3'(b) = -I(b), \qquad \int_{T^2}(e - j) = \int_{T^2} S_z = h^2 I(b)\lvert p'\rvert^2, \qquad \int_{T^2}\mathbf{q} = \int_{T^2}\mathbf{j}_z = h I(b)\phi' e_3,
```

   *transmitting work $`\mathcal{E} = h\int I(b)\lvert p'\rvert^2\,du`$ and axial charge $`Q = \oint_\Gamma I(b)\,d\phi`$ while returning $`(N, \Pi)`$ identically at every fixed cross-section after passage.*
2. *(Winding-parity sheet exchange, planar colour integration, and non-numerical strict signs.) For any fixed colour $`w_c = e^{r + i\psi}`$ ($`w_c \notin \{0, \infty\}`$), its two preimages on $`T^2`$ (related by $`\zeta \mapsto -\zeta`$) remain distinct throughout the wave whenever $`\Gamma`$ avoids $`p_m = r + i(\psi + m\pi)`$ ($`m \in \mathbb{Z}`$). Because $`w_0'`$ is odd, analytic continuation of $`\sqrt{w_0(w_0^2 - 1)}`$ at $`w_0 = w_c e^{-p}`$ distinguishes the two sheets, proving*

```math
\nu(r, \psi) = \sum_{m \in \mathbb{Z}} \mathrm{Ind}_\Gamma(p_m), \qquad \text{preimages exchange} \iff \nu(r, \psi) \equiv 1 \pmod 2.
```

   *For any smooth function $`g(b)`$, planar integration by parts over $`0 \le \psi < \pi`$ (counting antipodal longitudes once) gives*

```math
\oint_\Gamma g(b)\,d\phi = \int_{\mathbb{R}}\int_0^\pi g'(r)\,\nu(r, \psi)\,d\psi\,dr.
```

   *Under the change of variables $`t = \log\lvert w_0\rvert`$, the two-sheet pushforward colour density is proportional to $`\rho(t) = \int_0^{2\pi}(\sinh^2 t + \sin^2\theta)^{-1/2}\,d\theta`$, which is even, strictly decreasing on $`t > 0`$, and logarithmically singular at $`t = 0`$. Since $`I(b)`$ is the convolution of normalized $`\rho`$ with $`\mathrm{sech}^2 t`$, integration by parts proves rigorously without numerical assumptions that $`M_3(0) = 0`$, $`I`$ is even, $`I''(0) < 0`$, and*

```math
f(b) = \frac{I'(b)}{2 I(b)}, \qquad f(-b) = -f(b), \qquad -1 < f(b) < 0 \quad (b > 0), \qquad f'(0) < 0.
```

> [Line omitted in this extract.]

```math
p_{uv} + f(b) p_u p_v = 0, \qquad N = m_p + O(h^2), \qquad (N_t, N_z) = h(\partial_{ht} m_p, \partial_{hz} m_p) + O(h^3),
```

   *preserving $`I\lvert p_u\rvert^2`$ along $`v`$ and $`I\lvert p_v\rvert^2`$ along $`u`$. For the linear probe derivative $`Z = \left.\partial_\varepsilon p_v\right|_0`$, integrating $`Z_u = -f(b) p_u Z`$ along closed $`\Gamma`$ cancels the real connection part and rotates the outgoing probe by $`Z_{\mathrm{out}} = e^{i\gamma} g'(v)`$:*

```math
\gamma = -\oint_\Gamma f(b)\,d\phi = -\int_{\mathbb{R}}\int_0^\pi f'(r)\,\nu(r, \psi)\,d\psi\,dr, \qquad \mathcal{R} = \frac{\int g'(v)(R_1 + i R_2)\,dv}{\varepsilon I(b_0)\int(g')^2\,dv} = e^{i\gamma} + O(\varepsilon) + O\!\left(\frac{h^2}{\varepsilon}\right),
```

   *where $`R_1 = -h^{-1}\partial_t\int_{T^2} N_3`$ and $`R_2 = h^{-1}\int_{T^2}(N \times \Pi)_3`$ are measured on one post-separation slice over the probe support (so $`Q`$ and $`\gamma`$ integrate the same winding map $`\nu`$ against odd weight $`I'`$ vs. even weight $`-f'`$).*

---

**Theorem 4.2 (Four-History Separation of Sheet Exchange from Probe Rotation, Regularity-Margin Obstruction, and Eight-History Three-Sign Independence):**
*Fix $`B > 0`$, $`0 < L < \pi/8`$, background $`p_0 = 2B`$, and test colour $`w_c = \exp(B/2 + iL/2)`$ in Theorem 4.1. Starting from $`2B \to 0`$ and ending $`0 \to 2B`$ along the real axis (with identical smooth flat-jointed monotone schedules on every segment), insert between them:*
- *First block ($`\sigma \in \{-1, +1\}`$): traverse $`0 \to \sigma B \to \sigma B + il \to il \to 0`$ for $`l = L`$ then $`l = -L`$ (net $`Q = 0`$, net $`\gamma = 0`$, enclosing the critical point $`B/2 + iL/2`$ of $`w_c`$ once iff $`\sigma = +1`$, so preimages exchange iff $`\sigma = +1`$).*
- *Second block ($`\tau \in \{-1, +1\}`$): traverse $`0 \to \tau B \to \tau B + iL \to -\tau B + iL \to -\tau B \to 0`$ twice (net $`Q = 0`$, trivial exchange for **every** colour regular on the block, yet exact nonzero rotation $`\gamma = -4\tau L f(B)`$ satisfying $`0 < \lvert\gamma\rvert < \pi/2`$ and $`\mathrm{sign}(\sin\gamma) = \tau`$ by $`-1 < f(B) < 0`$; changing $`\tau`$ preserves the entire regular-colour permutation map and critical-colour set while flipping the probe rotation).*

*Then:*
1. *(Four histories with identical torus-integrated current histories.) Because reflections $`\sigma \mapsto -\sigma`$ and $`\tau \mapsto -\tau`$ send $`b \mapsto -b`$ at fixed $`\phi`$ and $`I`$ is even, all four histories $`(\sigma, \tau) \in \{-1, +1\}^2`$ share **pointwise identical** torus-integrated energy, momentum, and axial-charge histories ($`\mathbf{Q} = 0`$, $`P_z = \mathcal{E} > 0`$) while realizing every combination of sheet exchange ($`\sigma`$) and probe-rotation sign ($`\tau`$), proving that sheet-exchange parity neither determines probe rotation nor carries a fixed Noether charge.*
2. *(Duration-work trade-off and loss of uniform continuity across critical colours.) On any compact $`b`$ strip, if $`\Gamma`$ stays at distance $`\ge \delta > 0`$ from all $`p_m`$ and exchanges the two preimages, its length is at least $`2\pi\delta`$ and duration $`T`$ obeys*

```math
\mathcal{E} T \ge 4\pi^2 I_{\min} \delta^2,
```

   *whose work infimum over free duration $`T`$ is zero. Moreover, shifting the right vertical edge of the first-block upper rectangle across $`B/2 + iL/2`$ ($`B/2 \pm \eta`$, $`\eta \downarrow 0`$) yields smooth maps converging in every fixed $`C^k`$ norm while flipping sheet-exchange parity, ruling out any uniformly continuous binary readout across the full smooth class without a positive regularity margin $`\delta > 0`$.*
3. *(Eight-history three-sign independence.) Appending before the final return to $`2B`$ a doubly traversed third block ($`\lambda \in \{-1, +1\}`$) passing both $`\sigma = +1`$ and $`\sigma = -1`$ first-block rectangles at common $`l = \lambda L`$ twice preserves the existing permutation of each colour regular throughout and yields*

```math
\Delta Q = 4\lambda L\bigl[I(B) - I(0)\bigr], \qquad \Delta\gamma = 0 \qquad (\lambda\Delta Q < 0),
```

   *producing **eight** preparations on the same torus support with identical energy and momentum profiles and independently assignable sheet exchange ($`\sigma`$), probe-rotation sign ($`\tau`$), and axial-charge sign ($`-\lambda`$; varying $`L`$ tunes $`Q`$ and $`\gamma`$ continuously rather than discretely).*

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Tables 7–9)

All benchmarks in Tables 7–9 are bound to `packet_336/raw/data.json` inside `PAPER_LXXXIX_PRIMARY_INPUTS.zip` and independently recomputed from scratch in pure stdlib Python by `verify_paper_lxxxix.py` ($`B = 0.6`$, $`L = 0.3`$, $`w_c = \exp(0.3 + 0.15i)`$, $`e_1 = \wp(1/2) \approx 6.87518581802`$, half-period identity residual $`\le 1.777 \times 10^{-15}`$).

**Table 7.** Four-history sheet-exchange vs. adiabatic probe-rotation comparison at $`B = 0.6`$, $`L = 0.3`$, $`n = 128`$ (`packet_336/raw/data.json`, `history`; equal-energy difference across all 4 histories exact `0`, pointwise energy-power and axial-profile diffs $`\le 1.777 \times 10^{-15}`$, net charge neutrality $`\le 2.167 \times 10^{-16}`$, exchange-root continuation residual $`\le 7.658 \times 10^{-16}`$, all 4 pointwise exact-wave jet checks $`\le 2.843 \times 10^{-14}`$).

| $`\sigma`$ | $`\tau`$ | Preimages of $`w_c`$ | Work $`\mathcal{E}`$ ($`h = 1`$) | Axial charge $`Q`$ | Rotation $`\gamma`$ | $`\sin\gamma`$ | Endpoint error |
|---|---|---|---|---|---|---|---|
| `-1` | `-1` | Unchanged | `8.476828172` | `2.143e-17` | `-0.2904362504` | `-0.2863702322` | `1.478e-10` |
| `-1` | `+1` | Unchanged | `8.476828172` | `2.143e-17` | `0.2904362504` | `0.2863702322` | `1.478e-10` |
| `+1` | `-1` | Exchanged | `8.476828172` | `2.143e-17` | `-0.2904362504` | `-0.2863702322` | `2.300e-09` |
| `+1` | `+1` | Exchanged | `8.476828172` | `2.143e-17` | `0.2904362504` | `0.2863702322` | `2.300e-09` |

**Table 8.** Independent square-torus grid vs. elliptic colour-density quadrature refinement across $`n \in \{16, 32, 64, 128\}`$ (`packet_336/raw/data.json`, `quadrature` and `history`; at $`n = 128`$, torus-vs-colour metric mismatch across all 5 functions $`(I, I', f, f', M_3)`$ at $`b \in \{-B, 0, B, 2B\}`$ is $`\le 1.505 \times 10^{-14}`$, endpoint error $`\le 2.301 \times 10^{-9}`$, angle error $`\le 2.525 \times 10^{-9}`$, and inverse-branch elliptic residual $`\le 4.800 \times 10^{-8}`$).

| $`n`$ | Torus $`I(B)`$ | Colour $`I(B)`$ | Max metric mismatch | Max endpoint error | Max angle error |
|---|---|---|---|---|---|
| `16` | `0.518672996343` | `0.518672987668` | `2.478e-05` | `1.869e-04` | `1.059e-05` |
| `32` | `0.518672987528` | `0.518672987529` | `5.291e-10` | `4.239e-07` | `6.454e-07` |
| `64` | `0.518672987528` | `0.518672987528` | `1.277e-14` | `3.679e-08` | `4.038e-08` |
| `128` | `0.518672987528` | `0.518672987528` | `1.504e-14` | `2.300e-09` | `2.524e-09` |

**Table 9.** Third independent sign block ($`\lambda \in \{+1, -1\}`$, $`n = 128`$) comparing line-integral sums on the verified edges against planar area integrals (`packet_336/raw/data.json`, `quadrature` and `history`; $`Q`$ line-vs-area absolute error $`\le 8.942 \times 10^{-10}`$, $`\gamma`$ line-vs-area residual $`\le 7.577 \times 10^{-17}`$, strict polarity $`\lambda\Delta Q < 0`$).

| $`\lambda`$ | $`\Delta Q`$ (line sum) | $`\Delta Q`$ (area integral) | $`\Delta\gamma`$ (line sum) | $`\Delta\gamma`$ (area integral) |
|---|---|---|---|---|
| `+1` | `-0.1028725226` | `-0.1028725217` | `-9.310e-18` | `0` |
| `-1` | `0.1028725226` | `0.1028725217` | `9.310e-18` | `0` |

---

<a id="p337"></a>
## 5. Second-Variation Commutator Remnant Memory and Causally Separated Late Local Readout (Package 337)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Second-Variation Collision Remnant Formula and Three-Way Commutator Order Separation at Zero Winding Map and Matched Zero-Momentum Budgets):**
> [Line omitted in this extract.]

1. *(Second-variation remnant formula and composition algebra.) Along the initial path $`X`$, define the parallel-transport factor and complex second-variation path integral (distinct from the action determinant $`D_{\det}`$)*

```math
P_X(u) = \exp\!\left(-\int_0^u f(\Re X)\,dX\right), \qquad D_X = \int_X f'(b)\,\overline{P_X}\,dX.
```

   *On any closed $`X`$, $`\lvert P_X(\mathrm{end})\rvert = 1`$. Because $`p_v(u, v) = \varepsilon P_{p(\cdot, v)}(u) Y'(v)`$ holds identically in the limiting PDE, the first variation along $`X`$ is $`Z(u, v) = P_X(u) Y(v)`$. When linear transmission is trivial ($`P_X(\mathrm{end}) = 1`$), integrating $`f\,dZ`$ by parts cancels the boundary term and gives $`\delta\log P_{\mathrm{end}} = -i\int_X f'(b)\Im(\overline{Z}\,dX) = -i\Im(\overline{Y} D_X)`$. Integrating $`p_v`$ along the final $`v`$ side kills the $`O(\varepsilon)`$ term by closedness of $`Y`$ and yields*

```math
p_* = -i\varepsilon^2 S_Y D_X + O_X(\varepsilon^3), \qquad S_Y = \frac{1}{2}\oint_Y \Im(\overline{Y}\,dY).
```

   *Under time-ordered concatenation of basepoint-closed loops $`A, B`$,*

```math
P_{AB} = P_A P_B, \qquad D_{AB} = D_A + \overline{P}_A D_B, \qquad D_{A^{-1}} = -P_A D_A, \qquad D_{A B A^{-1} B^{-1}} = (1 - \overline{P}_B) D_A + (\overline{P}_A - 1) D_B.
```

   *In particular, any exactly retraced path $`X = W W^{-1}`$ yields $`p_* = 0`$ identically to **all** orders in $`\varepsilon`$ in the smooth limiting PDE (by uniqueness of reverse transport along $`u`$), whereas vanishing winding map and $`P_X = 1`$ do not.*
2. *(Three balanced reorderings of identical pieces and matched global zero-momentum budgets.) For any $`B > 0`$, denote the rectangle $`R(B, l): 0 \to B \to B + il \to il \to 0`$ and set*

```math
L = -\frac{\pi}{2 f(B)} > 0, \qquad A = R(B, L) R(B, -L), \qquad C = R(B, L) R(-B, -L),
```

```math
X_+ = A C A^{-1} C^{-1}, \qquad X_- = C A C^{-1} A^{-1}, \qquad X_0 = A C C^{-1} A^{-1}.
```

   *Use the same smooth monotone schedule on corresponding edges of $`A`$ and $`C`$, with all derivatives vanishing at the joints. The profiles of $`\lvert b\rvert, \phi, \lvert p'\rvert^2`$ then agree pointwise for these two blocks and also for their reversals. Since $`I`$ is even, all three orders give identical torus-integrated incoming energy, flux, and axial-charge profiles. Each path pairs every directed edge with its reverse, so each has **identically zero winding map** $`\nu \equiv 0`$ at every point outside the path, trivial permutations for all regular colours, and $`P_{X_\pm} = P_{X_0} = 1`$. Evaluating $`D_{R(B, l)}`$ across the four edges with the exact accumulated rotation factor $`\overline{P} = e^{if(B)l}`$ on the final vertical leg at $`b = 0`$ (verified and corrected in `packet_337/CORRECTION.md`) gives $`D_{R(B, l)} = (1 - e^{if(B)l})(H - G/f(B)) - ilc\,e^{if(B)l}`$ where $`c = f'(0) < 0`$, $`H = \int_0^B f'(x)\sqrt{I(0)/I(x)}\,dx`$, and $`G = f'(B)\sqrt{I(0)/I(B)}`$. Because the first rectangle of $`A`$ gives rotation $`i`$ and the second gives $`-i`$, the $`H, G`$ terms cancel identically: $`P_A = 1`$, $`D_A = -Lc(1 - i)`$, $`P_C = -1`$, and*

```math
D_{X_\pm} = \mp 2 L c (1 - i), \qquad D_{X_0} = 0, \qquad P_{X_\pm} = P_{X_0} = 1.
```

   *Choosing the neutral doubly traversed loop $`Y`$ ($`0 \to 1 \to 1 + i \to -1 + i \to -1 \to 0`$ twice, $`S_Y = 4`$, $`Q_Y = 0`$ for every $`\varepsilon`$, trivial regular-colour permutations) yields three distinct constant plateau shapes of the limiting characteristic problem ($`C_* = -8 L c > 0`$):*

```math
p_*^\pm = \mp C_*(1 + i)\varepsilon^2 + O(\varepsilon^3), \qquad p_*^0 = 0, \qquad \lvert M_3(b_*^\pm)\rvert = I(0) C_* \varepsilon^2 + O(\varepsilon^3) > 0.
```

   *Rescaling the slow-variable duration of $`Y`$ by $`E_Y/E_X`$ (identical across all three orders) leaves $`p_*`$ invariant under the limiting PDE while matching all three total global conserved budgets to $`(\mathcal{E}, \mathbf{P}, \mathbf{Q}) = (2 h E_X, 0, 0)`$.*

---

**Theorem 5.2 (Causally Separated Late Local Plateau Readout: Sign-Free Susceptibility Contrast and Signed Frame-Fixed Recovery):**
> [Line omitted in this extract.]

1. *(Sign-free susceptibility contrast without axis orientation.) Applying universal target rotation instructions $`p_* + i\eta g(\xi)`$ ($`\xi = t - t_0 - z`$, $`g`$ smooth compactly supported, rotating $`N`$ and $`V`$ consistently and forming $`\Pi`$ from $`\mathcal{L}_0`$) independently of $`p_*`$, let $`\delta`$ denote subtraction of the unprobed late solution. On a downstream slice where $`g' \neq 0`$, the amplitude-free, axis-orientation-free ratio*

```math
\mathcal{I} = \frac{\bigl(\delta\int_{T^2} q_3\bigr)^2}{\delta\int_{T^2}(e - j)} \longrightarrow I(b_*) \qquad (h \to 0)
```

   *satisfies (fixing small $`\varepsilon`$, then fixed $`\eta`$, then sufficiently small $`h`$, noting $`\frac{1}{2} I''(0) = I(0) c < 0`$)*

```math
\mathcal{I}_\pm - \mathcal{I}_0 = \frac{1}{2} I''(0) C_*^2 \varepsilon^4 + O(\varepsilon^5) + O_{\varepsilon,\eta}(h^2) = I(0) c C_*^2 \varepsilon^4 + O(\varepsilon^5) + O_{\varepsilon,\eta}(h^2) < 0.
```

2. *(Signed frame-fixed recovery.) Running two independent late conformal probes multiplying the stereographic coordinate by $`\exp[\pm d\,r(\xi) + i\eta g(\xi)]`$ ($`d > 0`$ small, $`r`$ compactly supported with $`r \equiv 1`$ on $`\mathrm{supp}\,g`$, $`r' = 0`$ at readout) and normalizing by $`2 I'(d)`$ on the unperturbed support yields*

```math
\mathcal{B} = \frac{\mathcal{I}(+d) - \mathcal{I}(-d)}{2 I'(d)} = b_* + O_d(b_*^3) + O_{\varepsilon,\eta,d}(h^2),
```

   *recovering both opposite signs $`b_*^\pm = \mp C_*\varepsilon^2 + O(\varepsilon^3)`$ in a shared frame.*

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Tables 10–12)

All benchmarks in Tables 10–12 are bound to `packet_337/raw/data.json` inside `PAPER_LXXXIX_PRIMARY_INPUTS.zip` and independently recomputed from scratch in pure stdlib Python by `verify_paper_lxxxix.py` (including pure-stdlib Chebyshev spectral RK4 characteristic evolution matching DOP853 on $`n = 8, \varepsilon = 0.02`$ to $`\le 4.43 \times 10^{-10}`$ on $`\pm 1`$ and $`\le 1.78 \times 10^{-16}`$ on $`0`$; $`B = 0.6`$, $`L \approx 6.49008381689`$, $`I(0) \approx 0.604400088964`$, $`c = f'(0) \approx -0.448488940654`$, $`C_* = -8 L c \approx 23.2858465263`$, late probe amplitude $`\eta = 0.07`$, conformal shift $`d = 0.2`$).

**Table 10.** Characteristic nonlinear collision plateau remnants $`(b_*, \phi_*)`$ and scaled ratios $`(b_*/\varepsilon^2, \phi_*/\varepsilon^2)`$ across all 3 orders $`(+1, -1, 0)`$ and all 7 amplitudes $`\varepsilon = 0.04/2^k`$ ($`k = 0, \dots, 6`$) at the finest grid $`(n, n_x) = (18, 64)`$ (`packet_337/raw/data.json`, `collisions`; $`P_{\mathrm{total}}`$ residual $`\le 7.184 \times 10^{-26}`$, $`D_{\mathrm{total}}`$ residual $`\le 2.014 \times 10^{-9}`$, closed-left residual $`\le 1.963 \times 10^{-17}`$, seam matching exact `0`, retraced $`X_0`$ residual $`\lvert p_*^0/\varepsilon^2\rvert \le 1.319 \times 10^{-11}`$, $`\varepsilon = 6.25 \times 10^{-4}`$ complex-modulus asymptotic error $`\lvert p_*^\pm/\varepsilon^2 \pm C_*(1 + i)\rvert \le 3.670 \times 10^{-2}`$ and Richardson extrapolation $`\le 1.344 \times 10^{-3}`$, with componentwise bounds $`\le 3.031 \times 10^{-2}`$ and $`\le 1.292 \times 10^{-3}`$).

| Order | $`\varepsilon`$ | $`b_*`$ | $`\phi_*`$ | $`b_*/\varepsilon^2`$ | $`\phi_*/\varepsilon^2`$ |
|---|---|---|---|---|---|
| `+1` | `0.04` | `-0.04421898582` | `-0.03676304063` | `-27.63686614` | `-22.97690039` |
| `+1` | `0.02` | `-0.009864296932` | `-0.009387744955` | `-24.66074233` | `-23.46936239` |
| `+1` | `0.01` | `-0.002379375049` | `-0.002343448412` | `-23.79375049` | `-23.43448412` |
| `+1` | `0.005` | `-0.0005874242285` | `-0.0005843175044` | `-23.49696914` | `-23.37270018` |
| `+1` | `0.0025` | `-0.0001461307615` | `-0.0001458267534` | `-23.38092183` | `-23.33228055` |
| `+1` | `0.00125` | `-3.645435649e-05` | `-3.64215691e-05` | `-23.33078816` | `-23.30980423` |
| `+1` | `0.000625` | `-9.104559135e-06` | `-9.100784937e-06` | `-23.30767138` | `-23.29800944` |
| `-1` | `0.04` | `0.03787157795` | `0.03233104764` | `23.66973622` | `20.20690478` |
| `-1` | `0.02` | `0.009231468933` | `0.00881562002` | `23.07867233` | `22.03905005` |
| `-1` | `0.01` | `0.002306890941` | `0.002273316677` | `23.06890941` | `22.73316677` |
| `-1` | `0.005` | `0.0005786855337` | `0.0005756853569` | `23.14742135` | `23.02741428` |
| `-1` | `0.0025` | `0.0001450559047` | `0.0001447573511` | `23.20894476` | `23.16117618` |
| `-1` | `0.00125` | `3.632101323e-05` | `3.628852995e-05` | `23.24544847` | `23.22465917` |
| `-1` | `0.000625` | `9.087952188e-06` | `9.08419586e-06` | `23.2651576` | `23.2555414` |
| `0` | `0.04` | `-4.423545e-17` | `-5.962653e-17` | `-2.7647e-14` | `-3.7267e-14` |
| `0` | `0.02` | `8.326673e-17` | `-2.956768e-17` | `2.0817e-13` | `-7.3919e-14` |
| `0` | `0.01` | `-9.714451e-17` | `1.579519e-17` | `-9.7145e-13` | `1.5795e-13` |
| `0` | `0.005` | `2.081668e-17` | `5.733070e-17` | `8.3267e-13` | `2.2932e-12` |
| `0` | `0.0025` | `-7.372575e-18` | `2.756225e-17` | `-1.1796e-12` | `4.4100e-12` |
| `0` | `0.00125` | `-6.505213e-19` | `-2.059544e-17` | `-4.1633e-13` | `-1.3181e-11` |
| `0` | `0.000625` | `4.553649e-18` | `1.536191e-19` | `1.1657e-11` | `3.9326e-13` |

**Table 11.** Causally separated late local probe susceptibility $`\mathcal{I}`$, background-subtracted contrast $`\mathcal{I} - I(0)`$, and signed conformal reading $`\mathcal{B}`$ ($`d = 0.2`$, $`\eta = 0.07`$) at $`\varepsilon = 0.02`$, $`(n, n_x) = (18, 64)`$ (`packet_337/raw/data.json`, `late`; late flux and power residuals $`\le 3.990 \times 10^{-17}`$, ratio identity exact `0`, even contrast vs. $`I(0) c b_*^2`$ absolute residual $`\le 9.873 \times 10^{-10}`$, signed reading vs. $`b_*`$ absolute residual $`\le 7.047 \times 10^{-7}`$, control contrast $`\le 3.997 \times 10^{-15}`$).

| Order | $`b_*`$ | $`\mathcal{I}`$ | Contrast $`\mathcal{I} - I(0)`$ | Signed reading $`\mathcal{B}`$ |
|---|---|---|---|---|
| `+1` | `-0.009864296932` | `0.604373714` | `-2.637e-05` | `-0.009863592324` |
| `-1` | `0.009231468933` | `0.6043769894` | `-2.310e-05` | `0.009230891415` |
| `0` | `8.326673e-17` | `0.604400089` | `3.997e-15` | `-1.584e-15` |

**Table 12.** Characteristic/torus grid refinement and matched-momentum budgets at $`\varepsilon = 0.02`$ across $`(n, n_x) \in \{(8, 24), (12, 40), (18, 64)\}`$ (`packet_337/raw/data.json`, `metric`, `budgets`, `collisions`; $`(18, 64)`$ torus-vs-colour metric mismatch $`\le 1.266 \times 10^{-14}`$, matched-momentum residual exact `0`, $`Y`$ charge neutrality $`\le 6.939 \times 10^{-18}`$, complex-modulus refinement step $`(12, 40) \to (18, 64)`$ across all 21 collision cases $`\le 8.329 \times 10^{-10}`$).

| $`n`$ | $`n_x`$ | $`C_* = -8 L c`$ | $`E_X`$ | $`E_Y`$ | $`Y`$ duration scale $`E_Y/E_X`$ | Max refinement $`\Delta(p_*/\varepsilon^2)`$ |
|---|---|---|---|---|---|---|
| `8` | `24` | `23.2858465289` | `622.919594357` | `0.00631118186946` | `1.01316155835e-05` | — |
| `12` | `40` | `23.2858465264` | `622.919594303` | `0.00631118186946` | `1.01316155844e-05` | `2.317e-08` |
| `18` | `64` | `23.2858465263` | `622.919594303` | `0.00631118186946` | `1.01316155844e-05` | `8.329e-10` |

---

## 6. Tier III — Exclusions, Negative Controls, Sealed Corrections, and `OPEN` Ledger

In strict accordance with the three-tier archival standard, every excluded interpretation, negative control, sealed mid-run correction, and remaining open boundary across Packages 334–337 is stated verbatim in scope without softening:

### 6.1 Exclusions, Negative Controls, and Sealed Mid-Run Corrections
- **Package 334 (`packet_334/REJECTED.md` & `packet_334/CORRECTION.md`):**
  1. *Total replacement without current specification rejected:* total work labels $`M = M_0 + M_1`$ turn over completely across $`[-L, L]`$, whereas under $`\lvert U\rvert \le u < aL`$ a positive fraction of internal $`w_1`$ labels remains inside throughout passage; no identical-object principle is used.
  2. *Self-assembly or external-flux necessity for the breather rejected:* setting $`\delta = 0`$ preserves the breather autonomously; unidirectional label turnover requires incident flux, and spontaneous assembly of $`W_1 > 0`$ from pure $`w_1 = 0`$ fronts is excluded by $`w_1 \ge 0`$ conservation in 1D.
  3. *State identification from $`(h, p)`$ alone rejected:* identical $`(h, p)`$ everywhere and identical asymptotic free-wave inputs do not distinguish the breather from an equatorial control ($`w_1 \equiv 0`$) or a shifted breather ($`X \mapsto X - X_0`$).
  4. *Sealed mid-run correction (`packet_334/CORRECTION.md`):* the initial draft of `BEND.md` at `477cedc3b` erroneously used $`b^2 = h_0^2/(1 + f'^2) - 1`$ when $`\Pi \perp N_r`$, which immediately failed the $`d = 1`$ zero control ($`-0.08364`$ at $`n = 384`$ instead of $`0`$, preserved in `packet_334/raw/data.json` `rejected`). Correcting to $`b^2 = h_0^2 - 1 - f'^2`$ restored the $`d = 1`$ zero control to $`\le 2.108 \times 10^{-28}`$ while leaving Theorems 2.1 and 2.2 intact.
  5. *No long-time 3D localization or irreversible radiation claimed:* short-time expansions $`O(t^2)`$ and $`O(t^6)`$ establish immediate visibility loss of $`h = h_0, \mathbf{p} = 0`$ on $`\mathbb{R}^d`$ ($`d \in \{2, 3\}`$) only; they do not establish long-time decay rates or apply on a periodic torus.
- **Package 335 (`packet_335/REJECTED.md`):**
  1. *Universal local-cycle $`2\pi/a`$ quantization refuted:* the paired family of Theorem 3.2 tunes $`J`$ continuously across $`[-\mathcal{P}/5, +\mathcal{P}/5]`$; $`aJ = 2\pi\ell`$ holds only under global asymptotic-rotor phase matching of an isolated pass.
  2. *Zero window-budget change does not fix $`J`$ or axial flux:* the proof of zero closed-cycle axial flux relies on vanishing internal flux at spatial infinity in $`(T, X)`$ on the open line and does not carry over to a periodic ring.
  3. *External rotor revolutions do not count internal breather cycles:* in Theorem 3.2 the external rotor completes two full revolutions per single internal breather cycle, and matching field arrows without conjugate momentum is insufficient.
  4. *Coarse-grid quadrature artifact documented:* $`n = 16`$ Gauss–Legendre nodes per panel produced a spurious axial-charge residual $`0.1592`$ and severely overestimated sampled node $`\min D`$, both eliminated cleanly at $`n \in \{128, 256\}`$ and checked against the exact analytic center minimum.
  5. *Breather does not generate throughput $`J`$ (equatorial control):* the equatorial control $`N_0`$ with identical inputs $`(b, c)`$ carries the exact same section throughput $`J`$ when the breather vanishes (with different axial charge $`Q`$); equal global budgets are therefore compared across members of the paired breather family, not against $`N_0`$.
- **Package 336 (`packet_336/REJECTED.md`):**
  1. *Probe rotation determined by sheet-exchange parity refuted:* changing $`\tau \mapsto -\tau`$ flips $`\sin\gamma`$ while preserving the entire regular-colour permutation map and critical-colour set.
  2. *Sheet exchange as a Noether-charge unit refuted:* both exchange outcomes occur at $`Q = 0`$ with identical torus-integrated current histories, and the sign of nonzero $`Q`$ varies independently via $`\lambda = \pm 1`$ (continuously with $`L`$).
  3. *Material-carrier swap and universal invisibility rejected:* sheet numbering is arbitrary without an initial convention and breaks down at critical colours; conversely, within the known wave class, time-resolved $`M_3(t)`$ and $`\int q_3`$ reconstruct the path and exchange parity, so equality of one linear-probe projection does not imply equality of all experiments.
  4. *No persistent emptied-section memory or finite-frequency off-symmetry evolution claimed:* an isolated wave returns cleanly, and the probe reads during interaction while carrying the signal away.
- **Package 337 (`packet_337/REJECTED.md` & `packet_337/CORRECTION.md`):**
  1. *Sealed mid-run sign correction (`packet_337/CORRECTION.md`):* commit `d73e4116d` initially dropped the accumulated rotation factor $`\overline{P} = e^{if(B)l}`$ on the final vertical leg at $`b = 0`$, predicting $`+23.29`$ instead of $`-23.29`$ for $`b_*/\varepsilon^2`$ at $`B = 0.6`$. Direct characteristic integration immediately exposed the opposite sign ($`-23.38`$ at $`\varepsilon = 0.0025`$), leading to the verified correction in `76d2147f1`.
  2. *Zero winding map plus $`P_X = 1`$ does not enforce collision transparency:* exact retracing $`X = W W^{-1}`$ is strictly stronger than vanishing winding map plus trivial linear transmission.
  3. *Degenerate-section shape storage without trapped work or arbitrary-time stability:* the plateau remnant stores shape in the degenerate static torus family with $`O(h^4)`$ residual work density; no persistent nonzero trapped work or infinite-time stability uniform in $`h`$ is proved.
  4. *Equal global budgets do not mean identical initial trajectories:* the three orders differ in intermediate path history, and at $`b_0 = 0`$ reading the sign requires a shared pole orientation (whereas the even contrast $`\mathcal{I}_\pm - \mathcal{I}_0 < 0`$ does not).
  5. *Ideal-plateau and characteristic-PDE scope:* ideal-plateau late measurements and characteristic-PDE grid refinement verify the adiabatic reduced system and must not be conflated with a full `3+1D` $`S^2`$ PDE simulation at fixed finite pulse length; full-PDE agreement enters strictly in the controlled limit order of Theorem 5.2.

### 6.2 Complete `OPEN` Ledger (Table 13)

**Table 13.** Verbatim-scope `OPEN` ledger consolidating all `12` open problems across sealed Packages 334–337 (`packet_334..337/OPEN.md`, all four bundled verbatim inside `PAPER_LXXXIX_PRIMARY_INPUTS.zip`).

| ID | Pkg | Archive Source | Concise Pure-PDE Open Problem Statement | Status |
|---|---|---|---|---|
| `OPEN-334.1` | 334 | `packet_334/OPEN.md` | For a wide transversely cut off preparation of the $`O(t^6)`$ velocity-varying class, measure $`W_0`$ in the moving core after boundary-signal arrival, separating local generation, returning flux, and outgoing front work, and determine whether a positive $`W_1`$ fraction persists at the center. | `OPEN` |
| `OPEN-334.2` | 334 | `packet_334/OPEN.md` | Determine whether a different separately conserved positive work current exists in $`d \in \{2, 3\}`$ that survives transverse rearrangement while agreeing with the 1D splitting in a central cylinder (only $`w_1 = a(q_* - q)`$ with zero exterior flux is excluded). | `OPEN` |
| `OPEN-334.3` | 334 | `packet_334/OPEN.md` | Determine what survives of local return and label turnover when the incident wave carries nonzero internal work $`w_1 > 0`$ altering the internal wave map $`n(T, X)`$, and quantify sensitivity to non-integer phase shifts. | `OPEN` |
| `OPEN-335.1` | 335 | `packet_335/OPEN.md` | Allow incident waves with nonzero $`w_1`$ modifying $`n(T, X)`$ and test whether at least the first variation of $`\mathcal{S}_R`$ persists under local-clock return and nonzero angular flux at infinity, measuring vector-flux differences across $`X`$ heights and checking whether $`W_1 = -a\,d\mathcal{S}_\infty/d\mathcal{P}`$ extends beyond the breather family. | `OPEN` |
| `OPEN-335.2` | 335 | `packet_335/OPEN.md` | Establish throughput bounds on $`J`$ for general internal cycles when one characteristic rapidity vanishes (where the smooth coordinate chart with $`b, c > 0`$ breaks down). | `OPEN` |
| `OPEN-335.3` | 335 | `packet_335/OPEN.md` | Determine the behavior of intrinsic cycle action for transversely finite preparations after arrival of signals from the transverse boundary (no long-time 3D memory conclusion follows from the 1D strip). | `OPEN` |
| `OPEN-336.1` | 336 | `packet_336/OPEN.md` | Test whether a different free wave distinguishes the two first-block orientations ($`\sigma = \pm 1`$) despite zero limiting phase $`\gamma = 0`$, starting with finite-frequency inversion-odd variations outside the quarter-turn symmetry sector compared against a pair sharing all regular-colour permutations. | `OPEN` |
| `OPEN-336.2` | 336 | `packet_336/OPEN.md` | Determine whether an internal field process leaves a stable binary imprint after interaction for a colour region with fixed positive regularity margin $`\delta > 0`$ (uniform continuity fails only as $`\delta \downarrow 0`$). | `OPEN` |
| `OPEN-336.3` | 336 | `packet_336/OPEN.md` | Extend the degree-two elliptic wave construction beyond the fixed periodic torus to an open transverse plane, free period selection, and long-time stability against general 3D perturbations. | `OPEN` |
| `OPEN-337.1` | 337 | `packet_337/OPEN.md` | Vanish the oriented winding map of **both** colliding waves ($`S_Y = 0`$ as well as $`\nu_X \equiv 0`$, killing the $`O(\varepsilon^2)`$ remnant) and identify the leading higher-order collision term capable of leaving a measurable plateau shape when both linear transmissions are trivial. | `OPEN` |
| `OPEN-337.2` | 337 | `packet_337/OPEN.md` | Quantify the admissible evolution duration at fixed readout accuracy (uniform threshold of $`h`$ in $`\varepsilon`$), beyond fixed slow-time intervals, without symmetry restriction, and on an open transverse plane. | `OPEN` |
| `OPEN-337.3` | 337 | `packet_337/OPEN.md` | Determine whether the plateau remnant can be read out when late local probe preparation is forbidden and an externally launched probe along $`z`$ must first cross one of the departed fronts, separating the front crossing from the plateau shift under purely initial-slice preparation. | `OPEN` |

---
