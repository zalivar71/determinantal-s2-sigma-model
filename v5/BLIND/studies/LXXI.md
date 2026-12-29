# Study LXXI

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, and Verification Architecture

All dynamical, variational, spectral, and topological results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$) with fixed parameter $`\alpha \ge 0`$:

```math
\mathcal{L}_\alpha(N, \partial N) = F_\alpha(1) - F_\alpha(D), \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha} = l\sqrt{D} + \beta D, \qquad \beta = \frac{\alpha}{1 + 2\alpha} \in \bigl[0, \tfrac{1}{2}\bigr), \qquad l = 1 - 2\beta,
```

where $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ is a smooth unit-vector field and the tangent-plane determinant is

```math
D = \det_{\tan}\!\left(I + \sum_{i=1}^3 N_i N_i^{\mathsf{T}} - N_t N_t^{\mathsf{T}}\right) = -\det(\eta + dN^{\mathsf{T}} dN) > 0.
```

Writing $`G = I + V V^{\mathsf{T}}`$ ($`V = (N_x, N_y, N_z)`$) and $`M = 2 F'_\alpha(D)\,\mathrm{adj}(G - u u^{\mathsf{T}})`$ ($`u = N_t`$, in Sections 3–4 time is denoted $`\tau`$ whenever $`t`$ denotes the asymptotic length scale $`\beta^{1/4}/\sqrt{r}`$), the canonical momentum, energy (work) density, momentum / energy-flux density, Noether $`SO(3)`$ charge density, and spatial angular current are

```math
\Pi = 2 F'_\alpha(D)\,\mathrm{adj}(G)\,u, \qquad e = \Pi \cdot u - \mathcal{L}_\alpha, \qquad S_i = p_i = -\Pi \cdot N_i, \qquad \mathbf{q} = N \times \Pi, \qquad \mathbf{j}_i = -N \times M N_i,
```

while the pullback of the unit-sphere area 2-form $`\omega = \frac{1}{2} N \cdot (dN \times dN)`$ ($`\int_{S^2}\omega = 4\pi`$) gives the exact closed 2-form $`F_{\mu\nu} = N \cdot (N_\mu \times N_\nu)`$ with spatial axial vector $`B = (F_{yz}, F_{zx}, F_{xy})`$ ($`\mathrm{div}\,B = 0`$ identically) and transverse Jacobian $`j = \xi = F_{xy} = B_z`$.

Throughout this monograph, three epistemic tiers are strictly separated:
- **Tier I (Exact Continuum Theorems, Theorems 2.1–5.2):** Every inequality, compactness theorem, classification theorem, topological obstruction, and exact PDE solution is derived from scratch strictly inside unmodified $`\mathcal{L}_\alpha`$ with complete hypotheses, explicit limit orders, and exact domain boundaries.
> [Line omitted in this extract.]
- **Tier III (Exclusions, Negative Controls, and `OPEN` Ledger, Section 6 & Table 15):** Every rejected hypothesis, failed coarse mesh, negative control, and open dynamical or variational problem across Packages 262–265 is recorded transparently with verified `packet_262..265/` archive paths inside `PAPER_LXXI_PRIMARY_INPUTS.zip`.

---

<a id="p262"></a>
## 2. Transverse Concentration, Free-Shape Crossover, and Free-Return Fluxes (Package 262)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Helical-Rotor Reduced Budget, Latitude Diffeomorphism, Single-Sheet Obstruction, Polar-Cap Concentration, and Conformal-Kernel Crossover).**
*Consider smooth Cauchy data $`(N, \Pi)`$ with $`D > 0`$ on a flat transverse torus $`X`$ of physical area $`A > 0`$ (shortest non-zero period $`H`$) and longitudinal period $`L > 0`$ (or on $`\mathbb{R}^2`$ with constant equatorial limit), carrying positive transverse degree $`d = (4\pi)^{-1}\int_X j > 0`$ ($`j = N \cdot (N_x \times N_y)`$). Fix a reference helical equatorial rotor $`N_{\mathrm{h}} = R_3(\omega t - k z) e_1`$ ($`k L \in 2\pi\mathbb{Z}`$, $`0 < r^2 = \omega^2 - k^2 < 1`$, $`\omega > 0`$, $`b = 1 - r^2`$, $`s = \sqrt{b}`$, $`v = k/\omega`$, $`a = \omega - v k`$, $`q_{\mathrm{h}} = \omega(l/\sqrt{b} + 2\beta)`$, $`p_{\mathrm{h}} = k q_{\mathrm{h}}`$), and define the reduced excess cost per unit longitudinal length*

```math
\mathcal{B} = \frac{1}{L}\int \bigl[e - v p_z - a q_3 - F_\alpha(b) + F_\alpha(1)\bigr]\,d^3 x - 4\pi d.
```

*(When total vectors $`\mathbf{Q}, \mathbf{P}`$ equal those of $`N_{\mathrm{h}}`$, $`\mathcal{B}`$ is the exact energy excess per unit length above the rotor and $`4\pi d`$.) Then:*

1. *(Pointwise supporting tangent and uniform lower bound.) Because $`\mathcal{L}_\alpha`$ is strictly convex in $`u = N_t`$ on the admissible ellipse $`D > 0`$, evaluating the supporting Legendre tangent at $`u_* = -v N_z + a K`$ ($`K = e_3 \times N`$) gives $`e - v p_z - a q_3 \ge F_\alpha(D_*) - F_\alpha(1)`$ with $`D_* = \det[C + V_\perp V_\perp^{\mathsf{T}} + (1 - v^2)(N_z + k K)(N_z + k K)^{\mathsf{T}}]`$, $`C = I - r^2 K K^{\mathsf{T}} \ge b I`$. Setting $`c = \sqrt{b + r^2 N_3^2}`$, $`R = \sqrt{\det(C + V_\perp V_\perp^{\mathsf{T}})} \ge c + \lvert j\rvert`$, and $`\delta = R - c - j \ge 2 j_- \ge 0`$, every term is pointwise non-negative and*

```math
\mathcal{B} + 8\pi\beta d \ge \frac{1}{L}\int_0^L B_X\,dz, \qquad B_X = \int_X \bigl[l(\delta + c - \sqrt{b}) + \beta(R^2 - b)\bigr]\,dx\,dy.
```

   *At $`\lambda = \beta^{1/4}`$ and small $`\beta`$, combining $`\frac{1}{2} l r^2 N_3^2 + \beta j^2`$ with $`\int\lvert N_3 j\rvert \ge 2\pi d`$ gives the shape-uniform floor $`\mathcal{B} \ge 2\pi d\sqrt{2 l}\,r\lambda^2 - 8\pi\beta d`$.*
2. *(Exact latitude diffeomorphism and almost-conformality.) On any slice, define the smooth sphere diffeomorphism $`N = \Psi(m)`$ preserving longitude and mapping latitude $`h = N_3`$ via*

```math
\mathrm{atanh}\,m_3 = \int_0^h \frac{\sqrt{b + r^2\tau^2}}{1 - \tau^2}\,d\tau = \mathrm{atanh}(h/c) - r\,\mathrm{atanh}(r h/c).
```

   *Then $`d\Psi\,d\Psi^{\mathsf{T}} = \sigma C`$ with $`\sigma = (1 - h^2)/[c^2(1 - m_3^2)]`$, $`j = c\sigma J`$ ($`J = m \cdot (m_x \times m_y)`$), and $`U = m_x + m \times m_y`$ satisfies $`\sigma c^2\lvert U\rvert^2 = R^2 - (c + j)^2 = \delta(2 c + 2 j + \delta)`$. Whenever $`B_X \le M\lambda^2`$, constants $`C_0(M, r, d)`$ yield*

```math
\int m_3^2 + \int J_- + \int\delta \le C_0\lambda^2, \qquad \int J^2 \le \frac{C_0}{\lambda^2}, \qquad \lvert U\rvert \le C_0\bigl[\sqrt{\delta}(1 + \sqrt{\lvert J\rvert}) + \delta\bigr], \qquad \lvert dm\rvert \le \lvert U\rvert + \sqrt{2\lvert J\rvert}.
```

3. *(Single-sheet obstruction and wide-domain polar-cap concentration at fixed $`0 < r < 1`$, $`\beta \downarrow 0`$.) On a disk of radius $`S \le 1`$ with $`S/\lambda \to \infty`$, bounded $`\int\lvert J\rvert`$, and boundary image length and maximum height $`O(\lambda/S)`$, closing the boundary to an equatorial constant cannot produce degree $`1`$: the oriented inverse-coordinate sum $`f_\lambda(p) = (Z(p) - C_\lambda)/\lambda = (i/\lambda)\int\eta_p(m) U\,dx\,dy`$ converges strongly in $`L^1(S^2)`$ to $`f = B/w + g`$ ($`g \in W^{1,2}(S^2; \mathbb{C})`$) with non-negative Jacobian $`\mathcal{J}_f \ge 0`$ satisfying $`0 < \int p_3^2\mathcal{J}_f\,d\Omega < \infty`$, which forces $`B = 0`$ (ruling out the logarithmic pole divergence) and hence $`\int_{S^2}\mathcal{J}_f\,d\Omega = 0`$, a contradiction. Consequently, on any wide flat torus ($`H/\lambda \to \infty`$) or the plane with constant equatorial limit, at fixed $`0 < r < 1`$ and $`\beta \downarrow 0`$, no degree-$`1`$ sequence satisfies $`B_X \le M\lambda^2`$, whereas on wide domains accommodating fixed physical disks degree $`2`$ achieves $`\Theta(\lambda^2)`$ (`BUILD`: conformal disk $`w = \chi(\lvert\zeta\rvert)(t/\zeta)^d`$ at $`t = \lambda`$ gives $`\mathcal{B}_{\Omega=\omega} \le C(t^2[1 + \mathbf{1}_{d=1}\lvert\log t\rvert] + \beta/t^2)`$, with exact $`d = 1`$ logarithmic coefficient $`2\pi r^2/b^{3/2}`$ in the root-height integral):*

```math
\inf_{d=2}\mathcal{B} = \Theta(\sqrt{\beta}), \qquad \frac{\inf_{d=1}\mathcal{B}}{\sqrt{\beta}} \longrightarrow +\infty.
```

   *For every $`d = 2`$ slice with $`B_X \le M\lambda^2`$, all positive-degree components above the polar caps $`\lvert m_3\rvert \ge 1/2`$ lie inside a single disk of radius $`C(M, r)\lambda`$ (cannot separate even at a scale vanishing more slowly than $`\lambda`$). If $`\mathcal{B} \le M_0\lambda^2`$, the longitudinal fraction where $`B_X > M\lambda^2`$ is at most $`(M_0 + 8\pi d\lambda^2)/M`$, and along any smooth time evolution preserving $`E, \mathbf{P}, \mathbf{Q}, d`$ with $`D > 0`$, this concentration bound persists at every instant.*
4. *(Conformal-kernel crossover at fixed $`r > 0`$, $`\beta \downarrow 0`$.) Compare all positive-conformal planar degree-2 kernels $`v = 1/w = Z^2 - B`$ ($`B \in \mathbb{C}`$, scaled by $`u\lambda`$, cut off at fixed physical radius) against two separated exponential strips ($`w = \exp[(x - x_1 + i y)/(u\lambda)]`$ and its spatial inversion on a thin torus of fixed area $`A`$ and short period $`2\pi u\lambda`$). Using $`H_* = \frac{1}{2}\int m_3^2`$, $`T_* = \int J_0^2`$, every planar conformal double obeys $`H_*(B)/H_*(0) \ge (1 + 2\lvert B\rvert/\pi)^{-1}`$, $`T_*(B)/T_*(0) \ge \max(1, 16\lvert B\rvert/(3\pi))`$, hence $`H_*(B) T_*(B) \ge \frac{8}{11} H_*(0) T_*(0) = 16\pi^4/11`$ (minimum of the lower bound at $`\lvert B\rvert = 3\pi/16`$), while one strip has $`H_* = \pi, T_* = 8\pi/3`$. By $`r^2 H_* \le H_r \le r^2 s^{-3} H_*`$ and $`e^{-4(1-s)} T_* \le T_r \le s^{-2} T_*`$, the squared leading-cost ratio of two separated strips to any wide conformal double is at most*

```math
\frac{22}{3\pi^2}\,\frac{e^{4(1 - s)}}{s^5}, \qquad s = \sqrt{1 - r^2},
```

   *which is strictly less than $`1`$ for every $`0 < r \le 1/5`$ (at $`r = 3/5`$ this bound exceeds $`1`$ and does not decide the finite-$`r`$ comparison).*

**Theorem 2.2 (Joint-Limit Free-Shape Crossover, Optimal Period Scale, Pointwise Flux–Fibre Orthogonality, and Open-Space / Infinite-Volume Boundaries).**
*Consider the joint limit $`r \downarrow 0`$, $`t = \beta^{1/4}/\sqrt{r} \downarrow 0`$, $`\beta = r^2 t^4 = o(r^2)`$, $`\mathcal{E} = r^2 t^2 = r\sqrt{\beta}`$, with fixed or lower-bounded transverse area $`A > 0`$ and $`k = 0, \omega = r`$ (lower bounds also hold at arbitrary $`k`$ under the reduced budget $`\mathcal{B}`$):*

1. *(Unconditional wide-vs-narrow crossover across all smooth degree-2 maps.) For every sequence of smooth degree-2 data on wide flat tori ($`H/t \to \infty`$) at any longitudinal period $`L`$, local $`W^{1,4}`$ compactness of $`m`$ in units of $`t`$ extracts a non-constant holomorphic rational map $`M : \mathbb{C} \cup \{\infty\} \to S^2`$ with weak-$`L^2`$ Jacobian convergence $`J \rightharpoonup J_M`$ and finite $`\int_{\mathbb{R}^2}(\frac{1}{2} M_3^2 + J_M^2)`$, forcing degree $`2`$, equatorial infinity, and double zero $`1/w = Z^2 - B`$. Therefore*

```math
\liminf \frac{\mathcal{B}}{\mathcal{E}} \ge \frac{8\pi^2}{\sqrt{11}} \ge 23.80638154.
```

   *Conversely, allowing the torus shape to vary at fixed area $`A`$ ($`2 D_0 = A/(2\pi u^2 t^2)`$), the exact periodic meromorphic closure*

```math
V(Z) = -1 + \sum_{j \in \mathbb{Z}} \left[\tanh\!\left(\frac{Z - 2 j D_0}{2}\right) - \tanh\!\left(\frac{Z - D_0 - 2 j D_0}{2}\right)\right], \qquad w = \frac{1 + V}{1 - V},
```

   *has exact degree $`2`$, satisfies $`V(D_0 - Z) = V(Z)`$ and real reflection symmetry, approximates $`\exp Z`$ and its inversion to $`O(e^{-D_0/2})`$ on the two halves with exact $`\delta = 0`$ (zero cutoff loss even at arbitrarily small $`r`$), restores exact total budgets $`\mathbf{Q}, \mathbf{P}`$ via a uniform initial angular-rate shift of penalty $`O(r^2 t^4/A) = o(\mathcal{E})`$, and achieves at optimal $`u_s = (8/3)^{1/4}`$*

```math
\limsup \frac{\mathcal{B}}{\mathcal{E}} \le 4\pi\sqrt{\frac{8}{3}} \le 20.52079729 < 23.80638154 \le \frac{8\pi^2}{\sqrt{11}}.
```

   *Moreover, overly thin tori ($`H/t \to 0`$ at lower-bounded $`A`$) cannot even keep $`\mathcal{B}/\mathcal{E}`$ bounded (cutting along short circles into strips of axial length $`[1, 2]`$ forces zero degree on a regular north-cap value outside excluded small caps). Hence every sequence asymptotically beating the wide lower bound selects shortest period $`H = \Theta(t)`$. (Package 262 alone does not decide whether two separated units or a single bound map wins inside the optimal narrow torus; that question is resolved in Section 3.)*
2. *(Pointwise flux–fibre orthogonality and open-space ring contraction.) On every smooth field, Lorentz symmetry gives $`\mathcal{L}_{N_i} \cdot u = -\Pi \cdot N_i = p_i`$, while $`dN(B) = 0`$ identically at every point; hence*

```math
p \cdot B = 0
```

   *pointwise everywhere (forbidding energy flux along a regular colour fibre's own tangent; normal pattern velocity $`u + dN\,v_n = 0, v_n \perp B`$ satisfies $`p \cdot v_n = \Pi \cdot u \ge 0`$). In open $`\mathbb{R}^3`$ approaching a transversely uniform background outside a compact set, $`dF = 0`$ forces zero net flux of $`B`$ through every complete plane. Wrapping a centrally symmetric degree-2 disk around a circle of radius $`R_0`$ larger than the disk radius ($`x = \rho - R_0, y = z, u = \omega K`$) closes all fibres into unlinked coaxial circles ($`H = 0`$) with exact reduced cost $`2\pi R_0(8\pi + \mathcal{B}_{\mathrm{disk}})`$, strictly decreasing as $`R_0`$ shrinks at fixed cross-section; the unweighted $`p_y`$ vanishes by inversion so $`\partial_{R_0} P_y = 0`$, and the $`Q_3`$ shift is compensated on a distant volume $`V`$ with $`O((\Delta Q_3)^2/V)`$ penalty and zero momentum.*
3. *(Infinite-volume finite-charge degeneracy and degree-zero opposite charges.) Keeping finite total $`\mathbf{Q}`$ per length at $`k = 0`$ while sending both transverse periods to $`\infty`$ sends $`r \to 0`$: at any fixed $`\beta \ge 0`$, the quiet transverse infimum is $`4\pi d`$ for both single and double profiles (via conformal disks with $`t \to \infty, S \gg t`$), so the infimum gap vanishes. At $`\beta = 0`$ and fixed $`r`$, shrinking disks $`t \downarrow 0`$ likewise collapses the gap on a fixed torus. Independently, two opposite axial-charge excesses $`\pm q`$ require no degree-2 cover: perturbing $`\Pi = \Pi_{\mathrm{h}} \pm q f_V K`$ in two disjoint windows ($`\int f_V = 1, \int f_V^2 = O(1/V)`$) at fixed $`N`$ preserves all total budgets with $`d = 0`$ and excess cost $`O(q^2/V)`$.*

### Tier II — Primary-JSON Verified Certificates (Package 262)

**Table 1.** Conformal Disk and Strip Trial Integrals on the Helical Rotor (`packet_262/raw/cores.json`: fine quadrature $`N = 12`$, `angle = 64` at $`k = 0`$, $`\beta = 2^{-4 n}`$, $`\lambda = \beta^{1/4}`$, showing $`\int j`$, root-height excess $`H/\lambda^2`$, $`\beta`$-excess $`T/\lambda^2`$, charge excess $`\Delta Q_3/\lambda^2`$, $`\min D`$, and worst coarse-vs-fine relative grid difference across the four integrals; the helical $`k = 0.8`$ runs in `cores.json` match $`k = 0`$ in $`\int j, H, T, \min D`$ and obey exact charge ratio $`0.6\,\Delta Q_3(k = 0.8) = \Delta Q_3(k = 0)`$ with true relative error $`\le 2.756 \times 10^{-16}`$; the $`d = 1`$ height increment between $`n = 8`$ and $`n = 10`$ divided by $`\log 4`$ is `4.417758391` vs. exact analytical logarithmic coefficient $`2\pi(0.6)^2/(0.8)^3 = 4.417864669`$).

| $`n`$ | Map | $`r`$ | $`\int j`$ | $`H`$ | $`T`$ | $`\Delta Q_3/\lambda^2`$ | $`\min D`$ | Mesh Diff. |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `4` | `disk 1` | `0.6` | `12.50548542` | `8.753162586` | `17.96013082` | `-36.1123012` | `0.6725778441` | `5.635668675e-10` |
| `4` | `disk 2` | `0.6` | `25.13226187` | `1.370960056` | `77.58929547` | `-5.455237656` | `0.6400000001` | `8.514524256e-06` |
| `4` | `disk 2` | `0` | `25.13235774` | `0` | `78.95683521` | `0` | `1` | `2.304855285e-05` |
| `4` | `strip` | `0.6` | `12.56637061` | `1.624394175` | `7.991698092` | `-6.402420741` | `0.64` | `2.639650486e-09` |
| `6` | `disk 1` | `0.6` | `12.56253754` | `14.84056294` | `17.97181416` | `-62.12612833` | `0.6420254426` | `4.975804767e-10` |
| `6` | `disk 2` | `0.6` | `25.13273936` | `1.379090878` | `77.61324901` | `-5.57744491` | `0.6400000017` | `4.461510849e-06` |
| `6` | `disk 2` | `0` | `25.13273973` | `0` | `78.95683521` | `0` | `1.000000002` | `4.20412991e-06` |
| `6` | `strip` | `0.6` | `12.56637061` | `1.624443556` | `8.003650559` | `-6.446281605` | `0.6400000004` | `2.635160145e-09` |
| `8` | `disk 1` | `0.6` | `12.56613094` | `20.96266956` | `17.97256202` | `-88.27362365` | `0.6401266461` | `1.693969541e-09` |
| `8` | `disk 2` | `0.6` | `25.13274122` | `1.379596626` | `77.6147482` | `-5.585080056` | `0.6400000079` | `1.111253121e-05` |
| `8` | `disk 2` | `0` | `25.13274122` | `0` | `78.9568352` | `0` | `1.000000008` | `3.086424066e-05` |
| `8` | `strip` | `0.6` | `12.56637061` | `1.624443748` | `8.004400059` | `-6.449019659` | `0.6400000068` | `2.634879252e-09` |
| `10` | `disk 1` | `0.6` | `12.56635563` | `27.08698311` | `17.97260886` | `-114.4296087` | `0.6400079204` | `1.199693171e-09` |
| `10` | `disk 2` | `0.6` | `25.13274123` | `1.379628226` | `77.61484191` | `-5.58555724` | `0.64` | `1.738606951e-06` |
| `10` | `disk 2` | `0` | `25.13274123` | `0` | `78.95683521` | `0` | `1` | `1.605274696e-06` |
| `10` | `strip` | `0.6` | `12.56637061` | `1.624443749` | `8.004446913` | `-6.449190775` | `0.6400001082` | `2.634861793e-09` |

**Table 2.** Exact Periodic Meromorphic Closure Convergence in the Joint Limit (`packet_262/raw/period.json`: first half of the $`\tanh`$-pair series with paired indices $`-4 \dots 4`$ at $`D_0 \in \{8, 16, 24\}`$, fine grid $`N = 8, M = 32`$ vs. coarse $`N = 4, M = 16`$, converging to exact single-strip integrals $`(4\pi, \pi, 8\pi/3)`$; leading separated-pair upper bound $`4\pi\sqrt{8/3} \le 20.52079729`$ vs. wide-domain lower bound $`8\pi^2/\sqrt{11} \ge 23.80638154`$ in units of $`r\sqrt{\beta}`$).

| $`D_0`$ | $`\int J`$ | $`H_*`$ | $`T_*`$ | Mesh Diff. |
|---:|---:|---:|---:|---:|
| `8` | `12.56637061` | `3.114151994` | `8.377949874` | `2.021357573e-05` |
| `16` | `12.56637061` | `3.141572148` | `8.377580409` | `2.021399702e-05` |
| `24` | `12.56637061` | `3.141592643` | `8.377580409` | `2.021399702e-05` |
| `limit` | `12.56637061` | `3.141592654` | `8.37758041` | `—` |

**Table 3.** Full 4D Determinant and Pointwise Flux–Fibre Orthogonality Jet Diagnostics (`packet_262/raw/points.json`: central-difference checks at unit scale across all 18 points — 3 coordinates $`\times`$ 3 map families $`\times`$ $`k \in \{0, 0.8\}`$ at $`r = 0.6, \beta = 1/256`$, where `d = 0` encodes the exponential strip; overall $`\max\lvert p \cdot B\rvert \le 3.748 \times 10^{-16}`$, with $`\sqrt{D} = c + j`$, $`p_z = k q`$, and exact reduced density independently recomputed from the 4D determinant in `verify_paper_lxxi.py`).

| Map Family | Points | $`\min D`$ | $`\max \lvert p \cdot B\rvert`$ |
|---|---:|---:|---:|
| `strip (d=0)` | `6` | `1.394194185` | `4.163336342e-17` |
| `disk 1 (d=1)` | `6` | `0.7975058929` | `3.747002708e-16` |
| `disk 2 (d=2)` | `6` | `0.6781180254` | `2.220446049e-16` |

---

<a id="p263"></a>
## 3. Cylinder Binding, Limiting Profile Classification, and Colour-Fibre Charge Return (Package 263)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Joint-Limit Cylinder Compactness, End-Matching Rigidity, Separation Threshold, Derived Inversion Symmetry, and Strict Single-Circumference Binding Gap).**
*On a flat transverse torus $`X`$ of fixed physical area $`A > 0`$ (short period $`2\pi u t`$ along $`y`$, allowing arbitrary oblique shear along the long period and arbitrary $`z`$-dependence) and longitudinal period $`L`$, consider smooth Cauchy data of transverse degree $`+2`$ with exact rotor total budgets $`\mathbf{Q} = A L r(l/\sqrt{b} + 2\beta) e_3`$, $`\mathbf{P} = 0`$ ($`0 < r \downarrow 0`$, $`\beta = r^2 t^4`$, $`t \downarrow 0`$, $`\mathcal{E} = r^2 t^2 = r\sqrt{\beta}`$, time denoted $`\tau`$), and reduced excess $`\mathcal{B} = (E - r Q_3)/L - A[F_\alpha(b) - F_\alpha(1)] - 8\pi`$:*

1. *(Complete degree capture and absence of long-bridge turning.) Along any sequence with $`B_X \le M\mathcal{E}`$, Section 2 excludes $`u \to 0`$ and gives $`\liminf B_X/\mathcal{E} \ge 8\pi^2/\sqrt{11}`$ when $`u \to \infty`$. On any subsequence $`u \to u_0 \in (0, \infty)`$ in scaled cylinder coordinate $`Z = X + i Y = (x + i y)/(u t)`$ (short period $`2\pi`$, long height $`A/(2\pi u^2 t^2) \to \infty`$), partitioning the long direction into blocks of length $`[1, 2]`$ and marking blocks with $`\int(m_3^2 + \lvert J\rvert) > \delta`$ leaves zero degree over $`p_3 > 3/4`$ on every unmarked strip; grouping marked blocks at bounded relative distances extracts finitely many non-constant holomorphic rational cylinder limits $`M : \mathbb{R} \times S^1 \to S^2`$ with equatorial end limits and total degree exactly $`2`$ (zero lost degree). Moreover, the circle average $`\bar{m}(X) = (2\pi)^{-1}\int m\,dY`$ obeys the exact turning bound on every interval $`I`$*

```math
\int_I \lvert\bar{m}'(X)\rvert\,dX \le C \int_{I \times S^1} (\lvert\mathcal{D}\rvert + \lvert J\rvert), \qquad \mathcal{D} = m_X + m \times m_Y.
```

   *Because $`\int_{X_{\mathrm{tot}}}\lvert\mathcal{D}\rvert = O_A(r) \to 0`$ (using fixed $`A`$) and residual $`\lvert J\rvert`$ vanishes outside expanding windows around the marked clusters, no finite rotation of $`\bar{m}`$ can occur across empty bridges of any length. Consequently, a single degree-2 limit must have **identical** equatorial ends, while two separated degree-1 limits must have matched ends ($`p_1^+ = p_2^-`$, $`p_2^+ = p_1^-`$). Lower semicontinuity yields $`\liminf B_X/\mathcal{E} \ge \sum I_{u_0}(M)`$, where*

```math
H_m = \frac{1}{2}\int M_3^2\,dX\,dY, \qquad T_m = \int J_M^2\,dX\,dY, \qquad I_u(M) = u^2 H_m + u^{-2} T_m.
```

2. *(Sharp threshold for two separated degree-1 units.) Any rational degree-1 cylinder map in $`s = \exp Z`$ connecting distinct equatorial points $`p, q`$ with $`a_0 = \cos(\angle(p, q)/2) \in [0, 1)`$ has target-space Jacobian $`J_1(n) = (1 - p \cdot n)(1 - q \cdot n)/(1 - a_0^2)`$, yielding*

```math
T_1 = \frac{8\pi}{3}\,\frac{1 + a_0^2}{1 - a_0^2}, \qquad H_1 T_1 \ge \frac{8\pi^2}{3}(1 + a_0^2), \qquad I_u(M_1) + I_u(M_2) \ge C_{\mathrm{sep}} = 4\pi\sqrt{\frac{8}{3}}
```

   *uniformly over all end angles and relative phases, attained at $`a_0 = 0`$ (antipodal ends) and $`u = u_s = (8/3)^{1/4}`$.*
3. *(Forced classification with derived inversion symmetry and strict binding gap.) Rotating the common equatorial ends of a degree-2 cylinder map to $`-e_1`$ (preserving $`e_3`$), $`w = (M_2 + i M_3)/(1 + M_1)`$ has simple poles only at $`s = 0, \infty`$, so after translating $`X, Y`$ **every** limiting single degree-2 map has the form*

```math
w = B + c\cosh Z, \qquad c \in \mathbb{C}^*, \quad B \in \mathbb{C}.
```

   *In particular, central inversion symmetry $`Z \mapsto -Z`$ (pairing regular preimages with constant coordinate sum modulo period) is **derived** from equal ends and degree 2, not imposed as an ansatz. Setting $`B = 0, c = \sqrt{a} > 0`$ ($`H_0 = 2\pi`$, $`T_0 = 16\pi/3`$), exact $`Y`$-integration gives*

```math
\frac{H_m}{H_0} = \int_0^\infty \frac{ds}{(1 + s)^2}\sqrt{\frac{s}{s + a}}\sqrt{\frac{1 + s}{1 + s + a}} \le 1 - h(a), \qquad h(a) = \frac{a}{2}\left[\frac{\log(1/a)}{(1 - a)^2} - \frac{1}{1 - a}\right],
```

```math
\frac{T_m}{T_0} \le 1 + g(a), \qquad g(a) = 6 a^2\!\left(1 + \frac{1}{2}\log(1/a) + \frac{1}{8}\right) \qquad (0 < a < 1).
```

   *At $`a = 1/32`$, $`h(1/32) = 0.04157312637 > 0.01674532003 = g(1/32)`$, proving a strict binding gap already at the separated-optimal circumference $`u = u_s`$: *

```math
I_{u_s}(M) \le C_{\mathrm{sep}}\!\left[1 - \frac{h(a) - g(a)}{2}\right] \le 20.26605410 < 20.52079728 \le C_{\mathrm{sep}}.
```

   *As $`a \downarrow 0`$, two height-carrying regions sit near $`X = \pm\log(2/\sqrt{a})`$ with $`H_m/H_0 = 1 - \frac{a}{2}\log(1/a) + O(a)`$ and $`T_m/T_0 = 1 + O(a^2\lvert\log a\rvert)`$. Rotating $`c \mapsto e^{i\theta} c`$ leaves $`J`$ and $`T_m`$ invariant while shifting $`H_m`$ strictly upward by*

```math
H_m(\theta) - H_m(0) = 2\pi a\sin^2\theta \int_{\mathbb{R}} \frac{dX}{\bigl[(1 + a\sinh^2 X)(1 + a\cosh^2 X)\bigr]^{3/2}} > 0 \qquad (\sin\theta \neq 0),
```

   *reversing the sign of the leading binding shift at $`\theta = \pi/2`$ (showing that uncoloured fibre geometry and area orientation alone do not determine binding; latitude relative to the rotation axis is decisive).*

**Theorem 3.2 (Exact Torus Lifting, Joint-Limit Infimum Identity, Slice Compactness, and Colour-Fibre Charge Return).**
*For any fixed $`B \in \mathbb{C}, c \in \mathbb{C}^*`$, and $`u > 0`$ on a rectangular torus of scaled periods $`2\pi i`$ and $`D_0 = A/(2\pi u^2 t^2)`$:*

1. *(Smooth exact-budget lifting and exact infimum identity.) The meromorphic periodic map $`V(Z) = \sum_{n \in \mathbb{Z}}[B + c\cosh(Z - n D_0)]^{-1}`$, $`w = 1/V`$ has exact degree $`2`$ for large $`D_0`$ and converges with first derivative to $`[B + c\cosh Z]^{-1}`$ to $`O_{B, c}(e^{-D_0/2})`$ on $`\lvert\mathrm{Re}\,Z\rvert \le D_0/2`$. Lifting via $`N = \Psi_r(R_2(\delta) m)`$ and $`\Pi = \Pi_{\mathrm{ref}} + r(\epsilon_2 e_2 + \epsilon_3 e_3) \times N`$ keeps $`\mathbf{P} = 0`$ by $`Z \mapsto -Z`$ parity and restores exact total $`\mathbf{Q}`$ via unique $`(\delta, \epsilon_2, \epsilon_3) = O(t^2)`$ at quadratic excess cost $`O(r^2 t^4) = o(\mathcal{E})`$, giving $`\mathcal{B}/\mathcal{E} \to I_u(M)`$. Combined with Theorem 3.1, over all smooth data of degree $`+2`$ with exact rotor budgets and free flat transverse torus of fixed area $`A > 0`$,*

```math
\lim \frac{\inf \mathcal{B}}{r\sqrt{\beta}} = \min_{B \in \mathbb{C},\,c \neq 0} 2\sqrt{H_m T_m} = C_* < 4\pi\sqrt{\frac{8}{3}}, \qquad C_* \ge 4\sqrt{2}\,\pi.
```

   *Every near-minimizing sequence has $`u`$ bounded above and away from $`0`$, and along a subsequence almost every longitudinal slice $`z`$ converges after translation to a single bound profile $`w = B + c\cosh Z`$ (forbidding unbounded separation of two degree-1 centres in units of $`t`$, while still permitting two distinct peaks inside one bound profile; this persists across smooth budget-preserving time evolution while $`D > 0`$, without establishing finite-$`(r, \beta)`$ stationary minimizers).*
2. *(Colour-fibre observables and global charge return.) On the lifted $`z`$-independent trial data ($`N_\tau = \Omega K`$, $`\Omega > 0`$), let $`U = (B \times E)/\lvert B\rvert^2`$ ($`E_i = F_{\tau i} = N \cdot (N_\tau \times N_i)`$, the unique normal fibre velocity satisfying $`N_\tau + dN(U) = 0`$ and $`U \cdot B = 0`$) and $`h_{e_3} = (\nabla N_3 \times B)/\lvert B\rvert^2`$ (the unique vector orthogonal to $`B`$ satisfying $`dN(h_{e_3}) = e_3 \times N`$, with $`q_3 = -S \cdot h_{e_3}`$). Regular points with $`\lvert N_3\rvert < 1`$ and longitude $`\phi`$ satisfy exact pointwise identities*

```math
q_3 = 2 F'_\alpha(D)(1 + \xi/c_N)\Omega(1 - N_3^2), \qquad j_{3, i} = -\frac{q_3}{\Omega}\partial_i\phi, \qquad S_i = -q_3\partial_i\phi = \Omega j_{3, i}, \qquad U = -\Omega h_{e_3}, \qquad q_3 = U \cdot j_3,
```

   *with $`S_z = j_{3, z} = 0`$. Under central inversion $`Z \mapsto -Z`$, the two fibres over the same regular colour carry identical $`q_3`$ and $`\xi > 0`$ but opposite $`U, S_\perp, j_3`$ (hence no intrinsic $`\pm`$ charge labelling). Shifting $`Y \mapsto Y + \pi`$ at $`B = 0`$ applies $`O = R_1(\pi)`$ ($`N \mapsto O N, \Pi \mapsto -O\Pi`$), preserving $`E, \mathbf{Q}, \mathbf{P}, q_3, \xi`$ while flipping latitude, $`S`$, and $`j_3`$. At $`\Omega = r`$, the core exhibits a negative axial-charge deficit relative to the rotor background, globally compensated by raising $`\Omega > r`$: *

```math
\frac{\int_X (q_3|_{\Omega = r} - q_{\mathrm{h}})}{r(u t)^2} \longrightarrow -2 H_m, \qquad \frac{A(\Omega - r)}{r(u t)^2} \longrightarrow 2 H_m.
```

### Tier II — Primary-JSON Verified Certificates (Package 263)

**Table 4.** Cylinder and Periodic-Closure Energy Integrals (`packet_263/raw/cylinder.json`: fine grid $`n = 12`$ vs. coarse $`n = 6`$, showing parameter $`a`$ for `double`, $`a_0 = \cos(\angle/2)`$ for `single` per degree, and period $`L`$ for `closed`; separated-pair threshold $`C_{\mathrm{sep}} = 4\pi\sqrt{8/3} = 20.52079728`$, analytic $`a = 1/32`$ upper bound $`\le 20.26605410`$ using $`h = 0.04157312637`$ and $`g = 0.01674532003`$, confirming $`I_{u_s}(a = 1/32, \theta = 0) = 20.02641919 < 20.26605410 < 20.52079728 < 21.10241704 = I_{u_s}(a = 1/32, \theta = \pi/2)`$).

| Map | Param. | $`\theta`$ | $`H_m`$ | $`T_m`$ | $`\int J`$ | $`I_{u_s}`$ | $`I_{\mathrm{opt}}`$ | Mesh Diff. |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| `double` | `0.0078125` | `0` | `6.165972572` | `16.76345226` | `25.13274123` | `20.33446714` | `20.33351783` | `8.253358358e-09` |
| `double` | `0.0078125` | `π/2` | `6.398580791` | `16.76345226` | `25.13274123` | `20.71431477` | `20.71350319` | `8.253358358e-09` |
| `double` | `0.03125` | `0` | `5.943434104` | `16.85384799` | `25.13274123` | `20.02641919` | `20.01696629` | `1.791482468e-08` |
| `double` | `0.03125` | `π/2` | `6.602345528` | `16.85384799` | `25.13274123` | `21.10241704` | `21.09738637` | `1.791482468e-08` |
| `double` | `0.125` | `0` | `5.398571827` | `17.79738524` | `25.13274123` | `19.71445903` | `19.6041284` | `8.731371595e-09` |
| `double` | `0.125` | `π/2` | `6.971218014` | `17.79738524` | `25.13274123` | `22.2825795` | `22.27729361` | `8.731371595e-09` |
| `double` | `0.25` | `0` | `4.933635571` | `19.89780814` | `25.13274123` | `20.24146239` | `19.81600707` | `7.80949108e-09` |
| `double` | `0.25` | `π/2` | `7.092915149` | `19.89780814` | `25.13274123` | `23.76755117` | `23.75992128` | `7.80949108e-09` |
| `double` | `0.5` | `0` | `4.320999709` | `25.57188116` | `25.13274123` | `22.71567813` | `21.02342418` | `3.388470242e-09` |
| `double` | `0.5` | `π/2` | `6.937247173` | `25.57188116` | `25.13274123` | `26.98799235` | `26.63820267` | `3.388470242e-09` |
| `single` | `0` | `—` | `3.141592654` | `8.37758041` | `12.56637061` | `10.26039864` | `10.26039864` | `1.066705685e-09` |
| `single` | `0.5` | `—` | `2.711339656` | `13.96263402` | `12.56637061` | `12.97793132` | `12.30568053` | `6.732686438e-07` |
| `single` | `0.8` | `—` | `1.80540678` | `38.16453298` | `12.56637061` | `26.31912494` | `16.60150675` | `2.740008413e-05` |
| `closed` | `16` | `—` | `5.941687775` | `16.85387891` | `25.13274123` | `20.02358639` | `20.0140437` | `1.791494548e-08` |
| `closed` | `24` | `—` | `5.943433032` | `16.853848` | `25.13274123` | `20.02641745` | `20.0169645` | `1.791482467e-08` |

**Table 5.** Paired Finite-Torus Binding Comparison at Fixed Physical Area (`packet_263/raw/fixed.json` and `packet_263/raw/same.json`: $`r = t`$, $`u = u_s`$, fixed physical area $`A = 2\pi u_s^2 (24/64) = 3.84764949`$, bound $`a = 1/32`$ map vs. separated periodic transitions of Theorem 2.2 at identical degree $`+2`$ and exact total budgets $`\mathbf{Q}, \mathbf{P}`$; $`\Delta = \text{common} - \text{separated} < 0`$ exceeds $`10\varepsilon`$ on every row, with max budget residual across all 12 records $`\le 4.111 \times 10^{-14}`$).

| $`r`$ | $`A`$ | Period $`L_Z`$ | Common | Separated | $`\Delta_{\mathrm{coarse}}`$ | $`\Delta_{\mathrm{fine}}`$ | $`\varepsilon`$ | $`\min D`$ | Budgets Max |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.125` | `3.84764949` | `24` | `20.96644294` | `21.57627741` | `-0.6098347089` | `-0.6098344792` | `2.297281654e-07` | `0.9814075462` | `8.271161533e-15` |
| `0.0625` | `3.84764949` | `96` | `20.24596333` | `20.76697558` | `-0.5210124754` | `-0.5210122452` | `2.30263538e-07` | `0.9959258601` | `4.110600749e-14` |
| `0.03125` | `3.84764949` | `384` | `20.08045123` | `20.58132654` | `-0.5008755415` | `-0.5008753109` | `2.305780455e-07` | `0.9990131872` | `5.606626274e-15` |

**Table 6.** Axial Charge Restoration at Fixed Physical Area vs. Shrinking-Area Period (`packet_263/raw/fixed.json` and `packet_263/raw/rotor.json`: fine quadrature of the $`a = 1/32`$ common map, verifying that restoration penalty vanishes like $`O(t^2)`$ when physical area $`A`$ is held fixed while persisting near $`0.832`$ when the scaled period $`L_Z = 24`$ is held fixed and $`A \propto t^2 \to 0`$).

| Series | $`r`$ | $`A`$ | $`\Omega`$ | Deficit | Shift | Bare Cost | Restored Cost | Penalty |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `fixed A` | `0.125` | `3.84764949` | `0.1356994035` | `-12.11512249` | `12.90745634` | `20.11933957` | `20.96644294` | `0.847103369` |
| `fixed A` | `0.0625` | `3.84764949` | `0.06375551978` | `-11.94417614` | `12.11698704` | `20.05004742` | `20.24596333` | `0.1959159109` |
| `fixed A` | `0.03125` | `3.84764949` | `0.03140468524` | `-11.90121069` | `11.94290446` | `20.03235119` | `20.08045123` | `0.04810003624` |
| `period 24` | `0.125` | `3.84764949` | `0.1356994035` | `-12.11512249` | `12.90745634` | `20.11933957` | `20.96644294` | `0.847103369` |
| `period 24` | `0.0625` | `0.9619123726` | `0.06785100275` | `-11.94417398` | `12.91059527` | `20.05004567` | `20.88509113` | `0.8350454676` |
| `period 24` | `0.03125` | `0.2404780932` | `0.03392470478` | `-11.90120855` | `12.90675129` | `20.03234944` | `20.86407689` | `0.8317274446` |

---

<a id="p264"></a>
## 4. Open-Space Topological Return, Hopf-Linked Concentration, Round-Tube Exclusion, and Adjacent-Doubling Binding (Package 264)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Open-Space Rotor Budget, Identical-Budget Linked vs. Unlinked Tori, Axial-Slide Erasure, Positive-$`\beta`$ Hopf Concentration, and Leading-Cost Limit).**
*Consider smooth Cauchy data $`(N, \Pi)`$ on open $`\mathbb{R}^3`$ ($`D > 0`$) coinciding outside a free compact set with the homogeneous equatorial rotor $`R_3(r\tau) e_1`$ ($`0 < r < 1`$, $`b = 1 - r^2`$, $`q_0 = r(l/\sqrt{b} + 2\beta)`$), with global excess budgets $`\mathbf{Q} = \int(\mathbf{q} - q_0 e_3)`$, $`\mathbf{P} = \int S`$, and reduced work $`W = \int[e - e_\infty - r(q_3 - q_0)]`$. Let $`X = \int\lvert B\rvert`$, $`Y = \int\lvert B\rvert^2`$, and let $`H = (4\pi)^{-2}\int A \cdot B \in \mathbb{Z}`$ ($`\nabla \times A = B`$) be the compactified Hopf invariant on $`S^3`$:*

1. *(Global lower bound and free charge adjustment.) Evaluating the Legendre supporting tangent at $`N_\tau = r K`$ yields $`D_* = \det(C + V V^{\mathsf{T}}) \ge (c + \lvert B\rvert)^2`$ and*

```math
W \ge \int \bigl[F_\alpha(D_*) - F_\alpha(b)\bigr] \ge l X + \beta Y + \frac{1}{2} l r^2\int N_3^2 + \beta b\int\lvert\nabla N\rvert^2.
```

   *Any fixed finite $`\mathbf{Q}`$-shift can be inserted on a distant ball of radius $`L`$ via $`N = R_2(\delta f_L) e_1`$, $`\Pi = q_0 e_2 + \epsilon_2 f_L(e_2 \times N) + \epsilon_3 f_L(e_3 \times N)`$ ($`r > 0`$) with $`\mathbf{P} = 0`$ and cost $`O(L^{-3}) \to 0`$, so the infimum $`I_h(\beta, r) = \inf\{W : H = h, \mathbf{P} = 0, \mathbf{Q} = 0\}`$ is independent of any prescribed finite $`\mathbf{Q}`$ (while $`\mathbf{P}`$ cannot be shifted for free).*
2. *(Identical-budget linked vs. unlinked tori, separation-gap bound, and barrier-free slide erasure.) Place two smooth toroidal tubes of radius $`a = R/5`$ around $`c_1(u) = R(\cos u, \sin u, 0)`$ and $`c_2(v) = R(d + \cos v, 0, -\sin v)`$ with cross-sectional profile $`f = 2\,\mathrm{atan2}(e^{-s^2/(1-s^2)}, s)`$, $`N = (\cos f, \sin f\cos\theta, \sigma\sin f\sin\theta)`$ ($`\sigma = \pm 1`$), $`\Pi = 0`$ inside $`\lvert x\rvert \le 8 R`$, and radial compensation $`q_0 e_2(1 - \chi_R + \psi_R)`$ on $`[8 R, 12 R]`$ restoring $`\mathbf{Q} = \mathbf{P} = 0`$ identically with $`D > 0`$. Comparing $`d = 1`$ (linked) against $`d = 4`$ (unlinked) preserves $`W, E, \mathbf{Q}, \mathbf{P}`$, spatial momentum moments, and local gradient spectra identically, while the four pairwise fibre linking numbers sum to*

```math
H(d = 1) = 0 + \sigma_1\sigma_2 + \sigma_1\sigma_2 + 0 = 2\sigma_1\sigma_2, \qquad H(d = 4) = 0.
```

   *Whenever two disjoint toroidal carriers each contain a linked regular-colour preimage circle across full $`S^2`$ separated by gap $`g > 0`$, Gauss's linking formula $`1 \le L_1 L_2/(4\pi g^2)`$ gives $`W \ge l X \ge 16\pi^{3/2} l g`$ (valid while carriers remain disjoint; ceases upon contact/reconnection). Conversely, for any compactly supported axisymmetric $`\Pi = 0`$ map $`M(\rho, z)`$ (independent of $`\varphi`$), the smooth axial-slide family $`N_\delta(\rho, \varphi, z) = M(\sqrt{\rho^2 + \delta^2}, z)`$ satisfies $`\rho\,d\rho = g\,dg`$ and $`D_\delta = 1 + \lvert M_z\rvert^2 + (1 - \delta^2/g^2)(\lvert M_g\rvert^2 + \lvert\Omega(M_g, M_z)\rvert^2)`$ ($`g \ge \delta`$), strictly decreasing $`W`$ to $`0`$ through the axis (erasing the unlinked $`d = 4`$ pair at $`\delta = 6 R/5`$, followed by linear contraction of the outer shell to the rotor with $`\mathbf{Q} = \mathbf{P} = 0`$; for $`d = 1`$, the slide initiates a strict local descent until carrier contact, where $`H = \pm 2`$ forbids continuation to $`H = 0`$).*
3. *(Positive-$`\beta`$ Hopf lower bound, uniform ball concentration, and exact leading open-space limit.) Using $`A = \nabla \times (-\Delta)^{-1} B`$ and splitting the Biot–Savart kernel at scale $`\delta > 0`$ gives $`16\pi^2\lvert h\rvert \le \delta Y + X^2/(4\pi\delta^2)`$, optimizing to $`16\pi^2\lvert h\rvert \le C(X Y)^{2/3}`$ ($`C = 3/[2(2\pi)^{1/3}]`$) and hence, for all $`0 < \beta < 1/2`$,*

```math
W \ge 2\sqrt{l\beta}\left(\frac{16\pi^2}{C}\right)^{3/4}\lvert h\rvert^{3/4}.
```

   *Moreover, whenever $`W \le M`$ and $`h \neq 0`$, setting $`K = 16\pi^2\lvert h\rvert`$, $`d_0 = K\beta/(4 M)`$, $`D_0 = M/(l\sqrt{\pi K})`$, and $`X_R^* = \sup_y\int_{\lvert x - y\rvert \le R}\lvert B(x)\rvert dx`$ enforces simultaneous non-collapse and non-evaporation:*

```math
X_{D_0}^* \ge \frac{2\pi K d_0^2 l}{M}, \qquad \sup_y W(B_{D_0}(y)) \ge l X_{D_0}^*, \qquad \lvert\mathrm{supp}\,B\rvert \ge \frac{X^2}{Y} \ge \left(\frac{K}{C}\right)^3 \frac{\beta^3}{M^3}.
```

   *At $`M = O(\sqrt{\beta})`$, both lengths scale as $`\sqrt{\beta}`$, a moving ball of radius $`O(\sqrt{\beta})`$ retains $`\Theta(\sqrt{\beta})`$ reduced work, and the support volume stays $`\Omega(\beta^{3/2})`$ (at $`\beta = 0`$, scaling $`s \downarrow 0`$ gives $`I_h(0, r) = 0`$ even for $`h \neq 0`$). For every fixed $`0 < r < 1`$ and integer $`h \neq 0`$, shrinking a smooth compact map by $`\sqrt{\beta}`$ eliminates the $`O_r(\beta^{3/2})`$ shell cost and proves*

```math
\lim_{\beta \downarrow 0} \frac{I_h(\beta, r)}{\sqrt{\beta}} = \mu_h := \inf_{H = h} 2\sqrt{X Y} = \inf_{H = h}(X + Y).
```

**Theorem 4.2 (Uniform Exclusion of Linked Round/Curved Tubes at $`H = 2`$, Two-Sided $`\lvert h\rvert^{3/4}`$ Records, and Forced Adjacent-Doubling Binding).**
*Within the same open-space rotor setting ($`0 < r < 1`$, $`\mathbf{Q} = \mathbf{P} = 0`$):*

1. *(Exclusion of two linked round or moderately curved full-flux tubes.) Suppose two disjoint embedded tubes of constant normal-disk radii $`a_i < R_i`$ around linked circular axes (or arbitrary smooth linked axes of lengths $`L_i`$ with $`a_i\max\lvert\kappa_i\rvert \le 2/3`$, for which radial projection from a convex-hull point yields $`L_i \ge 2\pi(a_1 + a_2)`$) each carry average absolute algebraic flux $`\ge 4\pi`$ across their normal disks at total $`H = \pm 2`$. Projecting $`f = \lvert B\rvert/\langle\lvert B\rvert\rangle`$ onto $`\{1, 1/w - 1\}`$ in the $`w`$-weighted inner product ($`M = \langle w f\rangle, T = \langle w f^2\rangle`$, $`c = (\langle 1/w\rangle - 1)^{-1}`$) yields $`M T \ge 18/35`$ when $`\delta_i = a_i/R_i \le 2/3`$ (and $`M T \ge 79/88`$ for the thinner tube when one $`\delta_i > 2/3`$, since $`\delta_1 + \delta_2 \le 1`$). Summing the geometric means gives uniformly*

```math
\frac{W}{\sqrt{\beta}} \ge 32\pi^2\sqrt{l}\,\min\!\left\{4\sqrt{\frac{18}{35}},\,3\sqrt{\frac{79}{88}}\right\} \ge 897.7247278\sqrt{l} > 64\sqrt{2}\,\pi^2\sqrt{l}.
```

   *By contrast, composing inverse stereographic projection $`\mathbb{R}^3 \to S^3 \subset \mathbb{C}^2`$ with the Hopf map yields $`\lvert B\rvert = 16/(1 + \rho^2)^2`$, $`X = 16\pi^2`$, $`Y = 32\pi^2`$, $`2\sqrt{X Y} = 32\sqrt{2}\,\pi^2`$; cutting off outside $`L \gg 1`$ and placing two disjoint copies gives*

```math
\limsup_{\beta \downarrow 0} \frac{W_{\mathrm{two}}}{\sqrt{\beta}} \le 64\sqrt{2}\,\pi^2 \le 893.2946176.
```

   *Hence at sufficiently small $`\beta > 0`$, **every** linked two-tube configuration in this class is strictly beaten by two separated $`H = 1`$ units (ruling out two independent round full-flux tubes as a free $`H = 2`$ optimum, without deciding whether an unconstrained single $`H = 2`$ map beats $`2\mu_1`$).*
2. *(Two-sided $`\lvert h\rvert^{3/4}`$ growth and infinitely many strict-binding partition records.) Composing a compact $`H = 1`$ template with an $`n`$-fold target cover supported on $`n`$ disjoint disks in a coordinate square away from $`e_1`$ (derivative $`O(\sqrt{n})`$, $`H = n^2`$) and rescaling to size $`\sqrt{\beta n}`$ establishes for $`0 < \beta \le \beta_0 < 1/2`$, $`0 < r < 1`$*

```math
c_{\beta_0}\sqrt{\beta}\,\lvert h\rvert^{3/4} \le I_h(\beta, r) \le C_{r, \beta_0}\sqrt{\beta}\,\lvert h\rvert^{3/4}
```

   *(and analogously $`c\lvert h\rvert^{3/4} \le \mu_h \le C\lvert h\rvert^{3/4}`$). Taking $`A_h = \mu_h`$ or $`I_h(\beta, r)`$, infinitely many $`n = 2^j`$ satisfy $`A_{2 n}/(2 A_n) \le 2^{-1/4} + \varepsilon`$, and taking the first minimizer $`h \ge n`$ on the tail of any strict record of $`A_n/n`$ produces infinitely many $`h > 0`$ satisfying strict binding against **every** non-trivial topological splitting:*

```math
A_h < A_{k_1} + \dots + A_{k_m}, \qquad \sum_{i=1}^m k_i = h, \quad m \ge 2, \quad k_i \in \mathbb{Z} \setminus \{0\}
```

   *(for $`\mu_h`$ and hence small $`\beta`$, this holds even against separated balls carrying arbitrary opposite momenta, whereas for fixed finite $`\beta`$ with $`A_h = I_h`$ it compares separated parts each having $`\mathbf{P} = 0`$; arbitrary finite $`\mathbf{Q}`$ transfers are allowed in both cases).*
3. *(Smoothed $`n`$-fold cover bound, forced adjacent-doubling alternative, and collar-collapse stability.) Composing any smooth compact map of charge $`h`$ with the polar-smoothed target map $`(f, \theta) \mapsto (\tilde{f}, n\theta)`$ (where $`\tilde{f} = f\chi(f/\varepsilon)`$ near $`e_1`$ and $`-e_1`$ preserves smoothness and $`e_1`$) sends $`H' = n^2 h`$, $`B' \to n B`$ in $`L^1 \cap L^2`$, $`X' \to n X`$, $`Y' \to n^2 Y`$, proving*

```math
\mu_{n^2 h} \le n^{3/2}\mu_h \qquad (n \ge 1, \; h \neq 0).
```

   *Setting $`b_h = \mu_{2 h}/(2\mu_h) > 0`$ immediately forces $`b_h b_{2 h} = \mu_{4 h}/(4\mu_h) \le 1/\sqrt{2}`$, and hence the unconditional adjacent-doubling strict-binding alternative:*

```math
\min(b_h, b_{2 h}) \le 2^{-1/4} < 1, \qquad 1 - 2^{-1/4} \ge 0.15910358.
```

   *In particular, at $`h = 1`$, either $`\mu_2`$ saves at least $`15.910358\%`$ over $`2\mu_1`$ or $`\mu_4`$ saves at least $`15.910358\%`$ over $`2\mu_2`$ (or both; unconditionally $`\mu_4 \le 2\sqrt{2}\,\mu_1 < 4\mu_1`$), persisting at sufficiently small $`\beta > 0`$ by Theorem 4.1(3). Finally, if outside disjoint balls a configuration stays within spherical cap radius $`\varepsilon`$ around $`e_1`$ (allowing arbitrary speeds and gradients on the collars), collapsing the cap via the flat-start area integral $`\tilde{s} = g(s)/g(1)`$, $`g(s) = \int_0^s\chi(v/\delta)\,dv`$ multiplies $`X, Y`$ by at most $`1 + O(\varepsilon^2)`$ and yields $`W \ge (1 - O(\varepsilon^2))\sqrt{l\beta}\sum_i \mu_{k_i}`$ (when the collapsed exterior has $`H = 0`$), extending strict binding beyond exact constancy between separated balls.*

### Tier II — Primary-JSON Verified Certificates (Package 264)

**Table 7.** Pairwise Gauss Linking Integrals for Linked ($`d = 1`$) and Separated ($`d = 4`$) Tori (`packet_264/raw/link.json`: $`\sigma_1 = +1`$, two regular colours $`s = 1/4, 1/2`$, angles $`0, \pi/3`$, showing all four pair contributions on $`n = 128`$, total $`H_{64}`$, $`H_{128}`$, and max mesh difference; max absolute deviation from exact integers $`2\sigma_2`$ or $`0`$ on $`n = 128`$ is $`\le 2.221 \times 10^{-16}`$).

| $`d`$ | $`\sigma_2`$ | Term 11 | Term 12 | Term 21 | Term 22 | $`H_{64}`$ | $`H_{128}`$ | Mesh Diff. |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `1` | `-1.42205576e-17` | `1` | `1` | `-1.558300623e-17` | `2` | `2` | `1.110223025e-16` |
| `1` | `-1` | `-1.42205576e-17` | `-1` | `-1` | `1.558300623e-17` | `-2` | `-2` | `1.110223025e-16` |
| `4` | `1` | `-1.42205576e-17` | `2.043672948e-18` | `2.724897264e-18` | `-1.37947924e-17` | `-2.179917811e-17` | `-2.324677978e-17` | `3.40612158e-18` |
| `4` | `-1` | `-1.42205576e-17` | `-1.362448632e-18` | `-2.724897264e-18` | `1.37947924e-17` | `-1.089958906e-17` | `-4.513111094e-18` | `2.810050304e-18` |

**Table 8.** Leading Open-Space Cost Comparison at $`H = 2`$ (`packet_264/raw/price.json` and `packet_264/raw/alternative.json`: scale-optimized $`\sqrt{\beta}`$-coefficient; `LINK` lists combined $`X, Y`$ of both tubes, while `ROUND` lists single-copy $`X = 16\pi^2, Y = 32\pi^2`$ and the pair coefficient $`64\sqrt{2}\,\pi^2 = 893.2946176`$, strictly below the uniform round-tube lower bound `897.7247278`; guaranteed adjacent-doubling saving $`1 - 2^{-1/4} = 15.910358\%`$; normal-disk degree on `n = 32, 64` is `1.00000000109` and `1`).

| Map | $`n`$ | $`X`$ | $`Y`$ | Pair Coeff. |
|---|---:|---:|---:|---:|
| `LINK` | `32` | `157.9136706` | `24021.04041` | `3895.253862` |
| `LINK` | `64` | `157.9136704` | `24021.04041` | `3895.25386` |
| `ROUND` | `24` | `157.9136704` | `315.8273408` | `893.2946176` |
| `ROUND` | `48` | `157.9136704` | `315.8273408` | `893.2946176` |

**Table 9.** Rotor-Compensation Shell Background Cost (`packet_264/raw/shell.json`: rate $`r = 1/3`$, radius $`R = 1`$; scales as $`R^3`$ with exact zero transverse $`\mathbf{Q}`$ and $`\mathbf{P}`$ by radial symmetry; fine $`\lvert Q_3\rvert \le 3.980 \times 10^{-13}`$).

| $`\beta`$ | $`c`$ | $`W_{32}`$ | $`W_{64}`$ | $`\min D`$ | Fine $`Q_3`$ Excess |
|---:|---:|---:|---:|---:|---:|
| `0` | `1.692153545` | `295.1116758` | `295.1116758` | `0.524669614` | `2.273736754e-13` |
| `0.0001` | `1.692153545` | `295.1149698` | `295.1149698` | `0.5246478181` | `2.273736754e-13` |
| `1e-06` | `1.692153545` | `295.1117087` | `295.1117087` | `0.5246693961` | `3.410605132e-13` |
| `1e-08` | `1.692153545` | `295.1116761` | `295.1116761` | `0.5246696118` | `3.97903932e-13` |

**Table 10.** Global Dilation of the Prepared Linked Configuration (`packet_264/raw/price.json` and `packet_264/raw/shell.json`: tube-only cost at $`n = 32, 64`$, total cost $`W_{\mathrm{tubes}} + W_{\mathrm{shell}} R^3`$ at $`n = 64`$, and total log-scale derivative $`\partial_{\log R} W_{\mathrm{total}}`$ at $`n = 64`$; each $`\beta > 0`$ block ends at the leading optimal radius $`R_* = \sqrt{\beta Y/X}`$, demonstrating positive-to-negative slope reversal at small $`R`$ for $`\beta > 0`$ vs. strictly positive collapse slope at $`\beta = 0`$).

| $`\beta`$ | $`R`$ | Tubes $`n = 32`$ | Tubes $`n = 64`$ | Total $`n = 64`$ | Slope $`n = 64`$ |
|---:|---:|---:|---:|---:|---:|
| `0` | `0.01` | `1.579145526` | `1.579145667` | `1.579440779` | `1.580047547` |
| `0` | `0.1` | `15.79721843` | `15.7972202` | `16.09233187` | `16.69295125` |
| `0` | `1` | `160.9031285` | `160.9025079` | `456.0141837` | `1051.057326` |
| `0.0001` | `0.01` | `241.7898962` | `241.7898964` | `241.7901915` | `-238.6300099` |
| `0.0001` | `0.1` | `39.82172375` | `39.82172552` | `40.11684049` | `-7.324616444` |
| `0.0001` | `1` | `163.3392955` | `163.338675` | `458.4536448` | `1048.698203` |
| `0.0001` | `0.1233349161` | `38.96726589` | `38.96727886` | `39.52094679` | `1.694235149` |
| `1e-06` | `0.01` | `3.981253032` | `3.981253174` | `3.981548286` | `-0.8220530275` |
| `1e-06` | `0.1` | `16.03746348` | `16.03746525` | `16.33257696` | `16.45277557` |
| `1e-06` | `1` | `160.9274902` | `160.9268695` | `456.0385783` | `1051.033734` |
| `1e-06` | `0.01233349161` | `3.895274156` | `3.895274409` | `3.895828071` | `0.001711508495` |
| `1e-08` | `0.01` | `1.603166601` | `1.603166742` | `1.603461854` | `1.556026542` |
| `1e-08` | `0.1` | `15.79962088` | `15.79962265` | `16.09473432` | `16.69054949` |
| `1e-08` | `1` | `160.9033721` | `160.9027515` | `456.0144276` | `1051.05709` |
| `1e-08` | `0.001233349161` | `0.3895254138` | `0.3895254126` | `0.3895259662` | `1.729442295e-06` |

**Table 11.** Barrier-Free Axial-Slide Contraction of Unlinked Rings (`packet_264/raw/price.json`: $`R = 1`$, two tubes minus the constant outer compensation shell, strictly decreasing across all four $`\beta`$ values to exact zero at $`\delta = 1.2`$, with worst coarse-vs-fine relative grid difference).

| $`\delta`$ | $`\beta = 0`$ | $`\beta = 10^{-4}`$ | $`\beta = 10^{-6}`$ | $`\beta = 10^{-8}`$ | Mesh Diff. |
|---:|---:|---:|---:|---:|---:|
| `0` | `160.9025079` | `163.338675` | `160.9268695` | `160.9027515` | `3.833447356e-06` |
| `0.1` | `160.102383` | `162.5141887` | `160.126501` | `160.1026242` | `3.843423099e-06` |
| `0.2` | `157.6769995` | `160.0157259` | `157.7003868` | `157.6772334` | `3.872896701e-06` |
| `0.3` | `153.5471079` | `155.7640531` | `153.5692774` | `153.5473296` | `3.920216195e-06` |
| `0.4` | `147.5646937` | `149.6111853` | `147.5851586` | `147.5648984` | `3.981499747e-06` |
| `0.5` | `139.480889` | `141.3083044` | `139.4991632` | `139.4810718` | `4.048354104e-06` |
| `0.6` | `128.8755022` | `130.4353027` | `128.8911002` | `128.8756582` | `4.103919212e-06` |
| `0.7` | `114.9792499` | `116.2230509` | `114.9916879` | `114.9793743` | `4.126138909e-06` |
| `0.8` | `96.04315529` | `96.92292186` | `96.05195296` | `96.04324327` | `4.311895594e-06` |
| `0.9` | `65.28857988` | `65.77084689` | `65.29340255` | `65.28862811` | `3.052775335e-06` |
| `1` | `31.30464064` | `31.48373089` | `31.30643154` | `31.30465855` | `3.95915452e-05` |
| `1.1` | `5.802681203` | `5.820024292` | `5.802854634` | `5.802682937` | `1.027788572e-06` |
| `1.2` | `0` | `0` | `0` | `0` | `0` |

---

<a id="p265"></a>
## 5. Saturated Transverse Transport, Gaussian-Tail Classification, Far-Cross-Section Readout, and Permanent Front-Recorded Memory (Package 265)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Exact Saturation Identity, $`\alpha > 0`$ and Homogeneous-Rest Obstructions, Complete Gaussian-Tail Polynomial Classification, and Exact Area-Moment Transfer Law).**
*Consider the unmodified determinantal $`S^2`$ action on open $`\mathbb{R}^3`$ without walls ($`u = N_t`$, $`a = N_x, b = N_y, c = N_z`$, $`J v = N \times v`$, $`r^2 = 1 + \lvert a\rvert^2 + \lvert b\rvert^2 + j^2`$, $`j = F_{xy}`$, $`\epsilon = \pm 1`$):*

1. *(Exact saturation identity and obstructions.) Evaluating the Legendre supporting tangent at $`u_* = -\epsilon c`$ gives*

```math
e - \epsilon S_z = F_\alpha(r^2) - F_\alpha(1) + \left(\frac{l}{2\sqrt{D}} + \beta\right)\lvert u + \epsilon c\rvert_K^2 + \frac{l}{2\sqrt{D}}(\sqrt{D} - r)^2 \qquad (K = \mathrm{adj}\,G).
```

   *On homogeneous rest for **all** $`\alpha \ge 0`$, finite excess energy $`\mathcal{E} = \lvert P_z\rvert`$ forces $`a = b = 0`$ pointwise (ruling out any non-trivial localized saturated wave, including linked open-space assemblies). At $`\alpha = 0`$, $`r^2 = (1 + j)^2 + \lvert a + J b\rvert^2`$, so above any static positively holomorphic transverse support ($`b = J a`$) with integrable differences and $`\int(j - j_{\mathrm{bg}}) = 0`$, $`\mathcal{E} = \int(e - j) \ge \lvert P_z\rvert`$, with equality equivalent to $`u = -\epsilon c`$ and $`b = J a`$. Every smooth curve of holomorphic transverse maps evaluated at $`s = t - \epsilon z`$ solves the full nonlinear PDE exactly (including at branch points) with $`G - u u^{\mathsf{T}} = (1 + j) I`$, $`D = (1 + j)^2 \ge 1`$, $`M = I`$, and*

```math
e = j + \lvert u\rvert^2, \qquad S_z = \epsilon\lvert u\rvert^2, \qquad (S_x, S_y) = (-F_{ty}, F_{tx}), \qquad \mathbf{j}_z = \epsilon\mathbf{q}, \qquad \mathbf{q} = N \times u, \qquad S \cdot B = 0.
```

   *Around any static $`\alpha = 0`$ holomorphic support, the second variation of $`\int(e - j)`$ is $`\frac{1}{2}\int[\lvert v_t\rvert^2 + \lvert v_z\rvert^2 + (1 + j_{\mathrm{bg}})^{-1}\lvert\nabla_x v + J\nabla_y v\rvert^2]`$, so every $`L^2`$ holomorphic tangent mode yields a gapless lightlike branch $`\omega^2 = k_z^2`$. Conversely, at every $`\alpha > 0`$, the same holomorphic maps have $`M = (1 + 2\beta j) I`$ and fail the PDE unless $`2\beta\,d_\perp N(\nabla j) = 0`$, which would force constant $`j`$ on open regular sets and hence flat pullback metric $`j(dx^2 + dy^2)`$, contradicting unit sphere curvature.*
2. *(Complete polynomial classification of Gaussian-localized perturbations.) On the open transverse plane $`\zeta = x + i y`$ with square lattice $`\Lambda = \mathbb{Z} + i\mathbb{Z}`$ (general period $`L > 0`$ obtained by $`\zeta \mapsto \zeta/L`$), define the Weierstrass entire lift $`W = (w_0\sigma^2, \sigma^2)^{\mathsf{T}}`$ ($`w_0 = -(\log\sigma)''`$, $`\sigma'(0) = 1`$, $`\sigma(i\zeta) = i\sigma(\zeta)`$, degree $`2`$ per cell, $`\int_{\mathrm{cell}} j = 8\pi`$, $`H = \lvert W\rvert^2`$, $`\Delta = \det(W, W') = \sigma(2\zeta)`$, $`j = 4\lvert\Delta\rvert^2/H^2 = \Delta_{\mathrm{pl}}\log H`$, $`H e^{-2\pi\lvert\zeta\rvert^2}`$ periodic and strictly positive). For any integer $`m \ge 0`$, **all** holomorphic maps $`N'`$ satisfying $`\int_{\mathbb{C}}(j' - j)\,dA = 0`$ and uniform half-chord decay $`d = \frac{1}{2}\lvert N' - N(W)\rvert \le C(1 + \lvert\zeta\rvert)^m e^{-2\pi\lvert\zeta\rvert^2}`$ are uniquely parameterized by complex polynomials $`g`$ of degree $`\le m`$ (with no common zeros in $`W_g`$, automatic for small coefficients) via*

```math
D_0 = \frac{(-\bar{V}, \bar{U})^{\mathsf{T}}}{H}, \qquad \mu_g = -\frac{g\bar{\Delta}}{H^2}, \qquad h_g(\zeta) = \frac{1}{\pi}\int_{\mathbb{C}} \frac{\mu_g(\xi)}{\zeta - \xi}\,dA_\xi, \qquad W_g = (1 - h_g) W + g D_0,
```

   *with $`d = \lvert g\rvert/(\sqrt{H}\lvert W_g\rvert)`$ and $`\lvert N_t\rvert^2 = 4\lvert\det(W_g, \partial_t W_g)\rvert^2/\lvert W_g\rvert^4`$. In particular, uniform $`d = o(e^{-2\pi\lvert\zeta\rvert^2/L^2})`$ forces $`N' \equiv N(W)`$; $`O(e^{-2\pi\lvert\zeta\rvert^2/L^2})`$ permits exactly one complex coordinate ($`g = b_0`$), and $`O((1 + \lvert\zeta\rvert) e^{-2\pi\lvert\zeta\rvert^2/L^2})`$ adds one more ($`g = b_0 + b_1\zeta`$). Any smooth small compactly supported curve $`g(t - \epsilon z)`$ gives an exact finite-excess-energy $`\alpha = 0`$ solution propagating without dispersion to arbitrary axial distance (stretching pulse duration by $`T`$ divides excess energy by $`T`$, leaving no finite range cutoff).*
3. *(Exact area-moment transfer law and non-zero Weierstrass coupling.) Define the cross-sectional area-difference moments $`A_k = \int_{\mathbb{C}}\zeta^k(j_g - j)\,dA`$ ($`k \ge 1`$). By $`dF = 0`$ and Theorem 5.1(1),*

```math
\dot{A}_k = k\int_{\mathbb{C}}\zeta^{k-1}(S_x + i S_y)\,dA, \qquad A_k = 4\pi k\,[\zeta^{-k}]\{-\log(1 - h_g)\}.
```

   *Because $`K(z) = 4\int e^{B_* z\bar{\xi}}\Delta(\xi) e^{-B_*\lvert\xi\rvert^2} P(\xi)^{-2} dA_\xi`$ ($`B_* = 4\pi`$, $`P = H e^{-2\pi\lvert\zeta\rvert^2}`$) shares the shift multipliers and simple half-period zeros of $`\Delta(\zeta) = \sigma(2\zeta)`$, exact cell-plane duality yields $`K = C\Delta`$ with strictly positive closed-form constant*

```math
C = 8\sqrt{2}\,\pi D_1^2 e^{-\pi/2} > 0, \qquad D_1 = \sum_{n=0}^\infty (-1)^n e^{-\pi n(n+1)}(2 n + 1)\pi,
```

   *and exact linearized transfer matrix at $`g = 0`$: *

```math
d A_k[\zeta^m] = -k C\,\frac{n!}{B_*^n}\,[z^n]\sigma(2 z), \qquad n = m + k - 1.
```

**Theorem 5.2 (Localization–Visibility Trade-Off, Transverse-Vector Flux Readout, and Permanent Static Fibre Memory Between Diverging Fronts).**
*In the exact $`\alpha = 0`$ polynomial family $`W_g`$ of Theorem 5.1 (unit period $`L = 1`$):*

1. *(First-moment silencing vs. second-moment readability.) For $`g = b_0 + b_1\zeta`$, exact evaluation gives*

```math
A_1 = -\frac{C b_1}{2\pi}, \qquad A_2 = -\frac{C b_0}{\pi} + \frac{A_1^2}{4\pi}.
```

   *At the sharpest non-trivial Gaussian envelope $`g = b_0`$ ($`b_1 = 0`$), total transverse momentum vanishes identically ($`A_1 \equiv 0`$), yet both real components of $`b_0`$ remain strictly readable via the oriented second area moment $`A_2`$ (transforming with spin-2 weight under axial rotation).*
2. *(Full transverse-vector flux readout at zero total conserved budgets.) For $`g = b_1(s)\zeta`$, the cross-sectional transverse momentum flux along $`z`$ is exact:*

```math
\int_{\mathbb{C}} T_{z x}\,dA + i\int_{\mathbb{C}} T_{z y}\,dA = \epsilon\int_{\mathbb{C}}(S_x + i S_y)\,dA = -\frac{\epsilon C b_1'(s)}{2\pi},
```

   *transforming as a genuine spatial transverse vector under coordinate rotations (requiring at least the $`O(r e^{-2\pi r^2/L^2})`$ tail; $`o(r e^{-2\pi r^2/L^2})`$ forces $`b_1 = 0`$). Tracing any small smooth path $`b_1(s)`$ out from $`0`$ and back along the exact reverse path produces strictly positive $`\mathcal{E} = \lvert P_z\rvert`$ with $`\mathbf{Q} = 0`$ (1-form integral reversal) and $`P_x = P_y = 0`$ (and $`\mathbf{P} = 0`$ upon adding a symmetric counter-propagating copy), leaving zero permanent alteration after passage.*
3. *(Permanent static fibre-redistribution memory in the neutral symmetry sector.) For real $`(b_2, b_6)`$ in $`g = b_2\zeta^2 + b_6\zeta^6`$, quarter-turn symmetry $`\mu_g(i\zeta) = i\mu_g(\zeta)`$ ($`w \mapsto -w`$) and conjugation ($`w \mapsto \bar{w}`$) enforce $`\int\mathbf{q}\,dA = 0`$ identically on every slice and $`A_1 = A_2 = A_3 = 0`$. From $`\sigma(z) = z(1 - a z^4/12 - 5 a^2 z^8/2016 + 115 a^3 z^{12}/10378368 + \dots)`$ ($`a \neq 0`$), the $`2 \times 2`$ derivative matrix of $`(A_4, A_8)`$ with respect to $`(b_2, b_6)`$ has negative diagonal product and positive off-diagonal product, hence strictly negative non-zero determinant (invertible locally). Choosing a smooth monotone ramp $`b(\lambda)`$ ($`b = 0`$ for $`\lambda \le 0`$, $`b = b_* \neq 0`$ for $`\lambda \ge 1`$) and setting $`\lambda = 1 + (t + d - \lvert z\rvert)/T`$ ($`T, d > 0`$) defines an exact global $`t \ge 0`$ solution with $`D \ge 1`$, two diverging lightlike fronts carrying $`\mathcal{E}_\pm = J_b/T`$, $`P_{z, \pm} = \pm J_b/T`$, $`P_{\perp, \pm} = 0`$, $`\mathbf{Q}_\pm = 0`$ (total $`\mathcal{E} = 2 J_b/T`$, $`\mathbf{P} = 0`$, $`\mathbf{Q} = 0`$), and an expanding static interior $`\lvert z\rvert < t + d`$ ($`u = \Pi = 0`$) carrying permanently redistributed fibre density $`j_g - j`$ whose two real parameters $`b_* = (b_{2*}, b_{6*})`$ are uniquely recovered from $`(A_4, A_8)`$. (The initial strip $`\lvert z\rvert < d`$ is prepared in the Cauchy data, and $`\int\lvert e - e_{\mathrm{bg}}\rvert d^3 x`$ grows linearly with the recorded length $`2(t + d)`$ while remaining finite at every finite $`t`$.)*

### Tier II — Primary-JSON Verified Certificates (Package 265)

**Table 12.** Quadrature Convergence and Exact-Identity Residuals on the Square Degree-2 Support (`packet_265/raw/jets.json` and `packet_265/raw/fine.json`: half-side $`r \in \{2, 3\}`$, $`n \in \{12, 24, 48\}`$ points per period; coarse mesh $`n = 12`$ fails the preregistered $`2 \times 10^{-4}`$ period-area tolerance with mean $`j = 25.041572489`$ vs. $`8\pi = 25.132741229`$ — relative error $`3.6275 \times 10^{-3}`$ — and is preserved as an explicit negative control; resolved grids $`n = 24, 48`$ satisfy all identities and $`\max\lvert e - \text{cost}\rvert \le 8.882 \times 10^{-16}`$).

| $`r`$ | $`n`$ | Mean $`j`$ / Cell | $`\min D`$ | Max $`S, F`$ Err. | Max $`\lvert\int q_i\rvert`$ | Max $`\Pi`$ Err. | Max $`\lvert(e - j) - \lvert S_z\rvert\rvert`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `2` | `12` | `25.041572489` | `1.114274931` | `2.2084230905e-14` | `1.6040406467e-17` | `1.3322676296e-15` | `0` |
| `2` | `24` | `25.13283564` | `1.0279718403` | `2.8916994303e-14` | `3.3629293034e-16` | `1.7763568394e-15` | `0` |
| `2` | `48` | `25.132741229` | `1.0069565187` | `3.1776437162e-14` | `3.8023985982e-16` | `2.2204460493e-15` | `0` |
| `3` | `12` | `25.041572489` | `1.114274931` | `2.2084230905e-14` | `9.1323521675e-17` | `1.3322676296e-15` | `0` |
| `3` | `24` | `25.13283564` | `1.0279718403` | `2.9296427511e-14` | `2.8788591163e-16` | `1.7763568394e-15` | `0` |
| `3` | `48` | `25.132741229` | `1.0069565187` | `3.1776437162e-14` | `3.1110036537e-16` | `2.2204460493e-15` | `0` |

**Table 13.** Linearized Signal Costs and Area-Moment Derivatives Across All Four Input Modes (`packet_265/raw/jets.json` and `packet_265/raw/fine.json`: unit-speed kinetic cost and area-moment derivatives for $`\zeta, i\zeta`$ and real-speed neutral modes $`\zeta^2, \zeta^6`$; eighth moment $`\mathrm{Re}\,\dot{A}_8`$ recorded on resolved meshes $`n = 24, 48`$).

| $`r`$ | $`n`$ | Mode | Cost | $`\mathrm{Re}\,\dot{A}_1`$ | $`\mathrm{Im}\,\dot{A}_1`$ | $`\mathrm{Re}\,\dot{A}_4`$ | $`\mathrm{Re}\,\dot{A}_8`$ |
|---:|---:|---|---:|---:|---:|---:|---:|
| `2` | `12` | `ζ` | `3.7630963095` | `-11.434798631` | `2.4478905099e-17` | `9.7604876797e-17` | `—` |
| `2` | `12` | `iζ` | `3.7630963095` | `3.2379010269e-18` | `-11.434798631` | `0` | `—` |
| `2` | `12` | `ζ²` | `1.4015641814` | `-2.1097714322e-16` | `0` | `2.7743925879` | `—` |
| `2` | `12` | `ζ⁶` | `0.055182927856` | `2.4524428633e-17` | `6.1679056924e-18` | `1.5145716667` | `—` |
| `2` | `24` | `ζ` | `3.7758549802` | `-11.476472362` | `-3.2863982108e-17` | `-2.9683834351e-17` | `-2.1284997276e-18` |
| `2` | `24` | `iζ` | `3.7758549802` | `-5.0982793976e-17` | `-11.476472362` | `0` | `0` |
| `2` | `24` | `ζ²` | `1.4073601094` | `1.2622109354e-17` | `0` | `2.7845037664` | `3.0401829421` |
| `2` | `24` | `ζ⁶` | `0.055469787701` | `9.784643371e-18` | `2.4671622769e-17` | `1.5200914711` | `-1.413792599` |
| `2` | `48` | `ζ` | `3.7758522477` | `-11.47642925` | `5.4957923706e-17` | `3.6246548761e-17` | `2.4735021005e-17` |
| `2` | `48` | `iζ` | `3.7758522477` | `-4.0936719731e-17` | `-11.47642925` | `0` | `0` |
| `2` | `48` | `ζ²` | `1.4073597792` | `1.716957713e-16` | `-3.9474596431e-16` | `2.7844933064` | `3.0401715217` |
| `2` | `48` | `ζ⁶` | `0.055469874732` | `-2.3195324271e-17` | `0` | `1.5200857608` | `-1.4137872882` |
| `3` | `12` | `ζ` | `3.7630963095` | `-11.434798631` | `-9.8892551417e-17` | `2.9671969277e-16` | `—` |
| `3` | `12` | `iζ` | `3.7630963095` | `2.5015866477e-17` | `-11.434798631` | `0` | `—` |
| `3` | `12` | `ζ²` | `1.4015641814` | `-2.9605108606e-16` | `0` | `2.7743925879` | `—` |
| `3` | `12` | `ζ⁶` | `0.055182927856` | `-1.2190019641e-17` | `6.1679056924e-18` | `1.5145716668` | `—` |
| `3` | `24` | `ζ` | `3.7758549802` | `-11.476472362` | `1.3949508962e-17` | `4.1232644785e-17` | `3.5581783713e-17` |
| `3` | `24` | `iζ` | `3.7758549802` | `5.3969004225e-17` | `-11.476472362` | `3.9474596431e-16` | `0` |
| `3` | `24` | `ζ²` | `1.4073601094` | `4.0311198625e-22` | `-3.9474596431e-16` | `2.7845037664` | `3.0401829424` |
| `3` | `24` | `ζ⁶` | `0.055469787701` | `-2.7039979837e-17` | `-6.1679056924e-18` | `1.5200914712` | `-1.4137925945` |
| `3` | `48` | `ζ` | `3.7758522477` | `-11.47642925` | `-1.4608685717e-17` | `-2.9407481761e-17` | `4.7936865724e-17` |
| `3` | `48` | `iζ` | `3.7758522477` | `-5.4438828771e-18` | `-11.47642925` | `0` | `0` |
| `3` | `48` | `ζ²` | `1.4073597792` | `2.1446551619e-18` | `0` | `2.7844933064` | `3.0401715219` |
| `3` | `48` | `ζ⁶` | `0.055469874732` | `-1.7482147732e-17` | `0` | `1.520085761` | `-1.4137872836` |

**Table 14.** Energetic Gram Matrix, Readout Rank Determinants, and Exact Analytical Weierstrass Series Agreement (`packet_265/raw/fine.json`: kinetic Gram matrix $`G`$ of $`(\zeta^2, \zeta^6)`$, vector readout determinant $`\det_1`$ of $`(\zeta, i\zeta) \mapsto (\mathrm{Re}\,\dot{A}_1, \mathrm{Im}\,\dot{A}_1)`$, neutral-memory determinant $`\det_2`$ of $`(\zeta^2, \zeta^6) \mapsto (\mathrm{Re}\,\dot{A}_4, \mathrm{Re}\,\dot{A}_8)`$, and max absolute error across all six non-zero derivatives against the exact analytical Weierstrass series of Theorem 5.1(3), reaching $`\le 4.575 \times 10^{-9}`$ at $`(2, 48)`$ and $`\le 9.294 \times 10^{-12}`$ at $`(3, 48)`$).

| $`r`$ | $`n`$ | $`G_{12}`$ | $`\det G`$ | $`\det_1`$ | $`\det_2`$ | Max Series Err. |
|---:|---:|---:|---:|---:|---:|---:|
| `2` | `24` | `-0.21514065698` | `0.031780464201` | `131.70941787` | `-8.5580669775` | `4.3111288289e-05` |
| `2` | `48` | `-0.21514100013` | `0.03178042072` | `131.70842834` | `-8.5580026812` | `4.5745827126e-09` |
| `3` | `24` | `-0.21514065698` | `0.031780464201` | `131.70941787` | `-8.5580669658` | `4.3111288267e-05` |
| `3` | `48` | `-0.21514100013` | `0.03178042072` | `131.70842834` | `-8.5580026693` | `9.2938989837e-12` |

---

## 6. Tier III — Exclusions, Negative Controls, and Consolidated `OPEN` Ledger

Every rejected hypothesis, failed coarse mesh, methodological boundary, and unresolved mathematical/PDE problem across Packages 262–265 is explicitly archived below:

- **Package 262 exclusions:** (i) Both universal extremes are refuted — wide-domain single-sheet separation is excluded by Theorem 2.1(3), while universal superiority of a wide double under free cell shape is refuted by Theorem 2.2(1); (ii) a naive truncated exponential cannot control the joint $`r \downarrow 0`$ limit without relating cutoff error to $`r`$ (replaced by the exact periodic $`\tanh`$-pair meromorphic series); (iii) an initial Stokes boundary-area check mistakenly applied the pre-$`\Psi`$ circular-cap formula to the post-$`\Psi`$ truncated disk and was corrected via exact Stokes boundary integration; (iv) opposite axial-charge excesses do not require a degree-2 cover; (v) no variational descent path is mistaken for free dynamical emission (total energy is conserved).
- **Package 263 exclusions:** (i) Equal cost of a bound double and two arbitrarily separated units on the optimal cylinder is refuted by Theorem 3.1(3); (ii) arbitrary finite target rotation across a long empty cylinder bridge is forbidden at fixed physical area; (iii) a single bound cylinder profile does not imply a single peak, and opposite transverse currents on fibres of the same colour do not imply opposite total charges; (iv) the fixed-$`L_Z = 24`$ series (`rotor.json`) has shrinking physical area $`A \propto t^2`$ and is explicitly rejected as a test of vanishing restoration cost (preserved as a control alongside the fixed-$`A`$ series `fixed.json`); an initial `cosh` overflow on large translations was caught by the `NaN` gate and fixed via exact decaying-exponential `sech` evaluation.
- **Package 264 exclusions:** (i) Global conserved integrals $`(E, \mathbf{Q}, \mathbf{P})`$ cannot reconstruct $`H`$, mutual linking, or the sign of $`H`$; (ii) $`H = 0`$ does not rule out all local barriers in general (axial-slide erasure applies to axisymmetric unlinked rings without azimuthal twist); (iii) $`H \neq 0`$ does not protect an individual tube, a fixed window's charge, or a non-zero energy floor at $`\beta = 0`$; (iv) the periodic-cylinder binding law of Package 263 does not transfer to open $`\mathbb{R}^3`$ (net flux $`+2`$ across a complete plane is impossible on a constant far background); (v) naive target-cover doubling without polar smoothing and naive $`\tilde{s} = s\chi(s/\delta)^2`$ cap collapse failed smoothness/Jacobian bounds and were replaced by the exact smoothed constructions of Theorem 4.2(3).
- **Package 265 exclusions:** (i) The coarse `n = 12` mesh in `jets.json` failed even the cell-area tolerance (`25.041572489` vs. $`8\pi`$) and was explicitly rejected prior to registering `n = 48` (`REFINE.md`); (ii) periodic repetition of the moving signal across infinitely many cells would cost infinite energy (only the static background is periodic); (iii) zero spatial average over the infinite plane does not imply zero integral, zero first moment ($`A_1 = 0`$) does not exclude second-moment readability ($`A_2 \neq 0`$), and a spin-2 moment must not be conflated with a spatial vector; (iv) holomorphic lightlike transport fails strictly at $`\alpha > 0`$ by the PDE itself (not by numerical tolerance); (v) current shape during passage does not force non-zero residual charge afterward.

**Table 15.** Consolidated `OPEN` Ledger and Scope Boundaries Across Packages 262–265 (every archive path verified inside `PAPER_LXXI_PRIMARY_INPUTS.zip`).

| ID | Pkg | Status | Statement & Exact Scope Boundary | Primary Archive Path |
|---|---|---|---|---|
| `O262-1` | `262` | `closed_in_263` | Narrow-torus dichotomy ($`H = \Theta(t)`$): single degree-2 map vs. two separated degree-1 transitions — resolved in favour of strict cylinder binding in Section 3 | `packet_262/OWN.md` |
| `O262-2` | `262` | `open` | Exact leading constant for wide degree-2 maps with free angular distortion at finite $`r > 0`$, exact divergence rate of $`\inf_{d=1}\mathcal{B}/\sqrt{\beta}`$, and the crossover regime $`\beta \sim r^2`$ | `packet_262/CONSTANT.md` |
| `O262-3` | `262` | `open` | Existence of smooth finite-$`(r, \beta)`$ minimizers, fluctuation spectrum, coalescence timescale, and local transitions in the number of centres along $`z`$ | `packet_262/LOCALIZE.md` |
| `O262-4` | `262` | `open` | Open-space returning closed rings with non-zero linking or prescribed spatial angular momentum (partially addressed via Hopf linking in Section 4; prescribed angular momentum remains open) | `packet_262/RETURN.md` |
| `O263-1` | `263` | `open` | Optimal four-real-parameter profile $`(B, c)`$ attaining $`C_* = \min 2\sqrt{H_m T_m}`$ in $`w = B + c\cosh Z`$ (whether $`B = 0`$ minimizes or a $`B \neq 0`$ two-branch-point profile lowers $`C_*`$ further) | `packet_263/OPEN.md` |
| `O263-2` | `263` | `open` | Existence and stability of smooth stationary minimizers with the same binding selection at finite $`(r, \beta)`$ where global charge-restoration terms can compete with the $`O(r\sqrt{\beta})`$ gap | `packet_263/OPEN.md` |
| `O263-3` | `263` | `open` | Dynamical capture into the bound cylinder state by radiating excess energy into longitudinal waves in the free Cauchy problem | `packet_263/OPEN.md` |
| `O263-4` | `263` | `open` | Dynamical stability of a closed finite ring in open $`\mathbb{R}^3`$ carrying both fibres and flux return | `packet_263/OPEN.md` |
| `O264-1` | `264` | `open` | Principal open fork at $`H = 2`$: whether $`\mu_2 < 2\mu_1`$ strictly over all unconstrained smooth maps (Theorem 4.2(1) excludes linked round/curved full-flux tubes; Theorem 4.2(3) forces strict binding at $`H = 2`$ or $`H = 4`$; proving $`\mu_2 < 2\mu_1`$ requires a lower certificate on $`\mu_1`$) | `packet_264/OPEN.md` |
| `O264-2` | `264` | `open` | Existence of a barrier-free smooth homotopy from linked $`H = 2`$ rings to two cheaper separated $`H = 1`$ units (initial descent and cheaper endpoint are proven separately; contact reconnection cost is uncontrolled) | `packet_264/OPEN.md` |
| `O264-3` | `264` | `open` | Bounded-cost sequences joined by thin bridges spanning a wide colour range, variable tube cross-sections, tight curvature bends ($`a_i\max\lvert\kappa_i\rvert > 2/3`$), and partial disk flux covers | `packet_264/OPEN.md` |
| `O264-4` | `264` | `open` | Attainment of smooth open-space minimizers, dynamical stability, motion, decay, and pair creation of opposite-$`H`$ states ($`H_{\mathrm{tot}} = 0`$) from wave collisions | `packet_264/OPEN.md` |
| `O264-5` | `264` | `open` | Fast-rotor joint limit ($`r \uparrow 1`$ simultaneously with $`\beta \downarrow 0`$) and prescribed non-zero total spatial momentum $`\mathbf{P} \neq 0`$ | `packet_264/OPEN.md` |
| `O265-1` | `265` | `open` | Whether any non-holomorphic static periodic support at $`\alpha > 0`$ admits a flat zero-mode Bloch band across transverse phases supporting localized lightlike transport | `packet_265/OPEN.md` |
| `O265-2` | `265` | `open` | Nonlinear stability of localized saturated waves under head-on wave collisions and non-holomorphic perturbations, and spontaneous nucleation of the support or memory strip from a uniform state | `packet_265/OPEN.md` |
| `O265-3` | `265` | `open` | Isotropic multi-directional transport of two independent transverse components on a single 3D background (here the support fixes the $`z`$-axis), and comparison on a homogeneous rotating background | `packet_265/OPEN.md` |
| `O265-4` | `265` | `open` | Non-Gaussian tail classes, non-zero transverse-degree changes, and the finite-length cost of closing the periodic support into a bounded open-space object | `packet_265/OPEN.md` |

---

## 7. Provenance & Deterministic Verification

To verify the entire 6-file release bundle offline (pure Python 3 stdlib, zero `ast.Assert`, `signal.alarm(60)`):

```sh
shasum -a 256 -c SHA256SUMS_PAPER_LXXI.txt
PYTHONDONTWRITEBYTECODE=1 python3 -B verify_paper_lxxi.py
PYTHONDONTWRITEBYTECODE=1 python3 -B -O verify_paper_lxxi.py --self-test-tamper
```

> [Line omitted in this extract.]
> [Line omitted in this extract.]
> [Line omitted in this extract.]
