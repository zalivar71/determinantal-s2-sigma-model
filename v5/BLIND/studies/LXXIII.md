# Study LXXIII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, Symbol Conventions, and Verification Architecture

All dynamical, variational, spectral, and topological results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (flat signature $`-+++`$, $`c = 1`$) with fixed dimensionless parameter $`\alpha \ge 0`$:

```math
\mathcal{L}_\alpha(N, \partial N) = F_\alpha(1) - F_\alpha(D), \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha} = l_\alpha\sqrt{D} + \beta D, \qquad \beta = \frac{\alpha}{1 + 2\alpha} \in \bigl[0, \tfrac{1}{2}\bigr), \qquad l_\alpha = 1 - 2\beta,
```

where $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ is a smooth (or $`W^{1,2}_{\mathrm{loc}}`$ in Theorem 5.1(3)) unit-vector field ($`\lvert N\rvert = 1`$) with quiet-infinity asymptotic state $`e \in S^2`$ on finite-body branches, and the tangent-plane determinant on $`T_N S^2`$ is

```math
C = I + V V^{\mathsf{T}} - N_t N_t^{\mathsf{T}}, \qquad V = (N_x, N_y, N_z), \qquad D = \det_{\tan}(C) = -\det(\eta + dN^{\mathsf{T}} dN) > 0.
```

> [Line omitted in this extract.]

```math
\begin{aligned}
\Pi &= M N_t, & e &= \Pi \cdot N_t - \mathcal{L}_\alpha, & S_i &= -\Pi \cdot N_i, & T_{ij} &= N_i \cdot M N_j + \mathcal{L}_\alpha\delta_{ij}, \\
\mathbf{q} &= N \times \Pi, & \mathbf{j}_i &= -N \times M N_i, & J v &= N \times v, & F_{\mu\nu} &= N \cdot (N_\mu \times N_\nu), \\
B &= (F_{23}, F_{31}, F_{12}), & E^{\mathrm{em}}_i &= F_{ti}, & C^{\mathrm{can}}_i &= -\Pi \cdot J N_i, & j &= F_{xy},
\end{aligned}
```

with Euler–Lagrange equation equal to the $`T_N S^2`$-projection of $`\partial_t \Pi - \partial_i(M N_i) = 0`$ and exact local conservation laws $`e_t + \partial_i S_i = 0`$, $`S_{j,t} + \partial_i T_{ij} = 0`$, and $`\mathbf{q}_t + \partial_i\mathbf{j}_i = 0`$ (since $`M`$ is a polynomial in $`C`$ and commutes with $`C`$).

To prevent any symbol collision across Sections 1–6, every section-local quantity carries an explicit disambiguated symbol: $`C`$ is the tangent matrix while $`C^{\mathrm{can}}_i = -\Pi \cdot J N_i`$ is the canonical flux, $`C_{\mathrm{hel}} = (3/(16\pi^2))^{1/3}`$ is the helicity constant in Section 5, and $`C_i`$ denotes a spatial grid cube in Section 5; $`H`$ denotes the normalized Hopf/helicity invariant $`16\pi^2 H = \int A \cdot B`$ while $`\mathcal{H}(b) = \int b \cdot \mathrm{curl}(-\Delta)^{-1} b`$ is the unnormalized helicity quadratic form, $`H_{\mathrm{tr}} = \mathcal{D}^\dagger r_{\mathrm{w}}^{-1}\mathcal{D}`$ is the transverse Jacobi operator in Section 4, and $`H_{\mathrm{rf}} = \sqrt{(r + j)(r + h^2 j)}`$ is the root-action algebraic factor in Table 8; $`B = (F_{23}, F_{31}, F_{12})`$ is the area 2-form vector while $`B_{\mathrm{ring}}`$ is the ring eigenvalue in Section 2, $`B_{\mathrm{tan}}`$ is the unit holomorphic tangent field $`\delta w = 1`$ in Section 4, and $`B_r(x)`$ is the open ball of radius $`r`$ in Section 5; $`b_{\mathrm{c}}(u) \in \mathbb{C}`$ is the holomorphic shape coordinate in Sections 3–4 (never a background determinant), $`b_{\mathrm{cut}} = \sqrt{L R}`$ is the ring cutoff scale in Section 2, and $`b_{\mathrm{ball}} = \sqrt{3} R`$ is the tracking ball radius in Section 5; $`\beta = \alpha/(1 + 2\alpha)`$ is the global coupling while $`\beta_{\mathrm{g}} = (p - l)/(p + l)`$ is the group velocity in Section 4; $`m_{\mathrm{hel}} = 2\sqrt{\beta}(16\pi^2/C_{\mathrm{hel}})^{3/4}`$ is the helicity mass floor in Section 5 while $`m_{\mathrm{ell}} = r^2/(1 + r^2)`$ is the elliptic modulus in Section 3 and $`m_{\mathrm{wt}} \in \mathbb{Z}_{>0}`$ is the logarithmic weight exponent in Section 2; $`K_{\mathrm{ell}}, E_{\mathrm{ell}}`$ are complete elliptic integrals while $`\mathbf{K}`$ is the transport curvature vector in Section 3 and $`K_{\mathrm{ax}}(t, z)`$ is the half-space axial charge in Section 4; and $`S_i`$ is momentum/energy flux while $`S_{\mathrm{f}} = \sin f`$ in Section 2 and $`S_{\mathrm{wt}}`$ is the symmetric logarithmic-weight operator.

Throughout this monograph, three epistemic tiers are strictly separated:
- **Tier I (Exact Continuum Theorems, Theorems 2.1–5.2):** Every obstruction, energy estimate, curvature classification, aperture deconvolution bound, lightcone optical balance, torus dispersion split, helicity inequality, cube localization lemma, and subluminal tracking bound is derived cleanly from scratch strictly inside unmodified $`\mathcal{L}_\alpha`$ with complete hypotheses, explicit regularity classes, and exact limit orders.
> [Line omitted in this extract.]
- **Tier III (Exclusions, Negative Controls, and `OPEN` Ledger, Section 6 & Table 17):** Every rejected hypothesis, archived pre-correction error (`packet_271/raw/rejected.json`, `packet_273/raw/initial.json`), negative control, and open dynamical problem across Packages 270–273 is recorded transparently with verified `packet_270..273/` archive paths inside `PAPER_LXXIII_PRIMARY_INPUTS.zip`.

---

<a id="p270"></a>
## 2. Finite-Return Obstructions, Curved-Ring Tension Balance, and Large-Radius Momentum Passage (Package 270)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Energy Dominance, Compact-Slice Return Prohibition Without Spectral Gap, and Infinite-Tail Rotated-Return Prohibition at All $`\alpha \ge 0`$):**
*Let $`\alpha \ge 0`$ be fixed ($`\mathcal{L}_\alpha = F_\alpha(1) - F_\alpha(D)`$, $`2 F'_\alpha(1) = 1`$) on $`\mathbb{R}^{1,3}`$ with quiet infinity $`N \to e \in S^2`$ and $`D > 0`$. Then:*

1. *(Pointwise energy dominance and global plane-flux cap.) At fixed spatial Jacobian $`V`$, the admissible velocity domain $`D = \det(I + V V^{\mathsf{T}}) - u^{\mathsf{T}}\mathrm{adj}(I + V V^{\mathsf{T}}) u > 0`$ is a strictly convex ellipsoid on which $`\mathcal{L}_\alpha`$ is strictly convex in $`u = N_t`$, making the Legendre map $`u \mapsto \Pi = M u`$ a smooth bijection at fixed $`(N, V)`$. Testing $`u_* = \pm N_s`$ along any unit direction $`s`$ gives $`D_* \ge 1`$ and $`e - \Pi \cdot u_* \ge -\mathcal{L}_\alpha(u_*) \ge 0`$, hence pointwise $`e \ge \lvert S\rvert`$. On any smooth isolated finite-energy evolution with vanishing lateral flux as the transverse cutoff recedes, the net normal momentum transfer across any fixed plane over $`[t_1, t_2]`$ equals the half-space momentum increment and obeys*

```math
\left\lvert\int_{t_1}^{t_2}\!\!\int_{x_1 = x_0} T_{11}\,dA\,dt\right\rvert \le 2 E, \qquad \lim_{T \to \infty} \frac{1}{T}\int_0^T\!\!\int_{x_1 = x_0} T_{11}\,dA\,dt = 0.
```

2. *(Compact-slice exact-return prohibition without temporal gap.) Suppose that at $`t = 0`$ the Cauchy data $`(N, \Pi)`$ coincide with the constant rest state $`(e, 0)`$ outside a ball, and that the smooth free evolution on $`\mathbb{R}^{1,3}`$ with $`D > 0`$ returns **all** data $`(N, \Pi)`$ at some $`T > 0`$ up to a single paired spatial isometry and target orthogonal map fixing $`e`$:*

```math
N(T, A x + b) = U N(0, x), \qquad \Pi(T, A x + b) = U \Pi(0, x), \qquad A, U \in O(3), \quad U e = e.
```

   *Then $`N`$ is identically constant on $`\mathbb{R}^{1,3}`$. In particular, neither non-zero Hopf invariant $`H \neq 0`$ nor a non-zero static average deformation inside the ball can evade this prohibition.*
   *Proof sketch.* Strict velocity convexity gives $`N_t(T, A x + b) = U N_t(0, x)`$, and invertibility of the kinetic block determines every higher time derivative recursively, gluing the smooth strip $`[0, T]`$ smoothly to all $`t \in \mathbb{R}`$ via $`N(t + T, A x + b) = U N(t, x)`$. Integrating $`e_t + \nabla \cdot S = 0`$ over backward lightcones using $`e \ge \lvert S\rvert`$ confines support on $`[0, T]`$ inside the initial ball expanded by $`t`$. If $`E > 0`$, then strict inequality $`\lvert\mathbf{P}\rvert < E`$ holds (equality would simultaneously force zero transverse gradients via the tangent-cone inequality and transverse compactness). The center of energy moves as $`x_c(t) = x_c(0) + V t`$ with $`V = \mathbf{P}/E`$, $`\lvert V\rvert < 1`$, forcing $`A V = V`$ and (after shifting the origin to $`x_c(0)`$) $`b = V T`$; hence support stays in the tube $`\lvert x - V t\rvert \le C`$ for all $`t`$. Applying a Lorentz boost of velocity $`V`$ (which commutes with $`A`$ and preserves $`\mathcal{L}_\alpha`$ and $`D`$) makes the translation purely temporal with period $`T' = T\sqrt{1 - \lvert V\rvert^2}`$ and confines support inside one fixed ball for all $`t`$. Writing $`w = (N_1, N_2)`$ near $`e`$ in the outer annulus, the Euler–Lagrange equation takes the exact quasilinear form $`(\Delta - \partial_t^2) w = f_{\mathrm{nl}}`$ with $`\lvert f_{\mathrm{nl}}\rvert \le C(\lvert\partial w\rvert^2\lvert\partial^2 w\rvert + \lvert w\rvert\lvert\partial w\rvert^2)`$, and the temporal gluing preserves the real inner product and commutes with $`\Delta_\Omega`$ and radial weights. Setting $`s = \log r`$, $`y = r^{m_{\mathrm{wt}} + 1/2} w`$ ($`m_{\mathrm{wt}} \in \mathbb{Z}_{>0}`$), $`B_\Omega = -\Delta_\Omega + 1/4`$, $`S_{\mathrm{wt}} = \partial_s^2 + m_{\mathrm{wt}}^2 - B_\Omega - r^2\partial_t^2`$, and $`A_{\mathrm{wt}} = -2 m_{\mathrm{wt}}\partial_s`$, direct integration by parts over one period $`T'`$, the sphere $`S^2`$, and $`ds`$ yields the **all-harmonic positive commutator identity**

```math
U_{\mathrm{wt}}^2 = \|(S_{\mathrm{wt}} + A_{\mathrm{wt}}) y\|^2 = \|S_{\mathrm{wt}} y\|^2 + 4 m_{\mathrm{wt}}^2 \|y_s\|^2 + 4 m_{\mathrm{wt}} \|r y_t\|^2,
```

   *together with $`(m_{\mathrm{wt}} - 1/4)\|y\|^2 \le \|y\| U_{\mathrm{wt}} + \|y_s\|^2 + \|r y_t\|^2`$, controlling $`m_{\mathrm{wt}}\|y\|`$ and $`\|\nabla_\Omega y\|`$ uniformly in $`m_{\mathrm{wt}}`$ **without requiring any temporal spectral gap** (holding even at frequency $`\nu = 0`$). If the minimal outer support radius were strictly positive, smoothness makes $`w, \partial w, \partial^2 w`$ arbitrarily small on a thin inner annulus just inside that radius; applying the identity with an inner cutoff absorbs $`f_{\mathrm{nl}}`$ and shrinks the outer radius, contradicting minimality, while smoothness rules out single-point support. (Sufficiency of matching $`N`$ alone without $`\Pi`$ is not claimed, nor are near-returns, partial retention after radiation to infinity, or non-periodic dynamics excluded.)*
3. *(Infinite-tail rotated-return prohibition.) Let $`N : \mathbb{R}^{1,3} \to S^2`$ be a smooth finite-energy solution at any fixed $`\alpha \ge 0`$ with $`D > 0`$ and $`N \to e`$ uniformly over a period $`T > 0`$, satisfying either rotated return $`N(t + T, x) = R_e(\gamma) N(t, x)`$ with $`\gamma \notin 2\pi\mathbb{Z}`$ or ordinary periodicity with identically zero time-average of $`w = (N_1, N_2)`$ at every $`x`$. Assume **either** of the two tail-regularity conditions in the rest frame: (i) $`w, \partial w = O(\lvert x\rvert^{-1})`$, $`\partial^2 w = o(1)`$ uniformly over the period; **or** (ii) all derivatives of $`w`$ of orders $`1 \dots 5`$ are square-integrable over one period outside some ball, with derivatives up to order $`4`$ uniformly bounded there. Then $`N`$ is identically constant everywhere.*
   *Proof sketch.* The discrete temporal frequencies $`(2\pi k + \gamma)/T`$ (or non-zero harmonics in the zero-mean case) provide a strict temporal gap $`\|w_t\|_t \ge \nu \|w\|_t`$ ($`\nu > 0`$). Under condition (ii), convolving the cut-off equation with the retarded kernel $`-1/(4\pi\lvert x - y\rvert)`$ on each non-zero harmonic (eliminating any homogeneous spherical-Bessel remainder by $`L^2`$-integrability and radial averaging) yields $`M_2(R) \le C/R + o(1) M_2(R/2)`$, recovering condition (i) and $`\|f_{\mathrm{nl}}\|_t \le o(1)\lvert x\rvert^{-1}(\|w\|_t + \|\partial w\|_t)`$. Setting $`v = r w`$, $`E(r) = \|v_r\|^2 + \|v_t\|^2 + r^{-2}\|\nabla_\Omega v\|^2`$, $`F = E - 2 r^{-2}\|\nabla_\Omega v\|^2`$, $`H(R) = \int_R^\infty E(r)\,dr`$, the identities $`(r F)' \ge E/2`$ and $`(v, v_r)' = 2\|v_r\|^2 - F + (v, g)`$ give $`H(4 R) \le C H(R)/R`$, proving super-polynomial decay $`r^k E(r) \in L^1`$ for all $`k > 0`$. Removing the outer cutoff in the logarithmic-weight identity above and sending $`m_{\mathrm{wt}} \to \infty`$ forces $`w \equiv 0`$ outside $`2 R`$, after which the same shrinking-annulus contradiction forces $`N \equiv e`$ globally. In particular, rigid internal rotation of any smooth finite-energy shape at any non-zero rate is excluded under (i) or (ii). (Ordinary periodicity with a non-zero static tail component lacks the temporal gap and is explicitly not covered.)*

**Theorem 2.2 (Exact Straight-Column Impulse Passage, Compact Tension-Balanced Rings, Large-Radius Free Passage Limit, and Curvature-Driven Charge Drift at $`\alpha = 0`$):**
*Fix $`\alpha = 0`$ ($`\mathcal{L}_0 = 1 - \sqrt{D}`$). Then:*

1. *(Exact straight-column rotational waves and zero-charge impulse transfer.) In cylindrical cross-section coordinates $`d e^{i\theta} = \xi + i z`$ along an infinite straight axis $`s`$, the degree-2 map $`f(d) = 2\arctan(d^2/L^2)`$, $`\psi = 2\theta + \Phi(t - s)`$ ($`L > 0`$, arbitrary smooth $`\Phi`$) solves the full nonlinear PDE identically for all $`t`$ with $`C = (1 + J) I`$, $`D = (1 + J)^2 \ge 1`$, $`M = I`$, $`J = f'^2 = 4\sin^2 f/d^2`$, static tension $`\mathcal{T} = \int J\,dA = 8\pi`$, rotational inertia $`I = \int\sin^2 f\,dA = \pi^2 L^2`$, and exact sectional densities ($`a = \Phi'`$):*

```math
\int e = \mathcal{T} + I a^2, \qquad \int S_s = I a^2, \qquad \int T_{ss} = -\mathcal{T} + I a^2, \qquad \int q = \int j_s = I a, \qquad S \cdot B = 0.
```

   *Comparing $`\Phi(u) = \omega u + \chi(u)`$ (smooth compactly supported $`\chi \not\equiv 0`$) against the background $`\chi = 0`$ gives exact zero net charge passage and strictly positive longitudinal momentum transfer across every complete cross-section,*

```math
\int \Delta j_s\,dt = 0, \qquad \int \Delta T_{ss}\,dt = I \int (\chi')^2\,du > 0,
```

   *invariant under $`\chi \mapsto -\chi`$. Moreover, the linearized open-column operator $`-\partial_s^2 + H_{\mathrm{tr}}`$ ($`H_{\mathrm{tr}} \ge 0`$) possesses no $`L^2`$ eigenfunctions (even when $`\ker H_{\mathrm{tr}} \neq 0`$, since $`\lambda - k_s^2`$ meets the countable point spectrum of $`H_{\mathrm{tr}}`$ only on a measure-zero set of $`k_s`$; this does not assert a general nonlinear scattering theorem).*
2. *(Compact degree-2 ring initial data, tension root, and immediate curvature-driven charge drift.) In cylindrical coordinates $`(\rho, \varphi, z)`$ with $`\rho = R + d\cos\theta`$, $`z = d\sin\theta`$, cutoff scale $`b_{\mathrm{cut}} = \sqrt{L R}`$, $`2 b_{\mathrm{cut}} < R`$, define at $`t = 0`$ the smooth compactly supported ring data*

```math
\pi - f(d) = 2\arctan\!\left(\frac{L^2 \chi_0(d/b_{\mathrm{cut}})}{d^2}\right), \qquad \psi = 2\theta - n\varphi, \qquad N_t = \omega e_3 \times N, \qquad \omega = \frac{n}{R}, \quad n \in \mathbb{Z}\setminus\{0\},
```

   *where $`\chi_0 \equiv 1`$ on $`[0, 1]`$, $`\chi_0 \equiv 0`$ on $`[2, \infty)`$, and $`\chi_0(1 + y) = e^{-1/(1-y)}/(e^{-1/y} + e^{-1/(1-y)})`$ on $`(0, 1)`$. Then the Hopf linking invariant is $`H = -2 n`$ ($`\gcd(2, \lvert n\rvert)`$ components per regular colour), $`C`$ is diagonal with $`A_{\mathrm{ring}} = 1 + f'^2`$, $`B_{\mathrm{ring}} = 1 + S_{\mathrm{f}}^2(4/d^2 + k^2 - \omega^2)`$ ($`S_{\mathrm{f}} = \sin f`$, $`k = n/\rho`$, $`h = S_{\mathrm{f}}^2\sqrt{A_{\mathrm{ring}}/B_{\mathrm{ring}}}`$), and $`D = A_{\mathrm{ring}} B_{\mathrm{ring}} \ge 1 - \frac{2\omega^2 L}{R}\cdot\frac{4(5/3)^{5/4}}{(1 + 5/3)^2} > \frac{1}{2}`$ across the entire registered series (converging to $`1`$ as $`R \to \infty`$ at fixed $`\omega`$). Exact initial integrals obey $`J_z^{\mathrm{space}} = n Q`$, $`\frac{d}{dt}\int e_\rho \cdot S\,d^3 x\vert_0 = 2\pi F`$ ($`F = \int T_{\hat\varphi\hat\varphi}\,dA`$), and as $`\lvert n\rvert \to \infty`$ with $`\omega`$ in a compact set bounded away from $`0`$, $`E/(2\pi R) \to 8\pi + I\omega^2`$, $`Q/(2\pi R) \to I\omega`$, and $`F \to I\omega^2 - 8\pi`$, yielding tension-balanced rings $`F = 0`$ with $`\lvert\omega\rvert \to \sqrt{8/\pi}/L`$ and linearly growing total energy $`E \sim 32\pi^2 R`$ (more generally, any tube carrying $`\ge 8\pi`$ absolute meridional area over radius $`a < R`$ obeys $`E \ge 16\pi^2(R - a)`$ at $`\alpha = 0`$). Nevertheless, **even at exact $`F = 0`$**, the exact local current divergence enforces immediate top-bottom axial-charge redistribution:*

```math
q_t = -\frac{2\sin\theta}{d\rho}\,h\left(1 + \frac{S_{\mathrm{f}}^2 k^2}{B_{\mathrm{ring}}}\right), \qquad D_q = \int \rho z q_t\,dA = -2\int h\sin^2\theta\left(1 + \frac{S_{\mathrm{f}}^2 k^2}{B_{\mathrm{ring}}}\right)\,dA < 0,
```

   *with exact global identities $`2\pi D_q = \int j_z^{(3)}\,d^3 x = P_z/\omega`$ and relative center-of-charge vs center-of-energy velocity*

```math
\dot Z_Q - \dot Z_E = P_z\left(\frac{1}{\omega Q} - \frac{1}{E}\right) < 0 \quad (\omega > 0,\text{ large balanced ring}), \qquad \frac{E}{\omega Q} \longrightarrow 2,
```

   *both speeds $`O(1/R)`$, while at $`(\rho = R, z = \pm L)`$ one has $`q_z = 0`$ identically alongside $`q_t = \mp 2(1 + \omega^2/(1 + 4/L^2))/(L R) \neq 0`$, proving the redistribution cannot be attributed to rigid axial drift.*
3. *(Large-radius free-evolution impulse passage on compact rings.) Comparing two free compact-ring releases at the same $`R`$ differing at $`t = 0`$ only inside a fixed short arc by $`\psi \mapsto \psi + \chi(-s)`$, $`\psi_t = \omega + \chi'(-s)`$ ($`s = R\varphi`$, smooth compact $`\chi`$, preserving $`H`$ and $`D > 1/2`$ for large $`R`$), the pure square-root principal symbol $`\sqrt{D}\,C^{-1} G^{\mu\nu} k_\mu k_\nu`$ ($`G_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N`$, causal cone contained in the Minkowski lightcone) supplies uniform local energy estimates on finite balls. Therefore, for **any** fixed meridional section $`s = a`$ outside the initial arc and **any** fixed $`t_1 > a + \sup\lvert\mathrm{supp}\,\chi\rvert`$ chosen **before** taking $`R \to \infty`$ (with or without setting $`F = 0`$),*

```math
\int_0^{t_1}\!\!\int_{s = a} \Delta T_{\hat\varphi\hat\varphi}\,dA\,dt \longrightarrow I \int (\chi')^2\,du > 0, \qquad \int_0^{t_1}\!\!\int_{s = a} \Delta j_{\hat\varphi}^{(3)}\,dA\,dt \longrightarrow 0.
```

   *(No estimate is claimed for $`a \sim R`$, a full revolution, a fixed total budget independent of $`a`$, or an isolated second body across vacuum; in fact, if two compact datasets are separated by an empty gap $`g`$, no cross-term can arise before $`t = g/2`$.)*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 270)

*Table 1. Tension-balanced compact rings ($`F = 0`$, $`L = 1`$, $`\alpha = 0`$) across $`n \in \{32, 128, 512\}`$ and quadrature meshes $`n_r \times n_\theta \in \{64 \times 32, 112 \times 64\}`$ (`packet_270/raw/rings.json`, root rows). Across all non-diagnostic columns (`R`, `omega`, `degree`, `energy`, `charge`, `axialP`, `dipole`, `no_weight`), coarse-vs-fine true relative difference is $`\le 8.771 \times 10^{-15}`$, degree error $`\lvert\text{degree} - 2\rvert \le 9.593 \times 10^{-14}`$, and root tension residual $`\lvert F\rvert \le 3.570 \times 10^{-14}`$ ($`\le 4.885 \times 10^{-15}`$ on the fine mesh). Note that grid-sampled $`\min D`$ differs by $`2.976 \times 10^{-5}`$ at $`n = 32`$ and $`3.289 \times 10^{-6}`$ at $`n = 128`$ (`DRIFT.md`), so only the analytical lower bound $`D > 1/2`$ is claimed.*

| $`n`$ | $`n_r \times n_\theta`$ | $`R`$ | $`\omega`$ | Degree | Grid $`\min D`$ | $`E / (2\pi R)`$ | $`Q / (2\pi R)`$ | $`P_z`$ | $`F`$ | $`D_q`$ | $`\Delta v`$ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `32` | `64x32` | `19.757706304` | `1.6196212004` | `2` | `0.99509163543` | `50.232399029` | `15.456290742` | `-142.87186177` | `-6.2172489379e-15` | `-14.039556302` | `-0.023062800856` |
| `32` | `112x64` | `19.757706304` | `1.6196212004` | `2` | `0.99506187687` | `50.232399029` | `15.456290742` | `-142.87186177` | `-4.8849813084e-15` | `-14.039556302` | `-0.023062800856` |
| `128` | `64x32` | `79.89762115` | `1.6020502007` | `2` | `0.99959597505` | `50.260149098` | `15.680962482` | `-142.91066915` | `-7.9936057773e-15` | `-14.197394942` | `-0.0056678323474` |
| `128` | `112x64` | `79.89762115` | `1.6020502007` | `2` | `0.99959268626` | `50.260149098` | `15.680962482` | `-142.91066915` | `-3.7747582837e-15` | `-14.197394942` | `-0.0056678323474` |
| `512` | `64x32` | `320.52356915` | `1.5973864305` | `2` | `0.99997142025` | `50.264939515` | `15.733035181` | `-142.85672092` | `3.5693670242e-14` | `-14.233470909` | `-0.0014113053961` |
| `512` | `112x64` | `320.52356915` | `1.5973864305` | `2` | `0.99997122539` | `50.264939515` | `15.733035181` | `-142.85672092` | `1.9428902931e-15` | `-14.233470909` | `-0.0014113053961` |

*Table 2. Meridional tension sign-bracketing at $`\omega \in \{0.85, 1, 1.15\}\sqrt{8/\pi}`$ and curvature/cylindrical-weight diagnostics on the $`F = 0`$ root (`packet_270/raw/rings.json`). Total charge-rate neutrality holds to $`\lvert\int\rho q_t\,dA\rvert \le 4.080 \times 10^{-16}`$, omitting the cylindrical divergence weight alters $`D_q`$ by a factor of $`> 3`$ (`-4.505` vs `-14.040` at $`n = 32`$), $`q_t(R, 1) \neq 0`$ where $`q_z = 0`$, and the center-speed ratio $`E/(\omega Q)`$ converges cleanly to $`2`$ as $`n \to \infty`$.*

| $`n`$ | $`n_r \times n_\theta`$ | $`F_{\mathrm{low}}`$ | $`F_{\mathrm{line}}`$ | $`F_{\mathrm{high}}`$ | $`D_q^{\mathrm{no\text{-}wt}}`$ | $`\int\rho q_t\,dA`$ | $`q_t(R, 1)`$ | $`E / (\omega Q)`$ |
|---|---|---|---|---|---|---|---|---|
| `32` | `64x32` | `-7.4189754479` | `-0.72373889618` | `6.9990801859` | `-4.5052689751` | `-3.5003359901e-16` | `-0.15433315417` | `2.0066202403` |
| `32` | `112x64` | `-7.4189754479` | `-0.72373889618` | `6.9990801859` | `-4.5052689751` | `3.7472906331e-17` | `-0.15433315417` | `2.0066202403` |
| `128` | `64x32` | `-7.0951016807` | `-0.19593037237` | `7.808032569` | `-4.4098580534` | `-2.7075795162e-16` | `-0.03788130228` | `2.0006675871` |
| `128` | `112x64` | `-7.0951016807` | `-0.19593037237` | `7.808032569` | `-4.4098580534` | `-3.3161189338e-17` | `-0.03788130228` | `2.0006675871` |
| `512` | `64x32` | `-7.0055992405` | `-0.050815673847` | `8.0281402432` | `-4.3842675409` | `-4.0795682307e-16` | `-0.0094241349281` | `2.0000583206` |
| `512` | `112x64` | `-7.0055992405` | `-0.050815673847` | `8.0281402432` | `-4.3842675409` | `8.95921651e-17` | `-0.0094241349281` | `2.0000583206` |

*Table 3. Straight-column compact phase-pulse transfer ($`\chi(u) = \exp(-1/(1 - u^2))`$ on $`(-1, 1)`$, $`L = 1`$, $`\omega = \sqrt{8/\pi}`$, `packet_270/raw/pulse.json`). Net charge passage vanishes to $`\lvert\Delta Q\rvert \le 8.407 \times 10^{-17}`$, $`n = 96`$ vs $`160`$ relative difference is $`\le 3.494 \times 10^{-14}`$, and direct and reversed-pulse transfers match $`I\int(\chi')^2\,du`$ to $`\le 6.592 \times 10^{-16}`$.*

| $`n`$ | Net Charge $`\Delta Q`$ | Direct $`\int\Delta T_{ss}\,dt`$ | Reversed $`\chi \mapsto -\chi`$ | Exact $`I\int(\chi')^2\,du`$ |
|---|---|---|---|---|
| `96` | `3.6867071259e-17` | `4.0424622574` | `4.0424622574` | `4.0424622574` |
| `160` | `-8.4066954327e-17` | `4.0424622574` | `4.0424622574` | `4.0424622574` |

*Table 4. Direct quadrature verification of the all-harmonic logarithmic-weight commutator identity $`\|(S_{\mathrm{wt}} + A_{\mathrm{wt}}) y\|^2 = \|S_{\mathrm{wt}} y\|^2 + 4 m_{\mathrm{wt}}^2 \|y_s\|^2 + 4 m_{\mathrm{wt}} \|r y_t\|^2`$ (`packet_270/raw/weight.json`, $`n \in \{128, 192\}`$). LHS and RHS agree to relative difference $`\le 4.318 \times 10^{-16}`$ across all rows (including the gapless $`\nu = 0`$ static harmonic!), $`n = 128`$ vs $`192`$ relative difference is $`\le 1.538 \times 10^{-13}`$, and flipping the commutator sign creates a discrepancy $`\ge 1.3316`$ for every non-zero frequency $`\nu \neq 0`$ (while collapsing identically at $`\nu = 0`$, where $`4 m_{\mathrm{wt}}\|r y_t\|^2 = 0`$, confirming why no temporal gap is needed in Theorem 2.1(2)).*

| $`n`$ | $`m_{\mathrm{wt}}`$ | $`l`$ | $`\nu`$ | LHS $`U_{\mathrm{wt}}^2`$ | RHS Identity | Wrong-Sign Control |
|---|---|---|---|---|---|---|
| `128` | `1` | `0` | `1` | `12.10561636` | `12.10561636` | `10.773994122` |
| `128` | `3` | `3` | `2` | `34.018648831` | `34.018648831` | `18.039181985` |
| `128` | `4` | `2` | `0` | `41.712391378` | `41.712391378` | `41.712391378` |
| `128` | `6` | `7` | `3` | `131.658511` | `131.658511` | `59.750910189` |
| `192` | `1` | `0` | `1` | `12.10561636` | `12.10561636` | `10.773994122` |
| `192` | `3` | `3` | `2` | `34.018648831` | `34.018648831` | `18.039181985` |
| `192` | `4` | `2` | `0` | `41.712391378` | `41.712391378` | `41.712391378` |
| `192` | `6` | `7` | `3` | `131.658511` | `131.658511` | `59.750910189` |

---

<a id="p271"></a>
## 3. Curvature-Classified Vector Transport, Zero-Gap Rank-3 Synthesis, and Direct Aperture Readout (Package 271)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Operational Polarization Quotient, Curvature Law on the Open-Plane Holomorphic Family, Unique Sign-Reversal Radius $`r_*`$, Rank-3 Zero-Gap Scaling, and Root-Action Angular Flux Identity at $`\alpha = 0`$):**
*Fix $`\alpha = 0`$ on $`\mathbb{R}^2 \times \mathbb{R}_z`$. Then:*

1. *(Operational bound-vs-transport invariance.) Modifying any conserved current by an antisymmetric divergence $`\partial_\nu K^{\mu\nu}`$ ($`K^{\mu\nu} = -K^{\nu\mu}`$, i.e. $`(-\mathrm{div}\,P, \partial_t P + \mathrm{curl}\,M_b)`$) whose polarization $`P`$ returns uniquely whenever local field data return and whose lateral circulation vanishes after background subtraction contributes identically zero to the full-pass transported integral $`\int_{-\infty}^\infty dt\int_{\mathbb{R}^2} j_z\,dx_1 dx_2`$. (A zero full-pass integral for one experiment does not prove a current is bound, and adding a polarization variable with independent memory outside the field data is forbidden.)*
2. *(Exact one-way family, observables, and curvature classification.) For $`u = t - z`$, $`\xi = x_1 + i x_2`$, $`L > 0`$, and smooth compactly supported complex profiles $`X(u), b_{\mathrm{c}}(u)`$, the holomorphic wave*

```math
\zeta = \frac{\xi - X(u)}{L}, \qquad y = \zeta^2, \qquad w = y + b_{\mathrm{c}}(u), \qquad N = \frac{(2\Re w, 2\Im w, 1 - \lvert w\rvert^2)}{1 + \lvert w\rvert^2}, \qquad \Pi = N_t,
```

   *solves the full nonlinear $`\alpha = 0`$ PDE identically with $`j = 4\lvert\zeta\rvert^2 g/L^2`$, $`g = 4/(1 + \lvert w\rvert^2)^2`$, $`C = (1 + j) I`$, $`D = (1 + j)^2 \ge 1`$, $`M = I`$, $`\mathbf{j}_z = \mathbf{q}`$, $`C^{\mathrm{can}}_i = F_{ti}`$, $`C^{\mathrm{can}}_z = 0`$, and $`S \cdot B = 0`$, $`\mathbf{j}_i B_i = 0`$ on regular layers. Its exact area-weighted moments ($`\langle f\rangle_j = (8\pi)^{-1}\int f j\,d^2 x`$) and excess-work/momentum budgets over the static degree-2 support are*

```math
\langle\xi\rangle_j = X, \qquad \langle(\xi - X)^2\rangle_j = -L^2 b_{\mathrm{c}}, \qquad \int (F_{2t}, F_{t1})\,d^2 x = \int S_\perp\,d^2 x = 8\pi X', \qquad \int (e - e_0)\,d^2 x = \int S_z\,d^2 x = 8\pi\lvert X'\rvert^2 + I(b_{\mathrm{c}})\lvert b_{\mathrm{c}}'\rvert^2,
```

   *with $`I(b_{\mathrm{c}}) = \int g\,d^2 x`$. By inversion symmetry about $`X`$, translations $`X'`$ contribute zero sectional vector Noether charge instantaneously, while $`\int\mathbf{q}\,d^2 x = \mathbf{A}_b(b_{\mathrm{c}}')`$ ($`\mathbf{A}_b(db_{\mathrm{c}}) = \int N \times d_{b_{\mathrm{c}}} N\,d^2 x`$) admits the explicit bound-plus-transport splitting ($`r = \lvert b_{\mathrm{c}}\rvert`$, $`J(r) = \int (1 + \lvert w\rvert^2)^{-1}\,d^2 x`$)*

```math
A_+ = i\bigl[I(b_{\mathrm{c}}) - I(0)\bigr]\,db_{\mathrm{c}} + i\,d\!\left[I(0) b_{\mathrm{c}} - \int\bigl(N_+(b_{\mathrm{c}}) - N_+(0)\bigr)\,d^2 x\right], \qquad A_3 = -2\frac{J'(r)}{r}\Im(\bar b_{\mathrm{c}}\,db_{\mathrm{c}}).
```

   *Differentiating $`\mathbf{A}_b`$ yields the exact curvature 2-form $`d\mathbf{A}_b = \mathbf{K}(b_{\mathrm{c}})\,db_1 \wedge db_2`$ and Green's theorem formula for any piecewise-smooth closed cycle of winding multiplicity $`n(c)`$ (positive $`db_1 \wedge db_2`$ orientation in increasing $`u`$):*

```math
\mathbf{K}(b_{\mathrm{c}}) = 2\int N g\,d^2 x = (-\nabla I, \; I + r I'), \qquad \mathbf{Q} = \int_{\mathbb{C}} n(c)\,\mathbf{K}(c)\,d^2 c.
```

   *Writing $`m_{\mathrm{ell}} = r^2/(1 + r^2)`$ and complete elliptic integrals $`K_{\mathrm{ell}}(m_{\mathrm{ell}}), E_{\mathrm{ell}}(m_{\mathrm{ell}})`$, exact radial-angular integration gives*

```math
I(r) = 2\pi L^2\sqrt{1 - m_{\mathrm{ell}}}\,E_{\mathrm{ell}}(m_{\mathrm{ell}}), \qquad J(r) = \pi L^2\sqrt{1 - m_{\mathrm{ell}}}\,K_{\mathrm{ell}}(m_{\mathrm{ell}}), \qquad K_3(r) = 2\pi L^2(1 - m_{\mathrm{ell}})^{3/2}\bigl(2 E_{\mathrm{ell}}(m_{\mathrm{ell}}) - K_{\mathrm{ell}}(m_{\mathrm{ell}})\bigr),
```

   *with $`I(0) = \pi^2 L^2 = I_0`$ and $`I'(r) < 0`$ for all $`r > 0`$. Because $`E_{\mathrm{ell}}`$ strictly decreases and $`K_{\mathrm{ell}}`$ strictly increases to $`+\infty`$, $`K_3(r)`$ changes sign **strictly once** at a unique $`L`$-independent radius $`r_* \approx 2.1796604317`$ ($`2 E_{\mathrm{ell}}(m_*) = K_{\mathrm{ell}}(m_*)`$, positive for $`r < r_*`$, negative for $`r > r_*`$). Consequently, identically positively oriented disk pairs centered at $`\pm c`$ cancel $`\mathbf{Q}_\perp = 0`$ and deliver strictly opposite axial signs $`Q_3 > 0`$ ($`c + h < r_*`$) vs $`Q_3 < 0`$ ($`c - h > r_*`$), can be matched to **identical pointwise excess-work profiles** $`e - e_0`$ (via retraced metric-length excursions) and identical $`X(u)`$, and decouple completely from colour-sheet permutation parity $`n(c) \bmod 2`$ (repeating a pair twice gives even winding parity everywhere while doubling $`\mathbf{Q}`$, whereas a single small loop has odd parity with arbitrarily small $`\mathbf{Q}`$). Two separated co-moving passes on the same support maintain constant gap, exact additive work and momentum, and zero inter-pass force.*
3. *(Rank-3 vector synthesis and sharp zero-gap time-work scaling.) Inside any disk $`\lvert b_{\mathrm{c}}\rvert \le a`$ ($`a > 0`$), small origin-centered loops span $`e_3`$ while opposite-orientation pairs at $`\pm c`$ span the full transverse plane, so every finite vector $`\mathbf{Q} \in \mathbb{R}^3`$ is realizable inside an arbitrarily small disk $`a \downarrow 0`$ (without introducing three new linear field polarizations). From $`I(r) = I_0(1 - 3 r^2/4 + O(r^4))`$ and $`-2 J'/r = I_0(1/2 + O(r^2))`$, the shape work $`W_b = \int I(b_{\mathrm{c}})\lvert b_{\mathrm{c}}'\rvert^2\,du`$ and pass duration $`T`$ satisfy the sharp asymptotic infima over this family:*

```math
\inf_{\mathbf{Q} = q e_3} W_b T \sim \frac{4 q^2}{I_0 a^2}, \qquad \inf_{\mathbf{Q} = q e_1} W_b T \asymp \frac{q^2}{I_0 a^4} \qquad (a \downarrow 0,\ q \neq 0).
```

   *In particular, there is **no positive energy gap** at free duration $`T`$: stretching $`T \gg a^{-4}`$ achieves any prescribed $`\mathbf{Q} \in \mathbb{R}^3`$ at arbitrarily small work $`W_b`$, amplitude $`a`$, and derivatives, with zero winding around every fixed regular non-zero colour.*
4. *(Root-action algebraic angular-flux identity.) At $`\alpha = 0`$, on a conformal transverse slice ($`N_y = J N_x`$, so $`N_x N_x^{\mathsf{T}} + N_y N_y^{\mathsf{T}} = j I`$ on $`T_N S^2`$) with $`Z = N_z`$, $`\lvert Z\rvert^2 = j`$, $`r = 1 + j`$, $`\Pi = -h Z`$, and $`H_{\mathrm{rf}} = \sqrt{(r + j)(r + h^2 j)}`$, the velocity and conjugate derivative flux obey $`N_t = -(r + j) h Z/H_{\mathrm{rf}}`$ and $`T_z^{\mathrm{conj}} = (r + h^2 j) Z/H_{\mathrm{rf}}`$. Under an angular twist $`Z_z\vert_{\mathrm{ang}} = -\Omega J Z`$, averaging over a symmetric transverse section cancels derivatives of the base map by joint inversion and scalar-profile derivatives by orthogonality, leaving the exact angular contribution to the rate of the canonical flux density $`-\Pi \cdot J Z`$ equal to $`\Omega\,j r(1 - h^2)/H_{\mathrm{rf}}`$.*

**Theorem 3.2 (Canonical-Flux Divergence Obstruction vs Spatial-Pattern Deconvolution and Direct $`H^2 \to H^1`$ Charge Recovery):**
*In the exact family of Theorem 3.1:*

1. *(Divergence-integral obstruction.) On every transverse slice, $`\int C^{\mathrm{can}}_\perp\,d^2 x = 8\pi(X_2', -X_1')`$, $`C^{\mathrm{can}}_z = 0`$, and $`\int\mathrm{div}\,C^{\mathrm{can}}\,d^2 x = 0`$ identically. Adding any unambiguous smooth local polarization with vanishing lateral trace (including all smooth background-subtracted local functions of finite jets with bounded derivatives, which decay as $`O(R^{-3})`$ on a cylinder of radius $`R`$) and returning to background at both time ends still integrates to zero between full background slices — strictly forbidding extraction of the arbitrary transported charge $`\mathbf{Q}`$ via a divergence integral of $`C^{\mathrm{can}}`$ alone.*
2. *(Spatial-pattern injectivity and direct $`H^2 \to H^1`$ charge filter at $`X = 0`$.) Setting $`X = 0`$, the time-integrated transverse canonical flux $`U_i(\xi) = \int C^{\mathrm{can}}_i(t, \xi, z)\,dt`$ (independent of $`z`$) satisfies*

```math
U_i(\xi) = -\partial_{x_i} W\bigl((\xi/L)^2\bigr), \qquad W(y) = \int g(y + c)\,n(c)\,d^2 c, \qquad \widehat{W}(k) = \widehat{g}(k)\,\widehat{n}(-k),
```

   *where $`\widehat{g}(k) = 4\pi\int_0^\infty \exp[-t - \lvert k\rvert^2/(4 t)]\,dt > 0`$ ($`\le 8\pi\exp(-\lvert k\rvert/\sqrt{2})`$ ). Hence $`W`$ on $`\mathbb{R}^2_y`$ uniquely determines $`n(c)`$ a.e. (while full deconvolution of $`n`$ is exponentially unstable at high $`\lvert k\rvert`$). However, the charge density $`V(y) = \int 2 N(y + c) g(y + c) n(c)\,d^2 c`$ (whose weighted integral $`\int V(y)\frac{L^2}{2\lvert y\rvert}\,d^2 y = \mathbf{Q}`$) avoids dividing by $`\widehat{g}(k)`$ altogether via the exact Fourier identities ($`p = \lvert k\rvert > 0`$):*

```math
V_\perp = -\nabla_y W, \qquad \widehat{V}_3(k) = -\frac{k \cdot \nabla_k \widehat{g}(k)}{\widehat{g}(k)}\,\widehat{W}(k) = \mu_{\mathrm{ap}}(\lvert k\rvert)\,\widehat{W}(k), \qquad \mu_{\mathrm{ap}}(p) = p\,\frac{\int_{\mathbb{R}} e^{-p\cosh v}\,dv}{\int_{\mathbb{R}} \cosh v\,e^{-p\cosh v}\,dv} \in (0, p),
```

   *with $`\lim_{p \downarrow 0}\mu_{\mathrm{ap}}(p) = 0`$. Because $`\mu_{\mathrm{ap}}(p)`$ is isotropic, positive, and bounded by one derivative, any measurement error $`\Delta W \in H^2(\mathbb{R}^2_y)`$ controls $`\Delta V`$ in $`H^1(\mathbb{R}^2_y)`$, and for known support bound and $`L^1`$ norm of $`n`$ ($`V(y) = O(\lvert y\rvert^{-4})`$ ), the charge error on a disk of radius $`Y`$ is bounded by $`C\sqrt{Y}\|\Delta W\|_{H^2} + O(Y^{-3})`$. (Sensor noise conversion across the degenerate map $`\xi \mapsto y = (\xi/L)^2`$ at the origin remains an open inverse-problem task.)*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 271)

*Table 5. Cross-section inertia $`I(r)`$, curvature vector $`(K_1, K_3)`$, normalized second area moment $`\langle\zeta^2\rangle_j`$, and imaginary-axis current component $`(A_2)_3`$ for real $`b_{\mathrm{c}} = r \in \{0, 0.5, 1, 2, 3\}`$ at $`L = 1`$ across two quadrature grids (`packet_271/raw/section.json`). Coarse-vs-fine maximum true relative difference across non-zero entries is $`\le 2.452 \times 10^{-10}`$, metric-vs-area residual is $`\le 2.221 \times 10^{-15}`$, and exact $`\min D = 1`$. The unique sign-reversal radius (`packet_271/raw/zero.json`) is $`r_* = 2.17966043168`$ with $`K_1(r_*) = 1.39500842506`$ and $`\lvert K_3(r_*)\rvert \le 4.047 \times 10^{-16}`$; exact rational 256-term series certify $`2 E_{\mathrm{ell}} - K_{\mathrm{ell}} > 0`$ at $`r \in \{3/8, 5/8, 15/8, 17/8\}`$ and $`< 0`$ at $`r \in \{23/8, 25/8\}`$. Archived pre-correction `packet_271/raw/rejected.json` records the duplicated factor-two error in $`(A_2)_3`$ at $`r = 0.5`$ (`3.8347292555` vs `1.9173646278`, absolute error $`\ge 1.9173`$, `FACTOR.md`).*

| $`n \times m`$ | $`r`$ | Degree | $`I(r)`$ | $`K_1(r)`$ | $`K_3(r)`$ | $`\langle\zeta^2\rangle_j`$ | $`(A_2)_3`$ |
|---|---|---|---|---|---|---|---|
| `112x160` | `0` | `2` | `9.8696044011` | `1.2442003599e-16` | `9.8696044011` | `1.3441094472e-17` | `4.5906009368e-18` |
| `112x160` | `0.5` | `2` | `8.3681563289` | `4.8811542338` | `5.927579212` | `-0.5` | `1.9173646278` |
| `112x160` | `1` | `2` | `6.0007526546` | `4.1187183749` | `1.8820342797` | `-1` | `2.2366840952` |
| `112x160` | `2` | `2` | `3.3114693523` | `1.6276987749` | `0.056071802461` | `-2` | `1.51555517` |
| `112x160` | `3` | `2` | `2.1950964192` | `0.75610760285` | `-0.073226389295` | `-3` | `0.97578677077` |
| `176x256` | `0` | `2` | `9.8696044011` | `-3.9148177074e-16` | `9.8696044011` | `-3.7458448867e-17` | `-1.9532812698e-16` |
| `176x256` | `0.5` | `2` | `8.3681563289` | `4.8811542338` | `5.927579212` | `-0.5` | `1.9173646278` |
| `176x256` | `1` | `2` | `6.0007526546` | `4.1187183749` | `1.8820342797` | `-1` | `2.2366840952` |
| `176x256` | `2` | `2` | `3.3114693523` | `1.6276987749` | `0.056071802461` | `-2` | `1.51555517` |
| `176x256` | `3` | `2` | `2.1950964192` | `0.75610760283` | `-0.073226389313` | `-3` | `0.97578677077` |

*Table 6. Positive-orientation curvature disks of radius $`1/8`$ at centers $`c \in \{\pm 0.5, \pm 2, \pm 3\}`$ across grids $`32 \times 64`$ and $`64 \times 128`$ (`packet_271/raw/disk.json` and `packet_271/raw/outer.json`). Coarse-vs-fine maximum true relative difference across non-zero columns is $`\le 2.221 \times 10^{-16}`$, exterior winding index vanishes to $`\le 2.637 \times 10^{-17}`$, opposite-center pairs $`\pm c`$ cancel $`Q_1`$ and double $`Q_3`$, and paired axial charge flips strictly from $`+0.57880131496`$ ($`c = \pm 0.5`$) and $`+0.0056667265974`$ ($`c = \pm 2`$) to $`-0.0071729510238`$ ($`c = \pm 3`$, beyond $`r_*`$) at identical positive loop orientation.*

| $`n \times m`$ | Center $`c`$ | $`Q_1`$ | $`Q_3`$ | Paired $`Q_3`$ | $`W(\xi = 1)`$ | $`U_1(\xi = 1)`$ | Inside Turns | Outside Turns |
|---|---|---|---|---|---|---|---|---|
| `32x64` | `0.5` | `0.23569046073` | `0.28940065748` | `0.57880131496` | `0.018685660189` | `0.069017557206` | `1` | `2.125891584e-17` |
| `32x64` | `-0.5` | `-0.23569046073` | `0.28940065748` | `0.57880131496` | `0.12503157736` | `0.39315201255` | `1` | `1.3252311173e-17` |
| `32x64` | `2` | `0.079947760688` | `0.0028333632987` | `0.0056667265974` | `0.0019687200629` | `0.0047300984583` | `1` | `4.4174370576e-18` |
| `32x64` | `-2` | `-0.079947760688` | `0.0028333632987` | `0.0056667265974` | `0.049277626074` | `-0.19633156588` | `1` | `1.3804490805e-18` |
| `64x128` | `0.5` | `0.23569046073` | `0.28940065748` | `0.57880131496` | `0.018685660189` | `0.069017557206` | `1` | `-2.0637713753e-17` |
| `64x128` | `-0.5` | `-0.23569046073` | `0.28940065748` | `0.57880131496` | `0.12503157736` | `0.39315201255` | `1` | `-2.4502971179e-17` |
| `64x128` | `2` | `0.079947760688` | `0.0028333632987` | `0.0056667265974` | `0.0019687200629` | `0.0047300984583` | `1` | `-2.4157858909e-17` |
| `64x128` | `-2` | `-0.079947760688` | `0.0028333632987` | `0.0056667265974` | `0.049277626074` | `-0.19633156588` | `1` | `-9.8011884715e-18` |
| `32x64` | `3` | `0.037136542779` | `-0.0035864755119` | `-0.0071729510238` | `0.00068055023112` | `0.0012820059218` | `1` | `-7.1783352186e-18` |
| `32x64` | `-3` | `-0.037136542779` | `-0.0035864755119` | `-0.0071729510238` | `0.0078884195309` | `-0.025274406864` | `1` | `-7.1783352186e-18` |
| `64x128` | `3` | `0.037136542779` | `-0.0035864755119` | `-0.0071729510238` | `0.00068055023112` | `0.0012820059218` | `1` | `-2.6366577437e-17` |
| `64x128` | `-3` | `-0.037136542779` | `-0.0035864755119` | `-0.0071729510238` | `0.0078884195309` | `-0.025274406864` | `1` | `-2.6366577437e-17` |

*Table 7. Direct $`H^2 \to H^1`$ aperture-readout multiplier $`\mu_{\mathrm{ap}}(p)`$ across $`p \in \{0.25, 1, 4, 16\}`$ and Gauss half-node counts $`n \in \{64, 96\}`$ (`packet_271/raw/filter.json`). Coarse-vs-fine true relative difference is $`\le 1.242 \times 10^{-15}`$, confirming strict inequality $`0 < \mu_{\mathrm{ap}}(p) < p`$ at every tested wavenumber.*

| Half-Nodes $`n`$ | Wavenumber $`p`$ | Multiplier $`\mu_{\mathrm{ap}}(p)`$ |
|---|---|---|
| `64` | `0.25` | `0.10284868331` |
| `64` | `1` | `0.69948393559` |
| `64` | `4` | `3.5758167439` |
| `64` | `16` | `15.522081462` |
| `96` | `0.25` | `0.10284868331` |
| `96` | `1` | `0.69948393559` |
| `96` | `4` | `3.5758167439` |
| `96` | `16` | `15.522081462` |

*Table 8. Three-point root-action angular-flux algebraic control ($`j = (1/2, 1, 2)`$, $`h = 1 + e(\langle j^2\rangle/\langle j\rangle - j)`$, $`\Omega = 1`$, $`e = \pm 0.05`$, `packet_271/raw/bracket.json`). Direct tangent contraction matches the exact scalar formula $`\langle j r (1 - h^2)/H_{\mathrm{rf}}\rangle`$ to true relative difference $`\le 7.926 \times 10^{-14}`$ at zero mean momentum shift $`\lvert\langle j(h - 1)\rangle\rvert \le 7.402 \times 10^{-17}`$.*

| Perturbation $`e`$ | Angular Rate (Direct) | Scalar Formula $`\langle j r (1 - h^2)/H_{\mathrm{rf}}\rangle`$ | Mean Momentum Shift $`\langle j(h - 1)\rangle`$ |
|---|---|---|---|
| `0.05` | `-0.0038597232001` | `-0.0038597232001` | `-3.7007434154e-17` |
| `-0.05` | `0.0033544204171` | `0.0033544204171` | `-7.4014868308e-17` |

---

<a id="p272"></a>
## 4. Neutral-Driver Open-Plane Charge Sorting and Four-Character Torus Polarization Split (Package 272)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Neutral-Driver Collision on the Open Plane, Continuous-Spectrum Axial Charge Measure, Lightcone Optical Balance, and Arbitrary-Velocity Concentration at $`\alpha = 0`$):**
*Fix $`\alpha = 0`$ on $`\mathbb{R}^2 \times \mathbb{R}_z`$ ($`u = t - z`$, $`v = t + z`$, $`\zeta = (x + i y)/L`$, $`s = \lvert\zeta\rvert^2`$, $`L > 0`$) with pre-collision counter-propagating holomorphic waves*

```math
w = \bigl(\zeta - \delta X(v)/L\bigr)^2 + \epsilon b_{\mathrm{c}}(u),
```

*where $`X(v)`$ is real smooth compactly supported (strictly charge-neutral on every slice by planar inversion, $`\int (F_{2t}, F_{t1}) = 8\pi(\delta X', 0)`$) and $`b_{\mathrm{c}}(u)`$ is complex smooth compactly supported (with total input vector charge $`\mathbf{Q}_{\mathrm{in}} = 0`$ whenever $`b_{\mathrm{c}}`$ traverses a path and its exact retraced return at any stretch factor $`T_{\mathrm{ret}} > 0`$). For any pre-fixed finite time interval, sufficiently small amplitudes $`\epsilon, \delta`$ (depending on the interval and pulse widths) ensure smooth evolution with $`D > 1/2`$ and $`O(\lvert\zeta\rvert^{-3})`$ spatial decay; the late-time limit $`t \to \infty`$ below is taken on the fixed-time Taylor coefficients $`[\epsilon^2\delta^2]`$, not uniformly in $`(\epsilon, \delta)`$. Denote the static support $`m`$ by $`g = 4/(1 + s^2)^2`$, $`j = 4 s g/L^2`$, $`r_{\mathrm{w}} = 1 + j`$, $`d = j/r_{\mathrm{w}}`$, $`H_{\mathrm{tr}} = \mathcal{D}^\dagger r_{\mathrm{w}}^{-1}\mathcal{D}`$ ($`\mathcal{D} = \nabla_x + J\nabla_y`$), and $`B_{\mathrm{tan}}`$ the tangent field $`\delta w = 1`$ ($`I_0 = (B_{\mathrm{tan}}, B_{\mathrm{tan}}) = \pi^2 L^2`$, $`(B_{\mathrm{tan}}, m_3 B_{\mathrm{tan}}) = I_0/2`$). Then:*

1. *(Co-moving linear equation, purely continuous radial spectrum, and lightcone optical theorem.) In shifted coordinates $`x' = x - \delta X(v), y`$, the $`\epsilon`$-derivative $`\xi`$ obeys the complex-linear equation*

```math
\bigl(4\partial_u\partial_v + H_{\mathrm{tr}} - 2\delta X' G_x \partial_u + 4\delta^2 X'^2 d\,\partial_u^2\bigr)\xi = 0, \qquad L_x = \nabla_x - d\mathcal{D}, \quad G_x = L_x - L_x^\dagger,
```

   *whose $`[\delta]`$-coefficient $`h`$ obeys*

```math
(4\partial_u\partial_v + H_{\mathrm{tr}}) h = 4 X' b_{\mathrm{c}}' D_*, \qquad D_* = \frac{1}{2} G_x B_{\mathrm{tan}} = -\frac{1}{2}\mathcal{D}^\dagger r_{\mathrm{w}}^{-1} B_{\mathrm{tan}} = \frac{\bar\zeta}{L}\!\left(-\frac{4 s}{(1 + s^2) r_{\mathrm{w}}} - \frac{j_s}{r_{\mathrm{w}}^2}\right).
```

   *Because $`D_*`$ lies in angular harmonic $`-1`$ of $`\delta w`$, no holomorphic $`L^2`$ zero mode exists, and the transformed radial potential decays as $`O(\rho^{-2})`$ at infinity, excluding all positive $`L^2`$ eigenvalues: thus $`d\sigma(\lambda) = (D_*, d\mathsf{P}_{H_{\mathrm{tr}}} D_*)`$ is non-zero, purely continuous (atom-free), and has finite moments of all positive orders. Skew-Hermitian lightcone evolution ($`\partial_v\widehat{\xi} = (-i H_{\mathrm{tr}}/(4 p) + \delta X' G_x/2 + i\delta^2 p X'^2 d)\widehat{\xi}`$) enforces the exact optical balance behind the $`X`$-strip ($`Z_{12} = [\delta^2]\xi`$):*

```math
\widehat{h} = e^{-i H_{\mathrm{tr}} v/(4 p)}\widehat{b_{\mathrm{c}}}(p)\widehat{X'}\!\left(\frac{H_{\mathrm{tr}}}{4 p}\right) D_*, \qquad 2\Re\bigl(\widehat{b_{\mathrm{c}}} B_{\mathrm{tan}}, \widehat{Z}_{12}\bigr) = -\|\widehat{h}\|^2.
```

2. *(Exact mixed-order $`[\epsilon^2\delta^2]`$ half-space charge limit and front partition.) Mixed order $`[\epsilon\delta^2]`$ vanishes identically on finite time by angular-weight selection ($`-1`$ vs $`-3`$), and all odd $`\delta`$ orders vanish by inversion, making $`[\epsilon^2\delta^2]`$ the leading mixed order after subtracting the two single-entry waves. Writing $`K_{\mathrm{ax}}(t, z) = \int_z^\infty q(t, z')\,dz'`$ via the gradient-cancelling half-sum $`K_{\mathrm{ax}} = \frac{1}{2}\bigl(\int_{-\infty}^u R(a, v)\,da - \int_{-\infty}^v S(u, c)\,dc\bigr)`$, strong convergence of $`Z_{12}`$ (on the $`R`$-side) and $`Z_{21}`$ (on the $`S`$-side) into $`\ker H_{\mathrm{tr}}`$ annihilates the $`S`$-side cross term (via $`\int m_3 j = 0`$) while retaining the $`R`$-side back-reaction via $`(B_{\mathrm{tan}}, m_3 B_{\mathrm{tan}}) = I_0/2`$ as $`+\frac{1}{2} Q_*`$. Consequently, for every $`z/t \to c \in (-1, 1)`$ ($`p, l > 0`$, $`4 p l = \lambda`$, $`k = p - l`$, $`\omega = p + l`$, $`\beta_{\mathrm{g}} = k/\omega`$):*

```math
\lim_{t \to \infty}[\epsilon^2\delta^2] K_{\mathrm{ax}}(t, z) = \int_{\beta_{\mathrm{g}} > c} dQ_* - \frac{1}{4} Q_*, \qquad dQ_* = \bigl(\lvert\widehat{b_{\mathrm{c}}'}(p)\rvert^2 - \lvert\widehat{b_{\mathrm{c}}'}(-p)\rvert^2\bigr)\lvert\widehat{X'}(l)\rvert^2\,\frac{dk\,d\sigma(\lambda)}{2\pi\omega}, \qquad Q_* = \int dQ_*,
```

   *with energy/momentum measures $`dE_* = (\lvert\widehat{b_{\mathrm{c}}'}(p)\rvert^2 + \lvert\widehat{b_{\mathrm{c}}'}(-p)\rvert^2)\lvert\widehat{X'}(l)\rvert^2\,dk\,d\sigma/(2\pi)`$, $`dP_* = \beta_{\mathrm{g}}\,dE_*`$. In the sequential limit $`t \to \infty`$ then $`c \to \pm 1`$, total mixed charge $`0`$ splits into interior wave $`+Q_*`$, right lightcone front $`-Q_*/4`$, and left lightcone front (complement) $`-3 Q_*/4`$; the total charge passing any fixed plane $`z = Z`$ in this limit order is $`Q_{\mathrm{pass}} = \int_{\beta_{\mathrm{g}} > 0} dQ_* - Q_*/4`$, and for $`0 < c_1 < c_2 < 1`$ the window integral $`\int_{c_1 < \beta_{\mathrm{g}} < c_2} dQ_*`$ equals the late-time flux across fixed $`z = Z`$ over $`t \in [Z/c_2, Z/c_1]`$ as $`Z \to \infty`$.*
3. *(Stretched neutral-return survival and concentration at any prescribed subluminal velocity.) Taking $`b_f = \rho + i\eta\rho'`$ ($`\rho`$ real smooth even with compact support in $`[-1, 1]`$, $`\int\rho \neq 0`$, $`\eta > 0`$) gives $`\lvert\widehat{b_f'}(p)\rvert^2 - \lvert\widehat{b_f'}(-p)\rvert^2 = 4\eta p^3\lvert\widehat{\rho}(p)\rvert^2 > 0`$ a.e. on $`p > 0`$. Appending the exact charge-neutralizing reverse pass $`b_{\mathrm{c}}(u) = b_f(u) + b_f(-(u - u_0)/T_{\mathrm{ret}})`$ ($`u_0 > 1 + T_{\mathrm{ret}}`$, ensuring disjoint supports) enforces exact $`\mathbf{Q}_{\mathrm{in}} = 0`$ for every $`T_{\mathrm{ret}} > 0`$, cancels the interior axial measure identically at $`T_{\mathrm{ret}} = 1`$ (and to all orders for real $`b_{\mathrm{c}}`$), and has its contribution to the interior charge measure vanish in total variation as $`T_{\mathrm{ret}} \to \infty`$, leaving strictly non-zero late-time charge sorting of sign controlled by $`\eta \mapsto -\eta`$ at identical $`E, \mathbf{P}, \mathbf{Q}_{\mathrm{in}} = 0`$. Moreover, for any target velocity $`0 < \lvert c\rvert < 1`$ and any small open interval around $`c`$, picking a full-measure spectral point $`\lambda_0`$ with dyadic lower density $`\ge \mathrm{const}/R^2`$ and bounded-work wave trains $`b_f = R^{-1/2}\rho(u/R) e^{-i p_0 u}`$, $`X = R^{-1/2}\rho(v/R)\cos(l_0 v)`$ ($`4 p_0 l_0 = \lambda_0`$, $`(p_0 - l_0)/(p_0 + l_0) = c`$) plus a stretched return concentrates an arbitrarily close to $`100\%`$ fraction of $`Q_*`$ in that interval ($`Q_{\mathrm{pass}}/Q_* \to 3/4`$ for $`c > 0`$, $`-1/4`$ for $`c < 0`$), while no single fixed record possesses a velocity atom (every $`o(t)`$-width ray loses its entire fourth-order charge and $`h`$ disperses transversely out of every bounded transverse disk).*

**Theorem 4.2 (Four-Character Slow Dispersion on the Triangular Torus and Exact Linear Polarization-vs-Transport Split at $`\alpha = 0`$):**
*Let $`X_\triangle`$ be the even degree-2 triangular torus at $`\alpha = 0`$ carrying the exact periodic neutral translational wave $`m(y)`$ with $`s = z - t`$, $`y = (x_1, x_2) - Y(-s)`$, $`V = Y'(-s)`$, and constant slope $`\lvert V\rvert = p_{\mathrm{sl}} > 0`$. Then:*

1. *(Universal four-character Gram identity and slow chiral dispersion.) The linearized wave equation $`M_b\ddot h - G\dot h + H_{\mathrm{tr}} h = 0`$ ($`M_b = 1 + p_{\mathrm{sl}}^2 d`$, $`G = 2\partial_s + G_V`$, $`L_V = \nabla_V - d\,\bar V\mathcal{D}`$) has a 4-complex-dimensional kernel spanned by $`T = m_1`$ (trivial half-shift character) and the three rotational/conformal pairs $`T = e_i \times m`$, $`J T = e_i - m_i m`$ (the three non-trivial half-shift characters), with a uniform spectral gap of $`H_{\mathrm{tr}}`$ on each character's orthogonal complement $`Q`$. Because $`\mathcal{D}^\dagger`$ is surjective on $`X_\triangle`$ and $`d + 1/r_{\mathrm{w}} = 1`$, **every** one of the four complex lines ($`K = T^\dagger T`$) obeys*

```math
g_V = G_V T = -\mathcal{D}^\dagger r_{\mathrm{w}}^{-1} V T, \qquad U_V = H_Q^{-1} g_V, \qquad \mathcal{D} U_V = -V T, \qquad T^\dagger M_b T + g_V^\dagger U_V = (1 + p_{\mathrm{sl}}^2) K,
```

   *yielding the universal slow laboratory velocity $`\lim\omega/k = (p_{\mathrm{sl}}^2 - 1)/(p_{\mathrm{sl}}^2 + 1)`$ across all four characters. At the critical slope $`p_{\mathrm{sl}} = 1`$ with $`\Omega = -\partial_s\arg V`$ and $`U_1^\dagger U_1 = A_i K`$ ($`A_i > 0`$), third-order reduction yields the quadratic chiral dispersion $`\omega = \sigma A_i \overline{\Omega} k^2 + O(k^3)`$ ($`J a = i\sigma a`$, vanishing when $`\overline{\Omega} = 0`$), with rigorous linear PDE error $`O(k^2)`$ in energy norm and $`O(k)`$ in averaged kernel amplitude over the dispersive timescale $`t = O(k^{-2})`$ (and $`O(k^{-1})`$ for $`p_{\mathrm{sl}} \neq 1`$; nonlinear long-time control is not claimed).*
2. *(Exact linear polarization-vs-transport split.) For each rotational character $`T = e_i \times m`$ and real projection $`B_i = (T, h)_y`$, the first-order transverse-averaged Noether charge $`q_i`$ and axial current $`l_i`$ obey the exact identities*

```math
c_i = (T, M_b\dot h - G h)_y, \qquad \dot c_i = 0, \qquad q_i = c_i + \partial_s B_i = c_i(z - t) + \partial_z B_i, \qquad l_i = c_i + \partial_s B_i - \dot B_i = c_i(z - t) - \partial_t B_i.
```

   *Hence the entire first-order net transported charge through a fixed plane for a returning local wave equals $`\int c_i`$, which is a lightlike invariant and can be set identically to zero at $`t = 0`$ on the slow dispersive branch (via an $`O(k^3)`$ initial velocity adjustment preserving all error bounds), proving that the slow $`O(k)`$ linear charge density is purely bound moving polarization $`\partial_z B_i`$ rather than free net transported charge. (In the pure-translation sector, mean vector charge vanishes identically even nonlinearly by joint half-shift symmetry.)*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 272)

*Table 9. Radial source geometry and integration-by-parts identity for $`D_*`$ at $`L = 1`$ (`packet_272/raw/geometry.json`, $`n \in \{48, 96\}`$). Coarse-vs-fine maximum true relative difference is $`\le 6.859 \times 10^{-15}`$, $`I_0 = \pi^2`$, $`(B_{\mathrm{tan}}, m_3 B_{\mathrm{tan}}) = \pi^2/2`$, $`\|D_*\|^2 = 2.8232842064 > 0`$, and the pairing $`(\bar\zeta, D_*)`$ matches the adjoint integral $`-\langle 1/r_{\mathrm{w}}\rangle`$ to relative difference $`\le 8.932 \times 10^{-15}`$.*

| $`n`$ | $`I_0`$ | $`(B_{\mathrm{tan}}, m_3 B_{\mathrm{tan}})`$ | $`\lVert D_*\rVert^2`$ | $`(\bar\zeta, D_*)`$ | Adjoint IBP $`-\langle 1/r_{\mathrm{w}}\rangle`$ |
|---|---|---|---|---|---|
| `48` | `9.8696044011` | `4.9348022005` | `2.8232842064` | `-2.7844055755` | `-2.7844055755` |
| `96` | `9.8696044011` | `4.9348022005` | `2.8232842064` | `-2.7844055755` | `-2.7844055755` |

*Table 10. Lightcone Fourier spectra for $`X'`$, forward shape record $`b_f' = (\rho + i\rho')'`$, stretched reverse copy at $`-64 p`$ ($`T_{\mathrm{ret}} = 64`$), and neutral-input squared modulus $`\lvert\widehat{b_{\mathrm{neu}}'}(p)\rvert^2`$ (`packet_272/raw/pulse.json`, all $`24`$ rows across $`n \in \{256, 512, 1024, 2048\}`$). Between $`n = 1024`$ and $`2048`$, all non-zero entries agree to relative difference $`\le 5.550 \times 10^{-15}`$; at $`p = -1`$, $`\widehat{b_f'}(-1)`$ vanishes identically to $`\le 1.048 \times 10^{-16}`$ ($`n = 2048`$), while at every tested $`p > 0`$ the neutral-input weight obeys $`\lvert\widehat{b_{\mathrm{neu}}'}(p)\rvert^2 > \lvert\widehat{b_{\mathrm{neu}}'}(-p)\rvert^2`$ (`3.5896 > 3.2046`, `4.6835 > 0.004376`, `27.222 > 3.0832`).*

| $`n`$ | $`p`$ | $`\Im\widehat{X'}(p)`$ | $`\Im\widehat{b_f'}(p)`$ | Stretched Return ($`-64 p`$) | $`\lvert\widehat{b_{\mathrm{neu}}'}(p)\rvert^2`$ |
|---|---|---|---|---|---|
| `256` | `0.5` | `-0.59160640756` | `-0.88740960454` | `-1.6622161076` | `3.5896263658` |
| `256` | `-0.5` | `0.59160640756` | `0.29580321059` | `-1.7694558571` | `3.2045751858` |
| `256` | `1` | `-1.1141126318` | `-2.2282252596` | `0.064115958805` | `4.6834697979` |
| `256` | `-1` | `1.1141126318` | `3.9904206443e-09` | `0.066151385653` | `0.0043760063516` |
| `256` | `2` | `-1.7309740324` | `-5.1929221011` | `0.024565323881` | `27.221815312` |
| `256` | `-2` | `1.7309740324` | `-1.7309740362` | `0.024952178707` | `3.0831550783` |
| `512` | `0.5` | `-0.59160640758` | `-0.88740961137` | `-1.6622161164` | `3.5896264078` |
| `512` | `-0.5` | `0.59160640758` | `0.29580320379` | `-1.7694558659` | `3.2045752132` |
| `512` | `1` | `-1.1141126318` | `-2.2282252636` | `0.064115946503` | `4.6834698686` |
| `512` | `-1` | `1.1141126318` | `2.4254728155e-13` | `0.066151373376` | `0.0043760041996` |
| `512` | `2` | `-1.7309740324` | `-5.1929220973` | `0.024565287889` | `27.221814898` |
| `512` | `-2` | `1.7309740324` | `-1.7309740324` | `0.024952142817` | `3.0831549392` |
| `1024` | `0.5` | `-0.59160640758` | `-0.88740961137` | `-1.6622161164` | `3.5896264078` |
| `1024` | `-0.5` | `0.59160640758` | `0.29580320379` | `-1.7694558659` | `3.2045752132` |
| `1024` | `1` | `-1.1141126318` | `-2.2282252636` | `0.064115946503` | `4.6834698686` |
| `1024` | `-1` | `1.1141126318` | `-5.6446275899e-17` | `0.066151373376` | `0.0043760041995` |
| `1024` | `2` | `-1.7309740324` | `-5.1929220973` | `0.024565287889` | `27.221814898` |
| `1024` | `-2` | `1.7309740324` | `-1.7309740324` | `0.024952142816` | `3.0831549392` |
| `2048` | `0.5` | `-0.59160640758` | `-0.88740961137` | `-1.6622161164` | `3.5896264078` |
| `2048` | `-0.5` | `0.59160640758` | `0.29580320379` | `-1.7694558659` | `3.2045752132` |
| `2048` | `1` | `-1.1141126318` | `-2.2282252636` | `0.064115946503` | `4.6834698686` |
| `2048` | `-1` | `1.1141126318` | `-1.0473157366e-16` | `0.066151373376` | `0.0043760041995` |
| `2048` | `2` | `-1.7309740324` | `-5.1929220973` | `0.024565287889` | `27.221814898` |
| `2048` | `-2` | `1.7309740324` | `-1.7309740324` | `0.024952142816` | `3.0831549392` |

*Table 11. Direct-pass per-spectral-unit optical balance across interior wave $`Q_*`$, $`R`$-side reaction $`+Q_*/2`$, right front $`-Q_*/4`$, and left front complement $`-3 Q_*/4`$ for $`(p, l) \in \{0.5, 1, 2\}^2`$ and $`n \in \{256, 512\}`$ (`packet_272/raw/fronts.json`, all $`18`$ rows). Coarse-vs-fine maximum true relative difference is $`\le 2.312 \times 10^{-8}`$, and exact charge neutrality $`\lvert\text{Left} + \text{Right} + \text{Wave}\rvert \le 3.553 \times 10^{-15}`$ holds on every row.*

| $`n`$ | $`p`$ | $`l`$ | $`\beta_{\mathrm{g}}`$ | Interior Wave $`Q_*`$ | Reaction on $`R`$ | Right Front | Left Front |
|---|---|---|---|---|---|---|---|
| `256` | `0.5` | `0.5` | `0` | `0.24499739243` | `0.12249869621` | `-0.061249348106` | `-0.18374804432` |
| `256` | `0.5` | `1` | `-0.33333333333` | `0.86886823561` | `0.43443411781` | `-0.2172170589` | `-0.65165117671` |
| `256` | `0.5` | `2` | `-0.6` | `2.097378585` | `1.0486892925` | `-0.52434464626` | `-1.5730339388` |
| `256` | `1` | `0.5` | `0.33333333333` | `1.737736505` | `0.8688682525` | `-0.43443412625` | `-1.3033023788` |
| `256` | `1` | `1` | `0` | `6.1627760039` | `3.081388002` | `-1.540694001` | `-4.6220820029` |
| `256` | `1` | `2` | `-0.33333333333` | `14.876449484` | `7.4382247418` | `-3.7191123709` | `-11.157337113` |
| `256` | `2` | `0.5` | `0.6` | `8.3895145425` | `4.1947572712` | `-2.0973786356` | `-6.2921359069` |
| `256` | `2` | `1` | `0.33333333333` | `29.752899106` | `14.876449553` | `-7.4382247766` | `-22.31467433` |
| `256` | `2` | `2` | `0` | `71.82112416` | `35.91056208` | `-17.95528104` | `-53.86584312` |
| `512` | `0.5` | `0.5` | `0` | `0.24499739809` | `0.12249869904` | `-0.061249349522` | `-0.18374804857` |
| `512` | `0.5` | `1` | `-0.33333333333` | `0.86886825569` | `0.43443412785` | `-0.21721706392` | `-0.65165119177` |
| `512` | `0.5` | `2` | `-0.6` | `2.0973786335` | `1.0486893167` | `-0.52434465837` | `-1.5730339751` |
| `512` | `1` | `0.5` | `0.33333333333` | `1.7377365114` | `0.8688682557` | `-0.43443412785` | `-1.3033023835` |
| `512` | `1` | `1` | `0` | `6.1627760266` | `3.0813880133` | `-1.5406940066` | `-4.6220820199` |
| `512` | `1` | `2` | `-0.33333333333` | `14.876449538` | `7.438224769` | `-3.7191123845` | `-11.157337154` |
| `512` | `2` | `0.5` | `0.6` | `8.3895145339` | `4.194757267` | `-2.0973786335` | `-6.2921359005` |
| `512` | `2` | `1` | `0.33333333333` | `29.752899076` | `14.876449538` | `-7.438224769` | `-22.314674307` |
| `512` | `2` | `2` | `0` | `71.821124086` | `35.910562043` | `-17.955281021` | `-53.865843064` |

---

<a id="p273"></a>
## 5. Helicity Mass Floor, Uniform Cube Localization, Subluminal Tracking, and Weak Conservation at $`\alpha > 0`$ (Package 273)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Circular-Projection Helicity Bound, Below $`2 m_{\mathrm{hel}}`$ Hopf Realization, Anisotropic Boost Stress, and Weak $`W^{1,2}_{\mathrm{loc}}`$ Conservation at $`\alpha > 0`$):**
*Let $`\alpha > 0`$ ($`\beta = \alpha/(1 + 2\alpha) \in (0, 1/2)`$, $`l_\alpha = 1 - 2\beta`$) on $`\mathbb{R}^{1,3}`$ with quiet infinity $`N \to e_3`$ outside a compact set. Write $`X = \int\lvert B\rvert`$, $`Y = \int\lvert B\rvert^2`$, $`A = \mathrm{curl}(-\Delta)^{-1} B`$, $`\mathcal{H}(b) = \int b \cdot \mathrm{curl}(-\Delta)^{-1} b`$, and $`16\pi^2 H = \mathcal{H}(B)`$. Then:*

1. *(Dynamic slice bound and circular-projection helicity inequality.) On any smooth slice with $`D > 0`$, any unit $`n \in S^2`$, and any $`0 \le v < 1`$ ($`a = \sqrt{1 - v^2}`$), testing $`u_* = -v N_n`$ yields $`e - v S_n \ge F_\alpha(1 + T_v + \lvert B_v\rvert^2) - F_\alpha(1) \ge \lvert B_v\rvert + \beta\lvert B_v\rvert^2`$ ($`T_v = \lvert\nabla_\perp N\rvert^2 + a^2\lvert N_n\rvert^2 \ge 2\lvert B_v\rvert`$, $`B_v = B_\parallel + a B_\perp`$), hence $`\int\lvert\nabla N\rvert^2 \le E/\beta`$. Using the circular polarization projectors $`P_\pm(\hat k) = (I - \hat k\hat k^{\mathsf{T}} \pm i\hat k \times)/2`$ whose spherical average satisfies $`\frac{1}{4\pi}\int_{S^2} \lvert P_\pm(\hat k) v\rvert^2\,d\hat k = \lvert v\rvert^2/3`$, **every** real vector field $`b \in L^1 \cap L^2(\mathbb{R}^3, \mathbb{R}^3)`$ (with **no** divergence-free assumption required!) obeys*

```math
\lvert\mathcal{H}(b)\rvert \le C_{\mathrm{hel}}\bigl(\|b\|_1 \|b\|_2^2\bigr)^{2/3}, \qquad C_{\mathrm{hel}}^3 = \frac{3}{16\pi^2}.
```

   *Setting $`m_{\mathrm{hel}} = 2\sqrt{\beta}(16\pi^2/C_{\mathrm{hel}})^{3/4}`$ and using stretch invariance of $`H`$ yields the exact global slice bounds*

```math
E - v P_n \ge a m_{\mathrm{hel}}\lvert H\rvert^{3/4}, \qquad E^2 - \lvert\mathbf{P}\rvert^2 \ge m_{\mathrm{hel}}^2 \lvert H\rvert^{3/2}.
```

   *(At $`\beta = 0`$, $`m_{\mathrm{hel}} = 0`$ and rescaling any smooth compact static map sends $`E \to 0`$. Dropping circular projection worsens $`C_{\mathrm{hel}}`$ by $`3^{1/3}`$ and destroys the below $`2 m_{\mathrm{hel}}`$ margin below.)*
2. *(Explicit below $`2 m_{\mathrm{hel}}`$ Hopf realization and anisotropic non-stationarity.) Lifting $`U = (\cos f, \sin f\,n) \in S^3`$ with $`f(r) = 2\arctan(1/r)`$ ($`r = \lvert x\rvert/L`$, $`n = x/\lvert x\rvert`$) via the Hopf map gives $`H = -1`$ ($`+1`$ upon reflecting one spatial axis), $`j = \lvert B\rvert = 4\lambda^2`$ ($`\lambda = 2/[L(1 + r^2)]`$), $`D = (1 + j)^2 \ge 1`$, $`X = 16\pi^2 L`$, $`Y = 32\pi^2/L`$, and at the dilation-balanced scale $`L = \sqrt{2\beta}`$:*

```math
E_0 = 32\sqrt{2}\pi^2\sqrt{\beta}, \qquad \frac{E_0}{m_{\mathrm{hel}}} = 12^{1/4} \approx 1.8612097182 < 2.
```

   *Multiplying $`f`$ by a smooth cutoff between $`R`$ and $`2 R`$ preserves $`H = -1`$ and $`E < 2 m_{\mathrm{hel}}`$ on smooth compactly supported data (and under sufficiently small smooth perturbations). On the Lorentz-contracted initial slice $`N(x) = N_0(\gamma x_1, x_2, x_3)`$, $`N_t = -v N_1`$ ($`\gamma = (1 - v^2)^{-1/2}`$), $`D`$ is unchanged, $`M = (1 + 2\beta j) I`$, and exact integration yields*

```math
I_1 = \int (1 + 2\beta j)\lvert\partial_1 N_0\rvert^2 = \frac{14}{15} E_0, \qquad E(v) = \frac{E_0}{\gamma} + \gamma v^2 I_1 = \gamma E_0(1 - v^2/15), \qquad P_1(v) = \gamma v I_1, \qquad E - v P_1 = \frac{E_0}{\gamma}.
```

   *On the unboosted slice, $`\int T_{11} = -E_0/15 \neq 0`$ (persisting under far-tail compactification), proving that radial dilation balance does **not** eliminate anisotropy or make the profile a stationary solution.*
3. *(Weak $`W^{1,2}_{\mathrm{loc}}`$ helicity conservation without pointwise smoothness.) Suppose $`N \in W^{1,2}_{\mathrm{loc}}(t, x; S^2)`$ is constant outside a common ball on each finite time interval, with $`D > 0`$ a.e. and $`\mathrm{ess\,sup}_t \int e < \infty`$ at $`\beta > 0`$ (without assuming energy conservation). From $`e = l_\alpha(d/\sqrt{D} - 1) + \beta(d - 1 + w)`$ ($`d - 1 = \lvert\nabla N\rvert^2 + \lvert B\rvert^2`$, $`w = \lvert N_t\rvert^2 + \sum_i\lvert F_{ti}\rvert^2`$), all first derivatives, $`B`$, and $`E^{\mathrm{em}}_i = F_{ti}`$ lie in $`L^\infty_t L^2_x`$. The 2-form minors $`G_{\mu\nu} = \partial_\mu N \times \partial_\nu N = N F_{\mu\nu} \in L^2_{\mathrm{loc}}`$ are distributionally closed by $`W^{1,2}_{\mathrm{loc}}`$ approximation, whence $`d F = 0`$ distributionally and $`F \wedge F = 0`$ a.e. ($`\partial_t B = \nabla \times E^{\mathrm{em}}`$, $`\nabla \cdot B = 0`$, $`E^{\mathrm{em}} \cdot B = 0`$). Spatial mollification gives $`\mathcal{H}(B_\delta(t_2)) - \mathcal{H}(B_\delta(t_1)) = 2\int_{t_1}^{t_2}\int E^{\mathrm{em}}_\delta \cdot B_\delta \to 0`$, proving exact constancy of $`H`$ even upon loss of pointwise smoothness; moreover, on any bounded set, $`\mathrm{curl}(-\Delta)^{-1}`$ is compact in $`L^2`$, so both $`Z(r)`$ and (on a common bounded support) $`H`$ are continuous under bounded-budget $`L^2_{\mathrm{loc}}`$ limits, preventing disappearance of $`H`$ into a single point defect. (Existence/uniqueness of weak PDE solutions and extension of the smooth cube lift across non-smooth slices are not claimed.)*

**Theorem 5.2 (Uniform Cube Localization, Subluminal Majority-Energy Center Tracking, Local Ball-Averaged Helicity Readout, and Soft-Cloud Decoupling at $`\alpha > 0`$):**
*Under the hypotheses of Theorem 5.1 ($`\alpha > 0`$, $`\beta \in (0, 1/2)`$):*

1. *(Uniform cube-grid integrality via auxiliary $`S^3`$ lift.) For every $`\Gamma \ge 1`$ and $`\eta > 0`$, there exists a finite cube edge $`R = R(E, \beta, \Gamma, \eta)`$ — uniform in map shape, higher derivatives, and initial support diameter, requiring no small-oscillation or thin-bridge hypothesis — such that for any smooth finite-energy slice and fixed unit direction $`n`$ there exist a cube-grid shift $`\{C_i\}`$ of side $`R`$ and integers $`h_i`$ ($`\sum h_i = H`$) obeying simultaneously for all stretches $`L_\gamma = I + (\gamma - 1) n n^{\mathsf{T}}`$, $`1 \le \gamma \le \Gamma`$ ($`a = 1/\gamma = \sqrt{1 - v^2}`$, stretched field $`B_\gamma(L_\gamma x) = L_\gamma B(x)/\gamma`$):*

```math
\sum_i \left\lvert\frac{\mathcal{H}(b_{\gamma i})}{16\pi^2} - h_i\right\rvert < \eta, \qquad b_{\gamma i} = 1_{L_\gamma C_i} B_\gamma, \qquad \int_{C_i}(e - v S_n) \ge a m_{\mathrm{hel}}(\lvert h_i\rvert - \eta)_+^{3/4} \quad (h_i \neq 0).
```

   *Proof sketch.* Pulling back the Coulomb 1-form $`A_\gamma`$ of the stretched field gives $`d A_\gamma = F`$; lifting radially to $`U : \mathbb{R}^3 \to S^3`$ with $`U^*\theta = A_\gamma`$ ($`\lvert dU\rvert^2 = (\lvert dN\rvert^2 + \lvert A_\gamma\rvert^2)/4`$) yields the geometric boundary bound $`\mathrm{dist}(J_i(\gamma), \mathbb{Z}) \le \frac{1}{32\pi}\int_{\partial C_i}(\lvert dN\rvert^2 + \lvert A_\gamma\rvert^2)`$ on every cube. Averaging over a uniform random grid shift bounds the expected total boundary plus cross-cube-separation error by $`O(1/R)`$ uniformly in $`\gamma \in [1, \Gamma]`$; choosing $`R`$ so the sum is $`< \min(\eta, 1/4)`$ selects a good shift where every $`J_i(\gamma)`$ stays within $`1/4`$ of one constant integer $`h_i`$. Consequently, for $`\lvert H\rvert = 1`$ and $`E < 2 m_{\mathrm{hel}}`$ (with sufficiently small $`\eta`$), **exactly one** cube receives $`h_i = H`$ (and for $`H = 0, E < 2 m_{\mathrm{hel}}`$, every cube has $`h_i = 0`$).
2. *(Subluminal center tracking and exclusion of total linear dispersal.) Consider any smooth free evolution on a time interval with $`\alpha > 0, D > 0`$, compactly supported initial perturbation, $`\lvert H\rvert = 1`$, $`E < 2 m_{\mathrm{hel}}`$, and $`E/2 < m' < m_{\mathrm{hel}}`$, setting $`v_* = \sqrt{1 - (m'/E)^2}`$, $`\Gamma = E/m' < 2`$, $`m_{\mathrm{hel}}(1 - \eta)^{3/4} > m'`$, and $`b_{\mathrm{ball}} = \sqrt{3} R`$. On every time slice there exists a center $`x(t)`$ (any point with $`\int_{B_{b_{\mathrm{ball}}}(x)} e \ge m'`$) such that the ball $`B = B_{2 b_{\mathrm{ball}}}(x(t))`$ contains the unique marked cube for every direction $`n`$ simultaneously and satisfies*

```math
E_B^2 - \lvert\mathbf{P}_B\rvert^2 \ge m'^2, \qquad \int_B (e - S_n) \ge E - \sqrt{E^2 - m'^2} = E(1 - v_*),
```

   *together with active area $`X_{C_i} \ge m'^2/(4 E)`$ and support volume $`\ge \beta m'^4/(16 E^3)`$. Comparing total energy passage $`\le E`$ across moving lightlike planes $`n \cdot x - t = c`$ against the uniform lower bound $`E(1 - v_*)`$ inside the strip $`n \cdot x_2 - t_2 - 4 b_{\mathrm{ball}} \le n \cdot x - t \le n \cdot x_1 - t_1 + 4 b_{\mathrm{ball}}`$ proves for all $`t_1 < t_2`$*

```math
\lvert x(t_2) - x(t_1)\rvert \le v_*(t_2 - t_1) + 8 b_{\mathrm{ball}}
```

   *(on a full half-line, for any $`0 < \delta < 1 - v_*`$, piecewise-linear interpolation at step $`h \ge 8 b_{\mathrm{ball}}/\delta`$ yields a globally Lipschitz tracking curve of instantaneous speed $`\le v_* + \delta`$ at radius $`4 b_{\mathrm{ball}} + h`$; on an arbitrary finite interval, the two-point bound above still holds and guaranteeing the same instantaneous speed bound requires partitioning with all subintervals, including the last step, of length $`\ge h`$). On any global smooth evolution, $`\limsup_{t_2 - t_1 \to \infty} \lvert x(t_2) - x(t_1)\rvert/(t_2 - t_1) \le \sqrt{1 - m_{\mathrm{hel}}^2/E^2} < \sqrt{3}/2`$, and the energy escaping into $`\lvert x\rvert \ge w t`$ for any $`w > \sqrt{1 - m_{\mathrm{hel}}^2/E^2}`$ has $`\limsup \le E - m_{\mathrm{hel}}`$, strictly ruling out complete dispersal into free linear waves. (Global smoothness in time is not proved; the radius $`R`$ is not uniform as $`\beta \downarrow 0`$ or $`m' \uparrow m_{\mathrm{hel}}`$; and persistent internal pulsations, colour-fibre reconnections, or radiation up to $`E - m_{\mathrm{hel}}`$ remain compatible with this theorem.)*
3. *(Local ball-averaged helicity readout.) Around any majority-energy center $`x`$ ($`R \ge b_{\mathrm{ball}}`$) define $`Z(r) = \mathcal{H}(1_{B_r(x)} B)/(16\pi^2)`$ strictly from $`N`$ inside $`B_r(x)`$ and set $`q_{\mathrm{ext}} = ((E - m')/m_{\mathrm{hel}})^{4/3} < 1`$. Averaging the $`S^3`$-lift boundary and separation errors uniformly over $`r \in [R, 2 R]`$ yields, for an explicit constant $`D_0 = D_0(E, \beta)`$,*

```math
\frac{1}{R}\int_R^{2 R} \lvert Z(r) - H\rvert\,dr \le \bigl(1 + (1 - q_{\mathrm{ext}})^{-1}\bigr)\frac{D_0}{R},
```

   *recovering the exact integer $`H`$ by rounding the ball average once the right-hand side is $`< 1/2`$ (without knowing external field data and despite $`\int_{\partial B_r} B \cdot d\mathbf{A} = 0`$; spatial reflection flips $`H`$, while target reflection preserves $`H`$).
4. *(Decoupling from soft Noether charge clouds and open-3D flux-energy obstruction.) Adding two remote neutral pairs of smooth radial balls ($`N = (\sin\theta, 0, \cos\theta)`$, $`\theta = d f_L`$, $`\Pi = p f_L e_2`$, opposite $`(d, p)`$ within each region and opposite $`p`$ between the two regions, separated from each other and the compact $`H = \pm 1`$ core by $`\ge 4 L`$) gives $`\mathbf{Q}_{\mathrm{area}} = 2 p L^3 e_3\int f\sin(d f)`$, $`S = 0`$, $`B = 0`$, exact total $`\mathbf{Q} = \mathbf{P} = 0`$, unchanged $`H`$, exact energy invariance under exchanging regional signs, and exact regional charge conservation on fixed windows up to $`t < L`$ on smooth histories. Scaling $`d = h L^{-1/2}, p = h L^{-3/2}`$ yields $`Q_{\mathrm{area}} \propto h^2 L`$ (and $`Q_\perp \propto L^{3/2}`$ for $`N = e_3, \Pi_\perp \propto L^{-3/2}`$) at uniformly bounded energy $`E < 2 m_{\mathrm{hel}}`$. Therefore, any hypothetical universal flux law $`-\int\mathcal{F}\cdot\nabla\chi_L = g\int\chi_L q + o(\lvert Q_{\mathrm{area}}\rvert)`$ paired with an energy floor $`\kappa\int\lvert\mathcal{F}\rvert^2/2 \le E`$ satisfies $`(1 + o(1)) g^2 Q_{\mathrm{area}}^2 \le (2 E/\kappa) L\|\nabla\chi\|_2^2`$, forcing $`\kappa g^2 = O(L^{-1})`$ (axial) or $`O(L^{-2})`$ (transverse) $`\to 0`$ as $`L \to \infty`$.*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 273)

*Table 12. Direct spherical quadrature of the circular-polarization projection averages $`\frac{1}{4\pi}\int_{S^2}\lvert P_\pm(\hat k) v\rvert^2\,d\hat k = 1/3`$ and resulting helicity constant $`C_{\mathrm{hel}} = (3/(16\pi^2))^{1/3}`$ vs unprojected $`C_{\mathrm{unproj}} = 3^{1/3} C_{\mathrm{hel}}`$ (`packet_273/raw/frequency.json`, $`n \in \{24, 48\}`$). Maximum absolute error against exact analytical values is $`\le 6.107 \times 10^{-16}`$; removing the circular projection pushes $`E_0/m_{\mathrm{unproj}} = 12^{1/4} \cdot 3^{1/4} = 36^{1/4} \approx 2.4495 > 2`$, destroying the below $`2 m_{\mathrm{hel}}`$ localization margin.*

| $`n`$ | Avg $`\lvert P_+\rvert^2`$ | Avg $`\lvert P_-\rvert^2`$ | $`C_{\mathrm{hel}}`$ | Unprojected $`C_{\mathrm{unproj}}`$ |
|---|---|---|---|---|
| `24` | `0.333333333333` | `0.333333333333` | `0.266829499888` | `0.384834731559` |
| `48` | `0.333333333333` | `0.333333333333` | `0.266829499888` | `0.384834731559` |

*Table 13. Full and compactly supported degree-1 Hopf profiles at $`L = \sqrt{2\beta}`$ after stable subtraction (`packet_273/raw/profile.json`, $`\beta \in \{0.1, 0.003095/1.00619\}`$). Full profiles match exact $`X = \beta Y = 16\pi^2 L`$, $`E_0 = 2 X`$, $`E_0/m_{\mathrm{hel}} = 12^{1/4}`$, $`H = -1`$, and $`\min D = 1`$; compact profiles ($`[32 L, 64 L]`$ smooth cutoff) converge between $`n = 128`$ and $`256`$ to $`\lvert\Delta X\rvert \le 1.794 \times 10^{-7}`$, $`\lvert\Delta E\rvert \le 6.367 \times 10^{-12}`$, and $`\lvert H + 1\rvert \le 9.060 \times 10^{-14}`$, maintaining a strict below $`2 m_{\mathrm{hel}}`$ localization margin $`2 - E/m_{\mathrm{hel}} \ge 0.13629`$ across both couplings.*

| $`\beta`$ | Profile | $`n`$ | $`X`$ | $`Y`$ | $`H`$ | $`\min D`$ | $`E`$ | $`m_{\mathrm{hel}}`$ | $`E / m_{\mathrm{hel}}`$ |
|---|---|---|---|---|---|---|---|---|---|
| `0.1` | `full` | `32` | `70.621140326` | `706.21140326` | `-1` | `1` | `141.242280652` | `75.8873539454` | `1.8612097182` |
| `0.1` | `full` | `64` | `70.621140326` | `706.21140326` | `-1` | `1` | `141.242280652` | `75.8873539454` | `1.8612097182` |
| `0.1` | `compact` | `64` | `69.3523303615` | `706.211431575` | `-1` | `1` | `141.431832705` | `75.8873539454` | `1.86370752638` |
| `0.1` | `compact` | `128` | `69.3523229681` | `706.211431575` | `-1` | `1` | `141.431832705` | `75.8873539454` | `1.86370752638` |
| `0.1` | `compact` | `256` | `69.3523227888` | `706.211431575` | `-1` | `1` | `141.431832705` | `75.8873539454` | `1.86370752638` |
| `0.00307595980878` | `full` | `32` | `12.3858282688` | `4026.65478054` | `-1` | `1` | `24.7716565376` | `13.3094386384` | `1.8612097182` |
| `0.00307595980878` | `full` | `64` | `12.3858282688` | `4026.65478054` | `-1` | `1` | `24.7716565376` | `13.3094386384` | `1.8612097182` |
| `0.00307595980878` | `compact` | `64` | `12.1632991188` | `4026.65494199` | `-1` | `1` | `24.8045126691` | `13.3094386384` | `1.86367835211` |
| `0.00307595980878` | `compact` | `128` | `12.1632978221` | `4026.65494199` | `-1` | `1` | `24.8045126691` | `13.3094386384` | `1.86367835211` |
| `0.00307595980878` | `compact` | `256` | `12.1632977907` | `4026.65494199` | `-1` | `1` | `24.8045126691` | `13.3094386384` | `1.86367835211` |

*Table 14. Lorentz-boosted initial-data energy-momentum certificate on the full degree-1 Hopf profile across $`v \in \{0, -0.4, 0.4, 0.8\}`$, $`\beta \in \{0.1, 0.003095/1.00619\}`$, and $`n \in \{32, 64\}`$ (`packet_273/raw/profile.json` `motion`). Every entry matches exact $`E(v) = \gamma E_0(1 - v^2/15)`$, $`P_1(v) = \gamma v (14/15) E_0`$, and $`E - v P_1 = E_0/\gamma`$ to scaled error $`\le 2.582 \times 10^{-15}`$, verifying both $`\sqrt{E^2 - P_1^2} > m_{\mathrm{hel}}`$ (including at $`v = 0.8`$ where $`E > 2 m_{\mathrm{hel}}`$) and strict anisotropy $`I_1/E_0 = 14/15 \neq 1`$ ($`\int T_{11} = -E_0/15 \neq 0`$, non-stationary).*

| $`\beta`$ | $`n`$ | $`v`$ | $`E(v)`$ | $`P_1(v)`$ | $`E - v P_1`$ | $`\sqrt{E^2 - P_1^2} / m_{\mathrm{hel}}`$ |
|---|---|---|---|---|---|---|
| `0.1` | `32` | `0` | `141.242280652` | `0` | `141.242280652` | `1.8612097182` |
| `0.1` | `32` | `-0.4` | `152.464144213` | `-57.5336393258` | `129.450688483` | `1.86054783706` |
| `0.1` | `32` | `0.4` | `152.464144213` | `57.5336393258` | `129.450688483` | `1.86054783706` |
| `0.1` | `32` | `0.8` | `225.359905574` | `175.768171478` | `84.7453683912` | `1.85856077935` |
| `0.1` | `64` | `0` | `141.242280652` | `0` | `141.242280652` | `1.8612097182` |
| `0.1` | `64` | `-0.4` | `152.464144213` | `-57.5336393258` | `129.450688483` | `1.86054783706` |
| `0.1` | `64` | `0.4` | `152.464144213` | `57.5336393258` | `129.450688483` | `1.86054783706` |
| `0.1` | `64` | `0.8` | `225.359905574` | `175.768171478` | `84.7453683912` | `1.85856077935` |
| `0.00307595980878` | `32` | `0` | `24.7716565376` | `0` | `24.7716565376` | `1.8612097182` |
| `0.00307595980878` | `32` | `-0.4` | `26.7397934763` | `-10.0904881043` | `22.7035982346` | `1.86054783706` |
| `0.00307595980878` | `32` | `0.4` | `26.7397934763` | `10.0904881043` | `22.7035982346` | `1.86054783706` |
| `0.00307595980878` | `32` | `0.8` | `39.5245542088` | `30.8269503579` | `14.8629939225` | `1.85856077935` |
| `0.00307595980878` | `64` | `0` | `24.7716565376` | `0` | `24.7716565376` | `1.8612097182` |
| `0.00307595980878` | `64` | `-0.4` | `26.7397934763` | `-10.0904881043` | `22.7035982346` | `1.86054783706` |
| `0.00307595980878` | `64` | `0.4` | `26.7397934763` | `10.0904881043` | `22.7035982346` | `1.86054783706` |
| `0.00307595980878` | `64` | `0.8` | `39.5245542088` | `30.8269503579` | `14.8629939225` | `1.85856077935` |

*Table 15. Subluminal tracking speed cap $`v_* = \sqrt{1 - (m_{\mathrm{hel}}/E)^2} < \sqrt{3}/2`$, normalized flux margin $`(E - \sqrt{E^2 - m_{\mathrm{hel}}^2})/m_{\mathrm{hel}}`$, supercritical trial speed $`v_{\mathrm{trial}} = (1 + v_*)/2`$, and negative deficit $`\sqrt{E^2 - m_{\mathrm{hel}}^2} - E v_{\mathrm{trial}} < 0`$ across $`E/m_{\mathrm{hel}} \in \{1, 1.1, 1.5, 12^{1/4}, 1.99\}`$ (`packet_273/raw/speed.json`).*

| $`E / m_{\mathrm{hel}}`$ | Cap $`v_*`$ | Flux Margin ($`/ m_{\mathrm{hel}}`$) | Trial Speed $`v_{\mathrm{trial}}`$ | Deficit |
|---|---|---|---|---|
| `1` | `0` | `1` | `0.5` | `-0.5` |
| `1.1` | `0.416597790451` | `0.641742430504` | `0.708298895225` | `-0.320871215252` |
| `1.5` | `0.7453559925` | `0.38196601125` | `0.87267799625` | `-0.190983005625` |
| `1.8612097182` | `0.843400773894` | `0.291464001492` | `0.921700386947` | `-0.145732000746` |
| `1.99` | `0.864569907072` | `0.269505884927` | `0.932284953536` | `-0.134752942464` |

*Table 16. Archived pre-refinement unstable-tail diagnostic (`packet_273/raw/initial.json`, `REFINE.md`), where $`D - 1`$ was evaluated by raw subtraction in the infinite tail before rewriting $`D - 1 = T + Y`$ and $`\sqrt{D} - 1 = (D - 1)/(\sqrt{D} + 1)`$. Preserved verbatim to document the preregistered failure: at $`\beta = 0.1`$, raw subtraction incurred $`\lvert E_{\mathrm{ref}} - E_{\mathrm{init}}\rvert \ge 1.4604 \times 10^{-6}`$ on the full $`n = 64`$ grid and compact $`n = 64`$ vs $`128`$ had $`\lvert\Delta X\rvert \ge 7.3933 \times 10^{-6}`$ before adding $`n = 256`$ in `REFINE.md`.*

| $`\beta`$ | $`n`$ | Compact | $`X`$ | $`E_{\mathrm{init}}`$ | $`E_{\mathrm{ref}} - E_{\mathrm{init}}`$ |
|---|---|---|---|---|---|
| `0.1` | `32` | `0` | `70.621140326` | `141.242280617` | `3.50460140908e-08` |
| `0.1` | `64` | `0` | `70.621140326` | `141.242279191` | `1.46049592331e-06` |
| `0.1` | `64` | `1` | `69.3523303615` | `141.431832705` | `9.37916411203e-13` |
| `0.1` | `128` | `1` | `69.3523229681` | `141.431832705` | `6.8212102633e-13` |
| `0.00307595980878` | `32` | `0` | `12.3858282688` | `24.7716565378` | `-1.88698834336e-10` |
| `0.00307595980878` | `64` | `0` | `12.3858282688` | `24.7716565329` | `4.68497773909e-09` |
| `0.00307595980878` | `64` | `1` | `12.1632991188` | `24.8045126691` | `-3.5527136788e-15` |
| `0.00307595980878` | `128` | `1` | `12.1632978221` | `24.8045126691` | `0` |

---

## 6. Tier III — Explicit Exclusions, Negative Controls, and `OPEN` Ledger

Across Packages 270–273, the following interpretations, extrapolations, and naive shortcuts are explicitly **excluded or rejected**:

1. **Package 270 exclusions (`packet_270/REJECTED.md`, `packet_270/DRIFT.md`):** Return angle $`\gamma = 2\pi`$ provides no temporal spectral gap, so the infinite-tail argument is excluded for ordinary periodicity with a non-zero static tail component (whereas the compact-slice logarithmic-weight identity works at $`\nu = 0`$ without a gap, and flipping the commutator sign fails for every tested $`\nu \neq 0`$). A tension-balanced ring slice ($`F = 0`$) is not a stationary or periodic solution: its non-zero axial momentum $`P_z`$ is subtracted in $`\dot Z_Q - \dot Z_E`$, omitting the cylindrical divergence weight yields an erroneous dipole rate, and $`q_t \neq 0`$ at $`(\rho = R, z = \pm L)`$ where $`q_z = 0`$ excludes pure axial translation. Because grid-sampled $`\min D`$ shows inter-grid drift exceeding $`2 \times 10^{-6}`$ at $`n = 32, 128`$, only the analytical bound $`D > 1/2`$ on initial slices is claimed (not extended to $`t > 0`$). Large-radius impulse passage fixes $`a, t_1`$ before $`R \to \infty`$ at linearly diverging ring energy and does not establish a static force across vacuum or unbounded transfer at fixed budget.
2. **Package 271 exclusions (`packet_271/REJECTED.md`, `packet_271/FACTOR.md`, `packet_271/raw/rejected.json`):** Positive orientation of a shape loop does not guarantee positive axial charge $`Q_3`$ (first tested pairs $`\pm 1/2, \pm 2`$ lay inside $`r_*`$; `OUTER.md` added $`\pm 3`$ beyond $`r_*`$ to exhibit both signs numerically). The first independent angular quadrature duplicated a factor of $`2`$ in $`(A_2)_3`$ at $`r = 0.5`$ (archived verbatim in `raw/rejected.json`, error $`\ge 1.9173`$, fixed in `FACTOR.md`). Sheet-permutation parity does not even determine whether $`\mathbf{Q} \neq 0`$; vanishing $`\int\mathrm{div}\,C^{\mathrm{can}}\,d^2 x = 0`$ does not imply $`\mathbf{Q} = 0`$; single linear variation about $`b_{\mathrm{c}} = 0`$ cannot compute closed-cycle transport; full-pass equivalence fixes only smooth 1-forms on the $`b_{\mathrm{c}}`$-plane up to exact differentials without unique pointwise splitting; and zero residual after full passage excludes interpreting these waves as stationary carriers.
3. **Package 272 exclusions (`packet_272/REJECTED.md`):** Exact total input neutrality $`\mathbf{Q}_{\mathrm{in}} = 0`$ does not forbid late-time axial charge passage; however, an equal-duration reverse pass ($`T_{\mathrm{ret}} = 1`$) annihilates the fourth-order interior axial measure identically, and real $`b_{\mathrm{c}}`$ forbids axial charge to all orders by reflection symmetry. Doubling one lightcone side without gradient cancellation or dropping the $`B_{\mathrm{tan}}`$ back-reaction gives incorrect front fractions (conformal zero modes cancel on the $`X`$-front by oriented area while contributing the exact $`1/2`$ weight on the $`b_{\mathrm{c}}`$-front). Absence of discrete eigenvalues in $`h`$ rules out fourth-order transverse bound oscillations without ruling out higher-order residuals; arbitrarily slow axial velocity concentration does not create a 3D localized atom; and linear torus estimates over $`O(k^{-2})`$ do not control infinite time at finite amplitude. No 3D grid evolution was performed.
4. **Package 273 exclusions (`packet_273/REJECTED.md`, `packet_273/REFINE.md`, `packet_273/raw/initial.json`):** The topological invariant $`H`$ is defined by full-cycle colour linking (not by degree-2 transverse torus covers or two fibres over one colour) and cannot jump from $`0`$ to $`1`$ on smooth compactly supported histories. Cube marking holds on good grids with controlled boundary error; arbitrary spheres may cut linked fibres and cannot guarantee integer $`Z(r)`$ pointwise (Theorem 5.2(3) averages volume helicity, not surface flux of $`B`$). The $`2 m_{\mathrm{hel}}`$ cap is sufficient for single-ball localization, not a prohibition above $`2 m_{\mathrm{hel}}`$; dropping circular projection destroys the margin ($`36^{1/4} > 2`$); the bounds do not construct a smooth minimizer or exclude finite-time singularity formation in higher derivatives; majority-energy retention is fully compatible with non-stationarity, radiation, and the exact-return prohibition of Theorem 2.1(2); and the pre-refinement unstable-tail run is preserved verbatim in `raw/initial.json`.

*Table 17. Complete `OPEN` Ledger across Packages 270–273 (`15` open items). Every archive path is verified inside `PAPER_LXXIII_PRIMARY_INPUTS.zip` and every status is strictly `open`.*

| ID | Pkg | Status | Primary Archive Path | Open Problem Statement |
|---|---|---|---|---|
| `O270-1` | `270` | `open` | `packet_270/OPEN.md` | Resolve ordinary temporal periodicity with a non-zero static infinite tail: splitting static background and time harmonics inserts static principal-operator variations multiplying second time derivatives of oscillations, requiring a frequency-uniform weighted estimate on the perturbed metric to separate partial self-trapping from full radiation. |
| `O270-2` | `270` | `open` | `packet_270/OPEN.md` | Determine free ring evolution over revolution times $`t \sim R`$: quantify the leading energy leakage into free waves over a full orbit beyond the fixed $`(a, t_1)`$ $`R \to \infty`$ limit and initial $`O(1/R)`$ local charge-redistribution rate. |
| `O270-3` | `270` | `open` | `packet_270/OPEN.md` | Replace the passive measuring section in the ring passage experiment by an independently prepared second localized pattern, subtracting both single-entry evolutions and free support recoil to test whether residual momentum transfer or an inter-body force sign arises. |
| `O270-4` | `270` | `open` | `packet_270/OPEN.md` | Determine dynamical excitation channels for the rotational and linked-ring sectors: establish whether neutral counter-propagating translation waves (which belong to a different angular sector) can dynamically seed the degree-2 rotational mode or $`H = -2 n`$ linking from neutral initial data. |
| `O271-1` | `271` | `open` | `packet_271/OPEN.md` | Collide a neutral counter-propagating translation $`X`$ through a charged shape wave $`b_{\mathrm{c}}`$, comparing post-collision charge transfer against the unperturbed curvature integral (including transverse radiation charge and exit from the holomorphic family). |
| `O271-2` | `271` | `open` | `packet_271/OPEN.md` | Test how much of the zero-gap time-work scaling $`W_b T \sim 4 q^2/(I_0 a^2)`$ and $`\asymp q^2/(I_0 a^4)`$ persists when freeing leading polynomial coefficients, scale $`L`$, and general rational deformations, on finite rings, and at $`\alpha > 0`$ (where the unlifted holomorphic support ceases to be static). |
| `O271-3` | `271` | `open` | `packet_271/OPEN.md` | Quantify error propagation of the direct $`H^2 \to H^1`$ aperture readout from finite noisy physical $`\xi`$ sensors with unknown center and simultaneous $`X(u)`$ motion across the degenerate origin map $`\xi \mapsto (\xi/L)^2`$. |
| `O271-4` | `271` | `open` | `packet_271/OPEN.md` | Determine whether an alternative background support admits a conserved source simultaneously generating far-field flux and two transverse polarizations along arbitrary 3D directions (the present open-plane counterexample rules out universal identification of $`\mathrm{div}\,C^{\mathrm{can}}`$ with vector Noether charge without excluding other effective background laws). |
| `O272-1` | `272` | `open` | `packet_272/OPEN.md` | Compute the quadratic return-cycle charge transfer on the triangular torus by combining two slow dispersive modes from **distinct** non-trivial half-shift characters (since two copies of one non-trivial character lie in the trivial character) with zeroed linear invariants $`c_i = 0`$, measuring third-axis flux after full return of $`B_i`$ and lightlike-front shifts. |
| `O272-2` | `272` | `open` | `packet_272/OPEN.md` | Establish joint time-amplitude uniformity in the open-plane neutral-driver collision, obtain a duration-independent lower bound on charge yield at fixed input work, and compute the full vector reaction including transverse components and internal front profiles. |
| `O272-3` | `272` | `open` | `packet_272/OPEN.md` | Determine whether analogous late-time charge sorting can arise without internal charged sub-segments inside $`b_{\mathrm{c}}`$, and investigate lifted supports at $`\alpha > 0`$ (where the scaling-variation sign blocks direct carryover from open holomorphic statics). |
| `O273-1` | `273` | `open` | `packet_273/OPEN.md` | Resolve global regularity and $`D > 0`$ non-degeneracy on the localized $`\lvert H\rvert = 1, E < 2 m_{\mathrm{hel}}`$ core: extend weak $`W^{1,2}_{\mathrm{loc}}`$ helicity conservation to weak PDE continuation across potential smoothness loss, controlling $`1/\sqrt{D}`$ in $`\Pi`$ and energy/flux defect measures. |
| `O273-2` | `273` | `open` | `packet_273/OPEN.md` | Sharpen the localization radius $`R(E, \beta, \Gamma, \eta)`$ to scale comparably to $`\sqrt{\beta}`$ as $`\beta \downarrow 0`$ (improving the coarse gradient bound in the $`S^3`$-lift cube lemma) or prove that large colour oscillations inside thin shells force a larger tracking radius. |
| `O273-3` | `273` | `open` | `packet_273/OPEN.md` | Test whether a specially coupled Noether charge distribution on the $`\lvert H\rvert = 1`$ core can remain bound after radiation at matched $`(E, \mathbf{P}, \mathbf{Q}, H)`$ (beyond the remote soft-cloud decoupling which rules out universal identification of Noether charge from $`H`$ alone). |
| `O273-4` | `273` | `open` | `packet_273/OPEN.md` | Sharpen the splitting threshold above $`2 m_{\mathrm{hel}}`$, construct an exact smooth $`\lvert H\rvert = 1`$ energy minimizer at $`\alpha > 0`$ and compute its linearized spectrum, and investigate dynamical $`H = +1 / -1`$ pair creation from $`H = 0`$ data with $`E > 2 m_{\mathrm{hel}}`$. |

---
