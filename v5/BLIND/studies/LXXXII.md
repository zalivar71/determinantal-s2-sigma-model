# Study LXXXII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, Symbol Conventions, and Verification Architecture

All continuum theorems and numerical controls in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (flat signature $`-+++`$, $`c = 1`$) at its pure root branch $`\alpha = 0`$ with quiet constant spatial limit ($`a = 0`$):

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N, \qquad D = -\det(g) = \det(C)\bigl(1 - U^{\mathsf{T}} C^{-1} U\bigr) > 0,
```

where $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ is a smooth unit-vector field ($`\lvert N\rvert = 1`$), $`U = N_t`$, $`B`$ has spatial derivative columns $`N_i = \partial_i N`$ in an orthonormal frame of $`T_N S^2`$, and $`C = I + B B^{\mathsf{T}}`$. Defining $`M = I + \sum_i N_i N_i^{\mathsf{T}} - N_t N_t^{\mathsf{T}}`$ (with $`D = \det M`$, $`g^{\mu\nu} = \eta^{\mu\nu} - N^\mu \cdot M^{-1} N^\nu`$, and $`\Lambda = \sqrt{D}\,M^{-1}`$), the exact Euler–Lagrange equation and Legendre-dual densities and fluxes are

```math
g^{\mu\nu}\bigl(N_{\mu\nu} + N\,N_\mu \cdot N_\nu\bigr) = 0, \qquad \Pi = \Lambda N_t = h C^{-1} U, \qquad h = \sqrt{\det C + \Pi^{\mathsf{T}} C \Pi}, \qquad e = h - 1 = \sqrt{D} - 1 + \Pi \cdot N_t,
```

```math
S_i = -N_i \cdot \Pi, \qquad T_{ij} = (1 - \sqrt{D})\delta_{ij} + N_i \cdot \Lambda N_j = \mathcal{L}_0\delta_{ij} + B_i \cdot h_{B_j}, \qquad \mathbf{q} = N \times \Pi, \qquad \mathbf{j}_i = -N \times \Lambda N_i = -N \times h_{B_i},
```

obeying the exact local conservation laws $`\partial_t e + \partial_i S_i = 0`$, $`\partial_t S_j + \partial_i T_{ij} = 0`$, and $`\partial_t \mathbf{q} + \partial_i \mathbf{j}_i = 0`$, together with global budgets $`(E, \mathbf{P}, \mathbf{J}, \mathbf{Q})`$ and initial boost moment $`\mathbf{K} = \int \mathbf{x}\,e\,d^3x - t\mathbf{P}`$ when convergent. Every finite tangent vector $`\Pi \in T_N S^2`$ maps smoothly into $`D > 0`$, and $`h`$ is strictly convex in $`\Pi`$.

To prevent any symbol collision across Sections 1–6, every section-local quantity carries an explicit disambiguated symbol:
- **Global:** $`D = -\det g > 0`$, $`B`$ (spatial gradient matrix), $`U_{\mathrm{vel}} = N_t`$ (time derivative in Sections 1–3; in Section 5, $`U = -B^{-1} N_t`$ denotes the normal colour velocity), $`\Pi`$ (canonical momentum), $`h = 1 + e`$, $`S`$ (energy flux / momentum density), $`T_{ij}`$ (spatial stress), $`\mathbf{q} = N \times \Pi`$, $`\mathbf{j}_i`$, $`\Lambda = \sqrt{D}\,M^{-1}`$, integer Hopf invariant $`H_{\mathrm{Hopf}}`$.
- **Section 2 (Package 306):** $`T > 0`$ (exact temporal period), $`W = N_t`$ (velocity map), $`K`$ (compact spatial support of $`W`$ over the period), level function $`s`$ increasing outward with $`s_0 = \max_K s`$, coordinates $`(s, y)`$ where $`y = (y^1, y^2, t \bmod T)`$, $`V^A = g^{sA}/g^{ss}`$, $`L = \partial_s + V^A \partial_A`$, $`C^{AB} = g^{AB}/g^{ss} - V^A V^B`$, scalar weight $`\psi(s)`$, $`v = e^\psi W`$, $`\theta = \psi'`$, $`p_{\mathrm{wt}} = \theta^2 - \theta'`$, positive measure weight $`w(s, y)`$, $`k = L\log w + \mathrm{div}_y V`$, auxiliary form $`\mathcal{E}`$; slice integrals $`M(s) = \int \lvert W\rvert^2\,dy`$, $`A(s) = \int \lvert W_t\rvert^2\,dy`$, $`\nu_{\mathrm{rms}}(s) = \sqrt{A/M}`$, logarithmic scale $`H_{\mathrm{log}}(s) = e^2 + \log(1 + M_*/M(s))`$, iterated-log product $`L_j(x)`$; static exterior map $`n`$, outward Euclidean unit normal $`\nu`$, Euclidean second fundamental form $`\mathrm{II}`$, static metric $`G = I + B^{\mathsf{T}} B`$, $`C_0 = I + B B^{\mathsf{T}}`$, $`j = \sqrt{\det C_0}`$, auxiliary tangent vector $`p_{\mathrm{aux}} = C_0^{-1} B\nu`$, boundary shape form $`\mathcal{B}(v, v) = \mathrm{II}(v, v) - p_{\mathrm{aux}} \cdot \nabla^2 n(v, v)`$, $`b = B\nu`$, $`A_{\mathrm{tan}} = I + B_{\mathrm{tan}} B_{\mathrm{tan}}^{\mathsf{T}}`$, $`H_\Sigma = \nabla^2_\Sigma(n\rvert_\Sigma)`$, static normal internal current $`j_\nu^{\mathrm{int}} = -j\,n \times p_{\mathrm{aux}}`$; joint measurement weight $`A_* = \int e^{2\psi}\lvert W_t\rvert^2\,ds\,dy`$ and $`2 \times 2`$ tangential covariance matrix $`D_{\mathrm{meas}}`$.
- **Section 3 (Package 307):** cylindrical ring coordinates $`(r, \phi, z)`$, $`s = R\phi`$, $`x = r - R`$, $`w = r/R`$, $`\mathscr{L} = 2\pi R`$, target rotation $`\mathcal{R}_3(m\phi)`$ ($`m \neq 0`$), $`K = \mathbf{e}_3 \times N`$, $`q = K \cdot \Pi`$, $`j_i = \mathbf{e}_3 \cdot \mathbf{j}_i`$; multiplier velocities $`(\omega, v)`$, reduced functional $`I = E - \omega Q_3 - v P_z`$, area scale factor $`y(s) = 1 + t F(s)`$ (or $`1 + \varepsilon F(s)`$), straight-limit area energy $`f(y)`$, finite-ring $`f_R(y, \omega)`$, longitudinal gradient stiffness $`g_R > 0`$, slice charge $`q_R = -f_{R,\omega}`$, susceptibility $`\chi_R = -f_{R,\omega\omega} > 0`$, free and locked area curvatures $`D_{\mathrm{free}} = f_{R,yy}`$ and $`D_{\mathrm{fixed}} = f_{R,yy} + q_{R,y}^2/\chi_R`$, radial-dilation vector field $`X_F = \frac{1}{2} F(s)(x e_r + z e_z)`$, dilation momentum $`G_F = \int X_F \cdot S\,d^3x`$, shape-parameter constants $`0 < U_3 < U_2`$ for the compact $`H_{\mathrm{Hopf}} = +1`$ ($`m = -1`$) stereographic profile $`W_{\mathrm{st}} = \tan(\theta(\rho)/2) e^{-i(\phi+\beta)}`$.
- **Section 4 (Package 308):** south-pole stereographic colour $`u = 1/W_{\mathrm{st}}`$ (target metric $`4\lvert du\rvert^2/(1 + \lvert u\rvert^2)^2`$), meridian preimage axis $`C(\xi) = a(\xi) + i b(\xi)`$ ($`a > 0`$, $`\xi = \phi - \Omega t`$), inverse differential $`J\,\delta u = \lambda\,\delta u + \mu\,\overline{\delta u}`$, $`L = \log\lambda = \ell + i\chi`$, $`x = \lvert\lambda\rvert`$, $`Y = x^2`$, $`d = 4/\lvert\lambda\rvert^2`$, $`j = 1 + d`$, $`v = \Omega a`$ (or $`\Omega R`$), $`W_{\mathrm{dim}} = \omega R`$, $`k_{\mathrm{vel}} = 1 - v^2`$, slope $`h_0 = C'/a`$ (vector $`H_{\mathrm{sl}} = (a'/a, b'/a)`$), $`\Delta = 1 + (1 - v^2)(d/j)\lvert h_0\rvert^2`$, second-jet coefficient $`D_1`$ and $`\eta_* = 16 R^2 x^2 \lvert D_1\rvert^2 / j^2`$; colour tube $`\lvert u\rvert < h`$, per-radian budget $`P_h`$, co-moving cut flux $`A_h`$, outward relative side flux $`B_h`$, leading vector limits $`\mathbf{p}`$ and $`\mathbf{A}`$.
- **Section 5 (Package 309):** unit fibre tangent $`\tau`$, restricted differential $`B : \tau^\perp \to T_N S^2`$, normal colour velocity $`U = -B^{-1} N_t \in \tau^\perp`$, $`R_{\mathrm{st}} = B^{\mathsf{T}}\Lambda B`$, relative traction operator $`\mathcal{A} = I - B^{\mathsf{T}}\Lambda B^{-\mathsf{T}}`$; local stereographic coordinate $`w`$ centred at $`w = 0`$ ($`f = (1 + \lvert w\rvert^2/4)^{-1}`$), null-conformal invariant $`Z = \partial_\mu w\,\partial^\mu w`$, spacetime Hessian $`H_{\mu\nu} = \partial_\mu\partial_\nu w`$, sheet null tangents $`l_\pm = e_0 \pm e_1`$, fibre curvature $`\kappa = \nabla_\tau\tau`$, $`P_\perp = I - \tau\tau^{\mathsf{T}}`$; proper-length energy $`L = \oint ds/\sqrt{1 - \lvert U\rvert^2}`$ and mean velocity $`p_{\mathrm{loop}} = L^{-1}\oint U\,ds/\sqrt{1 - \lvert U\rvert^2}`$; Hopf bundle circle radius $`L_{\mathrm{circ}} = \sqrt{1 + c^2}`$, coarea kernels $`W_c(\gamma)`$, $`I_c, J_c, K_c`$, boundary transfer operators $`\mathcal{P}(c)`$ and $`\mathcal{E}(c)`$; global virial $`V(t) = \int \mathbf{x} \cdot S`$, $`K_{\mathrm{kin}} = \Pi \cdot N_t`$, anisotropy defect $`\delta = \mathrm{tr}\,\Lambda - 2 \ge 0`$, $`B_{\mathrm{aniso}} = \lvert U\rvert^2 \mathrm{tr}\,R_{\mathrm{st}} - K_{\mathrm{kin}} \ge 0`$, and time-average slope $`v_T = (V(T) - V(0))/T`$.

Throughout this monograph, three epistemic tiers are strictly separated:
- **Tier I (Exact Continuum Theorems, Theorems 2.1–5.2):** Every collar identity, spectral-band divergence, static-geometry and rank-two obstruction, joint measurement balance, area-concavity saddle, constant-budget splicing law, opposite free-evolution exchange response, round-axis conformal breakdown, Cauchy–Kowalevski travelling-core realization, mandatory wall momentum exchange, traction rigidity, null-curvature jet law, finite isolation-time ceiling, closed Hopf-bundle transfer formula, and global virial colour-speed floor is stated strictly inside unmodified $`\mathcal{L}_0`$ with complete hypotheses, exact signs, and explicit limit orders.
> [Line omitted in this extract.]
- **Tier III (Exclusions, Negative Controls, and `OPEN` Ledger, Section 6 & Table 15):** Every rejected mechanism, negative control (including the Packet 306 cancellation-breaking harmonic addition and Gauss-formula correction, Packet 307 equal-energy opposite-sign pair, Packet 308 uniform-angle and free $`D_1`$ controls, and Packet 309 luminal/superluminal colour-velocity and centred-torus work-vs-momentum controls), and all `15` open dynamical problems across Packages 306–309 are recorded transparently with verified `packet_306..309/OPEN.md` archive paths inside `PAPER_LXXXII_PRIMARY_INPUTS.zip`.

---

<a id="p306"></a>
## 2. Static-Boundary Spectral Divergence, Induced-Metric Shape Barriers, and Joint Measurement Balance (Package 306)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Weighted Collar Identity and Super-Polynomial Temporal-Band Divergence at Any External Contact Collar):**
*Let $`N : \mathbb{R}^{1,3} \to S^2`$ be a smooth solution of the unmodified $`\mathcal{L}_0`$ equation with $`D > 0`$ everywhere, exactly periodic in laboratory time with period $`T > 0`$ (both $`N`$ and $`\Pi`$, so $`W = N_t`$ has zero time mean), approaching a quiet constant colour at spatial infinity. Assume either the sufficient decay class*

```math
\lvert\partial N\rvert + \lvert\partial^2 N\rvert = o(\lvert x\rvert^{-1}) \quad \text{uniformly over } [0, T], \qquad \int_0^T\!\!\int_{\mathbb{R}^3}\bigl(\lvert\partial N\rvert^2 + \lvert\partial^2 N\rvert^2\bigr)\,d^3x\,dt < \infty,
```

*(under which the spatial projection $`K`$ of $`\mathrm{supp}\,W`$ over one period is compact, with $`N`$ static outside $`K`$ and $`W \equiv 0`$ if $`N`$ is constant on the unbounded exterior component) or directly the existence of a one-sided open static exterior region with $`W = 0`$. Let $`s`$ be a smooth spatial function increasing outward with $`s_0 = \max_K s`$, and work on a collar in coordinates $`(s, y)`$ ($`y = (y^1, y^2, t \bmod T)`$) where $`W \equiv 0`$ on any lateral boundary and $`g^{ss} > 0`$ uniformly.*

1. *(Exact weighted collar identity.) Differentiating $`g^{\mu\nu}(N_{\mu\nu} + N\,N_\mu \cdot N_\nu) = 0`$ with respect to $`t`$ gives all three ambient components of $`W`$ the same principal symbol:*

```math
L^2 W + \mathrm{div}_y(C\,d_y W) = F, \qquad \lvert F\rvert \le C_0\bigl(\lvert L W\rvert + \lvert d_y W\rvert + \lvert W\rvert\bigr),
```

   *where $`V^A = g^{sA}/g^{ss}`$, $`L = \partial_s + V^A \partial_A`$, and $`C^{AB} = g^{AB}/g^{ss} - V^A V^B`$ (with positive-definite spatial block and negative temporal component near $`s = s_0`$). For any smooth real function $`\psi(s)`$ and positive measure weight $`w(s, y) > 0`$, set $`v = e^\psi W`$, $`\theta = \psi'`$, $`p_{\mathrm{wt}} = \theta^2 - \theta'`$, $`k = L\log w + \mathrm{div}_y V`$, and*

```math
\mathcal{E}(s) = \int w\Bigl[\lvert L v\rvert^2 + p_{\mathrm{wt}}\lvert v\rvert^2 - C[d_y v, d_y v]\Bigr]\,dy.
```

   *Multiplying the conjugated equation by $`2 w L v`$ and integrating over $`y`$ (with periodic time boundary terms cancelling identically) yields the exact identity*

```math
\mathcal{E}'(s) = \int w\Bigl[(4\theta + k)\lvert L v\rvert^2 + (p'_{\mathrm{wt}} + k p_{\mathrm{wt}})\lvert v\rvert^2 - (\mathcal{L}_L C + k C)[d_y v, d_y v]\Bigr]\,dy + 2\int w\,L v \cdot \bigl(e^\psi F + C[d_y\log w, d_y v]\bigr)\,dy,
```

   *where $`(\mathcal{L}_L C)^{AB} = L C^{AB} - C^{DB}\partial_D V^A - C^{AD}\partial_D V^B`$.*
2. *(Super-polynomial frequency-band divergence.) Define the per-level velocity energy, acceleration energy, weighted RMS frequency, and logarithmic scale (for any fixed reference scale $`M_* > 0`$):*

```math
M(s) = \int \lvert W\rvert^2\,dy, \qquad A(s) = \int \lvert W_t\rvert^2\,dy, \qquad \nu_{\mathrm{rms}}(s) = \sqrt{\frac{A(s)}{M(s)}} \quad (M(s) > 0), \qquad H_{\mathrm{log}}(s) = e^2 + \log\left(1 + \frac{M_*}{M(s)}\right).
```

   *Whenever motion approaches $`s_0`$ arbitrarily closely from $`s < s_0`$, choosing $`k`$ sufficiently negative in the collar identity and applying the super-exponential family $`\psi(s_1) = P`$, $`\psi' = b\psi\log\psi`$ ($`b \ge 1`$ fixed before $`P \to \infty`$) gives the lower bound*

```math
\mathcal{E}'(s) \ge c\int\bigl(\theta\lvert L v\rvert^2 + \lvert d_{\mathrm{space}} v\rvert^2\bigr)\,dy + e^{2\psi}\bigl\{c b^3\psi^2(\log\psi)^3 M(s) - C A(s)\bigr\},
```

   *for constants $`c, C > 0`$ independent of $`(b, P)`$ once $`P`$ is sufficiently large. Consequently, without assuming monotonicity or absence of gaps in $`M(s)`$ or independence of Fourier modes:*

```math
\limsup_{\substack{s \uparrow s_0 \\ M(s) > 0}} \frac{\nu_{\mathrm{rms}}(s)}{H_{\mathrm{log}}(s)\bigl[\log H_{\mathrm{log}}(s)\bigr]^{3/2}} = \infty,
```

   *and expanding $`W = \sum_n W_n(x) e^{2\pi i n t / T}`$ with $`\omega_n = 2\pi\lvert n\rvert/T`$, on **every** spatial contact collar $`U`$ and for **every** $`\delta > 0`$,*

```math
\sum_n \exp\left(\frac{\delta\omega_n}{\bigl[\log(e + \omega_n)\bigr]^{3/2}}\right)\int_U \lvert W_n\rvert^2\,dx = \infty.
```

   *Replacing $`\log x`$ by any finite iterated-logarithm product $`L_j(x) = (\log x)(\log\log x)\cdots(\log^{(j)} x)`$ ($`j \ge 1`$, smoothly extended positively at small $`x`$) via $`\psi' = b\psi L_j(\psi)`$ yields the same divergence with $`L_j(H_{\mathrm{log}})^{3/2}`$ and $`L_j(\omega_n)^{3/2}`$. In particular, every finite frequency band, every uniformly time-analytic cycle at the edge, and even spatial-norm decay as $`\exp(-c\omega/\log(e + \omega))`$ are excluded; optimality of the exponent $`3/2`$ is not claimed, and $`C^\infty`$ smoothness alone is strictly weaker (verified by explicit separated-layer smooth test histories in Table 5).*

**Theorem 2.2 (Static Induced-Metric Shape Obstruction, Global Topological & Rank-Two Collar Requirements, and Joint Measurement Balance):**
*Under the setting of Theorem 2.1, let $`n`$ denote the static exterior map near a smooth supporting surface touching $`K`$ from the static side, with outward Euclidean unit normal $`\nu`$ and Euclidean second fundamental form $`\mathrm{II}`$ (positive on spheres). Set $`B = dn`$, $`C_0 = I + B B^{\mathsf{T}}`$, $`j = \sqrt{\det C_0}`$, $`p_{\mathrm{aux}} = C_0^{-1} B\nu`$, and define on tangent vectors $`v`$ to the surface*

```math
\mathcal{B}(v, v) = \mathrm{II}(v, v) - p_{\mathrm{aux}} \cdot \nabla^2 n(v, v) = \frac{1}{1 + b \cdot A_{\mathrm{tan}}^{-1} b}\Bigl[\mathrm{II}(v, v) - \bigl(A_{\mathrm{tan}}^{-1} b\bigr) \cdot H_\Sigma(v, v)\Bigr],
```

*where $`b = B\nu`$, $`A_{\mathrm{tan}} = I + B_{\mathrm{tan}} B_{\mathrm{tan}}^{\mathsf{T}}`$, and $`H_\Sigma = \nabla^2_\Sigma(n\rvert_\Sigma)`$ is the intrinsic surface Hessian (related to the ambient Hessian by the Gauss formula $`\nabla^2 n(v, v) = H_\Sigma(v, v) + b\,\mathrm{II}(v, v)`$).*

1. *(Pointwise induced-metric non-convexity.) In Gaussian coordinates of the static metric $`G = I + B^{\mathsf{T}} B`$, the Lie derivative of the inverse tangent metric at contact is $`-2 G_{\mathrm{tan}}^{-1}\mathrm{II}_G G_{\mathrm{tan}}^{-1}`$ with $`\mathrm{II}_G`$ a positive scalar multiple of $`\mathcal{B}`$. If $`\mathcal{B} > 0`$ at a contact point, isolating the contact by $`-\varepsilon\lvert x - x_0\rvert^2`$ and applying the collar identity of Theorem 2.1(1) with small $`k > 0`$ and $`\psi = \tau e^s`$ ($`\tau \to \infty`$) forces $`W \equiv 0`$ near contact. Hence at **every** external contact point:*

```math
\lambda_{\min}(\mathcal{B}) \le 0.
```

   *In particular, since the singular values of $`C_0^{-1} B`$ obey $`s_i/(1 + s_i^2) \le 1/2`$, every extreme point of any circumscribed ball of radius $`R`$ satisfies $`\sup_{\lvert v\rvert = 1}\lvert\nabla^2 n(v, v)\rvert \ge 2/R`$ (forbidding sharp vertices admitting arbitrarily small circumscribed touching balls), and on any strictly convex open patch the surface colour $`n\rvert_\Sigma`$ cannot be constant regardless of the size of $`b = B\nu`$ ($`p_{\mathrm{aux}} \neq 0`$ everywhere on a regular strictly convex boundary).*
2. *(Global Euler-characteristic strengthening and mandatory rank-two static collar.) Let $`\Sigma`$ be a smooth connected closed oriented component of the true spatial boundary of $`K`$ with static exterior.*
   - *If $`\chi(\Sigma) \neq 0`$, then at least one point of $`\Sigma`$ must satisfy $`\mathcal{B} \le 0`$ as a full quadratic form (otherwise the unique non-positive eigendirection lifts to a non-vanishing tangent vector field on the orientation double cover of Euler characteristic $`2\chi(\Sigma) \neq 0`$; on a torus $`\chi = 0`$, this topological step does not apply while $`\lambda_{\min}(\mathcal{B}) \le 0`$ remains).*
   - *Integrating $`\partial_t\mathbf{q} + \partial_i\mathbf{j}_i = 0`$ over one period inside the bounded region enclosed by $`\Sigma`$ gives exact vanishing of the net static internal-rotation current:*

```math
j_\nu^{\mathrm{int}} = -j\,n \times p_{\mathrm{aux}}, \qquad \int_\Sigma j\,n \times p_{\mathrm{aux}}\,dS = 0.
```

   - *On any strictly convex closed outer boundary, $`j\,n \times p_{\mathrm{aux}}`$ is continuous and nowhere zero, so it cannot lie in any closed half-space with non-zero projection anywhere. In particular, a static exterior map lying in a single great circle near $`\Sigma`$ is impossible — and more generally, any static exterior of spatial rank $`\le 1`$ throughout a connected one-sided external collar is excluded (locally $`n = \gamma(f)`$ satisfies $`\nabla_{\gamma'}\gamma'\,G^{-1}[df, df] = 0`$ from the static PDE, forcing $`\gamma`$ onto a single great circle across overlapping patches). Thus **every connected one-sided external collar of a strictly convex boundary must contain at least one point of spatial rank two**.*
3. *(Joint temporal-tangential measurement balance and exact static dipole exterior.) Isolating any contact point as in (1), working in $`G`$-orthonormal surface coordinates on a fixed collar $`[s_1, 0]`$, and taking $`P \to \infty`$ at fixed $`b \ge 1`$ in $`\psi' = b\psi\log\psi`$ (followed diagonally by removing the isolation perturbation), the normalized quadratic integrals $`A_* = \int e^{2\psi}\lvert W_t\rvert^2\,ds\,dy`$ and $`(D_{\mathrm{meas}})_{ij} = A_*^{-1}\int e^{2\psi}\partial_{y^i} W \cdot \partial_{y^j} W\,ds\,dy`$ ($`i, j \in \{1, 2\}`$) converge along a subsequence to*

```math
\frac{\int e^{2\psi}\lvert\partial_s W\rvert^2\,ds\,dy}{A_*} \longrightarrow 0, \qquad D_{\mathrm{meas}} \longrightarrow D_0 \ge 0, \qquad \mathrm{tr}\,D_0 = 1, \qquad \mathrm{II}_G : D_0 \le 0.
```

   *(For principal curvatures $`\kappa_- < 0 < \kappa_+`$, the weight along the positive direction cannot exceed $`-\kappa_-/(\kappa_+ - \kappa_-)`$; no finite temporal frequency band or finite-dimensional smooth surface-spectrum subspace can saturate $`\mathrm{tr}\,D_0 = 1`$.) Conversely, the exact static exterior family $`n = (\cos f, \sin f, 0)`$ solving $`\mathrm{div}(\nabla f/\sqrt{1 + \lvert\nabla f\rvert^2}) = 0`$ on $`\rho > 3/4`$ for small $`\varepsilon > 0`$ via $`H^4(\mathbb{R}^3)`$ contraction,*

```math
f = \varepsilon f_0 + O_{C^2}(\varepsilon^3), \qquad f_0 = \frac{x_3}{\rho^3}, \qquad \lvert\nabla f\rvert = O(\rho^{-3}),
```

   *has zero net flux, force, torque, and internal-current integrals across spheres; at the poles $`(0, 0, \pm 1)`$, $`\mathcal{B} = \mathrm{II} - [6\varepsilon^2/(1 + 4\varepsilon^2)]I + O(\varepsilon^4)`$ passes $`\lambda_{\min}(\mathcal{B}) \le 0`$ on the oblate touching ellipsoid $`x_3^2 + \varepsilon^2(x_1^2 + x_2^2) = 1`$ ($`\mathrm{II} = \varepsilon^2 I`$) yet violates it on the tangent unit sphere ($`\mathrm{II} = I`$) for the very same solution.*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 306)

*Table 1. Verification of the weighted collar identity of Theorem 2.1(1) (`packet_306/raw/controls.json`, key `form`, all `8` rows across mixed-harmonic amplitude $`g \in \{0, 0.5\}`$, slice level $`s \in \{0, 0.4\}`$, periodic grid $`n \in \{16, 32\}`$, and step $`h \in \{0.002, 0.001\}`$). At $`g = 0`$, the $`V`$-derivative and tangential $`w`$-derivative integrals cancel to $`\le 3.643 \times 10^{-17}`$ ($`\le 1.909 \times 10^{-17}`$ at $`n = 32`$); adding the phase-matched harmonic $`g = 0.5`$ separates both terms cleanly ($`\ge 0.9956`$ and $`\ge 0.02240`$ at $`s = 0.4`$). Independent pure-stdlib scalar-derivative recomputation confirms term errors $`\le 1.448 \times 10^{-15}`$, energy errors $`\le 1.856 \times 10^{-15}`$, exact sum errors $`\le 7.695 \times 10^{-16}`$, and central-difference errors refining `4×` from $`\le 6.093 \times 10^{-6}`$ (`h = 0.002`) to $`\le 1.524 \times 10^{-6}`$ (`h = 0.001`).*

| $`g`$ | $`s`$ | $`n`$ | $`h`$ | FD $`\mathcal{E}'`$ | Exact RHS | $`V`$-Deriv. Term | $`w`$-Deriv. Term |
|---|---|---|---|---|---|---|---|
| `0` | `0` | `16` | `0.002` | `4.13435919` | `4.134343968` | `-6.505213e-18` | `-6.7762636e-19` |
| `0` | `0.4` | `16` | `0.002` | `10.79802396` | `10.79796653` | `-3.6429193e-17` | `-3.2526065e-17` |
| `0` | `0` | `32` | `0.001` | `4.134347774` | `4.134343968` | `-3.469447e-18` | `-1.0842022e-18` |
| `0` | `0.4` | `32` | `0.001` | `10.79798089` | `10.79796653` | `-1.9081958e-17` | `-1.474515e-17` |
| `0.5` | `0` | `16` | `0.002` | `3.388951214` | `3.388933389` | `0.45056273` | `0.0011259378` |
| `0.5` | `0.4` | `16` | `0.002` | `10.54318207` | `10.54311174` | `0.99569581` | `0.022402119` |
| `0.5` | `0` | `32` | `0.001` | `3.388937845` | `3.388933389` | `0.45056273` | `0.0011259378` |
| `0.5` | `0.4` | `32` | `0.001` | `10.54312932` | `10.54311174` | `0.99569581` | `0.022402119` |

*Table 2. Verification of the static shape form $`\mathcal{B}`$ and internal normal current $`j_\nu^{\mathrm{int}}`$ of Theorem 2.2(1)–(2) on the stereographic jet $`W_{\mathrm{st}} = (x + 0.4 z + i(0.7 y - 0.2 z)) + 0.5 q(x^2 + 0.6 xy - y^2)`$ touching $`z + (\kappa_1 x^2 + \kappa_2 y^2)/2 = 0`$ (`packet_306/raw/controls.json`, key `graph`, fine step $`h = 0.001`$, all `9` curvature/jet pairs; coarse step $`h = 0.002`$ also verified across all `18` rows). Internal normal current components match exact $`-j\,n \times p_{\mathrm{aux}} = \sqrt{\det C_0}\,(p_{\mathrm{aux},2}, -p_{\mathrm{aux},1}, 0)`$ within $`\le 7.511 \times 10^{-17}`$, and surface shape-form matrix entries refine `4×` from $`\le 1.815 \times 10^{-5}`$ (`h = 0.002`) to $`\le 4.536 \times 10^{-6}`$ (`h = 0.001`).*

| $`q`$ | $`\kappa_1`$ | $`\kappa_2`$ | $`\mathcal{B}_{11}`$ | $`\mathcal{B}_{12}`$ | $`\mathcal{B}_{22}`$ | $`\lambda_{\min}(\mathcal{B})`$ | $`j_{\nu,1}^{\mathrm{int}}`$ | $`j_{\nu,2}^{\mathrm{int}}`$ | Max Rel. Err. |
|---|---|---|---|---|---|---|---|---|---|
| `-2` | `1` | `1` | `1.541425677` | `0.1624288669` | `0.4585690688` | `0.4347295202` | `-0.4781679567` | `-0.5661508608` | `1.85849e-06` |
| `-2` | `0` | `0.5` | `0.5414256774` | `0.1624288669` | `-0.04143093118` | `-0.08363954533` | `-0.4781679567` | `-0.5661508608` | `3.06419e-06` |
| `-2` | `-0.5` | `1` | `0.04142567735` | `0.1624288669` | `0.4585690688` | `-0.01436088584` | `-0.4781679567` | `-0.5661508608` | `4.53533e-06` |
| `0` | `1` | `1` | `1` | `0` | `1` | `1` | `-0.4781679567` | `-0.5661508608` | `0` |
| `0` | `0` | `0.5` | `0` | `0` | `0.5` | `0` | `-0.4781679567` | `-0.5661508608` | `0` |
| `0` | `-0.5` | `1` | `-0.5` | `0` | `1` | `-0.5` | `-0.4781679567` | `-0.5661508608` | `0` |
| `2` | `1` | `1` | `0.4585743226` | `-0.1624288669` | `1.541430931` | `0.4347347741` | `-0.4781679567` | `-0.5661508608` | `3.23826e-06` |
| `2` | `0` | `0.5` | `-0.5414256774` | `-0.1624288669` | `1.041430931` | `-0.5579218111` | `-0.4781679567` | `-0.5661508608` | `3.06419e-06` |
| `2` | `-0.5` | `1` | `-1.041425677` | `-0.1624288669` | `1.541430931` | `-1.051600309` | `-0.4781679567` | `-0.5661508608` | `2.31369e-06` |

*Table 3. Leading dipole static-exterior probe $`f = \varepsilon x_3/\rho^3`$ at the north pole $`(0, 0, 1)`$ comparing the tangent unit sphere against the oblate ellipsoid $`x_3^2 + \varepsilon^2(x_1^2 + x_2^2) = 1`$ (Theorem 2.2(3), `packet_306/raw/controls.json`, key `pole`, all `4` rows across $`\varepsilon \in \{0.05, 0.1\}`$ and $`h \in \{0.002, 0.001\}`$). On the exact same static profile, the ellipsoid yields strictly negative eigenvalues while the tangent sphere yields strictly positive eigenvalues (obstructing contact). Relative errors refine `4×` from $`\le 1.334 \times 10^{-6}`$ (gradient), $`\le 1.154 \times 10^{-6}`$ (Hessian), and $`\le 1.314 \times 10^{-7}`$ (form) at `h = 0.002` to $`\le 3.334 \times 10^{-7}`$, $`\le 2.886 \times 10^{-7}`$, and $`\le 3.282 \times 10^{-8}`$ at `h = 0.001`.*

| $`\varepsilon`$ | $`h`$ | $`f_\nu`$ (num.) | $`f_{11}`$ (num.) | Sphere $`\mathcal{B}`$ | Ellipsoid $`\mathcal{B}`$ | Exact Sphere | Exact Ellipsoid |
|---|---|---|---|---|---|---|---|
| `0.05` | `0.002` | `-0.1000008` | `-0.14999925` | `0.9851484726` | `-0.01235152735` | `0.9851485149` | `-0.01235148515` |
| `0.1` | `0.002` | `-0.2000016` | `-0.2999985` | `0.9423075547` | `-0.04769244527` | `0.9423076923` | `-0.04769230769` |
| `0.05` | `0.001` | `-0.1000002` | `-0.1499998125` | `0.9851485043` | `-0.0123514957` | `0.9851485149` | `-0.01235148515` |
| `0.1` | `0.001` | `-0.2000004` | `-0.2999996249` | `0.9423076579` | `-0.04769234208` | `0.9423076923` | `-0.04769230769` |

*Table 4. Super-exponential weight derivative $`p'_{\mathrm{wt}}/P^2`$ for $`\psi' = b\psi\log\psi`$, $`\psi(s_1) = P`$ (Theorem 2.1(2), `packet_306/raw/controls.json`, key `weight`, finest step $`h = 0.0005`$, all `4` $`(P, b)`$ pairs; coarser steps $`h = 0.002, 0.001`$ also verified across all `12` rows). Relative error refines `4×` per halving from $`\le 4.127 \times 10^{-4}`$ (`h = 0.002`) to $`\le 1.032 \times 10^{-4}`$ (`h = 0.001`) to $`\le 2.579 \times 10^{-5}`$ (`h = 0.0005`).*

| $`P`$ | $`b`$ | $`h`$ | FD $`p'_{\mathrm{wt}}/P^2`$ | Exact $`p'_{\mathrm{wt}}/P^2`$ | Rel. Err. |
|---|---|---|---|---|---|
| `10` | `1` | `0.0005` | `31.97838601` | `31.97830423` | `2.47993e-06` |
| `10` | `2` | `0.0005` | `255.8290509` | `255.8264338` | `1.01901e-05` |
| `100` | `1` | `0.0005` | `236.0869274` | `236.0854045` | `6.42331e-06` |
| `100` | `2` | `0.0005` | `1888.731969` | `1888.683236` | `2.57886e-05` |

*Table 5. Midpoint statistics of the separated smooth test layers $`f = \frac{1}{2}\sum_{j \ge 2} 2^{-j} e^{-j^2}\chi((\rho - r_j)/d_j)\sin(2^j t)`$ (`packet_306/raw/controls.json`, key `layer`, all `6` rows across period grids $`n \in \{16, 32\}`$ and layers $`j \in \{2, 4, 8\}`$, $`M_* = 1`$). Relative errors in $`M`$ and $`A`$ against exact analytical period averages satisfy $`\le 1.111 \times 10^{-16}`$ and $`\le 1.666 \times 10^{-16}`$; this kinematic smooth history satisfies Theorem 2.1(2)'s spectral criteria yet fails Theorem 2.2(1) on the constant-exterior sphere.*

| $`n`$ | $`j`$ | $`M`$ | $`A`$ | $`\nu_{\mathrm{rms}}`$ | Band Ratio |
|---|---|---|---|---|---|
| `16` | `2` | `4.193282849e-05` | `0.0006709278933` | `4.000007862` | `0.04733296888` |
| `16` | `4` | `1.583020694e-15` | `4.052532976e-13` | `16` | `0.05366903664` |
| `16` | `8` | `3.215261716e-57` | `2.107153918e-52` | `256` | `0.1704667916` |
| `32` | `2` | `4.193282849e-05` | `0.0006709278933` | `4.000007862` | `0.04733296888` |
| `32` | `4` | `1.583020694e-15` | `4.052532976e-13` | `16` | `0.05366903664` |
| `32` | `8` | `3.215261716e-57` | `2.107153918e-52` | `256` | `0.1704667916` |

---

<a id="p307"></a>
## 3. Linked-Thread Area Concavity, Exact Constant-Budget Splicing, and Opposite Free-Evolution Exchange Responses (Package 307)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Absence of Slice-Charge Conservation, Area-Concavity Saddle, and Constant-Budget Ring Splicing):**
*Work in quiet open $`\mathbb{R}^3`$ ($`a = \alpha = 0`$) with cylindrical ring coordinates $`(r, \phi, z)`$, $`s = R\phi`$, $`x = r - R`$, $`w = r/R`$, $`\mathscr{L} = 2\pi R`$, and closed-ring Cauchy data*

```math
N = \mathcal{R}_3(m\phi)\,n(x, z), \qquad \Pi = \mathcal{R}_3(m\phi)\,\pi(x, z),
```

*where $`m \neq 0`$ is an integer, $`\mathcal{R}_3`$ rotates around $`\mathbf{e}_3`$ in target $`S^2`$, and $`n(x, z)`$ (smooth, non-constant) equals $`\mathbf{e}_3`$ while $`\pi(x, z) = 0`$ outside a fixed transverse disc of radius $`B < R`$.*

1. *(Non-conservation of slice charge vs. topological degree invariance.) On every complete meridional section, $`\partial_t \int w q\,dx\,dz = -\partial_s \int j_{\hat\phi}\,dx\,dz`$ ($`K = \mathbf{e}_3 \times N`$, $`q = K \cdot \Pi`$, $`j_i = \mathbf{e}_3 \cdot \mathbf{j}_i`$). Rotating $`N_\phi = m K`$ at $`\Pi = 0`$ by a smooth periodic angle $`f(\phi)`$ around $`\mathbf{e}_3`$ preserves exact $`\mathbf{P} = \mathbf{J} = \mathbf{Q} = 0`$ yet gives $`j_{\hat\phi} = -j_0 b c/\sqrt{1 + b^2 c}`$ and $`\partial j_{\hat\phi}/\partial f' = -j_0 c/[r(1 + b^2 c)^{3/2}] \neq 0`$ ($`b = (m + f')/r`$, $`c = K^{\mathsf{T}} C_0^{-1} K`$), producing non-zero $`\partial_t\int w q`$ at first order in time (with identical global $`E`$ for half-wave shifted sinusoids). Meanwhile, closedness of $`F_{\mu\nu} = N \cdot (N_\mu \times N_\nu)`$ preserves the transverse degree on any section with constant boundary colour and global $`H_{\mathrm{Hopf}}`$ without fixing local cross-sectional width.*
2. *(Strict area-concavity saddle in the straight limit.) Consider a sequence of rings with either fixed $`m`$ or $`m/R \to k`$ finite, common compact transverse support $`B`$, and $`C^2`$ convergence of $`(n, \pi)`$ to smooth non-constant $`n`$ and finite $`\pi`$. Because $`J_z = -m Q_3`$ holds identically on the ring and $`(K, n_z)`$ have full rank `2` (a non-trivial compactly supported profile cannot stay purely along $`\mathbf{e}_3`$ or rotate uniformly along vertical lines), stationarity of $`E`$ over $`\Pi`$ at fixed $`(\mathbf{P}, \mathbf{J}, \mathbf{Q})`$ forces $`U_{\mathrm{vel}} = \omega K - v n_z`$, giving reduced energy density $`\mathcal{I} = \sqrt{\det(C - U_{\mathrm{vel}} U_{\mathrm{vel}}^{\mathsf{T}})} - 1`$ ($`I = E - \omega Q_3 - v P_z`$). Passing to the straight limit $`m/r \to k`$, $`w \to 1`$:*
   - *For $`\lvert v\rvert < 1`$: setting $`\gamma = \omega v/(1 - v^2)`$, $`\widetilde{n}(x, z) = \mathcal{R}_3(\gamma z) n(x, z)`$, and area-scaled $`n_y(x, z) = \mathcal{R}_3(-\gamma z)\widetilde{n}(x/\sqrt{y}, z/\sqrt{y})`$ yields*

```math
f(y) = \int\Bigl(\sqrt{\det(y C_* + T_{\mathrm{tr}})} - y\Bigr)\,dX\,dZ, \qquad D^2\sqrt{\det A}[C, C] = -\frac{1}{4}\sqrt{\det A}\,(\lambda_1 - \lambda_2)^2 \le 0,
```

*where $`C_* = I + (k^2 - \omega^2/(1 - v^2))\widetilde{K}\widetilde{K}^{\mathsf{T}}`$ and $`T_{\mathrm{tr}} = \widetilde{n}_x \widetilde{n}_x^{\mathsf{T}} + (1 - v^2)\widetilde{n}_z \widetilde{n}_z^{\mathsf{T}}`$. Whenever $`f'(1) = 0`$, vanishing $`f''(1) = 0`$ would force $`k^2 = \omega^2/(1 - v^2)`$ and weak conformality (hence harmonicity) of $`\widetilde{n}`$ with constant exterior, impossible for non-constant compact support; therefore*

```math
f'(1) = 0 \quad \Longrightarrow \quad f''(1) < 0.
```

*(Without compact cutoff on the open cylinder, exact conformal null waves at $`v = 0, k^2 = \omega^2`$ can saturate $`f''(1) = 0`$.)*
   - *For $`\lvert v\rvert \ge 1`$: uniaxial $`z`$-compression $`n_y(x, z) = n(x, z/y)`$ gives $`y\sqrt{\det A(y)} - y`$ ($`A(y) = D_{\mathrm{mat}} + \omega v(K a^{\mathsf{T}} + a K^{\mathsf{T}})/y + (1 - v^2) a a^{\mathsf{T}}/y^2`$, where $`D_{\mathrm{mat}} = I + n_x n_x^{\mathsf{T}} + (k^2 - \omega^2) K K^{\mathsf{T}}`$ and $`a = n_z`$), whose second derivative is strictly negative for $`\lvert v\rvert > 1`$ and for $`\lvert v\rvert = 1, \omega \neq 0`$, while $`\lvert v\rvert = 1, \omega = 0`$ already has $`f'(1) > 0`$ (immediate compression descent).*
3. *(Exact finite-ring splicing at fixed $`(\mathbf{P}, \mathbf{J}, \mathbf{Q})`$ — and optional fixed $`E`$.) Set $`y(s) = 1 + t F(s) > 0`$ with zero-mean $`F`$ of period $`2\pi R/l`$ ($`l \ge 2`$ not dividing $`m`$; for $`m = O(R)`$, pick one of two consecutive integers above $`\sqrt{\lvert m\rvert} + 1`$ so $`l/R \to 0`$). Using the constant-width momentum $`\pi_y`$ on each slice cancels horizontal $`\mathbf{P}, \mathbf{J}, \mathbf{Q}, \mathbf{K}`$ by $`l`$-fold symmetry and preserves $`J_z + m Q_3 = 0`$ **identically** because*

```math
J_z + m Q_3 = -R\int y_s\left[\int w\,\pi_y \cdot \partial_y n_y\,dx\,dz\right]ds = 0
```

   *is a closed-loop total differential. An $`O(t^2)`$ two-parameter Gram correction along $`(K_y, -\partial_z n_y)`$ (weighted by $`F^2`$ when localized to perturbed arcs) restores exact $`(Q_3, P_z)`$ without altering $`E''(0)`$, yielding*

```math
\frac{1}{\mathscr{L}} E''(0) = f_R''(1)\langle F^2\rangle_s + g_R\langle F_s^2\rangle_s, \qquad g_R = \int w^{-1} D_b^2 h[\partial_y n_y, \partial_y n_y]\Big\rvert_{y=1}\,dx\,dz > 0.
```

   *Hence for all sufficiently large finite $`R`$, **no** local energy minimum exists in the ring class at fixed $`(\mathbf{P}, \mathbf{J}, \mathbf{Q})`$: whenever $`f_R''(1) < 0`$, any long-wavelength mode with $`\langle F_s^2\rangle_s / \langle F^2\rangle_s < -f_R''(1)/g_R`$ lowers $`E`$ strictly (and adjoining an orthogonal third tangent momentum mode $`a = t c`$ produces two smooth paths of non-trivial width modulation at **exact fixed $`E, \mathbf{P}, \mathbf{J}, \mathbf{Q}`$**, with boost preserved automatically for $`z`$-even energy or restored by $`z`$-translation).*

**Theorem 3.2 (Explicit $`H_{\mathrm{Hopf}} = +1`$ Sign-Reversal Family and Opposite Free-Evolution Responses at Identical Global Budgets):**
*On the meridional plane $`x + i z = \rho e^{i\beta}`$, define the $`H_{\mathrm{Hopf}} = +1`$ ($`m = -1`$, transverse degree $`+1`$) stereographic ring $`W_{\mathrm{st}} = \tan(\theta(\rho)/2) e^{-i(\phi + \beta)}`$ with compactly supported shape profile ($`t > 0`$ small, $`L_{\mathrm{cut}} = t^{-2}`$, then $`R`$ sufficiently large finite — the limit order cannot be reversed):*

```math
\tan\frac{\theta(\rho)}{2} = \frac{1}{\rho}\exp\left(-\frac{t\rho^2}{1 + \rho^2}\right)\chi\left(\frac{\rho}{L_{\mathrm{cut}}}\right), \qquad \chi(u) = \begin{cases} \exp\bigl[-u^2/(1 - u^2)\bigr], & 0 \le u < 1, \\ 0, & u \ge 1. \end{cases}
```

*With $`A = (\theta')^2`$, $`S_{\mathrm{sq}} = \sin^2\theta`$, $`B_{\mathrm{sq}} = S_{\mathrm{sq}}/\rho^2`$, $`H_0 = 1 + B_{\mathrm{sq}}/y + S_{\mathrm{sq}}/r^2`$, purely azimuthal momentum $`\Pi = \pi_\psi e_{\hat\psi}`$ ($`v = 0`$), and equilibrium frequency $`\omega_{\mathrm{start}} > 0`$ selected by $`f_{R,y}(1, \omega_{\mathrm{start}}) = 0`$ ($`q_R = -f_{R,\omega}`$, $`\chi_R = -f_{R,\omega\omega} > 0`$, exact $`J_z = Q_3`$ pointwise, preserving non-zero $`P_z`$):*

1. *(Opposite area-stiffness signs under free exchange vs. per-slice charge locking.) Defining $`d_0 = 4/(1 + \rho^2)^2`$, $`D_* = 4\rho^2 d_0/(1 + \rho^2)^2`$, and $`0 < U_3 < U_2`$ by $`U_p = \int D_*^2/(1 + d_0)^p\,dX\,dZ`$, the equilibrium frequency satisfies $`\omega_{\mathrm{start}}^2 \int S_{\mathrm{sq}} = t^2 U_2/4 + o(t^2)`$, and the homogeneous area curvatures for free slice exchange versus artificial per-slice charge locking ($`\omega_y = -q_{R,y}/\chi_R`$) obey*

```math
D_{\mathrm{free}} = f_{R,yy} = -\frac{t^2 U_3}{4} + o(t^2) < 0, \qquad D_{\mathrm{fixed}} = f_{R,yy} + \frac{q_{R,y}^2}{\chi_R} = +\frac{t^2 (U_2 - U_3)}{4} + o(t^2) > 0.
```

   *Both strict signs persist for each sufficiently small fixed $`t`$ at all sufficiently large finite $`R`$, with $`D_{\mathrm{fixed}} > 0`$ surviving even after minimizing the gradient term over both components of $`\Pi`$ when $`\lvert\omega_{\mathrm{start}}\rvert < 1`$. Exact $`O(\varepsilon^2)`$ $`z`$-even annular corrections restore exact $`(P_z, Q_3)`$ (and boost) on both preparations for $`F = \cos(l\phi)`$ ($`l \ge 2`$, $`y = 1 + \varepsilon F`$, $`g_R = \int (1 + B_{\mathrm{sq}})\rho^2 A/(4 w h)\rvert_{y=1,y_s=0}\,dX\,dZ`$).*
2. *(Opposite free-evolution initial dilation-momentum rates and equal-energy twin slices.) For the radial-dilation vector field $`X_F = \frac{1}{2} F(s)(x e_r + z e_z)`$ (cut off in the exterior vacuum) and dilation momentum $`G_F = \int X_F \cdot S\,d^3x`$, both preparations start with exact $`G_F(0) = 0`$, and unmodified free $`\mathcal{L}_0`$ evolution gives $`\dot{G}_F = \int T : \nabla X_F\,d^3x = -\partial_b E\rvert_0`$ along the spatial flow $`\Phi_b`$ of $`X_F`$, yielding*

```math
\left.\frac{1}{\mathscr{L}}\partial_\varepsilon\dot{G}_F\right|_0 = -D_{\mathrm{prep}}\langle F^2\rangle_s - g_R\langle F_s^2\rangle_s, \qquad D_{\mathrm{prep}} \in \{D_{\mathrm{free}}, D_{\mathrm{fixed}}\},
```

   *which is strictly **positive** for the free-exchange preparation and strictly **negative** for the charge-equalized preparation on long waves (e.g. $`l = 2`$). Simultaneously, the free initial slice-charge evolution rate is*

```math
\partial_\tau\int w q\,dx\,dz = m\varepsilon F_s\bigl(\partial_y + \omega'_{\mathrm{prep}}\partial_\omega\bigr)\int\frac{y S_{\mathrm{sq}}}{r}\sqrt{\frac{1 + A/y}{H_0 - \omega^2 S_{\mathrm{sq}}}}\,dX\,dZ + O(\varepsilon^2),
```

   *whose coefficient (after multiplying by $`R`$) converges to $`q_y/\omega > 0`$ ($`\omega'_{\mathrm{prep}} = 0`$) or $`q_y q_R/(\omega^2\chi) > 0`$ ($`\omega'_{\mathrm{prep}} = -q_{R,y}/\chi_R`$), immediately breaking the equalized slice charge along slopes. Furthermore, because $`E_2(\varepsilon) - E_1(\varepsilon) = \frac{1}{2}\varepsilon^2\mathscr{L}\langle F^2\rangle_s q_{R,y}^2/\chi_R + O(\varepsilon^3) > 0`$, adding a $`z`$-even compactly supported annular material-momentum mode $`p \mapsto p + \varepsilon c F(s) V(X, Z)`$ (where $`p = w y \pi_\psi`$ is the material azimuthal momentum density) satisfying four homogeneous linear conditions (zero $`Q_3`$, zero $`P_z`$, zero mixed $`I''[(F, 0), (0, F V)]`$, and zero first variation of $`\int j_{\hat\phi}`$) equalizes $`E_1(\varepsilon, \varepsilon c) = E_2(\varepsilon)`$ by the implicit function theorem while keeping **identical** map $`N`$ (hence identical $`H_{\mathrm{Hopf}} = +1`$ and colour geometry), **identical** global $`(E, \mathbf{P}, \mathbf{J}, \mathbf{Q}, \mathbf{K})`$, identical $`G_F(0) = 0`$, and **strictly opposite** free initial responses $`\partial_\varepsilon\dot{G}_F\rvert_0`$ (distinguishable at first order by the local slice charge profile).*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 307)

*Table 6. Equilibrium frequency, slice charge, susceptibility, gradient stiffness, area curvatures, and predicted free initial radial-dilation responses $`B_1 = -\frac{1}{2}(D_{\mathrm{free}} + 4 g_R/R^2)`$, $`B_2 = -\frac{1}{2}(D_{\mathrm{fixed}} + 4 g_R/R^2)`$ ($`F = \cos(2\phi)`$, $`m = -1`$) for the $`H_{\mathrm{Hopf}} = +1`$ ring of Theorem 3.2 on the fine `192×32` quadrature (`packet_307/raw/controls.json`, key `rings`, all `4` fine $`(t, R)`$ rows; coarse `96×16` grid also verified across all `8` rows with max inter-grid error $`\le 2.722 \times 10^{-11}`$). In all four cases, $`D_{\mathrm{free}} < 0 < D_{\mathrm{fixed}}`$, $`B_1 > 0 > B_2`$, the fixed-charge shift identity $`D_{\mathrm{fixed}} - D_{\mathrm{free}} = q_{R,y}^2/\chi_R`$ holds within $`\le 3.470 \times 10^{-18}`$, $`\lvert f_y\rvert < 10^{-9}`$, and $`\min D_{\mathrm{nodes}} \ge 1 - \omega^2`$.*

| $`t`$ | $`R`$ | $`\omega`$ | $`q_R`$ | $`\chi_R`$ | $`q_{R,y}`$ | $`g_R`$ | $`D_{\mathrm{free}}`$ | $`D_{\mathrm{fixed}}`$ | $`B_1`$ | $`B_2`$ |
|---|---|---|---|---|---|---|---|---|---|---|
| `0.25` | `2048` | `0.03013107988` | `0.8432212871` | `27.99174669` | `0.8352203699` | `15.1320876` | `-0.01244605255` | `0.01247533138` | `0.006215810735` | `-0.006244881231` |
| `0.25` | `8192` | `0.03012737055` | `0.8431174811` | `27.99174506` | `0.8351175489` | `15.13198812` | `-0.01244605257` | `0.01246919723` | `0.006222575315` | `-0.006235049585` |
| `0.125` | `2048` | `0.009780328289` | `0.5761881658` | `58.91394183` | `0.5749709047` | `24.85999213` | `-0.002753510156` | `0.002857921213` | `0.00136490091` | `-0.001440814775` |
| `0.125` | `8192` | `0.009768894174` | `0.5755145482` | `58.91393955` | `0.5742987101` | `24.85794184` | `-0.002753510469` | `0.002844808214` | `0.00137601441` | `-0.001423144931` |

*Table 7. Independent pure-stdlib composite Gauss–Legendre stress-tensor ($`\dot{G}_F = \int T : \nabla X_F`$) and axial-current ($`C_i = R(\partial_y + \omega'_{\mathrm{prep}}\partial_\omega)\int j_{\hat\phi}`$) verification on an independent radial/angular split (`16` panels of `16`-node Gauss–Legendre in $`\mathrm{asinh}\,\rho`$ × `21` shifted midpoints) at central step $`\varepsilon = 0.001`$ (`packet_307/raw/controls.json`, key `rings`, all `4` fine pairs). Baseline stress-tensor match satisfies $`\le 6.614 \times 10^{-9}`$ (bracket match $`\le 6.592 \times 10^{-13}`$); central-difference errors across $`\varepsilon \in \{0.004, 0.002, 0.001\}`$ refine `4×` per halving to $`\le 5.316 \times 10^{-9}`$ (response), $`\le 1.863 \times 10^{-9}`$ (axial current), and $`\le 4.384 \times 10^{-9}`$ ($`q_y`$), giving sign-resolution margins $`\lvert B_i\rvert / \delta_i > 10^5`$ in every case.*

| $`t`$ | $`R`$ | $`B_1`$ via $`T`$ | $`C_1`$ | Budget $`\delta_1`$ | $`B_2`$ via $`T`$ | $`C_2`$ | Budget $`\delta_2`$ | Grid Gap |
|---|---|---|---|---|---|---|---|---|
| `0.25` | `2048` | `0.006215809903` | `27.7196868` | `8.3185443e-10` | `-0.006244875915` | `27.71310486` | `5.3158913e-09` | `1.22367e-12` |
| `0.25` | `8192` | `0.006222574487` | `27.71957087` | `8.2808702e-10` | `-0.006235044271` | `27.71299055` | `5.3135108e-09` | `1.22368e-12` |
| `0.125` | `2048` | `0.001364900725` | `58.79114029` | `1.8459629e-10` | `-0.001440813528` | `58.79016836` | `1.2466152e-09` | `2.72131e-11` |
| `0.125` | `8192` | `0.001376014218` | `58.7886722` | `1.9202704e-10` | `-0.001423143656` | `58.78770255` | `1.275412e-09` | `2.72044e-11` |

---

<a id="p308"></a>
## 4. Conformal-Axis Breakdown, Exact Travelling-Width Cores, and Mandatory Side Momentum Exchange (Package 308)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Round Conformal-Axis Acceleration & Ellipticity vs. Exact Cauchy–Kowalevski Travelling-Width Cores):**
*Work in quiet open $`\mathbb{R}^3`$ ($`a = \alpha = 0`$) with south-pole stereographic colour $`u = 1/W_{\mathrm{st}}`$ (target metric $`4\lvert du\rvert^2/(1 + \lvert u\rvert^2)^2`$), so the unmodified $`\mathcal{L}_0`$ PDE reads $`g^{\mu\nu}(u_{\mu\nu} - \Gamma^\lambda_{\mu\nu}(\eta) u_\lambda - \frac{2\bar{u}}{1 + \lvert u\rvert^2} u_\mu u_\nu) = 0`$. Along any regular meridian preimage $`C = r_c + i z_c`$ ($`r_c > 0`$), expand the inverse differential $`J = \partial(r, z)/\partial(\mathrm{Re}\,u, \mathrm{Im}\,u)`$ as $`J\,\delta u = \lambda\,\delta u + \mu\,\overline{\delta u}`$ ($`\det J = \lvert\lambda\rvert^2 - \lvert\mu\rvert^2`$, $`L = \log\lambda = \ell + i\chi`$ when conformal).*

1. *(Inescapable inward acceleration, ellipticity, and uniform-winding obstruction for round holomorphic slices.) On an initially round axis $`C = R, C_t = 0`$ with holomorphic tube data $`u = A\zeta + B\zeta^2 + O(\lvert\zeta\rvert^3)`$ and $`u_t = A_t\zeta + O(\lvert\zeta\rvert^2)`$ ($`\zeta = r - R + i z`$, $`A \neq 0`$, $`p = A_t/A`$, $`q = A_s/A`$, $`s = R\phi`$, $`d = 4\lvert A\rvert^2`$, $`j = 1 + d`$), the PDE at the fixed point gives $`u_{tt} = A/R + (2 B/R)\zeta - A\,\mathrm{Re}\,\zeta/R^2 + [A_{ss} + 2 A(d/j)(p^2 - q^2)]\zeta + O(\lvert\zeta\rvert^2)`$. Tracking the moving axis $`u(t, C, \phi) = 0`$ cancels $`B`$ identically and forces*

```math
C_{tt} = -\frac{1}{R}, \qquad \mu_{tt} = \frac{\bar{\lambda}}{2 R^2}, \qquad L_{tt} - L_{ss} = \frac{1 - d}{1 + d}\bigl(L_t^2 - L_s^2\bigr) + \frac{1}{2 R^2}.
```

   *Hence no choice of holomorphic $`B`$, width rate, or twist rate prevents second-order ellipticity (leading log semi-axis ratio $`t^2/(2 R^2) + o(t^2)`$). Moreover, even ignoring ellipticity, no non-constant periodic travelling width $`\ell = f(s - c t)`$ with uniform winding $`\chi = -s/R + \omega t`$ satisfies the $`L`$-equation: the imaginary part forces $`c \neq 0, \omega = 1/(c R)`$, leaving $`(c^2 - 1)f'' = \tanh(\ell - \log 2)(c^2 - 1)[(f')^2 + 1/(c R)^2] + 1/(2 R^2)`$, which fails immediately at $`c^2 = 1`$ and contradicts the extremum signs of $`f`$ for every $`c^2 \neq 1`$ (as $`\tanh(\ell - \log 2)`$ is strictly increasing in $`f`$).*
2. *(Exact real-analytic travelling cores and open-space finite-energy $`H_{\mathrm{Hopf}} = +1`$ realization.) Let $`C(\xi) = a(\xi) + i b(\xi)`$ ($`a > 0`$) be **any** real-analytic $`2\pi`$-periodic azimuthal graph, $`\lambda(\xi) \neq 0`$ any real-analytic periodic function of winding $`-1`$, and $`(\Omega, \omega)`$ any frequencies. Setting $`\xi = \phi - \Omega t`$ and $`u = e^{-i\omega t} U(r, \xi, z)`$ with Cauchy data $`U(r, \xi, b(\xi)) = (r - a(\xi))/\lambda(\xi)`$, $`U_z(r, \xi, b(\xi)) = i/\lambda(\xi)`$ along $`z = b(\xi)`$, we have on the axis ($`h_0 = C'/a`$, $`v = \Omega a`$, $`d = 4/\lvert\lambda\rvert^2`$, $`j = 1 + d`$):*

```math
\Delta = 1 + (1 - v^2)\frac{d}{j}\lvert h_0\rvert^2, \qquad D = j^2\Delta, \qquad g^{-1}(\nu, \nu) = \frac{1}{j}\left[1 + \frac{(1 - v^2)(b'/a)^2}{j\Delta}\right],
```

   *where $`\nu = dz - b'\,d\phi + \Omega b'\,dt`$. Whenever $`\Delta > 0`$ and $`g^{-1}(\nu, \nu) > 0`$ everywhere (automatically satisfied for all $`\lvert v\rvert \le 1`$, or for arbitrary $`v`$ whenever $`b' = 0`$ and $`\Delta > 0`$), Cauchy–Kowalevski yields a unique exact real-analytic periodic solution on a uniform positive tube around the axis in which all nearby colour preimages co-move rigidly with axis $`C(\phi - \Omega t)`$ and inverse differential $`e^{i\omega t}\lambda(\phi - \Omega t)`$. On a round axis $`C = R`$, this exact motion requires the non-conformal second-jet balance $`(\partial_r^2 + \partial_z^2)u = -(j/R) u_r`$, giving $`\partial_{\bar\zeta} u = -(j u_r/(4 R))\zeta + D_1\bar\zeta + O(\lvert\zeta\rvert^2)`$ whose squared modulus $`\lvert\partial_{\bar\zeta} u\rvert^2`$ has circular mean on $`\lvert\zeta\rvert = \rho`$ satisfying $`\ge j^2\lvert u_r\rvert^2\rho^2/(16 R^2) + o(\rho^2)`$. Homotoping $`U`$ smoothly outside a smaller inner tube to $`W_{\mathrm{st}} = \lambda/\zeta_C`$ and cutting off $`W_{\mathrm{st}}`$ and $`\Pi`$ smoothly to zero before $`r = 0`$ yields smooth finite-energy $`H_{\mathrm{Hopf}} = +1`$ Cauchy data on open $`\mathbb{R}^3`$ whose unmodified free $`\mathcal{L}_0`$ evolution (by finite causal speed $`\eta(V, V) \le g(V, V) \le 0`$) coincides **identically** with the travelling core inside the inner tube on a strictly positive open time interval prior to signal arrival from the exterior cutoff.*

**Theorem 4.2 (Mandatory $`O(h^2)`$ Side-Momentum Exchange, Exact Relative-Flux Identity, and Suppression vs. Second-Jet Freedom):**
*On any smooth tube carrying the co-moving law $`u = e^{-i\omega t} U(r, \phi - \Omega t, z)`$ with conformal first differential along a closed azimuthal graph $`C(\xi) = a(\xi) + i b(\xi)`$ ($`H_{\mathrm{sl}} = (a'/a, b'/a)`$, $`v = \Omega a`$, $`\gamma = 1 - v^2`$, $`\Delta = 1 + \gamma(d/j)\lvert H_{\mathrm{sl}}\rvert^2 > 0`$), define for each conserved density-flux pair $`(p, F)`$ on the colour disc $`\lvert u\rvert < h`$ the per-radian integral $`P_h = \int_{\lvert u\rvert < h} r p\,dr\,dz`$, co-moving cut flux $`A_h = \int_{\lvert u\rvert < h}(F_{\hat\phi} - \Omega r p)\,dr\,dz`$, and outward relative side flux $`B_h = -(\partial_t + \Omega\partial_\phi)P_h - \partial_\phi A_h`$ (using Cartesian components for spatial vectors before resolving in moving frame vectors).*

1. *(Unavoidable $`O(h^2)`$ vector momentum exchange across any closed colour tube.) For momentum density $`S`$ and stress $`T`$, the exact $`h \to 0`$ limits are*

```math
\mathbf{p} = \lim_{h \to 0}\frac{P_h}{4\pi h^2} = \frac{a v}{\sqrt{\Delta}}\bigl(-H_{\mathrm{sl}} + \lvert H_{\mathrm{sl}}\rvert^2 e_\phi\bigr), \qquad \mathbf{A} = \lim_{h \to 0}\frac{A_h}{4\pi h^2} = -\frac{\gamma H_{\mathrm{sl}}}{\sqrt{\Delta}} + \frac{1 - j/\sqrt{\Delta}}{d}\,e_\phi,
```

```math
\lim_{h \to 0}\frac{B_h}{4\pi h^2} = -\partial_\phi \mathbf{A} - \Omega e_z \times \mathbf{p}.
```

   *This leading side-momentum exchange vector **cannot vanish identically** on any closed azimuthal graph $`C(\xi)`$: vanishing vertical component forces $`\gamma b'/(a\sqrt{\Delta}) = \mathrm{const}`$ (hence $`b' = 0`$ wherever $`\gamma \neq 0`$), while the radial equation $`A_r' - A_{\hat\phi} - \Omega p_{\hat\phi} = 0`$ yields a strictly positive value $`\ge 1`$ at $`\max a`$ when $`\lvert v\rvert < 1`$, $`\ge 1`$ at $`\min a`$ when $`\lvert v\rvert > 1`$, $`1 + (a'/a)^2 > 0`$ at any boundary point of $`\{\lvert v\rvert = 1\}`$, and $`1`$ at an extremum of $`b`$ when $`\lvert v\rvert \equiv 1`$. On a round axis $`C = R`$, $`\mathbf{A} = -e_\phi`$, $`\mathbf{p} = 0`$, and $`B_h = -4\pi h^2 e_r + O(h^4)`$ (entering at the exact same $`O(h^2)`$ order as the leading tube energy $`P_h^E = 4\pi R h^2 + O(h^4)`$).*
2. *(Exact relative-flux identity, $`O(h^4)`$ side-flux suppression, and lifting of discrete speed selection.) Throughout the exact travelling tube, $`N_t = \omega K - \Omega N_\phi`$ implies pointwise $`e - \Omega r S_{\hat\phi} - \omega q = \sqrt{D} - 1`$ and $`S_i - \Omega r T_{\hat\phi i} - \omega j_i^{(3)} = \Omega r(\sqrt{D} - 1)\delta_{i\hat\phi}`$, yielding for **every** $`h > 0`$*

```math
B_h^E = \Omega B_h^{J_z} + \omega B_h^{Q_3}, \qquad A_h^E = \Omega A_h^{J_z} + \omega A_h^{Q_3}.
```

   *On a round axis $`C = R`$ ($`x = \lvert\lambda\rvert`$, $`Y = x^2`$, $`v = \Omega R`$, $`W_{\mathrm{dim}} = \omega R`$, $`k_{\mathrm{vel}} = 1 - v^2`$, $`\eta_* = 16 R^2 x^2 \lvert D_1\rvert^2/j^2`$), the leading per-radian densities distinguish travelling width ($`\ell' \neq 0`$) from pure internal rotation via $`P_h^{J_z} + \chi' P_h^{Q_3} = 2\pi R h^4 x^2 \Omega (\ell')^2 + O(h^6)`$, while the co-moving cut fluxes expand as*

```math
A_h^{Q_3} = -\frac{2\pi h^4}{R} x^2(k_{\mathrm{vel}}\chi' + v W_{\mathrm{dim}}) + O(h^6), \qquad A_h^{J_z} = -4\pi R h^2 + \frac{\pi h^4}{2}\left[8 R - \frac{j x^2}{2 R}(3 + \eta_*) + \frac{2 x^2}{R}\bigl(k_{\mathrm{vel}}\lvert L'\rvert^2 + W_{\mathrm{dim}}^2\bigr)\right] + O(h^6).
```

   *For linear $`z = 0`$ Cauchy data ($`\eta_* = 1`$), suppressing all three integral side fluxes $`(B_h^E, B_h^{J_z}, B_h^{Q_3})`$ to $`O(h^6)`$ requires $`c_Q = x^2(k_{\mathrm{vel}}\chi' + v W_{\mathrm{dim}}) = \mathrm{const} \neq 0`$, forbids uniform winding $`\chi' = -1`$ with varying width, and forces the sinusoidal family $`Y = A + B\cos(n\xi + \delta)`$ with free amplitude and phase ($`A > \lvert B\rvert > 0`$, $`\delta \in \mathbb{R}`$) and discrete frequency conditions $`n = 2\sqrt{W_{\mathrm{dim}}^2 - k_{\mathrm{vel}}}/\lvert k_{\mathrm{vel}}\rvert \in \mathbb{N}`$, $`v W_{\mathrm{dim}}/k_{\mathrm{vel}} = 1 + \mathrm{sgn}(c_Q/k_{\mathrm{vel}})(n/2)`$. On the subluminal ($`k_{\mathrm{vel}} > 0`$) branch with $`n = 2`$ and $`c_Q/k_{\mathrm{vel}} > 0`$, the unique positive root of $`k_{\mathrm{vel}}^2 + 4 k_{\mathrm{vel}} - 1 = 0`$ fixes the speed parameters while leaving $`A > \lvert B\rvert > 0`$ and $`\delta`$ free, realized for $`(A, B, \delta) = (2, 1, 0)`$ ($`Y = 2 + \cos 2\xi`$) by the explicit $`H_{\mathrm{Hopf}} = +1`$ representative*

```math
k_{\mathrm{vel}} = \sqrt{5} - 2, \qquad v = R\Omega = \sqrt{3 - \sqrt{5}}, \qquad W_{\mathrm{dim}} = \frac{2 k_{\mathrm{vel}}}{v}, \qquad \lambda(\xi) = e^{-2i\xi}\bigl(\sqrt{3}\cos\xi + i\sin\xi\bigr).
```

   *However, freeing the second transverse jet $`(U_{rr}, U_{rz})`$ on $`z = 0`$ renders $`D_1 = (2 U_{rr} + 2i U_{rz} + j U_r/R)/4`$ arbitrary: writing $`B_0 = 8 R - \frac{3 j x^2}{2 R} + \frac{2 x^2}{R}(k_{\mathrm{vel}}\lvert L'\rvert^2 + W_{\mathrm{dim}}^2)`$ and setting $`\eta_* = 2 R(B_0 - b_0)/(j x^2)`$ ($`b_0 < \min B_0`$) makes the $`O(h^4)`$ cut coefficient constant for **any** positive analytic $`x(\xi)`$ with uniform $`\chi' = -1`$, $`0 < \lvert v\rvert < 1`$, and $`W_{\mathrm{dim}} = k_{\mathrm{vel}}/v`$, completely lifting the discrete speed selection while leaving the $`O(h^2)`$ radial momentum exchange unchanged.*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 308)

*Table 8. Direct induced-metric verification of the conformal-axis second-time-jet equations of Theorem 4.1(1) at $`R = 3`$, $`A = 0.8 - 0.3i`$, $`q = 0.12 + 0.4i`$, $`m_{\mathrm{jet}} = A_{ss}/A = -0.25 + 0.17i`$ (`packet_308/raw/controls.json`, key `jets`, all `4` cases across $`B \in \{0, 0.3 + 0.11i\}`$ and $`p \in \{-0.12 - 0.4i, 0.45 - 0.08i\}`$, showing exact center acceleration $`u_{tt}(0) = A/R`$ within $`\le 2.383 \times 10^{-17}`$ and finite-difference residuals refining `4×` per halving from $`\le 2.024 \times 10^{-6}`$ (`h = 0.002`) to $`\le 5.059 \times 10^{-7}`$ (`h = 0.001`) to $`\le 1.265 \times 10^{-7}`$ (`h = 0.0005`), confirming complete cancellation of $`B`$ on the moving axis).*

| Case | $`\mathrm{Re}\,u_{tt}(0)`$ | $`\mathrm{Im}\,u_{tt}(0)`$ | Max Res. ($`0.002`$) | Max Res. ($`0.001`$) | $`L`$-Eq. Res. ($`0.0005`$) | Shear Res. ($`0.0005`$) |
|---|---|---|---|---|---|---|
| $`B=0, p=-0.12-0.4i`$ | `0.2666666667` | `-0.1` | `3.75947e-07` | `9.39869e-08` | `2.34966e-08` | `3.87468e-09` |
| $`B=0, p=0.45-0.08i`$ | `0.2666666667` | `-0.1` | `5.88208e-07` | `1.47052e-07` | `3.67631e-08` | `4.1915e-09` |
| $`B=0.3+0.11i, p=-0.12-0.4i`$ | `0.2666666667` | `-0.1` | `5.94199e-07` | `1.4855e-07` | `3.71374e-08` | `3.3583e-08` |
| $`B=0.3+0.11i, p=0.45-0.08i`$ | `0.2666666667` | `-0.1` | `2.02356e-06` | `5.05892e-07` | `7.16331e-08` | `1.26473e-07` |

*Table 9. Direct metric-inversion verification of determinant $`D = j^2\Delta`$, non-characteristic normal metric $`g^{-1}(\nu, \nu)`$, and leading axis vectors $`\mathbf{p}`$ and $`\mathbf{A}`$ of Theorems 4.1(2) and 4.2(1) at $`a = 4`$ (`packet_308/raw/controls.json`, key `axes`, all `4` regimes: static round, subluminal curved, superluminal flat, and luminal curved). All `8` components across all `4` regimes match analytical formulas within $`\le 3.553 \times 10^{-15}`$.*

| $`v`$ | $`d`$ | $`a'/a`$ | $`b'/a`$ | $`D`$ | $`g^{-1}(\nu, \nu)`$ | $`p_r`$ | $`p_\phi`$ | $`A_r`$ | $`A_\phi`$ |
|---|---|---|---|---|---|---|---|---|---|
| `0` | `1` | `0` | `0` | `4` | `0.5` | `0` | `0` | `0` | `-1` |
| `0.85` | `2` | `-0.3` | `0.65` | `9.8533125` | `0.3452322506` | `0.97483317` | `1.66534` | `0.07956359` | `-0.93357819` |
| `1.2` | `0.7` | `0.25` | `0` | `2.857275` | `0.5882352941` | `-1.2068524` | `0.30171309` | `0.11062813` | `-1.0138679` |
| `-1` | `4` | `0.5` | `0.4` | `25` | `0.2` | `2` | `-1.64` | `5.5511151e-17` | `-1` |

*Table 10. Colour-disc quadrature verification of the exact identity $`A_h^E = \Omega A_h^{J_z} + \omega A_h^{Q_3}`$ and $`O(h^4)`$ side-flux suppression vs. negative controls at $`R = 4`$ across `12` periodic angles $`\xi`$ and disc radii $`h \in \{0.04, 0.02, 0.01, 0.005\}`$ (`packet_308/raw/controls.json`, key `disks`, all `5` cases: Case 0 exact $`H_{\mathrm{Hopf}} = +1`$ suppressed core; Case 1 time-reversed core; Case 2 uniform-angle control breaking both $`Q_3`$ and $`J_z`$; Case 3 uniform-angle charge-suppressed control breaking $`J_z`$ alone; Case 4 free $`D_1`$ uniform-angle core suppressing all three fluxes). Exact flux identity holds within $`\le 6.939 \times 10^{-18}`$, `6×12`-vs-`10×24` fine-grid diff within $`\le 1.735 \times 10^{-9}`$, direct $`O(h^2)`$ errors refine `4×` per halving (`4.327e-2` to `6.773e-4`), and Richardson-extrapolated bias satisfies $`\le 1.037 \times 10^{-7}`$.*

| Case | $`\min D`$ | $`\min J`$ | Spread $`A_h^E`$ | Spread $`A_h^{Q_3}`$ | Spread $`A_h^{J_z}`$ | Extrap. Bias |
|---|---|---|---|---|---|---|
| `0 (exact H=1)` | `5.42401176` | `1` | `3.39715811e-10` | `1.098760194e-09` | `1.821447881e-09` | `3.383006648e-09` |
| `1 (time-rev.)` | `5.42401176` | `1` | `3.39715811e-10` | `1.098760194e-09` | `1.821447881e-09` | `3.383006648e-09` |
| `2 (unif. angle)` | `5.424184938` | `1` | `0.2622055967` | `0.7416294208` | `0.7416294233` | `3.983123367e-09` |
| `3 (Q3 quiet)` | `5.42480997` | `1` | `0.2371671903` | `5.602095916e-10` | `1.085393564` | `3.513769153e-09` |
| `4 (free D1)` | `4.90474421` | `0.8532005422` | `6.230548485e-09` | `8.632742141e-09` | `2.683038976e-08` | `1.036208156e-07` |

---

<a id="p309"></a>
## 5. Moving Colour-Surface Traction, Finite Isolation Time, Self-Closed Hopf Transfer, and Global Virial Colour-Speed Floor (Package 309)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Moving Colour-Surface Relative Traction Rigidity, Second-Jet Null-Curvature Identity, and Finite Isolation-Time Ceiling):**
*Work in quiet open $`\mathbb{R}^3`$ ($`a = \alpha = 0`$). At any point of spatial rank `2`, let $`\tau`$ be a unit tangent to the colour fibre, $`B : \tau^\perp \to T_N S^2`$ the invertible restricted spatial differential, $`U = -B^{-1} N_t \in \tau^\perp`$ the normal colour velocity, $`M = I + B(I - U U^{\mathsf{T}})B^{\mathsf{T}}`$, $`D = \det M > 0`$, $`\Lambda = \sqrt{D}\,M^{-1}`$ ($`\det\Lambda = 1`$), and $`R_{\mathrm{st}} = B^{\mathsf{T}}\Lambda B`$ (extended by zero along $`\tau`$, so $`e = \sqrt{D} - 1 + U^{\mathsf{T}} R_{\mathrm{st}} U`$, $`S = R_{\mathrm{st}} U`$, $`T = (1 - \sqrt{D})I + R_{\mathrm{st}}`$). Across any co-moving boundary defined by a fixed curve on $`S^2`$ with unit spatial normal $`n \perp \tau`$ and normal speed $`U \cdot n`$, define the relative momentum-traction operator $`\mathcal{A} n = T n - S(U \cdot n)`$.*

1. *(Exact traction operator and all-or-nothing autonomy rigidity.) On $`\tau^\perp`$,*

```math
\mathcal{A} = (1 - \sqrt{D})I + R_{\mathrm{st}}(I - U U^{\mathsf{T}}) = I - B^{\mathsf{T}}\Lambda B^{-\mathsf{T}}, \qquad (S - e U) \cdot n = U \cdot \mathcal{A} n, \qquad \mathrm{tr}\,\mathcal{A} = \det\mathcal{A} = 2 - \mathrm{tr}\,\Lambda \le 0,
```

   *and $`\mathcal{A}`$ is completely unaffected by arbitrary sliding speed along $`\tau`$. For any closed bundle $`\mathcal{O}(t)`$ of complete closed colour preimages without end caps, $`\dot{\mathbf{P}}_{\mathcal{O}} = -\int_{\partial\mathcal{O}} \mathcal{A} n\,dA`$ and $`\dot{E}_{\mathcal{O}} = -\int_{\partial\mathcal{O}} U \cdot \mathcal{A} n\,dA`$. Consequently:*
   - *Whenever $`\Lambda \neq I`$, $`\mathcal{A}`$ has two real eigenvalues of opposite signs and transfers a non-zero momentum vector across **every** normal $`n \perp \tau`$ (even if a normal projection or closed-boundary integral cancels).*
   - *If the traction **vector** $`\mathcal{A} n`$ vanishes for even **one** normal $`n \perp \tau`$, then $`\Lambda = I`$ and $`\mathcal{A} \equiv 0`$ for all normals, equivalently*

```math
B(I - U U^{\mathsf{T}}) B^{\mathsf{T}} = d I, \qquad d > 0 \quad (\text{forcing } \lvert U\rvert < 1),
```

*in which case $`e = J/b`$, $`S = e U`$, and $`T = e[U U^{\mathsf{T}} - b^2\tau\tau^{\mathsf{T}}]`$ ($`J = \lvert\det B\rvert`$, $`b^2 = 1 - \lvert U\rvert^2`$), whereas the relative internal-rotation current $`-N \times \Lambda B(I - U U^{\mathsf{T}})n`$ remains non-zero. Without $`\mathcal{A} = 0`$, luminal or superluminal colour velocities $`\lvert U\rvert \ge 1`$ remain admissible with $`D > 0`$ as moving-window geometries without implying superluminal signal propagation.*
2. *(Second-jet null-curvature identity and rest-start traction onset.) In a local stereographic coordinate $`w`$ centred at $`w = 0`$ ($`f = (1 + \lvert w\rvert^2/4)^{-1}`$), $`Z = \partial_\mu w\,\partial^\mu w = 0`$ is equivalent to $`\mathcal{A} = 0`$. On any open spatial domain at $`t = 0`$ with $`Z = Z_t = 0`$, let $`e_0 = (1, U)/\sqrt{1 - \lvert U\rvert^2}`$, $`e_1 = (0, \tau)`$, $`l_\pm = e_0 \pm e_1`$, and $`H_{\mu\nu} = \partial_\mu\partial_\nu w`$. Then smooth $`\mathcal{L}_0`$ solutions obey the exact identity*

```math
g^{tt} Z_{tt} = H(l_+, l_+)\,H(l_-, l_-),
```

   *where $`H(l_\pm, l_\pm) = -dw(\mathrm{II}_{\mathrm{sheet}}(l_\pm, l_\pm))`$ captures the normal accelerations along both null directions of the spacetime colour sheet. For a stationary conformal preparation ($`N_t = 0`$, conformal $`B`$ with stretch $`d`$, fibre curvature $`\kappa = \nabla_\tau\tau`$), $`U_t = \kappa`$, $`Z_{tt} = -4 d(\kappa_1 + i\kappa_2)^2`$, and*

```math
U = t\kappa + O(t^3), \qquad \mathcal{A} = t^2\frac{d}{1 + d}\bigl(\lvert\kappa\rvert^2 P_\perp - 2\kappa\kappa^{\mathsf{T}}\bigr) + O(t^4), \qquad P_\perp = I - \tau\tau^{\mathsf{T}},
```

   *forcing anisotropic traction to switch on at $`O(t^2)`$ on every curved closed loop (negative along $`\kappa`$, positive orthogonal to $`\kappa`$) even from an initially traction-free conformal rest state.*
3. *(Finite isolation-time ceiling for closed smooth colour loops.) Suppose an open spacetime tube of smooth closed colour preimages without end caps in flat open $`\mathbb{R}^3`$ maintains rank `2` and pointwise vanishing relative momentum traction ($`\mathcal{A} \equiv 0`$) throughout $`[0, T]`$. Then each individual loop carries conserved energy and momentum per unit colour area,*

```math
L = \oint \frac{ds}{\sqrt{1 - \lvert U\rvert^2}}, \qquad p_{\mathrm{loop}} = \frac{1}{L}\oint \frac{U\,ds}{\sqrt{1 - \lvert U\rvert^2}} \quad (\lvert p_{\mathrm{loop}}\rvert < 1),
```

   *and in the $`X_t = U`$ proper-length parametrization $`d\sigma = ds/\sqrt{1 - \lvert U\rvert^2}`$ obeys both the free string wave equation $`X_{tt} = X_{\sigma\sigma}`$ ($`X = \frac{1}{2}[A(\sigma + t) + C(\sigma - t)]`$, $`\lvert A'\rvert = \lvert C'\rvert = 1`$) and, from $`Z_{tt} \equiv 0`$ in (2), the single-map constraint $`A''(\sigma + t) = 0`$ or $`C''(\sigma - t) = 0`$ at every point. Because $`\lvert p_{\mathrm{loop}}\rvert < 1`$ forces $`A'`$ non-constant and $`C'`$ to have mean $`-p_{\mathrm{loop}}`$, the triangle inequality on any interval of length $`2 T`$ where $`C'`$ stays constant yields*

```math
T \le \frac{(1 + \lvert p_{\mathrm{loop}}\rvert) L}{4}
```

   *(in particular $`T \le L/4`$ in the loop rest frame $`p_{\mathrm{loop}} = 0`$; on a periodically identified cylinder where lifted curves have non-zero period shift, exact null shifts $`N_0(x_\perp - Y(z - t))`$ evade the closed-loop zero-mean step).*

**Theorem 5.2 (Self-Closed $`H_{\mathrm{Hopf}} = +1`$ Bundle Transfer Without End Caps and Global Virial Colour-Speed Floor):**

1. *(Exact closed-bundle energy and net momentum transfer from rest.) On $`\mathbb{R}^3`$ ($`r^2 = X^2 + Y^2`$), launch from rest ($`N_t = 0`$) the exact conformal $`H_{\mathrm{Hopf}} = +1`$ Hopf map*

```math
u = \frac{r^2 + Z^2 - 1 + 2i Z}{2(X - i Y)}, \qquad d = e = \frac{16}{(1 + r^2 + Z^2)^2}, \qquad D = (1 + d)^2,
```

   *(full energy $`16\pi^2`$ at exact $`\mathbf{P} = \mathbf{J} = \mathbf{Q} = 0`$; for any fixed bounded colour domain and closure neighbourhood, smoothly cutting off $`W_{\mathrm{st}} = 1/u`$ radially outside a large ball with $`N_t = 0`$ produces compactly supported $`H_{\mathrm{Hopf}} = +1`$ Cauchy data whose unmodified free $`\mathcal{L}_0`$ evolution agrees identically on the chosen regular torus over a positive local time interval). Every colour $`u = a + i b`$ is a circle of radius $`L_{\mathrm{circ}} = \sqrt{1 + a^2 + b^2}`$ centred at $`(a, b, 0)`$ in the plane $`Z = b X - a Y`$. With $`W_c(\gamma) = 4/[L_{\mathrm{circ}}(4 + L_{\mathrm{circ}}^2(L_{\mathrm{circ}} + c\cos\gamma)^2)]`$ and $`I_c = \int_0^{2\pi} W_c\cos\gamma(\cos\gamma + c/L_{\mathrm{circ}})\,d\gamma`$, $`J_c = \int_0^{2\pi} W_c(\cos\gamma + c/L_{\mathrm{circ}})\,d\gamma`$, $`K_c = \int_0^{2\pi} W_c\sin^2\gamma/L_{\mathrm{circ}}\,d\gamma`$, any closed colour bundle $`u \in \mathcal{D}`$ with outward unit normal $`m = (m_1, m_2)`$ (in radial/angular colour basis) satisfies*

```math
\mathbf{P}_{\mathcal{D}}(t) = -\frac{t^3}{3}\oint_{\partial\mathcal{D}} \mathcal{P} m\,d\sigma + O(t^5), \qquad E_{\mathcal{D}}(t) - E_{\mathcal{D}}(0) = -\frac{t^4}{4}\oint_{\partial\mathcal{D}} \mathcal{E} m\,d\sigma + O(t^6),
```

   *where in the orthonormal frame $`a_0 = (1, 0, 0)`$, $`f_0 = (0, 1, -c)/L_{\mathrm{circ}}`$, $`n_0 = (0, c, 1)/L_{\mathrm{circ}}`$ we have $`\mathcal{P}(c) m = -I_c m_1 a_0 + m_2(J_c n_0 - K_c f_0)`$ and $`\mathcal{E}(c) m = (J_c/L_{\mathrm{circ}}) m_1`$ (rotated around $`Z`$ by $`\arg u`$). Consequently:*
   - *Across **every** centred torus $`\lvert u\rvert < c`$ ($`c > 0`$), net momentum cancels by azimuthal symmetry while $`J_c > 0`$ strictly for all finite $`c > 0`$ (since $`\int (\cos\gamma + c/L_{\mathrm{circ}})/(L_{\mathrm{circ}} + c\cos\gamma)^2 = 0`$ and $`W_c(L_{\mathrm{circ}} + c\cos\gamma)^2`$ increases strictly with $`\cos\gamma`$), so leading outward energy transfer $`2\pi c J_c/L_{\mathrm{circ}} > 0`$ is strictly positive.*
   - *Near $`u = 0`$, the exact colour-plane divergences are*

```math
\mathrm{div}_u\mathcal{P} = \frac{48\pi}{125}(a, b, 0) + O(\lvert u\rvert^3), \qquad \mathrm{div}_u\mathcal{E} = \frac{64\pi}{25} + O(\lvert u\rvert^2),
```

*so an off-centre disc centred at $`u = c > 0`$ of radius $`c/2`$ acquires strictly negative net $`X`$-momentum $`\mathbf{P}_X(t) = -(4\pi^2 c^3/125) t^3 + O(c^5 t^3) + O(t^5)`$ (opposite sign at $`u = -c`$, and exact opposite energy/momentum change on the complement of the compactly cut-off bundle without end caps).*
2. *(Global virial trace identity and mandatory weighted colour-speed floor for long-time retention.) Setting $`s = \sqrt{D}`$, $`\delta = \mathrm{tr}\,\Lambda - 2 \ge 0`$, $`K_{\mathrm{kin}} = \Pi \cdot N_t`$, and $`R_{\mathrm{st}} = d_x N^{\mathsf{T}}\Lambda d_x N`$, the exact pointwise identities*

```math
e = s - 1 + K_{\mathrm{kin}}, \qquad \mathrm{tr}\,R_{\mathrm{st}} = 2(s - 1) + K_{\mathrm{kin}} - \delta, \qquad \mathrm{tr}\,T = -e + 2 K_{\mathrm{kin}} - \delta
```

   *hold everywhere (including rank $`< 2`$), showing that anisotropy $`\delta > 0`$ strictly lowers $`\mathrm{tr}\,T`$ at fixed $`(e, K_{\mathrm{kin}})`$. For any finite-energy ($`\mathcal{E} > 0`$) zero-boundary-flux history, $`V(t) = \int \mathbf{x} \cdot S`$ satisfies $`V'(t) = -\mathcal{E} + \int(2 K_{\mathrm{kin}} - \delta)`$. Whenever a normal colour speed $`U`$ exists almost everywhere on the energy support ($`N_t = -d_x N(U)`$, minimal-norm choice at rank `1`, excluding spatially uniform temporal rotation), $`B_{\mathrm{aniso}} = \lvert U\rvert^2\mathrm{tr}\,R_{\mathrm{st}} - K_{\mathrm{kin}} \ge 0`$ yields the exact time-averaged identity ($`v_T = (V(T) - V(0))/T`$):*

```math
\frac{\langle \lvert U\rvert^2 \mathrm{tr}\,R_{\mathrm{st}}\rangle}{\langle \mathrm{tr}\,R_{\mathrm{st}}\rangle} = \frac{\mathcal{E} + \langle\delta\rangle + v_T + 2\langle B_{\mathrm{aniso}}\rangle}{3(\mathcal{E} - \langle\delta\rangle) - v_T}.
```

   *Thus any long-time localized history with $`v_T \to 0`$ (e.g. uniformly bounded $`\int \lvert\mathbf{x}\rvert e \le M_1`$) must sustain weighted mean-square colour speed at least $`1/3`$ (strictly higher if $`\liminf\langle\delta\rangle > 0`$, and exactly $`1/2`$ energy-weighted if $`\delta \equiv 0`$ everywhere). If $`\lvert U\rvert \le u_0 < 1/\sqrt{3}`$ everywhere on the energy support while $`\int\lvert\mathbf{x}\rvert e \le M_1`$, then $`V' \le -\frac{1 - 3 u_0^2}{1 + u_0^2}\mathcal{E} - \frac{1 + 3 u_0^2}{1 + u_0^2}\int\delta`$ and the holding duration cannot exceed $`2 M_1(1 + u_0^2)/[(1 - 3 u_0^2)\mathcal{E}]`$. In particular, on the compactly cut-off Hopf rest start of (1), $`K_{\mathrm{kin}} = 0`$ gives $`V'(0) \le -\mathcal{E} < 0`$: the global second moment of energy initially contracts even while every pre-selected regular nested colour torus shielded from the spatial cutoff transfers energy outward.*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 309)

*Table 11. Pointwise verification of the relative-traction operator $`\mathcal{A}`$, energy work vector $`\mathcal{A}^{\mathsf{T}} U`$, trace/determinant identity $`\mathrm{tr}\,\mathcal{A} = \det\mathcal{A}`$, and virial identity $`\mathrm{tr}\,T = -e + 2 K_{\mathrm{kin}} - \delta`$ of Theorems 5.1(1) and 5.2(2) (`packet_309/raw/controls.json`, key `points`, all `6` regimes: conformal moving $`\Lambda = I`$, general non-conformal, added longitudinal slide $`U_\tau = 1.7`$, time-reversed $`-U`$, luminal $`\lvert U\rvert = 1`$, and superluminal $`\lvert U\rvert = 1.2`$ with $`D > 0`$). Every component across all `6` points matches pure-stdlib matrix inversion within $`\le 9.993 \times 10^{-16}`$, confirming exact sliding invariance, exact reversal of $`\mathcal{A}^{\mathsf{T}} U`$ at fixed $`\mathcal{A}`$, and zero traction exclusively in row 0.*

| Regime | $`\lvert U\rvert`$ | $`D`$ | $`e`$ | $`\mathrm{tr}\,\mathcal{A}`$ | $`\lVert\mathcal{A}\rVert_\infty`$ | $`(\mathcal{A}^{\mathsf{T}} U)_1`$ | $`(\mathcal{A}^{\mathsf{T}} U)_2`$ |
|---|---|---|---|---|---|---|---|
| conformal ($`\Lambda=I`$) | `0.6` | `4` | `1.5625` | `0` | `0` | `0` | `0` |
| general $`U`$ | `0.5` | `3.142475` | `0.9850479852` | `-0.04535138392` | `0.2307760079` | `0.043329781` | `-0.11728921` |
| with $`\tau`$-slide | `0.5` | `3.142475` | `0.9850479852` | `-0.04535138392` | `0.2307760079` | `0.043329781` | `-0.11728921` |
| reversed $`-U`$ | `0.5` | `3.142475` | `0.9850479852` | `-0.04535138392` | `0.2307760079` | `-0.043329781` | `0.11728921` |
| luminal | `1` | `2.3` | `1.320293948` | `-0.1759555622` | `0.5165750888` | `0.0065938047` | `-0.51657509` |
| superluminal | `1.2` | `1.763684` | `1.649698975` | `-0.3092718793` | `0.7318786104` | `0.0090358884` | `-0.87825433` |

*Table 12. Direct moving-sheet verification of the second-jet null-curvature identity $`g^{tt} Z_{tt} = H(l_+, l_+)\,H(l_-, l_-) = 4(h + k)(h - k)`$ of Theorem 5.1(2) at $`d = 1.7`$ (`packet_309/raw/controls.json`, key `jets`, all `6` rows across boost rapidities $`\beta \in \{0, 0.6, -0.7\}`$ for equal $`h = k = 0.5 - 0.25i`$ and unequal $`h = 0.5 - 0.25i, k = 0.3 + 0.1i`$). Notice the essential $`g^{tt} = -1 - d\sinh^2\beta/(1 + d)`$ dependence of $`Z_{tt}`$ at non-zero boost; all identity, null, first-derivative, and trace residuals satisfy $`\le 8.951 \times 10^{-16}`$.*

| Case | $`\beta`$ | $`g^{tt}`$ | $`\mathrm{Re}\,\mathrm{RHS}`$ | $`\mathrm{Im}\,\mathrm{RHS}`$ | $`\mathrm{Re}\,Z_{tt}`$ | $`\mathrm{Im}\,Z_{tt}`$ | JSON Res. |
|---|---|---|---|---|---|---|---|
| $`h = k`$ | `0` | `-1` | `0` | `0` | `0` | `0` | `0` |
| $`h = k`$ | `0.6` | `-1.255206382` | `0` | `-3.3306691e-16` | `0` | `2.6534832e-16` | `4.44089e-16` |
| $`h = k`$ | `-0.7` | `-1.362319887` | `0` | `-2.220446e-16` | `0` | `1.6299006e-16` | `2.22045e-16` |
| $`h \neq k`$ | `0` | `-1` | `0.43` | `-1.24` | `-0.43` | `1.24` | `0` |
| $`h \neq k`$ | `0.6` | `-1.255206382` | `0.43` | `-1.24` | `-0.34257315` | `0.98788535` | `4.44089e-16` |
| $`h \neq k`$ | `-0.7` | `-1.362319887` | `0.43` | `-1.24` | `-0.31563806` | `0.91021207` | `2.22045e-16` |

*Table 13. Outward energy ($`O(t^3)`$ flux coefficient) and $`X`$-momentum ($`O(t^2)`$ traction coefficient) transfer across closed $`H_{\mathrm{Hopf}} = +1`$ Hopf bundles without end caps, comparing independent `80`-node Gauss–Legendre colour coarea integration of Theorem 5.2(1) against Richardson-extrapolated (`t = 0.02, 0.01`, `64×64` grid) direct moving-surface tensor integration (`packet_309/raw/controls.json`, key `disks`, all `5` bundles covering all `30` raw rows). Initial defects and relative-vs-lab splits hold within $`\le 1.005 \times 10^{-13}`$, `32×32`-vs-`64×64` grid diff within $`\le 3.024 \times 10^{-10}`$, direct $`O(t^2)`$ errors refine `4×` per halving (`3.224e-4` to `2.015e-5`), and extrapolated relative bias satisfies $`\le 1.320 \times 10^{-9}`$. On centred tori ($`c = 0`$), $`P_x`$ cancels symmetrically while both outward energy $`E`$ and traction-norm integral $`\int\lvert\mathcal{A} n\rvert`$ remain strictly positive; on off-centre discs ($`c = \pm 0.4`$), opposite-sign net momentum transfer is cleanly resolved.*

| Center $`c`$ | Radius $`r`$ | $`\min D`$ | $`\min J`$ | $`E`$ (coarea) | $`E`$ (extrap. $`T`$) | $`P_x`$ (coarea) | $`P_x`$ (extrap. $`T`$) | Norm Int. $`T`$ | Extrap. Err. |
|---|---|---|---|---|---|---|---|---|---|
| `0` | `0.25` | `10.85385922` | `0.5903134132` | `1.373042991` | `1.373042992` | `0` | `-5.638363046e-13` | `7.365601685` | `9.72777e-10` |
| `0` | `1` | `1.803892851` | `0.1211103023` | `4.30276418` | `4.302764177` | `0` | `-3.148861746e-12` | `11.96502511` | `6.3459e-10` |
| `0` | `2` | `1.091156632` | `0.02493425907` | `1.19918912` | `1.19918912` | `0` | `-3.917337681e-13` | `4.573781085` | `5.85929e-10` |
| `0.4` | `0.2` | `3.773823588` | `0.2743474017` | `0.4605036831` | `0.4605036833` | `0.07705541315` | `0.07705541183` | `5.122857389` | `1.319e-09` |
| `-0.4` | `0.2` | `3.773823588` | `0.2743474017` | `0.4605036831` | `0.4605036833` | `-0.07705541315` | `-0.07705541183` | `5.122857389` | `1.31936e-09` |

*Table 14. Convergence of the off-centre disc (center $`u = c`$, radius $`c/2`$) outward momentum and energy flux coefficients to the analytical small-radius divergence limits $`12\pi^2 c^3/125`$ and $`16\pi^2 c^2/25`$ of Theorem 5.2(1) (`80`-node Gauss–Legendre coarea integration across $`c \in \{0.2, 0.1, 0.05, 0.025\}`$). Both ratios converge quadratically in $`c`$ to `1`, reaching within `0.33%` at $`c = 0.025`$ (well inside the preregistered `2%` threshold).*

| $`c`$ | Momentum Ratio | Energy Ratio |
|---|---|---|
| `0.2` | `1.134765817` | `0.8167519964` |
| `0.1` | `1.039729964` | `0.9501687276` |
| `0.05` | `1.01034761` | `0.9872684305` |
| `0.025` | `1.00261348` | `0.9967996155` |

---

## 6. Tier III — Exclusions, Negative Controls, Curated Provenance, and `OPEN` Ledger

### 6.1 Explicit Exclusions and Preserved Negative Controls

1. **Package 306 (`packet_306/REJECTED.md`):**
   - Absence of distant motion does **not** force a constant exterior: Theorem 2.2(3) constructs an exact decaying static exterior dipole family passing $`\lambda_{\min}(\mathcal{B}) \le 0`$ on a flat touching ellipsoid while failing it on the tangent unit sphere (no explicit existence interval in $`\varepsilon`$ is inferred from the leading-term pole probes of Table 3).
   - On the original `g = 0` weighted-identity test, the $`V`$-derivative and tangential $`w`$-derivative integrals cancelled to roundoff (`<= 3.643e-17`) and could not distinguish erroneous omission of either term; adding the phase-matched harmonic `g = 0.5` was separately preregistered (`ADDITIONAL.md`) and resolves both terms cleanly (Table 1).
   - An initial independent check of the surface shape-form formula erroneously substituted the Euclidean Hessian instead of the intrinsic surface Hessian $`H_\Sigma = \nabla^2 n - b\,\mathrm{II}`$, failing at non-zero curvature; the audit recomputation was corrected via the Gauss formula without altering the theorem, raw data, or tolerances.
   - Arbitrarily high RMS frequency on an almost motionless surface is not an energy concentration: the smooth separated-layer history of Table 5 passes Theorem 2.1(2)'s spectral criteria yet violates Theorem 2.2(1) on the constant-exterior sphere and is not a PDE solution.
   - Rank-one static closure is ruled out for strictly convex closed outer boundaries; non-convex boundaries or collars containing rank-two regions remain open, and numerical substitutions verify algebraic/derivative identities rather than finite-time PDE stability or radiation asymptotics.
2. **Package 307 (`packet_307/REJECTED.md`):**
   - Local conservation of slice charge without end-cap conditions is ruled out explicitly by Theorem 3.1(1) and broken at $`O(\varepsilon)`$ on the charge-equalized preparation by Theorem 3.2(2).
   - Total $`J_z`$ and $`Q_3`$ cannot be treated as interchangeable after non-uniform deformation (the three-constraint Gram matrix on the uniform ring is singular, and exact splicing requires the total-differential cancellation of Theorem 3.1(3)).
   - Positive compression stiffness under artificial per-slice charge locking does **not** imply a local energy minimum under free exchange ($`D_{\mathrm{free}} < 0 < D_{\mathrm{fixed}}`$ on the same map in Theorem 3.2(1)); at $`\omega = 0`$, all four test cases have $`f_y > 0`$ (not yet at area equilibrium).
   - A negative second energy differential is not automatically a dynamical decay signature: Theorem 3.2(2) equalizes the exact energies of two slices with opposite free initial dilation-momentum rates $`\partial_\varepsilon\dot{G}_F\rvert_0`$, and $`\dot{G}_F`$ is not the second derivative of geometric radius without accounting for longitudinal flux and weight $`F`$.
   - The strict negative sign $`f''(1) < 0`$ of Theorem 3.1(2) relies on compact transverse support (exact conformal null waves on the open cylinder allow zero gap), and positive short-wavelength stiffness in $`E''(0)`$ does not exclude cheaper deformations.
3. **Package 308 (`packet_308/REJECTED.md`):**
   - Initial transverse conformality and matched first velocities do **not** preserve conformality: changing the holomorphic second coefficient $`B`$ alters the fixed-point acceleration yet cancels identically on the moving preimage axis (Theorem 4.1(1), Table 8).
   - Uniform winding with varying travelling width fails the round conformal-axis equation of Theorem 4.1(1) yet succeeds inside the non-conformal Cauchy–Kowalevski continuation of Theorem 4.1(2) (two distinct hypotheses).
   - Time reversal flips the signs of $`P_h^{Q_3}, P_h^{J_z}`$ and $`A_h^E`$ while keeping $`A_h^{Q_3}, A_h^{J_z}`$ unchanged (Case 1 of Table 10), distinct from reversing observation angle.
   - Replacing the modulated winding of the exact $`H_{\mathrm{Hopf}} = +1`$ core (Case 0) by uniform winding breaks $`O(h^4)`$ suppression of both $`Q_3`$ and $`J_z`$ (Case 2); suppressing $`Q_3`$ alone still leaves $`O(h^4)`$ $`J_z`$ exchange (Case 3); freeing the second transverse jet $`D_1`$ suppresses all three fluxes without discrete speed selection (Case 4).
   - Suppressing $`(B_h^E, B_h^{J_z}, B_h^{Q_3})`$ does not suppress all components of $`(\mathbf{P}, \mathbf{J}, \mathbf{Q})`$, does not make laboratory currents vanish, does not cancel the mandatory $`O(h^2)`$ radial momentum exchange, and does not prove radiation to spatial infinity; polynomial quadrature representatives test exact second-jet coefficients rather than late-time PDE evolution.
4. **Package 309 (`packet_309/REJECTED.md`):**
   - Arbitrary sliding speed along the fibre tangent $`\tau`$ leaves the relative traction operator $`\mathcal{A}`$ and work vector $`\mathcal{A}^{\mathsf{T}} U`$ identically unchanged; reversing $`U \mapsto -U`$ preserves $`\mathcal{A}`$ while flipping $`\mathcal{A}^{\mathsf{T}} U`$ (Table 11).
   - On a periodically identified cylinder, exact null shifts $`N_0(x_\perp - Y(z - t))`$ achieve $`\mathcal{A} = 0`$ globally because their lifted curves are open with non-zero period shift, bypassing the closed-loop zero-mean step of Theorem 5.1(3).
   - Positivity $`D > 0`$ does **not** enforce $`\lvert U\rvert < 1`$: luminal and superluminal colour velocities (Table 11, rows 4–5) remain valid moving-window geometries whenever $`\mathcal{A} \neq 0`$, without implying superluminal signalling.
   - Cancellation of the closed-boundary momentum vector integral does **not** eliminate work or local traction: every centred Hopf torus in Table 13 has zero net $`P_x`$ alongside strictly positive outward energy flux and strictly positive traction-norm integral.
   - Outward energy transfer across pre-selected regular co-moving nested colour tori shielded from the spatial cutoff is fully compatible with initial contraction of the global second moment of energy ($`V'(0) \le -\mathcal{E} < 0`$, Theorem 5.2(2)); internal exchange and autonomous global retention obey distinct criteria, and the $`O(t^2)`$ displaced-surface checks in Table 13 verify exact leading time derivatives rather than late-time PDE trajectories.
5. **Curated Primary-Archive Provenance (`PAPER_LXXXII_PRIMARY_INPUTS.zip`):**
   - All `39` omitted source `SHA256SUMS` entries across Packages 306–309 (`README.md`, `FREEZE.md`, and `REPRO.md` across Packages 306–309, `COMPARISON.md` across Packages 307–309, `INPUTS.sha256`, `science/*`, and `source table`) are itemized by exact SHA-256 digest in `manifest.json`; all `38` clean verbatim top-level `.md` records and all `4` verbatim primary `raw/controls.json` certificates (`47` ZIP members total with `4` package `SHA256SUMS` and `manifest.json`) are bundled verbatim and verified byte-for-byte against the four sealed commits.

### 6.2 `OPEN` Ledger (Table 15)

*Table 15. Consolidated `OPEN` ledger across Packages 306–309 (`15` open problems; every primary archive path is verified present inside `PAPER_LXXXII_PRIMARY_INPUTS.zip` with strict `open` polarity).*

| ID | Pkg | Status | Primary Archive Path | Open Problem Statement |
|---|---|---|---|---|
| `O306-1` | `306` | `open` | `packet_306/OPEN.md` | Strengthen the pointwise joint measurement balance $`D_0 \ge 0, \mathrm{tr}\,D_0 = 1, \mathrm{II}_G : D_0 \le 0`$ of Theorem 2.2(3) into a propagation law along the boundary (determining whether non-positive curvature directions must connect along full boundary curves; $`2\theta L v`$ cannot be dropped from the first-order transport balance solely from $`\lVert L v\rVert^2 = o(A_*)`$). |
| `O306-2` | `306` | `open` | `packet_306/OPEN.md` | Determine whether a single static exterior map possessing spatial rank-two patches can satisfy $`\lambda_{\min}(\mathcal{B}) \le 0`$ at every external contact point while simultaneously maintaining zero total work, force, torque, and internal-current fluxes; separately analyze toroidal boundaries ($`\chi = 0`$) with sign-changing curvature where the Euler-characteristic step of Theorem 2.2(2) does not apply. |
| `O306-3` | `306` | `open` | `packet_306/OPEN.md` | Determine whether any smooth free $`\mathcal{L}_0`$ periodic solution exists with temporal spectrum wide enough to pass Theorem 2.1(2) (e.g. Gevrey-like decay $`\exp(-c\omega^\gamma)`$ with $`0 < \gamma < 1`$ is not yet excluded, and optimality of the iterated-logarithm exponent $`3/2`$ remains open). |
| `O306-4` | `306` | `open` | `packet_306/OPEN.md` | Relax the global decay hypothesis of Theorem 2.1 to finite energy alone, analyze growing-period limits, return up to global target/spatial isometries, and bounded-in-time or almost-periodic histories (actual radiation leakage, decay rates, and finite-body stability do not follow from exact-cycle obstructions). |
| `O307-1` | `307` | `open` | `packet_307/OPEN.md` | Evolve the equal-energy opposite-response twin pair of Theorem 3.2(2) freely without intervention to determine how quickly the sign of $`\dot{G}_F`$ changes once charge crosses section boundaries, tracking regular colour positions, level areas, centers, and uniform-profile controls to separate momentum-moment sign flips from actual geometric width evolution. |
| `O307-2` | `307` | `open` | `packet_307/OPEN.md` | Analyze the joint limit where the transverse cutoff $`L_{\mathrm{cut}}`$ is removed simultaneously with $`R \to \infty`$ (especially at fixed $`m`$ with growing disc in Theorem 3.2(1)), determining where the strict area-concavity gap competes with longitudinal transition stiffness and axis curvature on physical non-compact tails. |
| `O307-3` | `307` | `open` | `packet_307/OPEN.md` | Generalize Theorem 3.1's splicing and area-concavity analysis to multi-branch or general closed threads whose longitudinal derivative is not given by a single target rotation $`\mathcal{R}_3(m\phi)`$, so that $`J_z`$ is already independent of $`Q_3`$ on the unperturbed map and an additional independent momentum channel can be exchanged. |
| `O307-4` | `307` | `open` | `packet_307/OPEN.md` | Determine dynamical stability of time-varying linked patterns and existence of autonomous localized threads (an energy saddle and initial $`\dot{G}_F`$ response do not yield a linear spectrum on non-stationary backgrounds). |
| `O308-1` | `308` | `open` | `packet_308/OPEN.md` | Determine whether the side exchanges of $`Q_3`$ and $`J_z`$ can be suppressed simultaneously for **all** sufficiently small $`h`$ at non-constant travelling width by checking formal recursion compatibility and convergence at $`O(h^6)`$ and beyond, as well as longitudinal momentum and the remaining two internal-charge components. |
| `O308-2` | `308` | `open` | `packet_308/OPEN.md` | Extend the mandatory $`O(h^2)`$ side-momentum exchange theorem (Theorem 4.2(1)) to essentially non-conformal first differentials on the axis, closed preimage loops with vertical tangents (not azimuthal graphs), and independent axis-bending time evolution (noting that vanishing transverse degree on a large meridian decouples the small tube from the global pattern). |
| `O308-3` | `308` | `open` | `packet_308/OPEN.md` | Test the dynamical fate of the exact finite-energy $`H_{\mathrm{Hopf}} = +1`$ travelling core of Theorem 4.1(2) once waves from different smooth exterior continuations return to the core axis, separately measuring colour speed, co-moving flux $`B_h`$, and fixed-frame Cartesian momentum transfer (without pre-imposing static exterior boundaries, and establishing whether coincidence duration can reach a full revolution or whether any prepared speed is dynamically selected). |
| `O309-1` | `309` | `open` | `packet_309/OPEN.md` | Evolve the compactly cut-off $`H_{\mathrm{Hopf}} = +1`$ Hopf start of Theorem 5.2(1) beyond the leading $`O(t^3)/O(t^4)`$ terms (and derive the next analytical orders) to determine when the transfer sign reverses, whether energy returns into the initial colour bundle while preserving regularity, and how critical-value exits affect closed-bundle tracking. |
| `O309-2` | `309` | `open` | `packet_309/OPEN.md` | Construct or rule out a long-time localized 3D pattern with non-zero internal transfer that satisfies the global virial colour-speed floor $`\langle\lvert U\rvert^2\mathrm{tr}\,R_{\mathrm{st}}\rangle/\langle\mathrm{tr}\,R_{\mathrm{st}}\rangle \ge 1/3`$ of Theorem 5.2(2) together with full tensor balance, including regions of spatial rank drop where $`N_t`$ leaves the image of $`d_x N`$. |
| `O309-3` | `309` | `open` | `packet_309/OPEN.md` | Determine the sharpness of the closed-loop isolation-time ceiling $`T \le (1 + \lvert p_{\mathrm{loop}}\rvert)L/4`$ in Theorem 5.1(3): either construct a single regular $`S^2`$ map realizing pointwise $`\mathcal{A} \equiv 0`$ over a finite fraction of $`L`$ or strengthen the obstruction beyond kinematic support separation of $`A''`$ and $`C''`$. |
| `O309-4` | `309` | `open` | `packet_309/OPEN.md` | Trace how momentum passes between the antipodal off-centre Hopf bundles and their surrounding layer in Theorem 5.2(1) across finer neighbouring bundle partitions, testing whether sustained separation occurs and whether mechanical momentum exchange induces any non-zero internal charge in those regions. |

---
