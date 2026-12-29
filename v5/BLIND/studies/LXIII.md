# Study LXIII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, and Verification Architecture

All dynamical, variational, spectral, and topological results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$) with parameter $`\alpha \ge 0`$ and $`\gamma = (1 + 2\alpha)^{-1} \in (0, 1]`$, $`b_0 = \alpha\gamma = \alpha/(1 + 2\alpha) \in [0, 1/2)`$:

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(1)\bigr], \qquad F_\alpha(D) = \gamma\sqrt{D} + b_0 D = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad N(t, x, y, z) \in S^2 \subset \mathbb{R}^3,
```

where the spacetime determinant on the unit-sphere tangent bundle is $`D = \det_{TS^2}(I + \sum_{i=1}^3 N_i N_i^{\mathsf{T}} - N_t N_t^{\mathsf{T}}) = \det(M_{\mathrm{sp}}) - N_t^{\mathsf{T}}\,\mathrm{adj}(M_{\mathrm{sp}})\,N_t > 0`$ ($`M_{\mathrm{sp}} = I + \sum_{i=1}^3 N_i N_i^{\mathsf{T}}`$). Across all four packages (**230–233**), the vacuum reference is $`b = 1`$ (with static background energy subtracted explicitly when integrating along open spatial axes). On $`D > 0`$, the canonical momentum, Noether $`SO(3)`$ charge density, spatial Noether currents, energy density, spatial momentum density, and pullback area two-form are uniformly

```math
\Pi = \partial_{N_t}\mathcal{L}_\alpha = \ell(D)\,\mathrm{adj}(M_{\mathrm{sp}})\,N_t, \qquad \ell(D) = 2 F'_\alpha(D), \qquad \mathbf{q} = J^t = N \times \Pi, \qquad \mathbf{j}^i = J^i = N \times \mathcal{L}_{N_i}, \qquad P_i = -\Pi \cdot N_i, \qquad \mathcal{E} = \Pi \cdot N_t - \mathcal{L}_\alpha.
```

Because several classical letters (`a, b, c, d, f, g, h, j, k, l, m, n, p, q, r, s, u, v, w, A, B, C, D, G, H, I, J, K, L, M, N, Q, R, S, T, U, V, W, X, Y, Z`) serve distinct local roles across the four packages (for example, $`H = 1 + p^2`$ in Sections 2–3 vs. fourth moment $`H = \int f''^2`$ and depletion denominator in Section 4 vs. theta series $`H_{ij}`$ in Section 5; $`b_0 = \alpha/(1 + 2\alpha)`$ globally vs. seed amplitude $`b`$ in Section 4), every symbol is declared explicitly inside its theorem and disambiguated wherever two conventions meet.

Throughout this monograph:
- **Tier I (Continuum Theorems):** Exact algebraic identities, determinant factorizations, continuum spectral compactness estimates, symmetric-hyperbolic $`H^s`$ energy estimates, causal Fourier transfer asymptotics, non-perturbative $`L^1`$ charge-modulus bounds, relaxed variational eliminations, exact $`10^{24}`$-scale integer Fourier certificates, real-analytic resultant lemmas, and exact nonlinear null-ray identities derived strictly from the unmodified action with complete hypotheses.
- **Tier II (Verified Certificates, Tables 1–8):** Every numeric token in every row and numeric column (including Col 0–1 parameters and table captions) of Tables 1–8 is sign-sensitively bound by `verify_paper_lxiii.py` directly against the `11` self-contained verbatim primary `raw/*.json` certificates inside `PAPER_LXIII_PRIMARY_INPUTS.zip`, with strict outward-only rounding (`floor` on lower bounds, `ceil` on upper bounds) verified on all certified rational and integer-arithmetic enclosures (`packet_233/raw/bounds.json`) and residual upper bounds. (Curated provenance note: internal comparison notes, local-path logs, `science/*.py`, `source table`, `231/OPEN.md`, `232/OPEN.md`, `232/REJECTED.md`, `233/CURVATURE-PLAN.md`, `233/GLOBAL.md`, `233/OPEN.md`, `233/REJECTED.md`, `233/TABLES.md`, and `233/raw/compare.json` are excluded from `PAPER_LXIII_PRIMARY_INPUTS.zip` solely for internal-path/nickname/external-import hygiene and itemized by exact SHA-256 in `manifest.json`, while every independently derived continuum theorem — including the finite-amplitude shift-vs.-tilt delay, helical $`\mathbb{Z}_2`$ parity obstruction, autonomous three-channel circular-polarization closure, 8-branch analytic resultant lemma, and moving-cut rigid-profile jump formula — is derived self-containedly in this monograph and independently re-verified from scratch against the primary JSONs by `verify_paper_lxiii.py`.)
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 9):** Every rejected interpretation, negative control, and remaining open PDE/variational question across Packages 230–233 is documented explicitly with verified `packet_230..233/` archive paths inside `PAPER_LXIII_PRIMARY_INPUTS.zip`.

---

<a id="p230"></a>
## 2. Arbitrary-Axis Lightlike Instability, Antipodal Protection, Oriented-Path Charge Separation, and Neutrality Work Supremum (Package 230)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Exact Lightlike-Rotation Solution Identity, Odd-Index Continuum Instability for Arbitrary Periodic Axes, Near-Cutoff Gyroscopic Slope, Fixed-Budget Nonlinear Escape, and Unidirectional Helical Train Instability).**
*Consider the unmodified determinantal $`S^2`$ action on a flat 3-torus in $`(x, y, z)`$ with $`y`$-period $`L > 0`$ and $`t \in \mathbb{R}`$. Introduce the lightlike variable $`\xi = t + y`$ and the reversible change of dependent variable $`N(t, x, y, z) = U(\xi)\,M(t, x, z, \xi)`$ for any smooth $`L`$-periodic curve $`U : \mathbb{R}/L\mathbb{Z} \to SO(3)`$ with body angular velocity $`U^{-1} U' v = \Omega(\xi) \times v`$ (where dot denotes $`\partial_t|_\xi`$ and prime denotes $`\partial_\xi`$):*
1. *(Exact determinant identity and linearized real spectral pencil.) In orthonormal tangent coordinates along $`M`$, set $`C = I + M_x M_x^{\mathsf{T}} + M_z M_z^{\mathsf{T}}`$, $`A = \mathrm{adj}\,C`$, $`V = \dot{M}`$, and $`K = M_\xi + \Omega \times M`$. Because the laboratory derivatives are $`N_t = U(V + K)`$ and $`N_y = U K`$, transferring the determinant to $`T_M S^2`$ yields identically*

```math
D = \det\bigl(C - V V^{\mathsf{T}} - V K^{\mathsf{T}} - K V^{\mathsf{T}}\bigr) = \det C - 2 V^{\mathsf{T}} A K - V^{\mathsf{T}} A V - (V \wedge K)^2.
```

   *Consequently, **every** stationary map $`m(x, z)`$ of the transverse static functional $`\int F_\alpha(\det C)\,dx\,dz`$ (and even any smooth $`\xi`$-family $`m(\xi)`$ of such maps) yields an exact solution $`M = m`$ of the full 3+1D PDE for every $`\alpha \ge 0`$, because the linear-$`V`$ term has $`t`$-independent coefficient and integrates to zero. Fixing a single stationary $`m(x, z)`$ with $`D_s = \det C`$, $`l = 2 F'_\alpha(D_s)`$, $`c = \gamma D_s^{-3/2}`$, $`W = l A > 0`$, and $`\pi/2`$ tangent rotation $`J`$, the second variation on $`X = e^{\lambda t} v(\xi, x, z)`$ produces the real spectral pencil*

```math
\mathcal{P}(\lambda) = L_s + \lambda\bigl(2 W\partial_\xi + B\bigr) + \lambda^2 M_2, \qquad M_2 = W + l(J K)(J K)^{\mathsf{T}} + c(A K)(A K)^{\mathsf{T}} > 0,
```

   *where $`L_s`$ is the static transverse Hessian, $`D_1 X = \nabla_X[l A(\Omega \times m)]`$ (differentiating $`m`$ and its transverse derivatives, with no $`\Omega'`$ entering), $`B = D_1 - D_1^*`$ is skew-adjoint in $`(x, z)`$, smooth in $`\xi`$, and of transverse order $`\le 1`$, and $`2 W\partial_\xi`$ is skew-adjoint on the full torus with $`W`$ independent of $`\xi`$. A real root $`\lambda > 0`$ yields an exact growth factor $`e^{\lambda L}`$ per period $`L`$ as $`U`$ returns.*
2. *(Odd-index continuum instability for arbitrary smooth periodic $`U`$.) Suppose that in a closed $`(x, z)`$-invariant sector preserved by $`W, B, M_2`$ at every $`\xi`$, the static operator $`L_s`$ is strongly elliptic, has a **finite odd** number of negative eigenvalues (counted with multiplicity), and has **trivial kernel**. Then there exists a smooth growing mode $`e^{\lambda t} v(\xi, x, z)`$ with real $`\lambda > 0`$ for **every** smooth $`L`$-periodic $`U \in SO(3)`$ (with unrestricted period $`L`$ and angular speed; neither the number of positive roots nor a lower bound uniform over unbounded families of $`U`$ is asserted). Indeed, conjugating by $`W^{-1/2}`$ yields $`L_0, 2\partial_\xi + B_0, M_0 \ge I`$; on the orthogonal Galerkin truncation retaining $`2n + 1`$ real $`\xi`$-harmonics and the first $`j`$ eigenfunctions of $`L_0`$ (including all negative ones), $`\det\mathcal{P}_{j,n}(0) < 0`$ while $`\det\mathcal{P}_{j,n}(\lambda) > 0`$ for large $`\lambda`$, giving a real root $`\lambda > 0`$ with unit-$`L^2`$ eigenvector $`v`$. The identity $`(v, L_0 v) + \lambda^2(v, M_0 v) = 0`$ bounds $`\lambda`$ above and bounds $`v`$ uniformly in $`L^2_\xi H^1_{x,z}`$ by Gårding's inequality, hence $`\lVert(B_0 + \lambda M_0) v\rVert \le C`$ independently of $`(j, n)`$. Because $`L_0 + 2\lambda\partial_\xi`$ commutes with both projections and its two parts are orthogonal,*

```math
\mathrm{dist}\bigl(0, \sigma(L_0)\bigr)^2 \le \lVert L_0 v\rVert^2 + 4\lambda^2\lVert\partial_\xi v\rVert^2 = \lambda^2\lVert\mathrm{Proj}_{j,n}(B_0 + \lambda M_0) v\rVert^2 \le C^2\lambda^2,
```

   *bounding $`\lambda`$ strictly away from zero and uniformly controlling two transverse derivatives and one $`\xi`$-derivative. Compactness passes to a nonzero continuum solution, and regularity bootstrapping in the weighted scale $`1 + \lvert\mu_j\rvert + \lvert n\rvert`$ yields $`v \in C^\infty`$.*
3. *(Applications: great circle, side branches, and unidirectional helical trains.)*
   - *(a) Great circle:* For $`m = a_1\cos(px) + a_2\sin(px)`$ ($`p > 0`$, $`n = a_1 \times a_2`$, $`T = m_x/p`$, $`H = 1 + p^2`$, $`l = l(H)`$, $`l_h = l - \gamma p^2/H^{3/2} > 0`$) in the sector odd under the half-shift-plus-antipode involution ($`X = h T + g n`$ with $`h`$ antiperiodic and $`g`$ periodic over $`\pi/p`$, $`\cos(qz)`$ factor), $`W = l\,\mathrm{diag}(1, H)`$ and $`L_s = \mathrm{diag}(-l_h\partial_x^2 + l q^2,\, l(-\partial_x^2 - p^2 + H q^2))`$ have Morse index 1 and zero kernel for every $`0 \le \lvert q\rvert < q_* = p/\sqrt{H}`$. Hence **no smooth periodic axis motion $`U(\xi)`$ stabilizes the great circle** for any $`\alpha \ge 0`$, including $`q = 0`$ and the double rotation $`U = R_3(k\xi) R_1(2k\xi)`$. For $`\lvert q\rvert > q_*`$, the positive conserved energy $`(\dot{X}, M_2\dot{X}) + (X, L_s X)`$ rules out exponential growth in this sector.
   - *(b) Side branches:* For the exact profiles $`m_u = \cos u(z)\,m + \sin u(z)\,n`$ ($`0 < u_0 < \pi/2`$) in the sector breaking simultaneous $`(x, z)`$-half-shift plus antipode (preserved by every $`U \in SO(3)`$ since the antipode commutes with rotations), the $`x`$-zero harmonic carries Morse index 1 while nonzero $`x`$-harmonics pair with equal multiplicity, yielding a real growing mode for every smooth periodic $`U`$ outside at most a locally finite exceptional set of amplitudes at fixed $`(p, \alpha)`$.
   - *(c) Unidirectional helical shift-phase trains:* On a static helical map $`m = n(\theta(x), k_0 y)`$ ($`\theta(x + \ell) = \theta(x) + \pi, \theta' > 0`$, open $`z`$) with $`\xi = t - z, X = x + G(\xi)`$ and any smooth periodic unidirectional train $`N = R_3(k_0 y + F(\xi)) M(t, X, \xi)`$ preserving $`y`$-equivariance while lifting the half-shift antipode constraint, the coordinate Jacobian equals $`1`$, $`W`$ is independent of $`\xi`$, and $`G'\partial_X`$ enters the first-order skew operator $`B`$. Since the static odd-sector block at $`\omega = 0, k = k_0`$ has Morse index 1 and zero kernel, part 2 implies that no such unidirectional shift-phase train stabilizes the helix once half-shift antipode symmetry is lifted.
4. *(Near-cutoff gyroscopic slope despite infinite boundary kernel.) On the great circle at fixed smooth periodic $`U`$ and $`q \uparrow q_*`$, every function $`a(\xi) E`$ ($`E = (0, 1)`$ in the $`(T, n)`$ frame) lies in the $`\lambda = 0, q = q_*`$ kernel. Decomposing $`v = E a(\xi) + w`$ ($`w \perp_x E`$, $`\lVert a\rVert = 1`$, $`\Delta = l H(q_*^2 - q^2)`$) yields $`\lambda = O(\sqrt{\Delta})`$, $`\lVert w\rVert_{L^2_\xi H^1_x} \le C\lambda`$, $`2 l H\lambda a' = \Delta a - \lambda(E, B w)_x - \lambda^2(E, M_2 v)_x`$, hence $`a = 1 + O(\lambda)`$ uniformly, $`w/\lambda \to -L_s(q_*)_\perp^{-1} B E`$ with $`B E = -(2 l - 2 b_0 p^2) r(1, 0)`$, and $`\partial_\xi w = O(\lambda)`$. Integrating in $`\xi`$ proves for every positive real root:*

```math
\lim_{q \uparrow q_*} \frac{\lambda^2}{q_*^2 - q^2} = \frac{l H}{\overline{M_*}}, \qquad \overline{M_*} = l\bigl(H + \langle\nu^2\rangle\bigr) + \left(\frac{c_0 H^2}{2} + \frac{(2 l - 2 b_0 p^2)^2}{2(l_h p^2 + l q_*^2)}\right)\langle\lvert\Omega_\perp\rvert^2\rangle,
```

   *where $`r = \Omega \cdot m`$, $`\nu = \Omega \cdot n`$, $`\Omega_\perp = \Omega - \nu n`$, $`c_0 = \gamma H^{-3/2}`$, and angle brackets average over $`\xi`$. **At fixed mean-square speeds $`\langle\nu^2\rangle, \langle\lvert\Omega_\perp\rvert^2\rangle`$, traversal order is invisible in the near-cutoff slope**, and $`v \to E`$ (including $`\partial_\xi`$) justifies the boundary strip-current limit in Theorem 2.2(3).*
5. *(Smooth nonlinear fixed-budget escape on the torus.) For the great circle on a finite torus (including $`q \neq 0`$, with all $`x, z, \xi`$ harmonics unconstrained), conjugating $`\mathcal{P}(\mu)`$ on the full space shows that $`\mathcal{P}(\mu)^{-1}`$ is meromorphic on $`\mathrm{Re}\,\mu > 0`$ with smooth Laurent coefficients, generating an $`N`$-th-order exponential-polynomial asymptotic series with Sobolev residual $`\le C_N e^{(N + 1/2)\lambda t}`$ on $`(-\infty, t_0]`$ (requiring smoothness, not analyticity, in $`\xi`$). Because the raw comoving frame lacks a pure $`\partial_\xi^2`$ term, passing to the shifted derivative $`D_c = \partial_t + c\partial_\xi`$ ($`c > 0`$ small, preserving time slices) produces a uniformly positive spatial Hessian $`2 c W - O(c^2) > 0`$ (using the rank-one static map $`m`$) and a symmetric-hyperbolic first-order system in $`(X, D_c X, \partial_j X)`$ satisfying $`Y' \le C_s Y + C_N e^{(N + 1/2)\lambda t}`$ in $`H^s`$ ($`s \ge 5`$). Choosing $`(N + 1/2)\lambda > C_s + \lambda`$ and sending the start time $`-T \to -\infty`$ yields, for each fixed consistent formal exponential-polynomial series $`X_N(t)`$, a **unique** smooth exact nonlinear solution satisfying $`\lVert X(t) - X_N(t)\rVert_{H^s} = O(e^{(N + 1/2)\lambda t})`$ as $`t \to -\infty`$ (hence $`X(t) = e^{\lambda t} v + o(e^{\lambda t})`$; for mere leading asymptotics $`e^{\lambda t} v + o(e^{\lambda t})`$ at $`q \neq 0`$, only existence is claimed since faster-growing $`q = 0`$ modes with $`\lambda(0) > \lambda(q)`$ yield a continuum of solutions) whose conserved totals $`(E, P, \mathbf{Q})`$ coincide **identically** with the background wave, departing a fixed positive $`L^2`$-distance from the compact isometry orbit in time $`O(\lambda^{-1}\log(1/\delta))`$ (local amplitude escape only; global late-time fate and decay are not established).*

**Theorem 2.2 (Antipodal Half-Shift Protection and Minimizer Classification, Finite-Amplitude Shift-vs.-Tilt Delay, Oriented-Path Strip Charge Separation, and Sharp Neutrality Work-Efficiency Supremum).**
*Retaining the unmodified action of Section 1:*
1. *(Exact $`\mathcal{E} + P_y`$ identity and antipodal half-shift protection.) For **any** smooth field $`N : \mathbb{R}^{1,3} \to S^2`$ (no smallness or symmetry required for the identity), set $`V = N_t - N_y`$, $`K = N_y`$, $`S = \det C`$, and $`R = V^{\mathsf{T}} A V + (V \wedge K)^2 \ge 0`$. Then identically*

```math
\mathcal{E} + P_y = F_\alpha(S) - F_\alpha(1) + \frac{\gamma(\sqrt{D} - \sqrt{S})^2}{2\sqrt{D}} + \left(b_0 + \frac{\gamma}{2\sqrt{D}}\right) R,
```

   *with equality to $`F_\alpha(S) - F_\alpha(1)`$ if and only if $`N_t = N_y`$. Imposing the dynamically preserved antipodal half-shift symmetry $`N(x + \pi/p) = -N(x)`$ (with matching initial velocity) on period $`2\pi/p`$, every $`x`$-line has length $`\ge 2\pi`$; strict convexity $`f''(v) = \gamma(1 + v^2)^{-3/2} + 2 b_0 > 0`$ of $`f(v) = F_\alpha(1 + v^2)`$ yields*

```math
\mathcal{D} = \langle\mathcal{E} + P_y\rangle - \bigl[F_\alpha(1 + p^2) - F_\alpha(1)\bigr] \ge 0,
```

   *whose **entire minimizer set** is the lightlike great-circle family $`N = U(t + y) m(x)`$ of Theorem 2.1 (ruling out any transition to a different pattern at identical $`E, P`$ inside this symmetry). For $`\alpha > 0`$, $`\mathcal{D} \ge b_0\langle\lvert V\rvert^2 + \lvert N_z\rvert^2 + \lvert N_x\rvert^2 - p^2\rangle`$ controls the $`L^2`$-distance of $`(N, N_x, N_z, V)`$ to the great-circle family uniformly across the smooth evolution interval at rate $`O(\sqrt{\mathcal{D}})`$; for $`\alpha = 0`$, qualitative $`L^2`$-closeness of $`N`$ and $`L^1`$-smallness of $`V`$ persist on a fixed torus. Neither estimate fixes $`U`$, $`U'`$, full $`\Pi`$, or global smoothness; lifting the antipode removes the lower bound $`\mathcal{D} \ge 0`$, reconciling this protection with Theorem 2.1(5).*
2. *(Exact first-order tilt vs. finite-amplitude shift collision.) On the $`y`$-independent great circle $`\theta = p x + G(u)`$ ($`u = t - z, v = t + z, H = 1 + p^2`$, arbitrary smooth compact $`G`$) collided against a small $`R_1(\varepsilon F(v))`$ wave ($`g = \delta N_3 = \sin(p x) F(v)`$, smooth compact $`F`$), exact to **first order in** $`\varepsilon`$ **and all orders in** $`G`$, the latitude equation $`p^2(\partial_\theta^2 + 1) g - 4\partial_v(H\partial_u + G'\partial_\theta + G'^2\partial_v) g = 0`$ has the unique incoming-free solution*

```math
g = \sin\bigl(\theta - d\bigr)\,F\bigl(v - D_G(u)\bigr), \qquad d = \frac{G}{H}, \qquad D_G(u) = \frac{1}{H}\int_{-\infty}^u G'(\tau)^2\,d\tau,
```

   *leaving after $`G = 0`$ the exact wave with positive arrival delay $`D_G(+\infty)`$ (equal to the excess work of $`G`$ per transverse area divided by $`l(H) H`$). The $`x`$-averaged transverse charge and axial flux satisfy $`\langle\delta q_1 + i\delta q_2\rangle = \frac{1}{2} l(H) H\partial_z(f e^{id})`$ and $`\langle\delta j^z_1 + i\delta j^z_2\rangle = -\frac{1}{2} l(H) H\partial_t(f e^{id})`$ ($`f = F(v - D_G)`$, zero integrated charge for arbitrary $`G`$), while the fixed-boundary quarter half-difference $`\delta B = \frac{l(H)}{2p}[(H + G'^2) f'\sin(2G - d) - G' f\cos(2G - d)]`$ is generically nonzero during overlap ($`\frac{l(H)}{2p}[(2H - 1) G F' - G' F]`$ at mixed order) yet **vanishes identically** once $`G = 0`$ even on the delayed wave.*
3. *(Oriented-path strip separation at identical conserved budgets.) On any $`m_u = \cos u(z)\,m + \sin u(z)\,n`$ ($`u = 0`$ included; $`c_u = \cos u, s_u = \sin u, A_1 = 1 + u_z^2, A_2 = 1 + p^2 c_u^2, D_s = A_1 A_2, l_u = l(D_s)`$), every lightlike wave $`U(\xi) m_u`$ obeys $`\mathbf{j}^y = -\mathbf{q}`$ (complete advection along $`y`$, zero trapping), $`\mathcal{E} = F_\alpha(D_s) - F_\alpha(1) + W_w`$, $`P_y = -W_w`$ ($`W_w = l_u[A_1(\nu c_u - r s_u)^2 + A_2 d^2]`$), and its half-shift-odd vector charge averages over $`\xi`$ to the oriented path integral $`-2 l_u A_1 s_u c_u\langle\nu U m\rangle_\xi`$. For the explicit neutral family $`U = R_1(\beta) R_3(\chi)`$ ($`s = k\xi, k = 2\pi/L > 0, \chi = h\sin s, 0 < b, h < \pi`$) with $`\beta = \sigma b\sin 2s`$ ($`\sigma = \pm 1`$) and the backtracking control $`\beta = (2b/3)\sin 3s`$ ($`\sigma = 0`$), all three histories share identical conserved $`\overline{\mathbf{q}} = \mathbf{0}`$, $`\overline{P}_x = \overline{P}_z = 0`$, identical $`-\overline{P}_y = l_u[A_1 c_u^2 k^2 h^2/2 + (A_1 s_u^2 + A_2) k^2 b^2]`$, and identical near-cutoff slope (Theorem 2.1(4)), yet the fixed strip $`\pi/2 < p x < 3\pi/2`$ records*

```math
\langle\mathbf{q} \cdot n\rangle_{\mathrm{strip},\xi} = \frac{4}{\pi} l_u A_1 s_u c_u\,\mathcal{I}, \qquad \mathcal{I} = \langle\chi'\sin\chi\sin\beta\rangle_\xi,
```

   *where $`\mathcal{I} > 0`$ for $`\sigma = +1`$, opposite for $`\sigma = -1`$ ($`\mathcal{I} = \sigma k b h^2/4 + o(bh^2)`$, vanishing at linear order in rotation), and zero for $`\sigma = 0`$ — so the strip charge is strictly positive on slices with $`s_u c_u > 0`$ ($`0 < u(z) < \pi/2`$), vanishes at $`u = 0`$, and reverses sign where $`s_u c_u < 0`$ (while the other two vector components and any quarter-period-shifted strip vanish). On the exact fixed-budget nonlinear escape from $`u = 0`$ (Theorem 2.1(5)) normalized with positive mean latitude mode $`a \to +1`$ (Theorem 2.1(4); negating $`v \mapsto -v`$ reverses the sign) over the closed-$`y`$ strip and half-$`z`$ domain $`\cos(qz) > 0`$, the leading transverse redistribution obeys*

```math
\lim_{q \uparrow q_*} \lim_{t \to -\infty} e^{-\lambda(q) t} \Delta\langle\mathbf{q} \cdot n\rangle = \frac{8 l(H)}{\pi^2}\,\mathcal{I}
```

   *(starting from zero in the past with exact conserved totals; late-time retention is not asserted).*
4. *(Sharp neutrality work-efficiency supremum.) Averaging also in $`z`$ with $`C_n = \langle l_u A_1 c_u^2\rangle_z > 0`$, $`C_t = \frac{1}{2}\langle l_u(A_1 s_u^2 + A_2)\rangle_z > 0`$, $`\mathcal{W} = C_n V + C_t(R + D_1)`$, and $`\mathcal{I}_v = \langle\nu U a_1\rangle = \langle r_1 U n\rangle`$, Cauchy–Schwarz proves*

```math
\lvert\mathcal{I}_v\rvert \le \frac{\sqrt{\mathcal{W}}}{\sqrt{C_n} + \sqrt{C_t}}.
```

   *At any finite period $`L`$ with $`\mathcal{W} > 0`$ and $`\overline{\mathbf{q}} = \mathbf{0}`$, **equality is impossible** (even in $`H^1`$, leaving a strict gap at fixed $`L`$ and work ceiling because equality forces constant aligned $`\nu, r_1`$ and nonzero net charge along $`v`$). Without fixing $`L`$, the bound is **sharp as a supremum** even under $`\overline{\mathbf{q}} = \mathbf{0}, \overline{P}_x = \overline{P}_z = 0`$: joining four smooth flat-ended constant-axis rotation arcs of $`j \to \infty`$ turns (orientation pairs $`(\sigma, \tau) \in \{\pm 1\}^2`$, speed ratio $`\nu_0^2/r_0^2 = \sqrt{C_t/C_n}`$) by bounded-work $`e_2`$-connectors drives the connector work fraction to $`0`$ and the normalized signal ratio to $`1`$ (every finite-$`j`$ cycle remains exact by Theorem 2.1(1) and linearly unstable on the great circle by Theorem 2.1(3)).*

### Tier II — Primary-Verified Data Tables (Package 230)

#### Table 1. Package 230: Neutral-Curve Strip Charge Separation & Zero-Budget Controls (`current.json`, $`n = 128, p = 1, k = 0.25, b = 0.6, h = 0.8, u = 0.4`$) and Four-Arc Work-Efficiency Convergence (`arcs.json`, $`n = 128`$, $`j = 1, 4, 16, 64, 256`$)

| Certificate / Case (`packet_230/raw/`) | $`\alpha`$ & Traversal $`\sigma`$ or Turns $`j`$ | Oriented Integral $`\mathcal{I}`$ or Period $`L`$ | Energy / $`P_y`$ or Connector Fraction | Left / Right Strip Charge or Signal / Bound | Rotated Window / Slope at $`u = 0`$ or $`64\to 128`$ Diff |
|---|---|---|---|---|---|
| `current.json` ($`n = 128`$, $`D = 1.848353355`$) | $`\alpha = 0`$, $`\sigma = +1`$ | `+0.0217371008` | $`\mathcal{E} = 0.405120980`$, $`P_y = -0.045579383`$ | `+0.0073017008` / `-0.0073017008` | rot `-6.397e-18`, slope `+0.0195702645` |
| `current.json` ($`n = 128`$, $`D = 1.848353355`$) | $`\alpha = 0`$, $`\sigma = -1`$ | `-0.0217371008` | $`\mathcal{E} = 0.405120980`$, $`P_y = -0.045579383`$ | `-0.0073017008` / `+0.0073017008` | rot `-5.457e-18`, slope `-0.0195702645` |
| `current.json` ($`n = 128`$, $`D = 1.848353355`$) | $`\alpha = 0`$, $`\sigma = 0`$ | `2.359e-19` | $`\mathcal{E} = 0.405120980`$, $`P_y = -0.045579383`$ | `-5.272e-18` / `6.826e-19` | rot `-9.261e-19`, slope `-2.807e-15` |
| `current.json` ($`n = 128`$, $`D = 1.848353355`$) | $`\alpha = 0.04`$, $`\sigma = +1`$ | `+0.0217371008` | $`\mathcal{E} = 0.411122666`$, $`P_y = -0.046793285`$ | `+0.0074961649` / `-0.0074961649` | rot `-5.204e-18`, slope `+0.0201707287` |
| `current.json` ($`n = 128`$, $`D = 1.848353355`$) | $`\alpha = 0.04`$, $`\sigma = -1`$ | `-0.0217371008` | $`\mathcal{E} = 0.411122666`$, $`P_y = -0.046793285`$ | `-0.0074961649` / `+0.0074961649` | rot `-4.156e-18`, slope `-0.0201707287` |
| `current.json` ($`n = 128`$, $`D = 1.848353355`$) | $`\alpha = 0.04`$, $`\sigma = 0`$ | `2.359e-19` | $`\mathcal{E} = 0.411122666`$, $`P_y = -0.046793285`$ | `-3.802e-18` / `-6.814e-18` | rot `-1.561e-18`, slope `2.460e-16` |
| `arcs.json` ($`n = 128`$, cost `38.58727920`) | $`\alpha = 0`$, $`j = 1`$ | `42.153435` | conn `0.6543882139` | ratio `0.5013596677` | diff `1.554e-15` |
| `arcs.json` ($`n = 128`$, cost `38.58727920`) | $`\alpha = 0`$, $`j = 4`$ | `106.985639` | conn `0.3153352865` | ratio `0.7901633194` | diff `1.221e-15` |
| `arcs.json` ($`n = 128`$, cost `38.58727920`) | $`\alpha = 0`$, $`j = 16`$ | `361.273446` | conn `0.1026319023` | ratio `0.9359794251` | diff `4.441e-16` |
| `arcs.json` ($`n = 128`$, cost `38.58727920`) | $`\alpha = 0`$, $`j = 64`$ | `1375.918985` | conn `0.0277524272` | ratio `0.9830361109` | diff `2.220e-16` |
| `arcs.json` ($`n = 128`$, cost `38.58727920`) | $`\alpha = 0`$, $`j = 256`$ | `5433.709529` | conn `0.0070826453` | ratio `0.9956940400` | diff `0` |
| `arcs.json` ($`n = 128`$, cost `39.77123285`) | $`\alpha = 0.04`$, $`j = 1`$ | `42.915546` | conn `0.6576727389` | ratio `0.4999541322` | diff `1.665e-15` |
| `arcs.json` ($`n = 128`$, cost `39.77123285`) | $`\alpha = 0.04`$, $`j = 4`$ | `108.801377` | conn `0.3185774024` | ratio `0.7888063705` | diff `1.443e-15` |
| `arcs.json` ($`n = 128`$, cost `39.77123285`) | $`\alpha = 0.04`$, $`j = 16`$ | `366.994553` | conn `0.1040288214` | ratio `0.9354168163` | diff `4.441e-16` |
| `arcs.json` ($`n = 128`$, cost `39.77123285`) | $`\alpha = 0.04`$, $`j = 64`$ | `1397.099331` | conn `0.0281628382` | ratio `0.9828732112` | diff `1.110e-16` |
| `arcs.json` ($`n = 128`$, cost `39.77123285`) | $`\alpha = 0.04`$, $`j = 256`$ | `5516.674045` | conn `0.0071896907` | ratio `0.9956517239` | diff `0` |

#### Table 2. Package 230: Variable-Axis Lightlike-Pencil Growth, Near-Cutoff Slope, Strip Derivative, and Basis Refinement (`pencil.json`, $`\alpha = 0.04, p = 1, k = 0.25, q/q_* \in \{0, 0.999, 0.9995, 0.99999, 0.999995, 1.1\}`$)

| Mode / Basis (`packet_230/raw/pencil.json`) | $`\lambda(0)`$ | $`\lambda(0.999995)`$ | Numerical vs. Analytic Slope (Thm. 2.1) | Strip Projection at $`q = 0`$ / $`0.999995`$ | Max Residual & Above-Cutoff Floor ($`q/q_* = 1.1`$) |
|---|---|---|---|---|---|
| `rot` $`(N, M) = (4, 0)`$ (frozen $`M = 0`$ ctrl) | `0.6027010377` | `0.0019200231` | `0.7372996100` vs. `0.7230169277` | `-1.013e-17` / `2.978e-18` | res `5.594e-17`, low `0.153048541` |
| `rot` $`(N, M) = (2, 3)`$ | `0.5991037529` | `0.0019013352` | `0.7230168999` vs. `0.7230169277` | `1.905e-17` / `-9.690e-18` | res `1.878e-16`, low `0.153048541` |
| `rot` $`(N, M) = (3, 5)`$ | `0.5990584757` | `0.0019013352` | `0.7230168998` vs. `0.7230169277` | `2.646e-18` / `-1.211e-17` | res `4.630e-17`, low `0.153048541` |
| `rot` $`(N, M) = (4, 7)`$ | `0.5990584161` | `0.0019013352` | `0.7230168999` vs. `0.7230169277` | `1.746e-18` / `-9.159e-18` | res `1.606e-16`, low `0.153048541` |
| `rot` $`(N, M) = (5, 9)`$ | `0.5990584163` | `0.0019013352` | `0.7230168999` vs. `0.7230169277` | `7.983e-17` / `-3.008e-17` | res `6.451e-17`, low `0.153048541` |
| `neutral` $`(N, M) = (4, 0)`$ (frozen $`M = 0`$ ctrl) | `0.6965140316` | `0.0022025585` | `0.9702551725` vs. `0.9356331571` | `0.0114215221` / `0.0201706437` | res `4.638e-17`, low `0.153048541` |
| `neutral` $`(N, M) = (2, 3)`$ | `0.6877127420` | `0.0021631329` | `0.9358310995` vs. `0.9356331571` | `0.0100139342` / `0.0201706135` | res `1.293e-16`, low `0.153048541` |
| `neutral` $`(N, M) = (3, 5)`$ | `0.6875632648` | `0.0021629043` | `0.9356333301` vs. `0.9356331571` | `0.0089476521` / `0.0201705976` | res `1.267e-16`, low `0.153048541` |
| `neutral` $`(N, M) = (4, 7)`$ | `0.6875627063` | `0.0021629042` | `0.9356332939` vs. `0.9356331571` | `0.0089411535` / `0.0201705977` | res `6.569e-17`, low `0.153048541` |
| `neutral` $`(N, M) = (5, 9)`$ | `0.6875627049` | `0.0021629042` | `0.9356332939` vs. `0.9356331571` | `0.0089411529` / `0.0201705977` | res `1.624e-16`, low `0.153048541` |
| `rot` refine $`(4, 7)\to(5, 9)`$ at $`q/q_* = 0`$ | `0.5990584163` | $`\Delta\lambda = `$ `2.281e-10` | slope `0.7177419723` | $`\Delta`$ strip `7.808e-17` | res `6.451e-17` |
| `rot` refine $`(4, 7)\to(5, 9)`$ at $`q/q_* = 0.999`$ | `0.0268821475` | $`\Delta\lambda = `$ `1.353e-16` | slope `0.7230113575` | $`\Delta`$ strip `2.024e-17` | res `2.257e-18` |
| `rot` refine $`(4, 7)\to(5, 9)`$ at $`q/q_* = 0.9995`$ | `0.0190109625` | $`\Delta\lambda = `$ `2.429e-17` | slope `0.7230141449` | $`\Delta`$ strip `2.049e-17` | res `2.619e-18` |
| `rot` refine $`(4, 7)\to(5, 9)`$ at $`q/q_* = 0.99999`$ | `0.0026888906` | $`\Delta\lambda = `$ `4.337e-19` | slope `0.7230168720` | $`\Delta`$ strip `2.090e-17` | res `1.837e-19` |
| `rot` refine $`(4, 7)\to(5, 9)`$ at $`q/q_* = 0.999995`$ | `0.0019013352` | $`\Delta\lambda = `$ `0` | slope `0.7230168999` | $`\Delta`$ strip `2.092e-17` | res `3.734e-19` |
| `neutral` refine $`(4, 7)\to(5, 9)`$ at $`q/q_* = 0`$ | `0.6875627049` | $`\Delta\lambda = `$ `1.427e-09` | slope `0.9454849464` | $`\Delta`$ strip `6.151e-10` | res `1.624e-16` |
| `neutral` refine $`(4, 7)\to(5, 9)`$ at $`q/q_* = 0.999`$ | `0.0305809198` | $`\Delta\lambda = `$ `8.216e-13` | slope `0.9356604876` | $`\Delta`$ strip `2.983e-10` | res `3.394e-18` |
| `neutral` refine $`(4, 7)\to(5, 9)`$ at $`q/q_* = 0.9995`$ | `0.0216265221` | $`\Delta\lambda = `$ `2.848e-13` | slope `0.9356468312` | $`\Delta`$ strip `1.496e-10` | res `2.352e-18` |
| `neutral` refine $`(4, 7)\to(5, 9)`$ at $`q/q_* = 0.99999`$ | `0.0030588049` | $`\Delta\lambda = `$ `8.717e-16` | slope `0.9356334307` | $`\Delta`$ strip `3.003e-12` | res `1.225e-18` |
| `neutral` refine $`(4, 7)\to(5, 9)`$ at $`q/q_* = 0.999995`$ | `0.0021629042` | $`\Delta\lambda = `$ `9.133e-16` | slope `0.9356332939` | $`\Delta`$ strip `1.501e-12` | res `6.846e-20` |

---

<a id="p231"></a>
## 3. Antipodally Protected Collision Memory, Fixed-Budget Sign Reversal, Dispersive Tail, Window Bound, and Helical Parity Obstruction (Package 231)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Antipodally Protected Collision Hierarchy, Bidirectional Delays, Causal Transfer Functions, Nonvanishing Third Harmonic, and Window-Size Dichotomy).**
*On $`x \bmod 2\pi/p`$ ($`p > 0`$), open $`z \in \mathbb{R}`$, $`y`$-independent, with $`u = t - z`$, $`v = t + z`$, $`X = px`$, $`H = 1 + p^2`$, $`l = 2 F'_\alpha(H)`$, $`\rho = -2 F''_\alpha(H)/l`$, $`C = H\rho = (1 + 2\alpha\sqrt{H})^{-1}`$, $`a = 1 - C`$, $`r = a p^2/2`$, $`d = (1 + 2r)/H`$, $`D_\mp = 1/2 \mp r`$, $`\mu = d p^2`$, and $`\nu = 2 p^2/H`$, consider two separated smooth compact incoming exact singletons $`m(X + G(u))`$ and $`R_1(\varepsilon F(v)) m(X)`$ on $`N = (\cos g\cos\theta, \cos g\sin\theta, \sin g)`$:*
1. *(Local well-posedness and exact triangular $`O(\varepsilon^3)`$ hierarchy at arbitrary finite $`G`$.) The antipodal symmetry $`N(x + \pi/p) = -N(x)`$ is preserved nonlinearly on every smooth interval; shifting to a slightly subluminal frame following $`G`$ gives symmetric-hyperbolic coercivity and local continuation/differentiability in amplitude on any fixed finite time interval for sufficiently small $`\varepsilon`$ (late-time limits below are taken **first** on amplitude derivatives at zero and **then** as $`t \to \infty`$; commuting these two limits is NOT proved). Writing $`\theta = \theta_0 + \varepsilon^2 h + \cdots`$ ($`\theta_0 = X + G`$, $`A = G'`$, $`J(u) = \int_{-\infty}^u A^2`$) and $`g = \varepsilon w + \varepsilon^3 b + \cdots`$ (Taylor coefficients without factorials), the full PDE restricts harmonic support exactly to $`h \in \{0, \pm 2\}`$ and $`b \in \{\pm 1, \pm 3\}`$ (no harmonic truncation) with linearized operators $`\mathcal{D}_{r,m} = \Box - r(\partial\theta_0\cdot\partial)^2 + m`$ ($`(r, m) = (\rho, 0)`$ for $`h`$, $`(1/H, p^2/H)`$ for $`b`$), reduced identically by $`X_r = X + r p^2 G, V_r = v - r J, U = u`$ to constant-coefficient Klein–Gordon operators $`-4\partial_U\partial_{V_r} + p^2(1 - r p^2)\partial_{X_r}^2 + m`$. Subtracting the delayed singleton $`R_1(\varepsilon f) m(X)`$ ($`f = F(v - J/H)`$) gives exact bidirectional delays:*
   - *(i) Right-outgoing mean longitude:* $`\overline{h}_R(u) = -\frac{1}{2} G'(u)\int F'^2`$, matching $`G(u - \frac{1}{2}\varepsilon^2\int F'^2)`$;
   - *(ii) Left-outgoing mean longitude:* $`\overline{h}_L(v) = \int [\frac{A}{4 H} F^2 - \frac{\eta A^3}{2} F'^2]|_{s + \eta(J(\infty) - J(u))}\,du`$ ($`s = v - J(\infty)/H, \eta = 1/H - \rho`$), compact with zero step, vanishing identically at $`\alpha = 0`$ ($`\eta = 0`$) and $`O(\delta^3)`$ under $`G \mapsto \delta G`$;
   - *(iii) Massive 2nd longitude and 3rd latitude harmonics:* the 2nd harmonic decays faster than any inverse power of $`t`$ along both light cones, leaving in any fixed window behind the fronts a constant 1st-harmonic orientation shift $`\varepsilon^3 B_*`$ (up to super-polynomial error) plus a free dispersive 3rd-harmonic oscillation decaying at most as $`O(t^{-1/2})`$.
2. *(Exact $`[\delta\varepsilon^3]`$ causal transfer functions and nonvanishing third harmonic.) Setting $`G \mapsto \delta G`$ at finite $`R_1(\varepsilon F(v))`$, expanding the exact linearized system in the rotating frame yields $`h = G + \varepsilon^2(A + Y\cos 2X) + \cdots`$, $`g = -\varepsilon F\cos X\,G/H + \varepsilon^3(b\cos X + c\cos 3X) + \cdots`$ with causal Fourier transfer ($`f = F', J_f(v) = \int_{-\infty}^v f^2, J_2(v) = \int_{-\infty}^v J_f, I = \int F f^2`$, $`\kappa \neq 0`$):*

```math
Y_\kappa(v) = \int_{-\infty}^v e^{i\mu(v - s)/\kappa}\left[-\frac{D_-}{H} f(s) F(s) + \frac{i\kappa}{2} f(s)^2\right] ds,
```

```math
\widehat{b}_R(\kappa) = \widehat{G}(\kappa)\,B(\kappa), \quad B(\kappa) = -\frac{i\kappa(2 - C)}{4 H} I - \frac{D_-}{H}\int f Y_\kappa, \qquad \widehat{c}(\kappa, v) = \widehat{G}(\kappa) e^{i\nu v/\kappa} K(\kappa), \quad K(\kappa) = -\frac{1}{H}\int e^{-i\nu s/\kappa}\left[D_+ f Y_\kappa + \frac{i\kappa C}{4} f^2 F\right] ds.
```

   *Both $`B, K`$ are analytic away from $`\kappa = 0`$ (with $`B(0) = 0`$ and rapid decay of $`K`$ at $`\kappa = 0`$). For large $`\lvert\kappa\rvert`$,*

```math
B(\kappa) = -\frac{i\kappa a I}{4} - \frac{D_-\mu}{2 H}\int F J_f - \frac{i D_-\mu}{2 H\kappa}\left[\frac{D_-}{H}\int F^3 + \mu\int F J_2\right] + O(\kappa^{-2}), \qquad K(\kappa) = \begin{cases} \dfrac{i\kappa a I}{4} + O(1), & \alpha > 0, \\[6pt] \dfrac{\mu}{4 H}\int F J_f + O(\kappa^{-1}), & \alpha = 0, \end{cases}
```

   *proving that for every smooth compact nonnegative $`F \not\equiv 0`$ and every $`\alpha \ge 0`$, both $`B`$ and $`K`$ are nontrivial, and no compact $`G \not\equiv 0`$ can zero the entire 3rd-harmonic tail at order $`\delta\varepsilon^3`$ (a single frequency $`\kappa_0 = \sqrt{\nu}`$ may vanish for tuned shapes, avoided explicitly by compressing $`F`$).*
3. *(Window-size dichotomy for the quarter half-difference.) Define $`\mathcal{B} = \frac{1}{2}(\int_0^{\pi/(2p)} - \int_{\pi/(2p)}^{\pi/p}) q_1\,dx`$ (identically zero on both delayed singletons, obeying $`\partial_t\mathcal{B} + \partial_z J_{\mathcal{B}} = \frac{1}{2}[j^x_1(0) + j^x_1(\pi/p)] - j^x_1(\pi/(2p))`$). At order $`\delta\varepsilon^3`$ behind $`F`$, $`\mathcal{B}_{13} = \frac{l H}{2p}\partial_t(b_R - c)`$ and the transverse boundary source equals $`4 l p\,c`$ ($`4\nu = 8 p^2/H`$ independently of $`\alpha`$). With $`Z(\kappa) = \widehat{G}(\kappa) K(\kappa)`$, $`k_* = \sqrt{\nu}`$, $`\omega_* = 2 k_*`$, stationary phase proves:*

```math
c(t, z) = \sqrt{\frac{k_*}{\pi t}}\,\mathrm{Re}\bigl\{Z(k_*) e^{i(\omega_* t + \pi/4)}\bigr\} + O(t^{-3/2}), \qquad \int_{\mathbb{R}} \mathcal{B}_{13}\,dz = -\frac{l H}{2 p}\,\mathrm{Re}\bigl\{i\omega_* Z(k_*) e^{i\omega_* t}\bigr\} + O(t^{-N}) \quad (\forall N).
```

   *Hence whenever $`Z(k_*) \neq 0`$, the fixed-window integral $`\int_{-R}^R \mathcal{B}_{13}\,dz`$ vanishes on every window $`R = o(\sqrt{t})`$ (acquiring a finite oscillating envelope only on $`R = c_0\sqrt{t}`$), whereas the whole-line integral oscillates persistently without decay — proving that order of limits in window width vs. time is essential and that whole-line oscillation does not prove central localization.*

**Theorem 3.2 (Orientation-Memory Angle vs. Opposite Front Charges, Fixed-Budget Sign Reversal, Non-Perturbative $`L^1`$ Window Bound, and Helical $`\mathbb{Z}_2`$ Two-Front Parity Obstruction).**
*Under the setting of Theorem 3.1:*
1. *(Exact $`[\varepsilon^3]`$ Noether balance and leading $`[\delta^2\varepsilon^3]`$ memory, front charges, and dividing-plane flux.) Every lightlike profile $`U(s) m(X)`$ carries $`x`$-averaged charge $`\overline{\mathbf{q}} = I_t\boldsymbol{\omega} + (l - I_t)(\boldsymbol{\omega}\cdot n) n`$ ($`I_t = l H/2, n = U e_3, \boldsymbol{\omega}\times = U' U^{-1}`$). The exact conserved budgets are $`E = l\int G'^2 + I_t\varepsilon^2\int F'^2`$, $`P_z = l\int G'^2 - I_t\varepsilon^2\int F'^2`$, $`P_x = P_y = 0`$, $`\mathbf{Q} = \mathbf{0}`$ (with $`P_z = 0`$ whenever $`2\int G'^2 = H\varepsilon^2\int F'^2`$). At $`[\varepsilon^3]`$, the two outgoing front transverse charges (complexified in the 1–2 plane) and central orientation tilt $`B_*`$ satisfy $`Q_R = I_t B_* - i l\int G' e^{iG} B_R\,du`$, $`Q_L = I_t B_* + i l\int f'\overline{h}_L\,dv`$, and $`B_* = \frac{i}{H}(\int G' e^{iG} B_R - \int f'\overline{h}_L)`$. Under $`G \mapsto \delta G`$, all lower terms up to total degree 5 vanish identically, so order $`\delta^2\varepsilon^3`$ is the **first order at which the coefficient can be nonzero** (vanishing at the tuned duration $`L_0`$ of part 2 where $`\mathcal{K}(L_0) = 0`$) for both full-$`x`$-period transverse half-line charge separation and $`B_*`$, yielding:*

```math
[\delta^2] B_* = \frac{\mathcal{K}}{H}, \qquad [\delta^2] Q_L = -[\delta^2] Q_R = \frac{l}{2}\,\mathcal{K}, \qquad \bigl[\delta^2\varepsilon^3\bigr]\int_{ -\infty }^{ +\infty } \overline{j^z_1}(t, z_0)\,dt = -\frac{l}{2}\,\mathcal{K}, \qquad \mathcal{K} = \frac{1}{2\pi}\int \kappa\,\mathrm{Im}\,B(\kappa)\,\lvert\widehat{G}(\kappa)\rvert^2\,d\kappa,
```

   *where $`B_*`$ is a static central rotation around axis 1 (measurable relative to untouched outer background, NOT a local charge density), $`Q_L, Q_R`$ are opposite integral charges carried by the receding fronts (invisible to delayed singletons, which each have zero integral charge), and the central local charge density vanishes at late time.*
2. *(Fixed-budget duration sign reversal and necessity of the secondary 2nd-harmonic longitude $`Y`$.) At small $`\kappa`$, $`Y_\kappa = -i\kappa D_- f F/(\mu H) + O(\kappa^2)`$ gives*

```math
\lim_{\kappa \to 0} \frac{\mathrm{Im}\,B(\kappa)}{\kappa} = \frac{I}{4 H}\,\frac{1 - (1 + 3 a) p^2 - a p^4}{p^2(1 + a p^2)},
```

   *which is strictly positive for all $`\alpha \ge 0`$ whenever $`p`$ is below the threshold (e.g., $`p = 2/5`$; exact crossover $`p = 1`$ at $`\alpha = 0`$), whereas Theorem 3.1(2) ensures $`\kappa\,\mathrm{Im}\,B(\kappa) < 0`$ at large $`\lvert\kappa\rvert`$ for every $`\alpha \ge 0`$ and nonnegative $`F \not\equiv 0`$. Scaling $`G_L(u) = \sqrt{L}\,G(u/L)`$ preserves $`\int G_L'^2 = \int G'^2`$ — hence preserves **every** conserved total $`E, P_z, P_x = P_y = 0, \mathbf{Q} = \mathbf{0}`$ without reversing either input — while sweeping $`\mathcal{K}(L)`$ continuously from strictly negative ($`L`$ small) through a zero $`L_0`$ (where the 3rd-harmonic tail remains nonzero) to strictly positive ($`L`$ large). Freezing/omitting the secondary 2nd-harmonic longitude $`Y`$ collapses $`\mathcal{K}`$ to the $`L`$-independent negative constant $`-(1 + a) I J/(4 H)`$, destroying sign reversal and breaking the $`\alpha = 0`$ high-frequency cancellation.*
3. *(Non-perturbative $`L^1`$ charge-modulus window bound.) At **arbitrary finite amplitude** (no small-amplitude expansion), $`A \le S I`$ gives $`\lvert\Pi\rvert^2 \le 4 K(\mathcal{E} + F_\alpha(1))`$ for $`K = \mathcal{E} - [F_\alpha(S) - F_\alpha(1)]`$, and the antipodal length floor $`\langle F_\alpha(S) - F_\alpha(1)\rangle_x \ge F_\alpha(H) - F_\alpha(1)`$ yields on any interval of length $`L`$ at every smooth time $`t`$:*

```math
\int_{\mathrm{win}} \overline{\lvert\mathbf{q}\rvert}\,dz \le 2\sqrt{E\bigl[E + L F_\alpha(H)\bigr]},
```

   *where $`E`$ is the finite excess energy. Consequently, the spatial average of $`\overline{\lvert\mathbf{q}\rvert}`$ on any growing central region between receding fronts vanishes at rate $`O(L^{-1/2}) \to 0`$ (excluding uniform central charge fill even for sign-alternating observables, while permitting static orientation tilt and leaving finite-width nonlinear remnants open).*
4. *(Self-contained helical $`\mathbb{Z}_2`$ two-front parity obstruction.) On a static helical map $`N_0 = (\sin\theta(x)\cos k_0 y, \sin\theta(x)\sin k_0 y, \cos\theta(x))`$ ($`\theta_x > 0, \theta(x + \ell) = \theta(x) + \pi, \theta(0) = 0`$), suppose unlinked smooth compact antipode-preserving zero-$`(Q_3, P_x)`$ inputs evolve smoothly into two pure lightlike helical fronts $`R_3(F_i(s)) N_0(x + G_i(s), y)`$ ($`s = t \pm z`$) sharing a common constant middle map with no other contributions to $`Q_3, P_x`$. Exact lightlike balances $`\bar{q}_3 = I_\phi F_i', \bar{P}_x = -I_x G_i'`$ ($`I_\phi, I_x > 0`$) force $`F_L = -F_R = \pi n`$ and $`G_L = -G_R = \ell m`$ ($`n, m \in \mathbb{Z}`$, forbidding arbitrarily small continuous pure-two-front separation). Closing $`[0, \ell] \times S^1_z`$ via antipodal boundary disks yields a smooth-homotopy-invariant $`\mathbb{Z}_2`$ degree parity forcing*

```math
m + n \equiv 0 \pmod{2},
```

   *so odd $`n`$ requires odd $`m`$ and an orientation-reversed middle map $`(N_{01}, N_{02}, -N_{03})`$, with Cauchy work floor $`(I_x\ell^2 m^2 + I_\phi\pi^2 n^2)/L_i`$ on each front of support $`L_i`$ (this topological obstruction neither asserts existence of such two-front scattering nor implies charge quantization for general multi-mode evolutions).*

### Tier II — Primary-Verified Data Tables (Package 231)

#### Table 3. Package 231: Protected-Collision Orientation Memory $`\mathcal{K}`$, Opposite Outgoing Front Charges, and Third-Harmonic Amplitudes (`waves.json`, $`p = 0.4, J = 1.316155516, I = 0.704504645, \kappa_0 = 0.525225731`$; finest quadrature $`(48, 32)`$)

| $`\alpha`$ & Width $`L`$ (`packet_231/raw/waves.json`) | Memory Integral $`\mathcal{K}`$ | Central Tilt $`[\delta^2] B_*`$ | Outgoing Charges $`[\delta^2] Q_L`$ / $`[\delta^2] Q_R`$ | Whole-Line Oscillation Amp | Central $`t^{-1/2}`$ Envelope Coeff |
|---|---|---|---|---|---|
| $`\alpha = 0`$, $`L = 0.25`$ | `-0.0012709892` | `-0.0010956804` | `-0.0005900419` / `+0.0005900419` | `0.0078816844` | `0.0032226794` |
| $`\alpha = 0`$, $`L = 1`$ | `-0.0180435283` | `-0.0155547658` | `-0.0083764977` / `+0.0083764977` | `0.0595376216` | `0.0243438656` |
| $`\alpha = 0`$, $`L = 4`$ | `-0.1741125035` | `-0.1500969858` | `-0.0808297005` / `+0.0808297005` | `0.1835115478` | `0.0750345805` |
| $`\alpha = 0`$, $`L = 16`$ | `-0.0023280967` | `-0.0020069799` | `-0.0010807917` / `+0.0010807917` | `5.4038e-06` | `2.2095e-06` |
| $`\alpha = 0`$, $`L = 64`$ | `+1.3572712045` | `+1.1700613832` | `+0.6300973383` / `-0.6300973383` | `1.0425e-10` | `4.2625e-11` |
| $`\alpha = 0`$, $`L = 256`$ | `+1.0618022471` | `+0.9153467647` | `+0.4929293184` / `-0.4929293184` | `4.3928e-15` | `1.7961e-15` |
| $`\alpha = 0`$, root $`L_0 = 16.03075176`$ | freq `-2.777e-15` | time `9.798e-15` | sign-reversal zero | $`\lvert Z(k_*)\rvert = `$ `3.8138e-06` | 3rd harmonic nonzero |
| $`\alpha = 0.04`$, $`L = 0.25`$ | `-0.0196508383` | `-0.0169403778` | `-0.0091747279` / `+0.0091747279` | `0.0078189275` | `0.0031970192` |
| $`\alpha = 0.04`$, $`L = 1`$ | `-0.0362811117` | `-0.0312768204` | `-0.0169391923` / `+0.0169391923` | `0.0590635608` | `0.0241500307` |
| $`\alpha = 0.04`$, $`L = 4`$ | `-0.1900724054` | `-0.1638555219` | `-0.0887424030` / `+0.0887424030` | `0.1820503602` | `0.0744371272` |
| $`\alpha = 0.04`$, $`L = 16`$ | `-0.0118784552` | `-0.0102400475` | `-0.0055459005` / `+0.0055459005` | `5.3608e-06` | `2.1919e-06` |
| $`\alpha = 0.04`$, $`L = 64`$ | `+1.2761774569` | `+1.1001529801` | `+0.5958311198` / `-0.5958311198` | `1.0342e-10` | `4.2286e-11` |
| $`\alpha = 0.04`$, $`L = 256`$ | `+0.9984012307` | `+0.8606907161` | `+0.4661409117` / `-0.4661409117` | `4.3578e-15` | `1.7818e-15` |
| $`\alpha = 0.04`$, root $`L_0 = 16.15858081`$ | freq `-8.619e-13` | time `-8.512e-13` | sign-reversal zero | $`\lvert Z(k_*)\rvert = `$ `3.6277e-06` | 3rd harmonic nonzero |

#### Table 4. Package 231: Spectral vs. Retarded-Bessel Cross-Check (`waves.json` & `retarded.json`), Frozen-$`Y`$ Distortion, Input Sign Flips, and Zero-Group-Velocity Point $`\kappa_0 = \sqrt{\nu}`$

| Case / Cross-Check (`packet_231/raw/`) | $`\alpha`$ & Width $`L`$ or $`\kappa_0`$ | Spectral Refinements ($`24\to 48`$ / $`Q: 16\to 32`$) | Retarded Time ($`64\to 128`$) & Method Diff | Frozen-$`Y`$ Value (`direct`) or $`K`$ Error | Direct Triangle / Parity Check |
|---|---|---|---|---|---|
| cross-check $`L = 0.25`$ | $`\alpha = 0`$ | `2.472e-17` / `2.168e-19` | `2.082e-15` / `1.496e-16` | `-0.1998357058` | mixed `+0.1985647166` |
| cross-check $`L = 1`$ | $`\alpha = 0`$ | `3.469e-18` / `6.939e-18` | `1.360e-15` / `4.684e-16` | `-0.1998357058` | mixed `+0.1817921775` |
| cross-check $`L = 4`$ | $`\alpha = 0`$ | `0` / `0` | `5.745e-15` / `4.358e-15` | `-0.1998357058` | mixed `+0.0257232023` |
| cross-check $`L = 16`$ | $`\alpha = 0`$ | `2.489e-16` / `5.291e-17` | `8.826e-15` / `1.087e-14` | `-0.1998357058` | mixed `+0.1975076092` |
| cross-check $`L = 64`$ | $`\alpha = 0`$ | `6.661e-16` / `4.441e-16` | `1.510e-14` / `3.664e-14` | `-0.1998357058` | mixed `+1.5571069103` |
| cross-check $`L = 256`$ | $`\alpha = 0`$ | `2.220e-16` / `6.661e-16` | `2.931e-13` / `5.662e-14` | `-0.1998357058` | mixed `+1.2616379529` |
| parity flips (`retarded.json`, $`n = 64`$) | $`\alpha = 0`$, $`L = 4`$ | $`F \mapsto -F`$: `+0.1741125035` | $`G \mapsto -G`$: `-0.1741125035` | direct `+0.1998357058` | odd in $`F`$, even in $`G`$ |
| $`\kappa_0`$ transfer (`waves.json`) | $`\alpha = 0`$, $`\kappa_0 = 0.525225731`$ | $`B = (-0.0256328425, -0.0312925285)`$ | $`K = (+0.0256328425, -0.0046452206)`$ | no-$`Y`$ err `0.0743339512` | tri err `1.255e-15` |
| cross-check $`L = 0.25`$ | $`\alpha = 0.04`$ | `1.527e-16` / `1.388e-17` | `1.638e-15` / `4.441e-16` | `-0.2156881857` | mixed `+0.1960373474` |
| cross-check $`L = 1`$ | $`\alpha = 0.04`$ | `4.163e-17` / `1.388e-17` | `9.437e-16` / `6.800e-16` | `-0.2156881857` | mixed `+0.1794070740` |
| cross-check $`L = 4`$ | $`\alpha = 0.04`$ | `5.551e-17` / `5.551e-17` | `6.051e-15` / `4.552e-15` | `-0.2156881857` | mixed `+0.0256157803` |
| cross-check $`L = 16`$ | $`\alpha = 0.04`$ | `4.198e-16` / `6.418e-17` | `8.660e-15` / `1.024e-14` | `-0.2156881857` | mixed `+0.2038097305` |
| cross-check $`L = 64`$ | $`\alpha = 0.04`$ | `2.220e-16` / `4.441e-16` | `1.621e-14` / `3.642e-14` | `-0.2156881857` | mixed `+1.4918656426` |
| cross-check $`L = 256`$ | $`\alpha = 0.04`$ | `4.441e-16` / `3.331e-16` | `2.913e-13` / `6.017e-14` | `-0.2156881857` | mixed `+1.2140894164` |
| parity flips (`retarded.json`, $`n = 64`$) | $`\alpha = 0.04`$, $`L = 4`$ | $`F \mapsto -F`$: `+0.1900724054` | $`G \mapsto -G`$: `-0.1900724054` | direct `+0.2156881857` | odd in $`F`$, even in $`G`$ |
| $`\kappa_0`$ transfer (`waves.json`) | $`\alpha = 0.04`$, $`\kappa_0 = 0.525225731`$ | $`B = (-0.0256000233, -0.0383916857)`$ | $`K = (+0.0256198914, +0.0019801475)`$ | no-$`Y`$ err `0.0750074912` | tri err `1.239e-15` |

---

<a id="p232"></a>
## 4. Triangular-Column Half-Shift No-Go, Relaxed Neutral-Seed Charge Transfer, and Autonomous Three-Channel Resonant Closure (Package 232)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Triangular-Column Pure-Shift No-Go, Relaxed 4th-Order Mixed Lagrangian, Long-Wave Neutral-Seed Charge and Energy Transfer, and Center-Plane Flux Identity).**
*Consider the unmodified action on the degree-two static triangular-lattice column $`m = m_\alpha`$ (periods $`a_1 = 1, a_2 = e^{i\pi/3}`$, open axis $`z`$, transverse area average $`\langle\cdot\rangle`$, zero transverse Bloch phase, sufficiently small fixed $`\alpha > 0`$) with right-handed half-turn axes $`e_1, e_2, e_3`$ ($`Z_i = e_i \times m`$) and static kinetic metric $`K = 2 D F'_\alpha(D)(I + m_x m_x^{\mathsf{T}} + m_y m_y^{\mathsf{T}})^{-1}`$ ($`\langle Z_i K Z_j\rangle = I\delta_{ij}`$, $`\langle m_i K m_j\rangle = T\delta_{ij}`$, $`\langle Z_i K m_j\rangle = 0`$; at $`\alpha = 0`$, $`I = 2/3, T = 8\pi/\mathrm{Im}\,\tau`$):*
1. *(Spectral structure and exact pure-shift no-go.) At zero transverse phase, the static transverse operator has exactly five zero modes (two inversion-odd translations in the trivial half-shift character and three inversion-even rotations in the three distinct nontrivial half-shift characters), three lifted conformal modes with gap squared $`4\alpha\langle j^2\rangle + O(\alpha^2)`$ ($`j = m\cdot(m_x \times m_y)`$ at $`\alpha = 0`$), and all remaining levels uniformly separated down to $`\alpha = 0`$; longitudinal dispersion adds $`+k_z^2`$ uniformly. Any single unidirectional wave $`U(u) m(x + X(u), y)`$ is exact ($`D = D[m] \ge 1`$). Colliding **two pure shifts** (zero internal inputs) preserves **both** half-shift symmetries nonlinearly by uniqueness on the smooth interval (even when higher harmonics and shape deformations are excited), forcing the averaged Noether vector current $`J^\mu = \langle N \times \mathcal{L}_{N_\mu}\rangle = \mathbf{0}`$ identically on every slice; cubic translation-rotation-rotation vertices vanish by inversion.*
2. *(Relaxed 4th-order mixed Lagrangian and certified $`\alpha \downarrow 0`$ coupling limits.) Allowing full smooth orthogonal cell relaxation $`Y \perp`$ the five zeros, define $`I_i(s)`$ as the rotational inertia along stationary strained columns $`((1 + s) m_x, m_y)`$ and $`K_i^\perp`$ as the second derivative of mean static energy along twisted columns $`(m_x + B Z_i, m_y)`$ (both smoothly solvable by the implicit function theorem because the preserved symmetry sectors have zero kernel even at $`\alpha = 0`$, with $`K_i^\perp = O(\alpha)`$ from the holomorphic twist branch). Eliminating $`Y`$ stationarily yields the exact 4th-order mixed Lagrangian (for $`X`$ along $`x`$):*

```math
-\frac{1}{4} I'_i (dX \cdot dX)(d\theta_i \cdot d\theta_i) + \frac{1}{2}(I - K_i^\perp)(dX \cdot d\theta_i)^2 \quad \Longleftrightarrow \quad 2 I\bigl\{g h\,A \cdot C B_* + g^2 B_* \cdot D^* B_* + h^2 A \cdot D^* A\bigr\},
```

   *with $`g = X_u, h = X_v, A = \theta_u, B_* = \theta_v`$, $`D_i^* = 1 - K_i^\perp/I`$, and $`C_i = 2(D_i^* - I'_i/I)`$. For smooth compact slow-profile inputs depending on $`\lambda u, \lambda v`$ at fixed small $`\alpha > 0`$, iterative elimination of $`(\partial_t^2 - \partial_z^2 + L_\perp) Y = S`$ ($`L_\perp \ge \delta_\alpha > 0`$) with $`O(1/\lambda)`$ energy bounds justifies this Lagrangian as the exact amplitude-derivative coefficient up to $`O_\alpha(\lambda^4)`$ (with super-polynomial decay of quadratic massive remainders away from overlap). Reflection across side 1 enforces $`D_2^* = D_3^* = D_*`$ and $`C_2 = C_3 = C`$; conformal $`\sum I_i(s) = 2`$ gives $`I'_2 = I'_3 = -I'_1/2`$ and $`\lim_{\alpha\downarrow 0}(C_1 + C_2 + C_3) = 6`$. From $`-0.411 < I'_1 < -0.409`$,*

```math
\lim_{\alpha \downarrow 0} C = 2 + \frac{3}{2} I'_1 \in (1.383, 1.387), \qquad \lim_{\alpha \downarrow 0} C_1 = 2 - 3 I'_1 > 3,
```

   *so all three channels are open for small $`\alpha > 0`$ (with axis 1 more strongly coupled; omitting the metric term $`2 D^*`$ flips $`C_2, C_3`$ negative).*
3. *(Separated neutral-seed charge and energy transfer, center-plane flux, and small finite data.) Collide separated exact zero-charge neutral inputs $`X_R = r f(\lambda u), X_L = l f(\lambda v)`$, $`\boldsymbol{\theta}_R = b p F(\lambda u), \boldsymbol{\theta}_L = b q F(\lambda v)`$ ($`p = e_2 + \kappa e_3, q = e_2 - \kappa e_3, F = f + \sigma f'`$, $`J = \int f'^2, H = \int f''^2, J_F = J + \sigma^2 H`$), with exact conserved totals $`E_{R,L} = \lambda[T(r^2, l^2) J + I b^2(1 + \kappa^2) J_F]`$, $`P_z = E_R - E_L`$ ($`P_z = 0`$ at $`r = l`$), $`P_x = P_y = 0, \mathbf{Q} = \mathbf{0}`$. Integrating the cubic angle equation gives $`\delta a = -\frac{C}{2} g B - D_* a_u\int h^2`$ and $`\delta d = -\frac{C}{2} h A - D_* d_v\int g^2`$ ($`A = r b\lambda J p, B = l b\lambda J q`$). At mixed order $`(2, 2)`$ in shifts and seeds, massive remainders and central plateau jumps vanish up to $`O_\alpha(\lambda^4)`$, the delay term $`D_*`$ cancels identically in both the outgoing loop integral and the center-plane flux $`Q_{R,1}^{(2,2)} = \frac{I}{2}\int[\theta \times M^z d\theta]_1^{(2,2)}(t, 0)\,dt`$ (with $`M^z dw = (1 + C g h)(w_u - w_v) + 2 D_*(h^2 w_u - g^2 w_v)`$), and the separated outgoing waves carry:*

```math
Q_R^{(2,2)} = -Q_L^{(2,2)} = -I C\kappa\,r l b^2\lambda^2 J^2 e_1 + O_\alpha\bigl((\lvert r\rvert + \lvert l\rvert)^2 b^2\lambda^4\bigr), \qquad \delta E_{\mathrm{rot},R}^{(2,2)} = \delta E_{\mathrm{rot},L}^{(2,2)} = -I C\sigma(1 - \kappa^2)\,r l b^2\lambda^3 J H + O_\alpha\bigl((\lvert r\rvert + \lvert l\rvert)^2 b^2\lambda^5\bigr),
```

   *balanced by opposite shift-energy recoil $`-\delta E_{\mathrm{rot}}^{(2,2)}`$ on the exact linear cone $`\omega^2 = k_z^2`$. Flipping $`\kappa`$ reverses the charge sign at fixed budgets; $`\kappa = 0`$ transfers energy with zero $`e_1`$-charge; $`\sigma = 0`$ transfers charge with zero leading energy exchange; $`0 < \lvert\kappa\rvert < 1, \sigma < 0, r = l`$ gives positive energy gain to both rotational exits alongside opposite vector charges. Using the finite-amplitude rotational readout $`\int \lvert J^t\rvert^2 / I\,dz`$ on each outgoing half-line (which equals the exact rotational energy on unidirectional soft waves and vanishes identically at $`b = 0`$ by half-shift symmetry, whereas pure-$`r^4`$ massive shift-shift radiation is $`b`$-independent), because pure-$`b^2`$ contributions vanish identically and both observables are even in $`b`$ and $`r = l`$, choosing sufficiently small $`r \neq 0`$ and then $`0 < \lvert b\rvert \ll \lvert r\rvert`$ at fixed small $`\lambda`$ continues both nonzero signs to genuine finite-amplitude Cauchy data on a fixed slow interval (vanishing continuously as $`b \to 0`$; no static central remnant and no long-time saturation are claimed).*

**Theorem 4.2 (Autonomous Three-Channel Resonant Amplitude Reduction: Half-Space vs. Fast-Window Dichotomy, Circular-Polarization Closure, Exact Depletion, and Single-Seed $`O(\delta^6)`$ Splitting).**
*Consider the autonomous five-wave complex-amplitude resonant system with $`0 < v < 1, s > 0`$, unit vectors $`E_1 = (1, \sqrt{3})/2, E_2 = (1, -\sqrt{3})/2, E_3 = (-1, 0)`$, $`K(A) = \bigl(\begin{smallmatrix} A_1 & A_2 \\ A_2 & -A_1 \end{smallmatrix}\bigr)`$, and the symmetric action-conserving bilinear form $`S(X, Y) = (X_1 Y_1 - X_2 Y_2,\, X_1 Y_2 + X_2 Y_1)^{\mathsf{T}} = K(X)\,\mathrm{diag}(1, -1)\,Y`$ (**stated strictly as a self-contained resonant amplitude reduction; neither its quantitative validity nor its continuation to finite $`\alpha`$ in the full 3+1D PDE is asserted here**):*

```math
(\partial_t + \partial_z) X = -K(A)\bar{Y}, \quad (\partial_t - \partial_z) Y = -K(A)\bar{X}, \quad (\partial_t + v\partial_z) B_j = 2 s(E_j^{\mathsf{T}} A)\bar{D}_j, \quad (\partial_t - v\partial_z) D_j = 2 s(E_j^{\mathsf{T}} A)\bar{B}_j, \quad A_t = S(X, Y) - 2 s\sum_{j=1}^3 E_j B_j D_j.
```

1. *(Half-space vs. fast-window dichotomy and growing-mode norm bound.) When localized sources separate into fast-carrier packets of charges $`q_R, q_L`$ (speeds $`\pm v`$) and soft angular compensation fronts (speeds $`\pm 1`$, each receiving $`-(q_R + q_L)/2`$ from zero initial charge), the half-space integrals obey $`Q_R^{\mathrm{half}} = (q_R - q_L)/2 = -Q_L^{\mathrm{half}}`$, so opposite half-space charges do **not** require two oppositely charged fast packets. For equal-rate growing modes with triangular sum $`k_1 + k_2 + k_3 = 0`$ ($`k_j = k e^{i\theta_j}`$), the half-difference per action along axis $`ij`$ equals $`\xi\cos[(\theta_j - \theta_i)/2]\sin[(\arg C_j - \theta_j/2) - (\arg C_i - \theta_i/2)]`$, whose full antisymmetric vector norm per action is bounded above by $`1/2`$ at triple coupling equality.*
2. *(Exact nonlinear three-channel circular-polarization closure and depletion solution.) For $`\chi = \pm 1`$, setting $`u = (1, i\chi)/\sqrt{2}`$ (so $`S(u, u) = K(u)\bar{u} = \sqrt{2}\,u`$ identically), $`c = (1, 1, 1)/\sqrt{3}`$, $`d_j = \sqrt{2}(E_j^{\mathsf{T}} u) c_j`$, and $`(X, Y, A, B, D) = (x u, y u, a u, b c, h d)`$ with real scalars $`(x, y, a, b, h)`$ closes the full back-reacting three-channel system identically onto $`(\partial_t + \partial_z) x = -\sqrt{2}\,a y`$, $`(\partial_t - \partial_z) y = -\sqrt{2}\,a x`$, $`(\partial_t + v\partial_z) b = \sqrt{2}\,s a h`$, $`(\partial_t - v\partial_z) h = \sqrt{2}\,s a b`$, $`a_t = \sqrt{2}(x y - s b h)`$, with exact conserved quantities $`\int(a^2 + x^2 + b^2)`$, $`\int(a^2 + y^2 + h^2)`$, $`\int(x^2 - y^2)`$, $`\int(b^2 - h^2)`$. In cyclic axes $`(23, 31, 12)`$, the charge $`\mathrm{Im}(\bar{W} \times W)`$ vanishes identically on $`c`$ and equals $`n = -\chi(1, 1, 1)/\sqrt{3}`$ on $`d`$, so $`q_R \equiv \mathbf{0}`$ and $`q_L = n\int h^2`$ for all time (achieving the $`1/2`$ norm bound when $`\int b^2 = \int h^2`$). At $`s = v, x = y = 0`$, the explicit profile $`H = \cosh z + e^{vt}, (a, b, h) = (1, e^{(vt+z)/2}, e^{(vt-z)/2})/(\sqrt{2} H)`$ solves the depletion system identically, transferring unit layer norm to unit $`b, h`$ norms with $`q_L = n`$ and soft compensations $`-n/2`$ on each side (nonvanishing past tails; not zero-seed creation).*
3. *(Single neutral seed $`O(\delta^6)`$ splitting.) Starting from zero-momentum neutral inputs $`x = \delta f(z - t), y = \delta Y f(z + t), b = \delta\rho f(z - v(t - t_0))`$ ($`Y = \sqrt{1 + v\rho^2}`$, zero $`a, h`$ and zero angular input, with $`v t_0 > 2\pi + v\pi`$ for $`\mathrm{supp}\,f \subset [-\pi, \pi]`$), exact characteristic integration gives $`a_2(z) = \sqrt{2} Y(f * f)(2z)`$, $`h_3(w) = \frac{s\rho Y}{v}((f * f) * \tilde{f})(w - v t_0)`$ ($`w = z + vt`$, $`\tilde{f}(s) = f(-s)`$, simplifying to $`f * f * f`$ for even $`f`$ and sharing the exact same $`L^2`$ norm $`\int((f * f) * \tilde{f})^2\,dw = \int(f * f * f)^2\,dw`$ for general $`f`$ by Plancherel), and separated half-space charge*

```math
Q_R^{\mathrm{half}} = -\frac{1}{2} n\,\delta^6\left(\frac{s\rho Y}{v}\right)^2\int (f * f * f)^2\,dw + O(\delta^8),
```

   *with opposite sign on the left and sign flip under $`\chi \mapsto -\chi`$ (strictly within the resonant reduction; late-time saturation is not extended beyond $`O(\delta^6)`$).*

### Tier II — Primary-Verified Data Tables (Package 232)

#### Table 5. Package 232: Triangular-Cell Relaxed Coupling Limits (`cell.json`, $`N = 16, 32, 64`$) and Center-Plane Flux Convergence & Sign/Omission Controls (`pulse.json`, $`\kappa = 0.5, \sigma = -0.25, l = 1, b = 1, N = 32..1024`$)

| Certificate / Grid (`packet_232/raw/`) | $`I'_1`$ or Center Flux $`Q_{\mathrm{flux}}`$ | $`I'_2 = I'_3`$ or $`\lvert Q_{\mathrm{flux}} - Q_R\rvert`$ | $`C_1`$ or Wrong-Sign $`D_*`$ Control | $`C_2 = C_3`$ or Omitted Explicit Current | Omitted-Metric $`C_2`$ or $`\min R`$ |
|---|---|---|---|---|---|
| `cell.json` $`N = 16`$ | `-0.41001324508` | `+0.20500662254` | `3.2300397352` | `1.3849801324` / `1.3849801324` | omit `-0.6150198676`, $`\min R = 0.924910268`$ |
| `cell.json` $`N = 32`$ | `-0.41001324521` | `+0.20500662261` | `3.2300397356` | `1.3849801322` / `1.3849801322` | omit `-0.6150198678`, $`\min R = 0.921829039`$ |
| `cell.json` $`N = 64`$ | `-0.41001324521` | `+0.20500662261` | `3.2300397356` | `1.3849801322` / `1.3849801322` | omit `-0.6150198678`, $`\min R = 0.920698278`$ |
| `pulse.json` flux $`N = 32`$ | `-1.1571042025` | `2.8879e-03` | `-1.7435256808` | `-1.2472694175` | exit $`Q_R = `$ `-1.1599921414` |
| `pulse.json` flux $`N = 64`$ | `-1.1597844219` | `2.0772e-04` | `-1.7479111145` | `-1.2502118221` | exit $`Q_R = `$ `-1.1599921414` |
| `pulse.json` flux $`N = 128`$ | `-1.1599790822` | `1.3059e-05` | `-1.7481057749` | `-1.2504064824` | exit $`Q_R = `$ `-1.1599921414` |
| `pulse.json` flux $`N = 256`$ | `-1.1599913240` | `8.1742e-07` | `-1.7481180166` | `-1.2504187242` | exit $`Q_R = `$ `-1.1599921414` |
| `pulse.json` flux $`N = 512`$ | `-1.1599920903` | `5.1108e-08` | `-1.7481187830` | `-1.2504194905` | exit $`Q_R = `$ `-1.1599921414` |
| `pulse.json` flux $`N = 1024`$ | `-1.1599921382` | `3.1946e-09` | `-1.7481188309` | `-1.2504195384` | exit $`Q_R = `$ `-1.1599921414` |

#### Table 6. Package 232: Separated Outgoing Charge & Rotational-Energy Knobs (`pulse.json`, $`N = 1024`$, 15 cases) and Autonomous Three-Channel Resonant Closure & Convolution Cross-Check (`circular.json`, $`s = v = 2/3`$)

| Parameters (`packet_232/raw/`) | Right / Left Charge $`Q_R / Q_L`$ or Closure $`D_j`$ | Right Rotational $`\Delta E_{\mathrm{rot},R}`$ or Convolution | Right Shift $`\Delta E_{\mathrm{shift},R}`$ or Fast Left | Left Rotational $`\Delta E_{\mathrm{rot},L}`$ or Angular / Side | Center Flux or Net Left & Residual |
|---|---|---|---|---|---|
| `pulse` $`(\kappa, \sigma, l, b) = (0.5, -0.25, 1, 1)`$ | `-1.1599921414` / `+1.1599921414` | `+1.9885579567` | `-1.9885579567` | `+1.9885579567` | `-1.1599921382` |
| `pulse` $`(\kappa, \sigma, l, b) = (0.5, 0, 1, 1)`$ | `-1.1599921414` / `+1.1599921414` | `-4.580e-16` | `-1.619e-16` | `-4.580e-16` | `-1.1599921414` |
| `pulse` $`(\kappa, \sigma, l, b) = (0.5, 0.25, 1, 1)`$ | `-1.1599921414` / `+1.1599921414` | `-1.9885579567` | `+1.9885579567` | `-1.9885579567` | `-1.1599921446` |
| `pulse` $`(\kappa, \sigma, l, b) = (-0.5, -0.25, 1, 1)`$ | `+1.1599921414` / `-1.1599921414` | `+1.9885579567` | `-1.9885579567` | `+1.9885579567` | `+1.1599921382` |
| `pulse` $`(\kappa, \sigma, l, b) = (-0.5, 0, 1, 1)`$ | `+1.1599921414` / `-1.1599921414` | `-4.580e-16` | `-1.619e-16` | `-4.580e-16` | `+1.1599921414` |
| `pulse` $`(\kappa, \sigma, l, b) = (-0.5, 0.25, 1, 1)`$ | `+1.1599921414` / `-1.1599921414` | `-1.9885579567` | `+1.9885579567` | `-1.9885579567` | `+1.1599921446` |
| `pulse` $`(\kappa, \sigma, l, b) = (0, -0.25, 1, 1)`$ | `0` / `0` | `+2.6514106089` | `-2.6514106089` | `+2.6514106089` | `0` |
| `pulse` $`(\kappa, \sigma, l, b) = (0, 0, 1, 1)`$ | `0` / `0` | `-3.539e-16` | `-4.210e-16` | `-3.539e-16` | `0` |
| `pulse` $`(\kappa, \sigma, l, b) = (0, 0.25, 1, 1)`$ | `0` / `0` | `-2.6514106089` | `+2.6514106089` | `-2.6514106089` | `0` |
| `pulse` $`(\kappa, \sigma, l, b) = (1, -0.25, 1, 1)`$ | `-2.3199842828` / `+2.3199842828` | `7.401e-16` | `-5.274e-16` | `7.401e-16` | `-2.3199842764` |
| `pulse` $`(\kappa, \sigma, l, b) = (1, 0, 1, 1)`$ | `-2.3199842828` / `+2.3199842828` | `-3.539e-16` | `-2.660e-16` | `-3.539e-16` | `-2.3199842828` |
| `pulse` $`(\kappa, \sigma, l, b) = (1, 0.25, 1, 1)`$ | `-2.3199842828` / `+2.3199842828` | `-1.628e-15` | `-5.274e-16` | `-1.628e-15` | `-2.3199842892` |
| `pulse` $`(\kappa, \sigma, l, b) = (0.5, -0.25, -1, 1)`$ | `+1.1599921414` / `-1.1599921414` | `-1.9885579567` | `+1.9885579567` | `-1.9885579567` | `+1.1599921442` |
| `pulse` $`(\kappa, \sigma, l, b) = (0.5, -0.25, 0, 1)`$ | `0` / `0` | `0` | `-2.961e-16` | `2.961e-16` | `1.4875e-09` |
| `pulse` $`(\kappa, \sigma, l, b) = (0.5, -0.25, 1, 0)`$ | `0` / `0` | `0` | `0` | `0` | `0` |
| `circular` closure $`\chi = +1`$ | $`B = (0, 0, 0)`$, $`D_j = `$ `-0.57735026919` | str `0.94280904158` | $`K = `$ `2.220e-16` | proj `2.221e-16` | decay `4.179e-17` |
| `circular` closure $`\chi = -1`$ | $`B = (0, 0, 0)`$, $`D_j = `$ `+0.57735026919` | str `0.94280904158` | $`K = `$ `2.220e-16` | proj `2.221e-16` | decay `4.179e-17` |
| `circular` $`N = 32, \rho = 1`$ | peak `1.5181198909` | `3.9592098932` | `3.9592098932` | `-1.9796049466` | net `1.9796049466`, err `1.153e-10` |
| `circular` $`N = 32, \rho = 0.25`$ | peak `0.3000447885` | `0.1546566365` | `0.1546566365` | `-0.0773283182` | net `0.0773283182`, err `2.278e-11` |
| `circular` $`N = 32, \rho = 0`$ | neutral ctrl | `0` | `0` | `0` | net `0`, err `0` |
| `circular` $`N = 64, \rho = 1`$ | peak `1.5181198909` | `3.9592098932` | `3.9592098932` | `-1.9796049466` | net `1.9796049466`, err `3.247e-15` |
| `circular` $`N = 64, \rho = 0.25`$ | peak `0.3000447885` | `0.1546566365` | `0.1546566365` | `-0.0773283182` | net `0.0773283182`, err `6.436e-16` |
| `circular` $`N = 64, \rho = 0`$ | neutral ctrl | `0` | `0` | `0` | net `0`, err `0` |
| `circular` $`N = 128, \rho = 1`$ | peak `1.5181198909` | `3.9592098932` | `3.9592098932` | `-1.9796049466` | net `1.9796049466`, err `4.441e-16` |
| `circular` $`N = 128, \rho = 0.25`$ | peak `0.3000447885` | `0.1546566365` | `0.1546566365` | `-0.0773283182` | net `0.0773283182`, err `1.110e-16` |
| `circular` $`N = 128, \rho = 0`$ | neutral ctrl | `0` | `0` | `0` | net `0`, err `0` |
| `circular` $`N = 256, \rho = 1`$ | peak `1.5181198909` | `3.9592098932` | `3.9592098932` | `-1.9796049466` | net `1.9796049466`, err `8.882e-16` |
| `circular` $`N = 256, \rho = 0.25`$ | peak `0.3000447885` | `0.1546566365` | `0.1546566365` | `-0.0773283182` | net `0.0773283182`, err `1.110e-16` |
| `circular` $`N = 256, \rho = 0`$ | neutral ctrl | `0` | `0` | `0` | net `0`, err `0` |

---

<a id="p233"></a>
## 5. Finite-Aperture Bloch Selection, Brillouin-Face Current-Wave Opening, Integer Certificates, and Nonlinear Null-Ray Obstructions (Package 233)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Bloch-Character Selection Rules, Aperture vs. Mask Leakage, Brillouin-Face Quadratic Current-Wave Opening, and Exact Integer-Arithmetic Certificates).**
*On the infinite periodic degree-two triangular static column $`m_\alpha`$ ($`a_1 = (1, 0), a_2 = (1/2, \sqrt{3}/2)`$, reciprocal lattice $`\Gamma`$ with $`G_i \cdot a_j = 2\pi\delta_{ij}`$, sufficiently small fixed $`\alpha > 0`$), let $`S_i V(x) = R_i^{-1} V(x + a_i/2)`$ be the half-shift operators, assigning every mode a unified label $`K = p + \nu_1 G_1 + \nu_2 G_2 \pmod{2\Gamma}`$ ($`S_i V = e^{i K\cdot a_i/2} V`$; shifts carry $`K = p`$, while rotation and conformal branches along axis $`j`$ carry $`K = p + B_j`$ with $`B_1 = G_2, B_2 = G_1, B_3 = G_1 + G_2`$):*
1. *(Exact multilinear label selection and aperture/mask distinction.) Although any nonzero finite-$`L^2(\mathbb{R}^2)`$ perturbation breaks exact half-shift invariance, the additive label rule $`K \pmod{2\Gamma}`$ holds exactly at every finite order $`n`$ (on finite time) for compactly frequency-supported canonical data in the shift branches (with vector-current component $`j`$ reading $`K + B_j + 2\Gamma`$):*
   - *(a) Narrow-band multi-order ban:* If input support $`S \subset B_\delta(0)`$, neither central internal modes nor vector current in $`\lvert p\rvert \le q_0`$ arise at order $`n`$ whenever $`n\delta + q_0 < \lvert G_2\rvert`$.
   - *(b) Open-hexagon quadratic transverse-integral ban:* Because no two points in the **open Voronoi hexagon** of $`\Gamma`$ sum to a nonzero vector of $`\Gamma`$, the **full transverse integral** of $`J^t, J^z`$ vanishes identically at orders 1 and 2 for every regular $`L^2`$ shift packet (at order 3, $`3(G_2/3) = G_2`$ removes the kinematic ban, without asserting a nonzero cubic vertex).
   - *(c) Readout window vs. preparation mask:* Applying a hard spatial window $`\chi`$ of width $`w`$ to a single zero-mean (nonzero-frequency) harmonic produces alternating-sign $`\mathrm{sinc}`$ leakage $`O(w^{-1})`$ (plus lateral flux $`\int\nabla\chi \cdot J^\perp`$), whereas a smooth Gaussian window suppresses leakage as $`e^{-\pi^2 w^2/2}`$. Conversely, multiplying a flat shift by a compact spatial mask at preparation spreads spectral support across all characters (at $`\alpha = 0`$, $`V = m_x w_1 + m_y w_2`$ injects $`\int m(\partial_x w_2 - \partial_y w_1)`$ immediately).
2. *(Brillouin-face quadratic opening of a free internal rotation wave without internal seeds.) Let $`U, V`$ be the two $`K`$-orthonormal visible shift eigenmodes continued from $`p = 0`$ to the face $`p_* = G_2/2`$ with split transverse frequencies $`\mu_h^2 > \mu_l^2 > 0`$ at $`k_z = 0`$. For $`U f(t, z)`$ and $`V g(t, z)`$, the second mixed Noether current along $`e_1`$ equals $`J^a_1 = I\partial_+^a\theta + b(U, V) f\partial_+^a g + b(V, U) g\partial_+^a f`$ ($`\partial_+^a = (\partial_t, -\partial_z)`$, $`b(U, V) = e_1 \cdot \langle U \times K V + m \times (\nabla_U K) V\rangle`$), so the shifted angle $`\psi`$ satisfies identically*

```math
I(\partial_t^2 - \partial_z^2)\psi = -B(\mu_h^2 - \mu_l^2) f g, \qquad B = \frac{b(U, V) - b(V, U)}{2}.
```

   *At $`\alpha = 0`$, $`\nabla_U K = \nabla_V K = 0`$ and $`\mu_h^2 - \mu_l^2 = 0`$, closing the source; for small $`\alpha > 0`$, both $`\lvert B\rvert`$ and $`(\mu_h^2 - \mu_l^2)/\alpha`$ are strictly positive. Directly on the Brillouin face ($`q = 0`$), difference-frequency resonance into the right-moving acoustic output obeys*

```math
\sqrt{\mu_h^2 + k^2} - k = \sqrt{\mu_l^2 + h^2} + h = L \in (\mu_l, \mu_h), \qquad k = \frac{\mu_h^2 - L^2}{2 L}, \quad h = \frac{L^2 - \mu_l^2}{2 L},
```

   *with no sum-frequency resonance, strictly positive group-velocity difference $`k/\omega_h + h/\omega_l > 0`$, and negative detuning slope $`k/\omega_h - 1 < 0`$. Shifting slightly inward at fixed small $`\alpha > 0`$ to $`p_1 = p_* - \Delta, p_2 = -p_* + \Delta`$ ($`\Delta`$ small along $`G_2`$) puts the product at $`q = p_1 - p_2 - G_2 = -2\Delta \neq 0`$ in the internal $`e_1`$-rotation character, where the negative face slope permits exact retuning of $`k`$ to satisfy the exact interior difference-frequency resonance*

```math
\omega_h(k) - \omega_l(h) = \sqrt{(k + h)^2 + \mu_1(q)^2}
```

   *(with input frequencies $`\omega_h(k)`$ and $`\omega_l(h)`$ evaluated at the shifted transverse labels $`p_1`$ and $`p_2`$, and $`\mu_1(0) = 0`$). Finite-time Cauchy data at $`-T`$ with $`N(-T) = m`$ and pure shift-branch canonical momentum packets (zero total $`\mathbf{Q}, \mathbf{P}`$, zero initial angular or lifted components) generate a strictly nonzero free internal-rotation current wave on an open set of outputs at the second mixed derivative (with zero transverse integral because $`q \neq 0`$, transverse carrier wavelength comparable to the lattice period, and no claim of a uniform $`\Delta`$-radius as $`\alpha \downarrow 0`$; persistent half-space charge splitting is not produced by this process).*
3. *(Exact $`10^{24}`$-scale integer-arithmetic certificates for face splitting, coupling, and lifted-mode curvature.) Using fixed-point integer Fourier convolution (Machin $`\pi`$, integer $`\sqrt{3}`$, explicit binomial expansion of $`R^{-k}`$ through degree 10 with $`\lVert R - 1\rVert_1 < 0.161 < 0.17`$, explicit geometric tail bounds $`< 10^{-8}`$ on $`R`$ and $`< 4\times 10^{-6}`$ on weighted series, and conservative margin $`10^{-4}`$ on $`\mathrm{link}, \mathrm{sight}, N, G_0, w, h_l, d, N_i, L_i`$ and $`10^{-2}`$ on $`M`$), exact rational corner evaluation proves at $`\alpha \downarrow 0`$:*

```math
\mathrm{link} \in [0.069146, 0.069347], \quad \mathrm{sight} \in [0.947001, 0.947202], \quad N \in [1.028221, 1.028422], \quad M \in [1.018721, 1.038722], \quad Q \in [-0.719489, -0.719237],
```

   *certifying $`0.06 < \mathrm{link} < 0.08`$, $`\mathrm{sight} > 0.9`$, $`1 < M < 1.06`$, $`-0.74 < Q < -0.70`$, nonvanishing $`\lvert B\rvert = \mathrm{link}/N \simeq 0.0673390`$, visibility $`\mathrm{sight}/\sqrt{w N} \simeq 0.906830`$, and strict level splitting $`\mu_l^2/\alpha \simeq 296.042 < \mu_h^2/\alpha \simeq 1672.832`$. At the zone center, the same exact integer convolution certifies the pair-trace quadratic curvatures $`T_x \in [74.003907, 75.145162] \subset (73, 76)`$ and $`T_y \in [-207.328503, -206.133535] \subset (-208, -205)`$; subtracting the certified acoustic parts $`(233, 234)`$ and $`(57, 58)`$ proves that the lifted-mode dispersion $`\mu_+^2(p) = \mu_+^2(0) + \alpha[(b_x + O(\alpha)) p_x^2 + (b_y + O(\alpha)) p_y^2 + O(\lvert p\rvert^4)]`$ obeys*

```math
-161 < b_x < -157, \qquad -266 < b_y < -262,
```

   *establishing $`O(\alpha)`$ quadratic anisotropy $`d_\alpha/\alpha = \lvert b_x - b_y\rvert\sin(\pi/3) + o(1) > 0`$ among the three lifted branches despite identical $`p = 0`$ gaps (negative curvature near a positive gap does NOT imply negative frequency squared; no quantitative threshold on finite $`\alpha`$ is certified).*

**Theorem 5.2 (Exact Nonlinear Null-Ray Half-Space Identity, Analytic 8-Branch Non-Degeneracy Lemma, Conditional Scattering No-Go, Joint-Limit Dephasing Law, and Moving-Cut Rigid-Profile Jump).**
*Retaining the infinite periodic triangular column $`m_\alpha`$ of Theorem 5.1:*
1. *(Exact nonlinear null-ray half-space identity.) For transversely integrated currents $`j^t, j^z`$ with vanishing lateral boundary flux and decaying linear moment $`A(t, z) = \int m \times K[m]\,P_m(N - m)\,d^2x`$, setting $`R^t = j^t - A_t`$ and $`R^z = j^z + A_z`$ (purely quadratic and higher in $`N - m`$) yields **identically** on every smooth solution:*

```math
Q_R(t) = \int_0^\infty j^t(t, z)\,dz = \frac{1}{2}\int_{-t}^\infty (j^t - A_z)(0, z)\,dz + \frac{1}{2}\int_t^\infty (j^t + A_z)(0, z)\,dz + \frac{1}{2}\sum_{\sigma=\pm 1}\int_0^t (R^z + \sigma R^t)\bigl(s, \sigma(t - s)\bigr)\,ds.
```

   *From $`Q_{\mathrm{tot}} = \mathbf{0}`$, persistent late-time half-space splitting is equivalent to a nonvanishing limit of the half-sum of the two nonlinear null-ray traces (compactly supported space-time overlap sources cannot produce persistent splitting).*
2. *(Self-contained analytic 8-branch non-degeneracy lemma.) For fixed sufficiently small $`\alpha > 0`$, lifting the four half-shift character pairs to a single rank-2 isolated low band on the **connected extended torus** $`\mathbb{R}^2/(2\Gamma)`$ (uniformly separated from higher modes by the $`\alpha = 0`$ gap) produces a globally real-analytic monic quadratic characteristic polynomial $`P_K(x)`$. For each nonzero $`B \in \Gamma/(2\Gamma)`$, the resultant $`\mathcal{R}_B(K) = \mathrm{Res}_x(P_K, P_{K+B})`$ is real-analytic on $`\mathbb{R}^2/(2\Gamma)`$; although both compared pairs share a common acoustic zero at $`K = 0`$ itself, arbitrarily close to $`K = 0`$ there exists a point where $`\mathcal{R}_B(K) \neq 0`$ (along a direction where the quadratic rotational form differs from both isotropic acoustic forms while the lifted mode remains gapped), so real-analyticity on the connected torus forces $`\mathcal{R}_B`$ to vanish only on a set of two-dimensional measure zero (and similarly the discriminant of $`P_K`$ separates the two shift branches a.e.). Folding the four sheets proves that for a.e. $`p`$, **no two of the 8 low branches with distinct half-shift characters share the same squared transverse frequency** (at $`\alpha = 0`$ the low band collapses to zero; finite $`\alpha`$ beyond the small-gap regime requires separate verification).*
3. *(Conditional scattering no-go for asymptotic half-space charge splitting.) On any finite collection of regular free bands with compact axial spectrum and bounded spectral densities whose distinct-character pairs obey $`\mu_i(p)^2 \neq \mu_j(p)^2`$ a.e. (including the full 8-branch low cluster for small $`\alpha > 0`$, extending across the four isolated mass zeros via the $`L^2_s`$ $`C/\lvert p\rvert`$ ray-trace bound), stationary-phase sign selection eliminates $`\sigma k < 0`$ on ray $`\sigma`$ and yields the dephasing factor $`\exp[-i t(\mu_i^2 - \mu_j^2)/(2\Omega)]`$ ($`\Omega = \omega + \sigma k > 0`$), driving both quadratic ray traces to zero as $`t \to \infty`$. Under the **explicit scattering hypothesis** that on each ray $`\sigma = \pm 1`$ the $`L^1_s([0, t])`$ difference between $`R^z + \sigma R^t`$ and this free quadratic form vanishes as $`t \to \infty`$ (implied by vanishing $`L^2`$ ray error of $`(Y, \nabla_\perp Y, (\partial_t - \sigma\partial_z)Y)`$, uniform $`L^2`$ bounds on both first axial null derivatives, and uniform convergence of the 1-jet to $`m_\alpha`$ on both rays),*

```math
\lim_{t \to \infty} Q_R(t) = \lim_{t \to \infty} Q_L(t) = \frac{Q_{\mathrm{tot}}}{2}.
```

   *This is a conditional scattering criterion, NOT an unconditional theorem for arbitrary nonlinear data: singular/delta spectra, upper-band transitions, $`\alpha = 0`$, and strong nonlinear remnants remain open.*
4. *(Non-commuting limits and exact joint-limit dephasing law.) For two distinct rotational (or lifted) branches with $`\mu_i^2 - \mu_j^2 = d_\alpha(p_1^2 - p_2^2) + O_\alpha(\lvert p\rvert^4)`$ ($`d_\alpha/\alpha > 0`$) evaluated on a normalized Gaussian transverse spectrum $`W^2 e^{-W^2\lvert p\rvert^2}/\pi`$ at fixed lightlike parameter $`\Omega > 0`$, taking $`W \to \infty`$ and $`t \to \infty`$ jointly with $`\zeta = t d_\alpha/(2\Omega W^2)`$ fixed gives the exact overlap*

```math
\frac{1}{\pi}\int_{\mathbb{R}^2} e^{-\lvert r\rvert^2 - i\zeta(r_1^2 - r_2^2)}\,d^2 r = \frac{1}{\sqrt{1 + \zeta^2}}.
```

   *Thus $`\lim_{t\to\infty} = 0`$ at every fixed $`W`$, whereas taking $`W \to \infty`$ first gives $`1`$ — reconciling the $`p = 0`$ finite-torus transfer of Theorem 4.1 with the planar scattering no-go on the dephasing time scale $`t \sim \Omega W^2/\alpha`$ (without asserting that a specific wave populates these branches).*
5. *(Self-contained moving-cut rigid-profile jump corollary.) Replacing vertex $`0`$ by $`c t`$ ($`\lvert c\rvert < 1`$) in part 1, if the late nonlinear current consists of rigid integrable profiles $`R^t = \sum f_j(z - v_j s), R^z = \sum v_j f_j(z - v_j s)`$ ($`\lvert v_j\rvert \le 1, v_j \neq c`$) without additional late ray remainders, then*

```math
Q_{z > ct}(t) \longrightarrow \frac{Q_{\mathrm{tot}}}{2} + \frac{1}{2}\sum_j \mathrm{sgn}(v_j - c)\int f_j,
```

   *jumping by the full profile charge as $`c`$ crosses $`v_j`$. When each profile carries a slowly varying amplitude $`a_j(s)`$, the finite-$`t`$ moving cut samples the retarded time $`s_j = t(1 + \sigma c)/(1 + \sigma v_j)`$ with $`\sigma = \mathrm{sgn}(v_j - c) \in \{\pm 1\}`$ (up to $`\lVert a'_j\rVert_\infty\int\lvert x f_j(x)\rvert dx/(2\lvert 1 + \sigma v_j\rvert)`$ plus finite-edge tails), not the instantaneous value $`a_j(t)`$.*

### Tier II — Primary-Verified Data Tables (Package 233)

#### Table 7. Package 233: Brillouin-Face Shift Visibility, Skew-Current Coupling, Level Splitting, and Zone-Center Trace Curvatures (`face.json`, $`N = 16, 32, 64`$) with Certified Exact Integer-Arithmetic Outward Brackets (`bounds.json`, scale $`10^{24}`$)

| Certificate / Grid (`packet_233/raw/`) | Visibility & $`\lvert B\rvert`$ or Raw Ratio | Split Levels $`\mu_l^2/\alpha`$ / $`\mu_h^2/\alpha`$ or Value | Form Hessian $`M`$ / $`Q`$ or Certified Outward Bracket | Zone-Center $`N_0`$ / $`L_0`$ or Tail Norm | Trace Curvatures $`T_x`$ / $`T_y`$ or Coarse Guarantee |
|---|---|---|---|---|---|
| `face.json` $`N = 16`$ ($`R_{\min} = 0.921829039`$) | `0.90682975422` / `0.0673390224077` | `296.041766948` / `1672.83222385` | `1.0287218005` / `-0.719362622675` | `0.99577893363` / `2.82927176509` | `74.5743669232` / `-206.730844023` |
| `face.json` $`N = 32`$ ($`R_{\min} = 0.920698278`$) | `0.90682975422` / `0.0673390224077` | `296.041766948` / `1672.83222385` | `1.0287218005` / `-0.719362622675` | `0.99577893363` / `2.82927176509` | `74.5743669232` / `-206.730844023` |
| `face.json` $`N = 64`$ ($`R_{\min} = 0.920458003`$) | `0.90682975422` / `0.0673390224077` | `296.041766948` / `1672.83222385` | `1.0287218005` / `-0.719362622675` | `0.99577893363` / `2.82927176509` | `74.5743669232` / `-206.730844023` |
| `bounds.json` `link` & `sight` | link `0.0692461302` | sight `0.9471013794` | `[0.069146, 0.069347]` | `[0.947001, 0.947202]` | $`0.06 < \mathrm{link} < 0.08`$, $`\mathrm{sight} > 0.9`$ |
| `bounds.json` `N`, `G_0`, `w` | $`N = `$ `1.0283210079` | $`G_0 = `$ `1.3666386301` | $`w = `$ `1.0607491861` | `[1.028221, 1.028422]` | $`1 < N < 1.1`$, $`1.35 < G_0 < 1.40`$, $`1.04 < w < 1.08`$ |
| `bounds.json` `M` & `Q` | $`M = `$ `1.0287218253` | $`Q = `$ `-0.7193626227` | $`M \in `$ `[1.018721, 1.038722]` | $`Q \in `$ `[-0.719489, -0.719237]` | $`1 < M < 1.06`$, $`-0.74 < Q < -0.70`$ |
| `bounds.json` `T_x` & `T_y` | $`T_x \in `$ `[74.003907, 75.145162]` | $`T_y \in `$ `[-207.328503, -206.133535]` | $`\lVert R - 1\rVert_1 = `$ `0.159595267` | max weight `13.465866461` | $`73 < T_x < 76`$, $`-208 < T_y < -205`$ ($`-161 < b_x < -157`$, $`-266 < b_y < -262`$) |

#### Table 8. Package 233: Difference-Frequency Resonance Kinematics, Hard vs. Smooth Aperture Window Leakage, and Joint-Limit Dephasing Overlap (`controls.json`)

| Block / Parameter (`packet_233/raw/controls.json`) | Parameter $`L`$ or Hard Window | Wavenumber $`k`$ or Smooth Gaussian | Wavenumber $`h`$ or $`n = 128`$ Overlap | Sum Detuning or $`n = 256`$ Overlap | Velocity Diff, Slope & Source or $`n = 512`$ vs. Exact |
|---|---|---|---|---|---|
| `resonance` $`f = 0`$ (err `-7.105e-15`) | `17.2058643185` | `40.0093372647` | `0` | `34.4117286371` | rel `0.6992780967`, slope `-0.3007219033`, src `92.711723428` |
| `resonance` $`f = 0.25`$ (err `-4.441e-15`) | `23.1294661600` | `24.5976282188` | `5.1650659865` | `46.2589323200` | rel `0.8028975547`, slope `-0.4846191971`, src `92.711723428` |
| `resonance` $`f = 0.5`$ (err `0`) | `29.0530680014` | `14.2627185451` | `9.4316888206` | `58.1061360028` | rel `0.8099572850`, slope `-0.6707270101`, src `92.711723428` |
| `resonance` $`f = 0.75`$ (err `-1.776e-15`) | `34.9766698429` | `6.4252084686` | `13.2563458802` | `56.2910648625` | rel `0.7655111280`, slope `-0.8448087688`, src `92.711723428` |
| `resonance` $`f = 1`$ (err `-7.105e-15`) | `40.9002716843` | `0` | `16.8310673769` | `48.1384086149` | rel `0.6992780967`, slope `-1.0000000000`, src `92.711723428` |
| `mask` width $`w = 1.5`$ periods | `-0.212206590789` | `1.5062e-05` | alternating sinc | Gaussian tail | hard leaks $`O(w^{-1})`$ vs. $`e^{-\pi^2 w^2/2}`$ |
| `mask` width $`w = 2.5`$ periods | `+0.127323954474` | `4.0296e-14` | alternating sinc | Gaussian tail | hard leaks $`O(w^{-1})`$ vs. $`e^{-\pi^2 w^2/2}`$ |
| `mask` width $`w = 4.5`$ periods | `+0.070735530263` | `3.9908e-44` | alternating sinc | Gaussian tail | hard leaks $`O(w^{-1})`$ vs. $`e^{-\pi^2 w^2/2}`$ |
| `mask` width $`w = 8.5`$ periods | `+0.037448221904` | `1.4351e-155` | alternating sinc | Gaussian tail | hard leaks $`O(w^{-1})`$ vs. $`e^{-\pi^2 w^2/2}`$ |
| `mask` width $`w = 16.5`$ periods | `+0.019291508254` | `0` | alternating sinc | Gaussian tail | hard leaks $`O(w^{-1})`$ vs. $`e^{-\pi^2 w^2/2}`$ |
| `rays` $`\zeta = 0`$ | exact $`(1 + \zeta^2)^{-1/2}`$ | joint $`W, t \to \infty`$ | `1.000000000000` | `1.000000000000` | `1.000000000000` vs. `1.000000000000` |
| `rays` $`\zeta = 0.25`$ | exact $`(1 + \zeta^2)^{-1/2}`$ | joint $`W, t \to \infty`$ | `0.970142500145` | `0.970142500145` | `0.970142500145` vs. `0.970142500145` |
| `rays` $`\zeta = 1`$ | exact $`(1 + \zeta^2)^{-1/2}`$ | joint $`W, t \to \infty`$ | `0.707106781187` | `0.707106781187` | `0.707106781187` vs. `0.707106781187` |
| `rays` $`\zeta = 2`$ | exact $`(1 + \zeta^2)^{-1/2}`$ | joint $`W, t \to \infty`$ | `0.447213595500` | `0.447213595500` | `0.447213595500` vs. `0.447213595500` |
| `rays` $`\zeta = 4`$ | exact $`(1 + \zeta^2)^{-1/2}`$ | joint $`W, t \to \infty`$ | `0.242535625099` | `0.242535625036` | `0.242535625036` vs. `0.242535625036` |
| `rays` $`\zeta = 8`$ | exact $`(1 + \zeta^2)^{-1/2}`$ | joint $`W, t \to \infty`$ | `0.120219526438` | `0.124034734591` | `0.124034734589` vs. `0.124034734589` |

---

## 6. Tier III — Explicit Exclusions, Falsified Readings, and `OPEN` Ledger

Every negative control and rejected interpretation across Packages **230–233** is preserved verbatim in scope:
- **Frozen-$`\xi`$ truncation fails (Package 230):** Setting $`M = 0`$ (freezing $`\xi`$-dependence of perturbations) distorts both growth rate and near-cutoff slope (`0.7372996100` vs. exact `0.7230169277` for double rotation; `0.9702551725` vs. `0.9356331571` for the neutral curve); a single finite determinant sign without the continuum compactness bound of Theorem 2.1(2) proves nothing for the PDE.
- **Neutrality does not imply antipodal protection, and advected throughflow is not trapping (Package 230):** Zero net charge $`\overline{\mathbf{q}} = \mathbf{0}`$ does not supply the antipodal floor $`\mathcal{D} \ge 0`$; on exact lightlike waves $`\mathbf{j}^y = -\mathbf{q}`$ advects completely along $`y`$; rotating the strip window by a quarter period hides the $`\cos(px)`$ signal; and finite-period neutral curves strictly miss the work-efficiency supremum.
- **Fixed budgets do not fix the sign of collision memory, and freezing $`Y`$ destroys sign reversal (Package 231):** Work-preserving duration scaling flips $`\mathcal{K}`$ without changing $`(E, P, \mathbf{Q})`$ or input orientations; omitting the secondary 2nd-harmonic longitude $`Y`$ locks $`\mathcal{K}`$ to an $`L`$-independent negative value and breaks the $`\alpha = 0`$ high-frequency cancellation; whole-line oscillation does not imply central localization; and quadrature convergence of amplitude derivatives does not prove uniform late-time validity at fixed finite amplitude.
- **Pure shift collisions cannot break half-shift symmetry, and metric relaxation is indispensable (Package 232):** By uniqueness, symmetric pure-shift data keep $`J^\mu \equiv \mathbf{0}`$; dropping the metric term $`2 D^*`$ flips $`C_2, C_3`$ negative (`-0.6150198678`); reversing the sign of $`D_*`$ or dropping the explicit current term in the center-plane flux leaves $`O(1)`$ grid-independent errors (`-1.7481188309` and `-1.2504195384` vs. `-1.1599921382`); opposite half-space charges do not require two oppositely charged fast modes; and the autonomous resonant amplitude system is not certified as a global reduction of the full 3+1D PDE.
- **Finite width alone does not remove quadratic transverse-integral bans, and hard masks fake signals (Package 233):** Hard aperture masks generate alternating `sinc` artifacts from a single harmonic; spatial masking at preparation injects hidden-character components; touching the Brillouin face at measure zero does not bypass the open-hexagon integral ban; opposite-sign ray legs cannot be extended past $`s = t`$; equal $`p = 0`$ gaps do not prevent $`O(\alpha)`$ quadratic dephasing among lifted modes; and negative transverse curvature near a positive gap does not imply negative energy.

#### Table 9. Consolidated `OPEN` Ledger Across Packages 230–233 (`16` Open Problems, Verified Archive Provenance)

| ID | Package | Open Mathematical / PDE Problem (Strictly Unclaimed in Paper LXIII) | Status | Verified Archive Source (`PAPER_LXIII_PRIMARY_INPUTS.zip`) |
|---|---|---|---|---|
| `OPEN-230.1` | 230 | Beyond the leading $`O(\varepsilon)`$ vanishing of quarter half-differences after a finite-shift collision, evaluate full nonlinear late-time retention inside the antipodally protected sector beyond perturbative amplitude derivatives | `open` | `packet_230/OPEN.md` |
| `OPEN-230.2` | 230 | Global late-time fate, possible long-term charge retention, and generic collision excitation of the fixed-budget nonlinear escape trajectories departing the great circle in Theorem 2.1(5) | `open` | `packet_230/OPEN.md` |
| `OPEN-230.3` | 230 | Additional unstable eigenvalues, open-$`y`$ continuous-spectrum mixing, uniform growth-rate lower bounds over unbounded $`U`$ families, exceptional static kernel amplitudes, and finite-amplitude nonlinear dynamics of the side branches | `open` | `packet_230/OPEN.md` |
| `OPEN-230.4` | 230 | Exact finite-period optimizer and sharp gap size for the neutrality work-efficiency bound of Theorem 2.2(4), as well as post-instability reserves and general transverse maps | `open` | `packet_230/OPEN.md` |
| `OPEN-230.5` | 230 | Stability regimes outside the single-lightlike-argument odd-index class (other transverse maps or genuine dependence on both null coordinates) | `open` | `packet_230/OPEN.md` |
| `OPEN-231.1` | 231 | Commuting the amplitude-derivative and $`t \to \infty`$ limits in Theorem 3.2(1): whether the orientation tilt $`B_*`$ and front charges persist at fixed small finite amplitudes, including resonant back-reaction of the 2nd-longitude and 3rd-latitude tails (and the frequency-equality point $`a p^2 = 1`$) | `open` | `packet_231/MEMORY.md` |
| `OPEN-231.2` | 231 | Complete classification of intermediate frequencies, sign-changing profiles, zero counts under duration scaling, and the next nonvanishing order when $`\mathcal{K}(L_0) = 0`$ | `open` | `packet_231/REJECTED.md` |
| `OPEN-231.3` | 231 | Finite-width localized nonlinear remnants, jet-singularity control, arbitrary $`y`$-dependence, antipode-breaking dynamics, and multi-collision evolutions beyond the $`L^1`$ window bound of Theorem 3.2(3) | `open` | `packet_231/WINDOW.md` |
| `OPEN-231.4` | 231 | Existence vs. higher-order obstruction of pure two-front helical scattering realizing the topological parity condition $`m + n \equiv 0 \pmod{2}`$ of Theorem 3.2(4) | `open` | `manifest.json` (pins excluded `packet_231/COMPARE.md`; great-circle hierarchy in `packet_231/HIERARCHY.md`) |
| `OPEN-232.1` | 232 | Direct verification in the unmodified 3+1D PDE of circular-polarization three-channel conversion and single-seed splitting from Theorem 4.2, including leakage out of the three-channel sector, detunings, competing rotational resonances, and higher-order initial neutrality | `open` | `packet_232/TABLES.md` |
| `OPEN-232.2` | 232 | Quantitative finite-$`\alpha`$ range of the triangular-column long-wave transfer (Theorem 4.1), approach to shape poles, simultaneous small-frequency/small-gap scaling, and the $`\alpha = 0`$ three-extra-zero-mode limit | `open` | `packet_232/CELL.md` |
| `OPEN-232.3` | 232 | Stability of the equal-polarization neutral-seed transfer under polarization mismatch, nonzero transverse Bloch phases, aperture-edge sensitivity, random axis-1 seeding, and attractivity of the circular-polarization family | `open` | `packet_232/OWN.md` |
| `OPEN-232.4` | 232 | Long-time nonlinear saturation as seed amplitude shrinks, localized remnants beyond order $`(2, 2)`$, full 3D dispersion, and finite-domain closure of the triangular column | `open` | `packet_232/OWN.md` |
| `OPEN-233.1` | 233 | True cubic ($`n = 3`$) vertex on three shift-hexagon labels summing to $`G_2`$ (including two polarizations of one train), full non-resonant deformation, and whether nonzero axial frequency yields persistent half-space charge | `open` | `packet_233/SELECTION.md` |
| `OPEN-233.2` | 233 | Proving or refuting the nonlinear null-ray scattering hypothesis of Theorem 5.2(3) for small two-shift data (accounting for soft spectra, upper-band transitions, low-frequency singularities, strong nonlinear remnants, singular/delta spectra, $`\alpha = 0`$, and finite $`\alpha`$) | `open` | `packet_233/RAYS.md` |
| `OPEN-233.3` | 233 | Direct 3+1D finite-amplitude comparison of central vs. opposite-Brillouin-face shift collisions (including lateral window flux, $`1 : 4`$ width-squared dephasing scaling, quantitative $`(\alpha, \Delta)`$ efficiency bounds, bound remnants, and repeated collisions) | `open` | `packet_233/FACE.md` |

---

## 7. Verification Protocol and Series Provenance

> [Line omitted in this extract.]

```sh
shasum -a 256 -c SHA256SUMS_PAPER_LXIII.txt
PYTHONDONTWRITEBYTECODE=1 python3 -B verify_paper_lxiii.py
PYTHONDONTWRITEBYTECODE=1 python3 -B -O verify_paper_lxiii.py --self-test-tamper
```

> [Line omitted in this extract.]
> [Line omitted in this extract.]
> [Line omitted in this extract.]
