# Study XCI

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Backgrounds, Symbol Conventions, and Verification Architecture

All continuum theorems and numerical controls in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (flat metric $`\eta = \mathrm{diag}(-1, 1, 1, 1)`$, $`c = 1`$) at its pure root branch $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N, \qquad D = -\det(g) = \det(C) > 0,
```

where $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ is a smooth unit-vector field ($`\lvert N\rvert = 1`$), $`C = I_2 + \sum_i N_i N_i^{\mathsf{T}} - N_t N_t^{\mathsf{T}}`$ acts on the tangent plane $`T_N S^2`$, $`L = \sqrt{\det C} = \sqrt{D}`$, $`M = L C^{-1}`$, $`\Pi = \partial\mathcal{L}_0/\partial N_t = M N_t`$, and exact stress-energy and Noether currents are $`e = N_t\cdot\Pi + L - 1`$, $`p_i = -\Pi\cdot N_i = -L g^{0i}`$, $`T_{ij} = N_i\cdot M N_j + (1 - L)\delta_{ij}`$, $`\mathbf{q} = N \times \Pi`$, and $`\mathbf{j}_i = N \times (\partial\mathcal{L}_0/\partial N_i)`$.

Three exact background regimes are analyzed across Sections 2–5:
- **Quiet flat open space $`\mathbb{R}^{1,3}`$ (Sections 2 and 3; Packages 342–343):** $`N \to n = \mathrm{const}`$ at spatial infinity, finite conserved total energy $`E = \int_{\mathbb{R}^3} e\,d^3x`$, zero background energy and flux, and no imposed spatial periods (with azimuthal-ring closure on $`\mathbb{R}^3`$ in Theorem 2.2 and free 3D rotating local-recurrence data in Theorem 3.1).
- **Two-dimensional static periodic and entire-plane supports and boosted spacelike helices (Section 4; Package 344):** smooth static $`z`$ homogeneous maps on an arbitrary flat 2D torus $`T^2 \times \mathbb{R}_z`$ or on the entire plane $`\mathbb{R}^2 \times \mathbb{R}_z`$, together with Lorentz-boosted spacelike helices $`\Phi = ky + \omega t`$ ($`\kappa^2 = k^2 - \omega^2 > 0`$).
- **One-dimensional uniform equatorial rotating background (Section 5; Package 345):** one active spatial axis $`x`$ (integrals per unit transverse area), $`V = N_t`$, $`Y = N_x`$, total energy density $`h = (1 + \lvert Y\rvert^2)/\sqrt{D} = e + 1`$, momentum density $`p = -\Pi\cdot Y`$, axial Noether current $`q = (N\times\Pi)_3`$, $`j = (N\times\mathcal{L}_Y)_3`$, asymptotic rotor $`N_\infty(t) = (\cos at, \sin at, 0)`$ ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`h_0 = 1/s`$, $`q_b = a/s`$), nonnegative excess work $`w = h - s - aq \ge 0`$, and work flux $`F = p - aj`$.

To prevent symbol collisions across Sections 1–6, section-local notations are explicitly disambiguated:
- **Section 2 (Package 342):** tangent-plane matrices $`C, M`$, scalar defect $`b = \mathrm{tr}\,M - 2`$, $`W = N_t\cdot\Pi`$, $`G_{ij} = N_i\cdot M N_j`$, $`B = \mathrm{tr}\,G`$, polar deviation $`Z = 1 - n\cdot N`$, $`Y = (n\cdot N)N - n`$, residence exponent $`0 < s < 1`$, moving ball centre $`A(t)`$, local weight $`g`$; in Theorem 2.2, cylindrical coordinates $`(\rho, \varphi, z)`$, azimuthal winding $`m \in \mathbb{N}`$, $`U = \sqrt{1 + K\sin^2 f}`$, $`S = \sqrt{1 + \lvert\nabla_X f\rvert^2 - f_t^2}`$, scaling $`\varepsilon = (\ell/m)^{1/3}`$, $`R = \ell/\varepsilon^2`$, $`T = \varepsilon t/2`$, envelope $`q, w`$, envelope Hamiltonian $`H[h]`$ (distinct from Hopf index), chirp parameter $`b \in \{0, \pm B\}`$, and radial concentration threshold $`M_*`$; in Theorem 2.3, local stereographic/graph coordinates $`u = (u_1, u_2)`$, Klainerman fields $`\mathcal{Z}`$, and virial sign functional $`I = \int(x\cdot p - Y\cdot\Pi)\,d^3x`$.
- **Section 3 (Package 343):** energy-current velocity $`V = p/e`$, energy measure $`d\mu_t = e\,d^3x`$, transport map $`X_{s,t}`$, mean-square displacement $`\mathcal{R}_U(P)`$, rotating profile $`u_1`$, rotating meridional factors $`S = \sqrt{1 + \lvert\nabla_{\rho, z} f\rvert^2}`$ and $`U_0 = \sqrt{1 + (\rho^{-2} - 1)\sin^2 f}`$ ($`D = S^2 U_0^2`$), leading quadratic energy density $`e_1 = \frac{1}{2}(\lvert\nabla H\rvert^2 + (1 + \rho^{-2})H^2)`$, leading angular transport rate $`\Omega_1 = H^2/(\rho^2 e_1)`$, complex rotational coherence moment $`B_j`$ (distinct from local polynomial $`B(s) = 1 - 2l + s l^2`$, ball $`B_R`$, and trace $`B = \mathrm{tr}\,G`$), local radius-squared $`s = \rho^2 + z^2`$ in Theorem 3.1(2) vs. spatial decay weight $`s = R/(R + r)`$ and $`h = 1/(R + r)`$ in Theorem 3.2(1), external ball energy coefficient $`E_1(L)`$, and radial flux deficit $`\int(e - p\cdot d)\,dx`$.
- **Section 4 (Package 344):** 2D static metric $`g = I_2 + dN^{\mathsf{T}} dN`$, $`L = \sqrt{\det g}`$, kinetic Hessian $`K = L(I + dN\,dN^{\mathsf{T}})^{-1}`$, stress matrix $`\mathcal{A} = L g^{-1}`$, area-response rows $`b_i(V) = \langle\Omega(V, N_i)\rangle`$, instantaneous Gram matrix $`\mathsf{W}_{ij}`$, principal-weight difference $`\Delta = b - b^{-1} = d/b`$ ($`B = b^2`$, $`d = B - 1`$), harmonic-map frame $`N_\xi = A e_1, N_\eta = C e_2`$, trial modes $`X = C e_1, Y = A e_2`$, Hessian forms $`H_X, H_Y`$, Bloch projection $`P(q)`$, and boosted helix parameters $`\kappa, a = \sin\theta_m, \omega/\kappa, P_x, L_h, L_\psi, M_h, M_\psi, G, F(s)`$, visibility function $`W(\zeta)`$.
- **Section 5 (Package 345):** rotor parameters $`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, 1D derivatives $`V = N_t`$, $`Y = N_x`$ (distinct from $`Y`$ in Sections 2 and 4), energy density $`h = (1 + \lvert Y\rvert^2)/\sqrt{D} = e + 1`$, axial Noether current $`(q, j)`$, pointwise maximal axial current $`q_* = (\lvert\Pi + Y\rvert + \lvert\Pi - Y\rvert)/2`$ and $`j_* = (A C_B - B C_A)/(A + B)`$, Riemann invariants $`A = (1 + p)/h`$, $`B = (1 - p)/h`$, $`C_i = \sqrt{1 - i^2}`$, conformal coordinates $`(T, X)`$, positive orthonormal frame $`(n, e, H)`$ in Theorem 5.1(1) (where unit vector $`e`$ is distinct from the scalar free-train energy parameter $`E_A = E_B = e`$ in Theorem 5.2 and from the Section 1 energy density $`e`$), internal work current $`(r, l)`$ with $`\mathcal{M} = \int r\,dX`$, oriented derivative angle $`\phi`$, sine-Gordon current $`(\epsilon, \pi, \tau)`$ with $`\mathcal{H} = \int\epsilon\,dX`$, $`\mathcal{P} = \int\pi\,dX`$, transition velocity $`v = \mathcal{P}/\mathcal{H}`$, Lorentz factor $`R = \sqrt{1 - v^2}`$, locking deficits $`\delta = \mathcal{H} - v\mathcal{P} - 8R`$ and $`\mu = \lvert\mathcal{M} - 2R\rvert`$, clipped-moment centre $`Z(T)`$, phase angle $`\alpha_v = \arccos v`$, and zero-charge passing train energy $`J`$.

Three epistemic tiers are strictly separated throughout this monograph:
> [Line omitted in this extract.]
> [Line omitted in this extract.]
- **Tier III (Exclusions and `OPEN` Ledger, Section 6 & Table 12):** Every rejected claim from `packet_342..345/REJECTED.md` (`23` exclusions total; zero `CORRECTION.md` files were required in Packages 342–345) and all `18` open items matching the verbatim scope of `packet_342..345/OPEN.md` are recorded transparently in Section 6 and Table 12.

---

<a id="p342"></a>
## 2. Open-Volume Weak-Map Residence Bounds, Free Finite-Work Ring Assembly, and Symmetry-Free 3D Focusing Pairs (Package 342)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Open-Volume Weak-Map Moving-Ball Residence Bound and Weighted Strong-Field Budget):**
*On flat $`\mathbb{R}^{1,3}`$ ($`\eta = \mathrm{diag}(-1, 1, 1, 1)`$, $`\alpha = 0`$), let $`N : \mathbb{R}^{1,3} \to S^2`$ be a smooth solution of unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ with $`D > 0`$, $`N \to n = \mathrm{const}`$ at spatial infinity, and finite conserved total energy $`E = \int_{\mathbb{R}^3} e\,d^3x`$ (compact deviations from quiet rest suffice; no symmetry, wavelength, periodicity, or bend restriction is assumed). In the tangent plane $`T_N S^2`$, set $`C = I_2 + \sum_i N_i N_i^{\mathsf{T}} - N_t N_t^{\mathsf{T}} > 0`$, $`L = \sqrt{\det C} = \sqrt{D}`$, $`M = L C^{-1}`$, $`\Pi = M N_t`$, $`W = N_t\cdot\Pi`$, $`G_{ij} = N_i\cdot M N_j`$, $`B = \mathrm{tr}\,G`$, $`b = \mathrm{tr}\,M - 2`$, $`m = n\cdot N`$, $`Z = 1 - m`$, and $`Y = m N - n = \nabla_{S^2} Z`$.*

1. *(Exact tangent-plane algebraic and virial identities.) Everywhere on the solution, $`e = W + L - 1`$, $`p_i = -\Pi\cdot N_i = -L g^{0i}`$, $`T_{ij} = G_{ij} + (1 - L)\delta_{ij}`$ obey $`e_t + \partial_i p_i = 0`$, $`(p_i)_t + \partial_j T_{ij} = 0`$, and the exact identities*

```math
B - W = 2L - 2 - b, \qquad B + W = 2e - b, \qquad 0 \le b \le \frac{e^2}{1 + e}, \qquad (M - I_2)^2 = b M,
```

   *together with $`\lvert p\rvert \le \sqrt{BW} \le e`$, $`\lvert\Pi\rvert^2 \le 2(1 + e)e`$, $`\lvert\nabla N\rvert^2 \le 2(1 + e)e`$. From $`\nabla_t\Pi = \sum_i\nabla_i(M N_i)`$ and $`\mathrm{Hess}_{S^2} Z = m\,I_2`$, we have $`\partial_t(Y\cdot\Pi) - \partial_i(Y\cdot M N_i) = m(W - B)`$ and, for every unit direction $`d`$,*

```math
\mathrm{tr}\,T + m(B - W) = e - 2b - Z(B - W), \qquad e - T_{dd} = B - G_{dd} + b.
```

   *In particular, for compactly supported deviations from quiet rest,*

```math
\frac{d}{dt}\int_{\mathbb{R}^3}(x\cdot p - Y\cdot\Pi)\,d^3x = \int_{\mathbb{R}^3}\bigl[e - 2b - Z(B - W)\bigr]\,d^3x.
```

2. *(Moving-ball weak-map residence bound.) Suppose $`e \le e_*`$ and $`Z \le Z_*`$ hold everywhere on a time interval $`[t_0, t_0 + T]`$, and let $`A : [t_0, t_0 + T] \to \mathbb{R}^3`$ be any Lipschitz trajectory with $`\lvert\dot A(t)\rvert \le v < 1`$ a.e. Choose $`0 < s < 1`$ such that*

```math
\gamma = s - v - (1 + s)e_* - 2 Z_* - \frac{1 - s}{s}\bigl(e_* + v\sqrt{1 + e_*}\bigr)^2 > 0
```

   *(for every fixed $`v < 1`$, pick $`s \in (v, 1)`$ and sufficiently small $`e_*, Z_*`$; concretely, $`s = 1/2`$, $`v \le 1/4`$, $`e_*, Z_* \le 1/100`$ gives $`\gamma \ge 1/8`$). Then for all $`0 < R \le T`$,*

```math
\frac{1}{T}\int_{t_0}^{t_0+T}\int_{\lvert x - A(t)\rvert < R} e(t, x)\,d^3x\,dt \le C(s, e_*, v)\gamma^{-1} E\,(R/T)^{1 - s}.
```

   *Proof sketch:* Set $`X = x - A(t)`$, $`r = \lvert X\rvert`$, $`d = X/r`$, and $`h(r) = r^{s-1}\chi(r/T)`$ where smooth $`\chi \equiv 1`$ on $`[0, 1]`$ and $`\chi \equiv 0`$ on $`[2, \infty)`$. Differentiating $`F = \int h(X\cdot p - Y\cdot\Pi)\,d^3x`$ on $`r < T`$ yields bulk integrand $`h[s e + (1 - s)(B - G_{dd}) - (1 + s)b - Z(B - W)] - Z\Delta h + h' Y\cdot(M - I_2)N_d - h[(I + (s - 1)dd^{\mathsf{T}})\dot A]\cdot p + h'(\dot A\cdot d)Y\cdot\Pi`$, where $`-\Delta(r^{s-1}) = s(1 - s)r^{s-3}`$ uses spatial dimension three. Completing the square against $`-Z\Delta h`$ via $`\lvert Y\rvert^2 \le 2Z`$ and $`(M - I_2)^2 = b M`$ bounds the mixed $`h'`$ terms below by $`-\frac{1 - s}{s} h e(\sqrt{b} + v\sqrt{1 + e})^2`$, while dropping $`B - G_{dd} \ge 0`$ and using $`\lvert B - W\rvert \le 2e`$ leaves $`\ge \gamma h e`$. On the cutoff annulus $`T < r < 2T`$ and at the endpoints $`t_0, t_0 + T`$, the 3D Hardy inequality $`\int\lvert N - n\rvert^2/r^2\,d^3x \le 4\int\lvert\nabla N\rvert^2\,d^3x`$ bounds the error and $`\lvert F\rvert`$ by $`C T^{s-1} E`$ and $`C T^s E`$ respectively without assuming finite first moments. Integrating over $`[t_0, t_0 + T]`$ gives $`\gamma R^{s-1}\iint_{r < R} e \le C T^s E`$.
   *Scope caveats:* Retaining a time-averaged fraction $`\theta > 0`$ inside radius $`R`$ requires $`T/R \le [C/(\gamma\theta)]^{1/(1 - s)}`$, excluding strictly periodic or uniformly localized subluminal weak-branch remnants with fixed radius and positive average energy; it does **not** exclude rare brief returns, luminal transport ($`v = 1`$), transient compression followed by escape, strong fields ($`e, Z`$ large), nonzero Hopf sectors, or rotating asymptotic backgrounds.

3. *(One-sided local weighted strong-field budget.) When $`e`$ is bounded on $`[t_0, t_0 + T]`$ without satisfying the uniform hypothesis above, define the local coefficient*

```math
g = s - v - (1 + s)\frac{b}{e} - 2Z - \frac{1 - s}{s}\bigl(\sqrt{b} + v\sqrt{1 + e}\bigr)^2
```

   *(with $`b/e = 0`$ at $`e = 0`$). Then $`\int_{t_0}^{t_0+T}\int_{r < T} h g e \le C T^s E`$, so for any $`\gamma_0 > 0`$,*

```math
\int_{t_0}^{t_0+T}\int_{r < T} h(\gamma_0 - g)_+ e\,d^3x\,dt \ge \gamma_0 R^{s-1}\int_{t_0}^{t_0+T}\int_{r < R} e\,d^3x\,dt - C T^s E.
```

   *This is strictly a necessary one-sided condition: pointwise or regional negativity of $`g`$ does not prove retention.*

**Theorem 2.2 (Free Finite-Work Azimuthal-Ring Closure, Controlled Slow-Time Cubic Envelope, Curvature Drift, Three-Fate Trichotomy, and Ball-Share Vanishing):**
*In cylindrical coordinates $`(\rho, \varphi, z)`$ on open $`\mathbb{R}^3`$ (no imposed spatial period or outer wall), consider the exact symmetry class $`N = (\sin f\cos m\varphi, \sin f\sin m\varphi, \cos f)`$, $`f = f(t, \rho, z)`$, $`m \in \mathbb{N}`$, with $`f, f_t`$ compactly supported away from the axis $`\rho = 0`$. Set $`X = (x, z) = (\rho - R, z)`$, $`g = \nabla_X f`$, $`K = m^2/\rho^2`$, $`U = \sqrt{1 + K\sin^2 f}`$, and $`S = \sqrt{1 + \lvert g\rvert^2 - f_t^2}`$.*

1. *(Exact meridional PDE and radial acceleration without azimuthal momentum flux.) The azimuthal Euler–Lagrange equation holds identically, while the meridional equation and observables (in unit orthonormal frame) are*

```math
\partial_t\!\left(\frac{U f_t}{S}\right) - \nabla_X\cdot\!\left(\frac{U g}{S}\right) - \frac{U f_\rho}{\rho S} + U_f S = 0, \qquad D = U^2 S^2, \qquad \Pi = \frac{U f_t}{S} N_f,
```

```math
e = \frac{U(1 + \lvert g\rvert^2)}{S} - 1, \qquad p_X = -\frac{U f_t g}{S}, \qquad p_\varphi \equiv 0, \qquad T_{\varphi\varphi} = 1 - \frac{S}{U}.
```

   *For $`z`$ even data, global $`\mathbf{P} = \mathbf{J}_{\mathrm{space}} = \mathbf{Q} = 0`$ (and on the hemisphere weak branch the Hopf index is $`0`$, so $`m`$ is not topologically protected outside the symmetry class). Projecting $`(p_i)_t + \partial_j T_{ij} = 0`$ onto $`\nabla\rho`$ ($`\nabla^2\rho = e_\varphi\otimes e_\varphi/\rho`$) yields for supports bounded away from the axis*

```math
\frac{d}{dt}\int_{\mathbb{R}^3}\rho e\,d^3x = P_\rho := \int_{\mathbb{R}^3} p_\rho\,d^3x, \qquad \dot P_\rho = \int_{\mathbb{R}^3} T_{\varphi\varphi}\,\frac{d^3x}{\rho}.
```

2. *(Finite-work simultaneous scaling limit and exact outward ring drift.) Fix $`\ell > 0`$ and $`q_0 \in C_c^\infty(\mathbb{R}^2)`$, and set*

```math
\varepsilon = \left(\frac{\ell}{m}\right)^{1/3}, \qquad R = \frac{\ell}{\varepsilon^2}, \qquad \frac{m}{R} = \frac{1}{\varepsilon}, \qquad T = \frac{\varepsilon t}{2}, \qquad f(0) = \sqrt{2}\,\varepsilon^2\Re q_0(X), \qquad f_t(0) = \sqrt{2}\,\varepsilon\Im q_0(X)
```

   *(allowing a $`1 + O(\varepsilon^2)`$ common scalar rescaling to match exact total $`E`$ across a family). Let $`q(x, z, T)`$ solve the tilted 2D cubic nonlinear Schrödinger equation on a fixed smooth interval $`0 \le T \le T_0`$:*

```math
i q_T + \Delta q + \frac{2x}{\ell} q + 2\lvert q\rvert^2 q = 0, \qquad q(0) = q_0.
```

   *For the error estimate put $`b_a=q e^{-it/\varepsilon}`$, $`f_a=\varepsilon^2(b_a+\bar b_a)/\sqrt{2}`$ and $`u_j=\partial_X^j(f-f_a)`$. Write $`\mathcal F(f)`$ for the left side of the meridional equation multiplied by $`S^3/U`$. Extend $`1/\rho`$ smoothly as $`R^{-1}d(x/R)`$, with $`d(y)=(1+y)^{-1}`$ for $`\lvert y\rvert\le1/2`$ and positive constant tails beyond $`\lvert y\rvert=3/4`$. Finite propagation keeps the solution in the unchanged region of the coefficients on the stated interval. Define*

```math
Z_e^2=\sum_{\lvert j\rvert\le s}\int_{\mathbb R^2}\left[(1+\lvert g\rvert^2)u_{j,t}^2+
(\nabla u_j)^{\mathsf T}(S^2 I_2-gg^{\mathsf T})\nabla u_j+K u_j^2\right]\,d^2X .
```

   *Under $`Z_e\le\varepsilon^2`$ the form is coercive and $`\|f-f_a\|_{H^s}\le C\varepsilon Z_e`$ since $`K\asymp\varepsilon^{-2}`$. Positive-order spatial derivatives of $`K`$ are bounded, so its commutators cost $`O(\varepsilon Z_e)`$. Using $`g=O_{H^s}(\varepsilon^2)`$, $`f_t=O_{H^s}(\varepsilon)`$ and $`f_{tt}=O_{H^{s-1}}(1)`$ in the differentiated difference equation, integration against $`u_{j,t}`$ bounds the coefficient losses by $`C\varepsilon Z_e^2`$. The residual below thus gives $`Z_e'\le C\varepsilon Z_e+C\varepsilon^4`$ with $`Z_e(0)=O(\varepsilon^3)`$. Gronwall closes the estimate for fixed $`T_0`$.*

   *Then for all sufficiently large $`m`$, the exact full nonlinear PDE admits a smooth solution up to physical time $`t = 2 T_0/\varepsilon`$ (remaining silent at the axis $`\rho = 0`$ by finite speed of propagation) with $`D = 1 + O(\varepsilon^2)`$, error energy $`\sup_{t \le 2T_0/\varepsilon} Z_e = O_{T_0}(\varepsilon^3)`$ in $`H^s`$ ($`s \ge 5`$, since the cubic third harmonic cancels in $`K^2 f_a^3 + K f_a f_{a,t}^2`$ and $`K = \varepsilon^{-2} - 2x/\ell + O(\varepsilon^2 x^2)`$ produces $`\|\mathcal{F}(f_a)\|_{H^s} \le C\varepsilon^4`$), and uniform window energy for every measurable meridional set $`A \subset \mathbb{R}^2`$*

```math
\int_{X \in A} e\,d^3x = 2\pi\ell\int_A\lvert q\rvert^2\,d^2X + O_{T_0}(\varepsilon^2).
```

   *Exact gauge reduction $`q(x, z, T) = e^{i(2Tx/\ell - 4T^3/(3\ell^2))} w(x - 2T^2/\ell, z, T)`$ maps $`q`$ to the free 2D cubic NLS $`i w_T + \Delta w + 2\lvert w\rvert^2 w = 0`$, $`w(0) = q_0`$. From $`T_{\varphi\varphi} = e + O_{L^1_X}(\varepsilon^4)`$, the global radial acceleration holds for every $`q_0 \in C_c^\infty(\mathbb{R}^2)`$, and for nonzero radial $`q_0`$ (more generally, any nonzero $`q_0`$ with $`\int x\lvert q_0\rvert^2\,d^2X = \int\Im(\bar q_0\partial_x q_0)\,d^2X = 0`$, giving $`\bar\rho(0) = R + O(\varepsilon^2)`$ and $`P_\rho(0) = O(\varepsilon^3)`$) the centroid drift obeys*

```math
\dot P_\rho = \frac{E}{R} + O(\varepsilon^4), \qquad \bar\rho := E^{-1}\int_{\mathbb{R}^3}\rho e\,d^3x = R + \frac{t^2}{2R} + O_{T_0}(\varepsilon^2) = R + \frac{2T^2}{\ell} + O_{T_0}(\varepsilon^2).
```

> [Line omitted in this extract.]

```math
\frac{1}{2\pi\ell\varepsilon}\int_{\mathbb{R}^3} X\cdot p_X\,d^3x = J + 2\int uv\,d^2X + O(\varepsilon^2), \qquad q_0 = u + iv, \qquad J = \frac{bV}{2}, \qquad \left\lvert 2\int uv\right\rvert \le M < \lvert J\rvert.
```

   *Writing $`Y = (x - 2T^2/\ell, z)`$ relative to the expanding circle and $`U_j(t) = \{\lvert Y\rvert < r_j\}`$ (full azimuth), pseudoconformal scaling $`w_b(Y, T) = d^{-1} e^{ib\lvert Y\rvert^2/(4d)} W(Y/d, T/d)`$ ($`d = 1 + bT > 0`$) yields sequences $`T_j \uparrow T_c = T_*/(1 + BT_*) < 1/B`$, $`r_j \downarrow 0`$, $`m_j \to \infty`$ such that on exact solutions at $`t_j = 2T_j/\varepsilon_j`$:*

```math
\liminf_{j \to \infty}\frac{E_{-B}(U_j(t_j))}{E} \ge \frac{M_*}{M}, \qquad \sup_{\text{meridional center}}\frac{E_{+B}(U_j(t_j))}{E} \longrightarrow 0
```

   *(with the first bound also holding at $`b = 0`$ along $`T_j \uparrow T_*`$ from zero initial velocity everywhere; choosing $`\ell > 4T_*^2/r_0`$, the fixed tube around the final circle is completely empty at $`t = 0`$, so all accumulated energy enters solely through a fixed boundary surface). For the smoothly truncated ground state $`Q`$ (cut off outside $`R/4 \le \lvert X\rvert \le R/3`$), the profile $`w = e^{iT} Q`$ preserves its cross-sectional width around the moving circle on every fixed $`[0, T_0]`$ while emptying any fixed-width window on the initial circle in the ordered limit $`m \to \infty`$ followed by $`T \to \infty`$ (a false-decay control, **not** proof of an eternal solution at fixed $`m`$). Crucially, in **every** example above, every ball of radius $`L = o(R)`$ at any centre captures at most $`O(L/R) \to 0`$ of $`E`$ by azimuthal homogeneity: this is two-dimensional cross-sectional compression at growing circumference, not three-dimensional point focusing, and evolution beyond controlled intervals at fixed $`m`$ remains `OPEN`.*

**Theorem 2.3 (Symmetry-Free 3D Small-Data Global Focusing-Versus-Dispersing Pair):**
*In local coordinates $`N = (u_1, u_2, \sqrt{1 - \lvert u\rvert^2})`$ near the north pole, take smooth compactly supported zero-velocity initial data at $`t = 0`$ inside the unit ball $`B_1`$ of the form $`u(0) = \lambda(F, G)`$ with rank two at the origin and smooth asymmetric perturbations (no symmetry or periodicity), for sufficiently small $`\lambda > 0`$.*

1. *(Global smooth existence and dispersive decay.) Using the graph equation $`g^{\mu\nu}(\partial_{\mu\nu} N + N\,\partial_\mu N\cdot\partial_\nu N) = 0`$ (whose $`u`$ nonlinearities are smooth cubic $`O(u(\partial u)^2)`$ with $`g^{-1} - \eta^{-1} = O((\partial u)^2)`$) and Klainerman vector fields $`\mathcal{Z}`$ (translations, rotations, Lorentz boosts, and scaling $`t\partial_t + x\cdot\nabla`$) up to order $`k \ge 12`$, the weighted Sobolev–Hardy bounds ($`d = 1 + \lvert t - \lvert x\rvert\rvert`$) yield $`\mathcal{E}_k' \le C\mathcal{E}_k^3/(1 + t)^2`$, closing globally for all $`t \in \mathbb{R}`$ with*

```math
\mathrm{supp}\,u(t) \subset \{\lvert x\rvert \le 1 + \lvert t\rvert\}, \qquad \|e(t)\|_\infty \le \frac{C\lambda^2}{(1 + \lvert t\rvert)^2}, \qquad D = 1 + O(\lambda^2).
```

2. *(Identical-snapshot focusing-versus-dispersing pair and virial sign.) Fixing one small $`E > 0`$ and taking full Cauchy slices of this single solution at $`-L`$ and $`+L`$ ($`L \gg 1`$) as two free initial preparations evolved forward in time gives identical pointwise $`N, e, D`$ and spatial stresses, opposite $`\Pi`$, and identical global $`E > 0`$, $`\mathbf{P} = \mathbf{Q} = \mathbf{J}_{\mathrm{space}} = 0`$, with initial share $`\le C/(1 + L)^2`$ in every unit ball. Under the first preparation, **100%** of $`E`$ passes into $`B_1`$ at $`t = L`$ (and into $`B_{1+\delta}`$ throughout $`\lvert t - L\rvert \le \delta`$) before dispersing out of every bounded ball; under the second, the share in every unit ball (stationary or moving) remains $`\le C/(1 + L)^2`$ for all future times. Before meeting, the two slices are separated by the translation-invariant (at $`\mathbf{P} = 0`$) virial functional*

```math
I = \int_{\mathbb{R}^3}(x\cdot p - Y\cdot\Pi)\,d^3x, \qquad I' \ge (1 - 2\sup e - 2\sup Z)E > 0, \qquad I(-L) < 0 < I(L),
```

   *where $`\lvert I(\pm L)\rvert \asymp L E`$. On small maps $`I`$ crosses zero at most once; for general unprepared data, $`I < 0`$ alone does not guarantee focusing.*

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Package 342)

**Table 1.** Local tangent-plane current and weak-map residence-bound jet checks across `24` test points per amplitude scale (`packet_342/raw/data.json`: `jets`, $`s = 1/2`$, $`v = 1/4`$, $`r_i = 0.12 + 0.07 i`$). Across all `48` jets, exact algebraic identities hold with metric tensor residual $`\le 7.772 \times 10^{-16}`$, matrix defect residual $`\le 5.815 \times 10^{-16}`$, trace identity $`\le 5.552 \times 10^{-16}`$, virial identity $`\le 1.145 \times 10^{-15}`$, normal stress identity $`\le 5.552 \times 10^{-16}`$, and pure-stdlib recomputation residual $`\le 1.000 \times 10^{-15}`$. At $`a_{\mathrm{test}} = 0.48`$, $`\min g < 0`$ illustrates where the uniform weak-map hypothesis fails without implying retention.

| $`a_{\mathrm{test}}`$ | $`\max e`$ | $`\min D`$ | $`\min g`$ | $`\min(\text{bulk}/(he))`$ |
|---|---|---|---|---|
| `0.032` | `0.002602812138` | `1.000538524` | `0.1819918814` | `0.6578519487` |
| `0.48` | `0.51759047` | `1.121154833` | `-0.8322736956` | `0.2894523097` |

**Table 2.** Local meridional ring PDE residual and curvature-tilt convergence across four points ($`\ell = 1`$, $`q_{TT} = 0`$, `packet_342/raw/data.json`: `residual`). Omitting the radial curvature tilt $`2xq/\ell`$ (`tilt = 0`) leaves an $`O(\varepsilon^2)`$ residual matching the analytical prediction $`-2x\sqrt{2}\Re q`$ within $`\le 5.679 \times 10^{-4}`$ at $`\varepsilon = 2^{-7}`$ (slope error $`\le 4.657 \times 10^{-5}`$); restoring the tilt (`tilt = 1`) raises the convergence order to $`O(\varepsilon^4)`$ (slope error $`\le 7.416 \times 10^{-4}`$). Direct and expanded divergence forms agree to $`\le 4.410 \times 10^{-16}`$.

| Tilt flag | $`\varepsilon`$ | Max residual | Observed order |
|---|---|---|---|
| `0` | `0.0625` | `1.426491e-02` | — |
| `0` | `0.03125` | `3.568065e-03` | `1.999256599` |
| `0` | `0.015625` | `8.921315e-04` | `1.999813819` |
| `0` | `0.0078125` | `2.230401e-04` | `1.999953433` |
| `1` | `0.0625` | `1.404478e-04` | — |
| `1` | `0.03125` | `8.849991e-06` | `3.988214655` |
| `1` | `0.015625` | `5.542613e-07` | `3.997037666` |
| `1` | `0.0078125` | `3.465914e-08` | `3.999258408` |

**Table 3.** Full azimuthal-ring initial data integrals at Gauss–Legendre order $`n = 96`$ ($`\ell = 1`$, profile $`H(s) = s(1 - s/4)^{12}`$ on $`s = \lvert X\rvert^2 \in [0, 4]`$, `packet_342/raw/data.json`: `rings`). Analytical mass $`M = 128\pi/(25\cdot 26\cdot 27)`$ matches to $`\le 6.246 \times 10^{-17}`$, phase moment $`J = 3bM/14`$ to $`\le 2.082 \times 10^{-17}`$, $`b \mapsto -b`$ reversal residual is identically `0`, $`n = 64 \to 96`$ quadrature agreement is $`\le 1.874 \times 10^{-16}`$, and at $`\varepsilon = 2^{-7}`$ relative discrepancies are $`\le 5.039 \times 10^{-4}`$ (energy), $`\le 5.040 \times 10^{-4}`$ (azimuthal stress), $`\le 1.008 \times 10^{-3}`$ (radial acceleration $`R\dot P_\rho/E`$), $`\le 4.937 \times 10^{-7}`$ (flow moment), and $`\le 2.152 \times 10^{-7}`$ (radial momentum drift $`2P_\rho/[\varepsilon^3(J + 2\int uv)]`$).

| $`\varepsilon`$ | $`b`$ | $`M`$ | $`E/(2\pi)`$ | $`R\dot P_\rho/(2\pi)`$ | Moment $`\int X\cdot p_X/(2\pi\ell\varepsilon)`$ | $`J + 2\int uv`$ | $`\min D`$ | $`P_\rho/(2\pi\varepsilon^3)`$ |
|---|---|---|---|---|---|---|---|---|
| `0.0625` | `-8` | `0.02291304044` | `0.02365189318` | `0.02217410861` | `-0.05474741351` | `-0.05474575576` | `0.999961505635` | `-0.02737321883` |
| `0.0625` | `0` | `0.02291304044` | `0.02359564235` | `0.02222900719` | `0` | `0` | `1` | `0` |
| `0.0625` | `8` | `0.02291304044` | `0.02365189318` | `0.02217410861` | `0.05474741351` | `0.05474575576` | `0.999961505635` | `0.02737321883` |
| `0.03125` | `-8` | `0.02291304044` | `0.02309774993` | `0.02272829377` | `-0.0547461839` | `-0.05474575576` | `0.999989764778` | `-0.02737296997` |
| `0.03125` | `0` | `0.02291304044` | `0.02308367501` | `0.02274198798` | `0` | `0` | `1` | `0` |
| `0.03125` | `8` | `0.02291304044` | `0.02309774993` | `0.02272829377` | `0.0547461839` | `0.05474575576` | `0.999989764778` | `0.02737296997` |
| `0.015625` | `-8` | `0.02291304044` | `0.02295921757` | `0.02286685292` | `-0.05474586365` | `-0.05474575576` | `0.99999740297` | `-0.02737290133` |
| `0.015625` | `0` | `0.02291304044` | `0.02295569808` | `0.02287027457` | `0` | `0` | `1` | `0` |
| `0.015625` | `8` | `0.02291304044` | `0.02295921757` | `0.02286685292` | `0.05474586365` | `0.05474575576` | `0.99999740297` | `0.02737290133` |
| `0.0078125` | `-8` | `0.02291304044` | `0.02292458471` | `0.0229014935` | `-0.05474578279` | `-0.05474575576` | `0.999999348353` | `-0.02737288377` |
| `0.0078125` | `0` | `0.02291304044` | `0.02292370479` | `0.0229023488` | `0` | `0` | `1` | `0` |
| `0.0078125` | `8` | `0.02291304044` | `0.02292458471` | `0.0229014935` | `0.05474578279` | `0.05474575576` | `0.999999348353` | `0.02737288377` |

---

<a id="p343"></a>
## 3. State Recurrence Versus Energy-Label Transport, Linear External Cost, and Almost-Sure Null-Ray Escape (Package 343)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Exact Energy-Current Flow Across Zeros, Return Criteria, and Arbitrary Finite-Cycle Local State Recurrence Without Energy-Label Return):**
*On flat $`\mathbb{R}^{1,3}`$ ($`\alpha = 0`$, quiet infinity $`N \to n`$, smooth $`D > 0`$, finite energy $`E`$), consider the exact energy continuity law $`\partial_t e + \mathrm{div}\,p = 0`$ and transport flow*

```math
\dot X = V(t, X), \qquad V = \frac{p}{e}, \qquad d\mu_t = e(t, x)\,d^3x, \qquad 2(e - p\cdot d) = \lvert N_t + N_d\rvert_M^2 + \sum_{a \perp d}\lvert N_a\rvert_M^2 + b \ge 0.
```

1. *(Global a.e. well-posedness across energy zeros and sufficient return criteria.) On any bounded ball of starts and finite time interval, starting with $`e(0)\ge c>0`$ and stopping trajectories at first entry into $`e \le \delta`$ ($`0 < \delta < c`$) gives total variation $`\int \mathrm{TV}(\log e)\,d\mu_0 \le \int_{\mathrm{cyl}}(\lvert e_t\rvert + \lvert\nabla e\rvert)\,d^3x\,dt < \infty`$ (expanding the cylinder by the interval length since $`\lvert V\rvert \le 1`$), so the stopped fraction vanishes as $`O(1/\log(c/\delta))`$. Exhausting $`e > 0`$, balls, and times (forward and backward) yields a unique invertible transport map $`X_{s,t}`$ (defined $`\mu_s`$ almost everywhere) with $`(X_{s,t})_\#\mu_s = \mu_t`$ (representing frame-dependent energy-current bookkeeping, distinct from added object species and from regular-preimage trajectories $`dN(1, V) = 0`$). For an isolated region $`U`$ ($`p\cdot\nu \equiv 0`$) repeating $`(N, \Pi)`$ after period $`P`$, pointwise return $`F = X_{0, P} = \mathrm{id}`$ almost everywhere with respect to $`\mu_0`$ is equivalent to vanishing mean-square displacement $`\mathcal{R}_U(P) = \mu_0(U)^{-1}\int_U\lvert F(X) - X\rvert^2\,d\mu_0(X) = 0`$. Recurrence forces pointwise return when motion is confined without mixing to 1D intervals/lines without inflow or satisfies $`V(P - t, x) = -V(t, x)`$; on circle bundles with invariant transverse label $`y`$ and loop energy $`A(y)`$, cumulative-mass coordinates evolve as $`u \mapsto u + \int_0^P j(t, 0, y)\,dt \pmod{A(y)}`$, requiring an exact integer multiple of $`A(y)`$ on a.e. circle.*
2. *(Exact local recurrence for arbitrary finite $`k \ge 1`$ with zero boundary energy flux and almost-nowhere energy-label return.) For every integer $`k \ge 1`$, set $`L = 2\pi k + 5`$ and solve in $`C^{s,\beta}(B_{L+2})`$ ($`s \ge 20`$) the elliptic fixed-point equation*

```math
u = \delta u_1 - G*(\chi\mathcal{B}(u)), \qquad u_1 = -(\partial_1, \partial_2)\frac{\sin r}{r}, \qquad G(x) = -\frac{\cos r}{4\pi r},
```

   *where $`(\Delta + 1)u + \mathcal{B}(u) = 0`$ is the exact rotating-frame graph equation for $`N = (R(-t)u, \sqrt{1 - \lvert u\rvert^2})`$, and $`\chi`$ is a smooth radial cutoff equal to $`1`$ on $`B_{L+1}`$ and $`0`$ near $`\partial B_{L+2}`$. For sufficiently small $`\delta > 0`$, contraction yields a unique symmetric solution $`u = h(\rho, z)(\cos\varphi, \sin\varphi) = \delta u_1 + O_L(\delta^3)`$ solving the exact PDE on $`B_{L+1}`$. Multiplying $`u`$ at $`t = 0`$ by a smooth radial cutoff ($`1`$ on $`B_L`$, $`0`$ outside $`B_{L + 1/2}`$) with initial velocity $`-e_3\times N`$ and evolving by the full small-data global Cauchy flow (Theorem 2.3, which extends directly to small nonzero velocity) produces a globally smooth finite-energy solution on $`\mathbb{R}^{1,3}`$ that coincides identically on $`r + t < L`$ with the exact rotating profile $`N = (\sin f\cos(\varphi - t), \sin f\sin(\varphi - t), \cos f)`$, $`f = f(\rho, z)`$. Inside $`B_{L+1}`$, writing $`S = \sqrt{1 + \lvert\nabla_{\rho, z} f\rvert^2}`$ and $`U_0 = \sqrt{1 + (\rho^{-2} - 1)\sin^2 f}`$ ($`D = S^2 U_0^2`$),*

```math
q_3 = -\frac{S\sin^2 f}{U_0}, \qquad p_\varphi = -\frac{q_3}{\rho}, \qquad p_\rho = p_z \equiv 0, \qquad e = \frac{S}{U_0}\!\left(1 + \frac{\sin^2 f}{\rho^2}\right) - 1, \qquad \Omega(\rho, z) = -\frac{q_3}{\rho^2 e}.
```

   *On the fixed torus $`U = A \times S^1`$, $`A = [0.4, 1.2] \times [-0.2, 0.2]`$ (setting locally $`s = \rho^2 + z^2 \le 1.48`$), the leading quadratic energy limit $`e_1 = \frac{1}{2}(\lvert\nabla H\rvert^2 + (1 + \rho^{-2})H^2)`$ ($`\delta^{-2} e \to e_1`$) with $`H = \rho F(s)`$, $`F(s) = (\sin\sqrt{s} - \sqrt{s}\cos\sqrt{s})/s^{3/2}`$, $`l = -2F'/F`$, $`\Omega_1 = H^2/(\rho^2 e_1) = 2/(2 + \rho^2 B(s))`$, $`B(s) = 1 - 2l + s l^2`$ obeys the grid-free alternating-series bounds $`F \ge 17/60`$, $`-1/30 \le F' \le 0`$, $`0 \le F'' \le 1/420`$, $`0 \le l \le 4/17`$, $`\lvert l'\rvert < 0.045`$, $`B \ge 9/17`$, $`B' \ge -0.09`$, whence $`\partial_{\rho^2}(\rho^2 B) \ge 9/17 - 1.44\cdot 0.09 > 0`$, proving rigorously $`0 < \Omega_1 < 1`$, $`e_1 > 0`$, and $`\partial_\rho\Omega_1 < 0`$ throughout $`A`$. Thus, for sufficiently small $`\delta`$, throughout all $`k`$ periods $`P = 2\pi`$, $`(N, \Pi)`$ repeats identically in $`U`$ with **zero instantaneous boundary energy flux** across $`\partial U`$, yet almost no energy label (with respect to $`\mu_0`$) returns at any cycle $`1 \le j \le k`$. Moreover, along a diagonal sequence $`k \to \infty`$ with $`\delta_k \downarrow 0`$,*

```math
\mathcal{R}_U(2\pi k) = \frac{\int_U 2\rho^2[1 - \cos(2\pi k\Omega)]e\,d^3x}{\int_U e\,d^3x} \longrightarrow B_0 := \frac{2\int_U \rho^2 e_1\,d^3x}{\int_U e_1\,d^3x} > 0, \qquad B_0^{(\delta_k)} - \lvert B_k^{(\delta_k)}\rvert \longrightarrow B_0,
```

   *where $`B_j^{(\delta)} = \int_U 2\rho^2 e\,\exp(2\pi i j\Omega)\,d^3x / \int_U e\,d^3x`$ uses the exact profile at amplitude $`\delta`$ and $`B_0^{(\delta)}\to B_0`$, so the mismatch persists even after minimizing over all rigid axial rotations of the observer frame. (This is a diagonal family of finite-cycle free solutions, not an eternal solution at fixed $`\delta`$.)*

**Theorem 3.2 (Linear Global-to-Local Energy Cost Under Spatial Decay and Boundary Stress-Gradient Support):**
*Let $`N`$ be a smooth solution of $`\mathcal{L}_0`$ with compact deviations from quiet rest on each slice, and for a fixed ball $`B_R`$ set $`r = \lvert x\rvert`$ and $`s = R/(R + r)`$.*

1. *(Linear global-to-local price.) If $`0 \le e, Z \le s/16`$ holds everywhere on $`[t_0, t_1]`$, then applying the weighted virial functional $`F = \int_{\mathbb{R}^3} h(x\cdot p - Y\cdot\Pi)\,d^3x`$ with weight $`h = 1/(R + r)`$ ($`-\Delta h = 2R/[r(R + r)^3]`$, giving $`F' \ge \frac{1}{2}\int h s e`$) yields an absolute constant $`C > 0`$ such that*

```math
\int_{t_0}^{t_1}\int_{r < R} e\,d^3x\,dt \le C R E.
```

   *Consequently, any subset $`U \subset B_R`$ retaining constant (or uniformly lower-bounded) energy $`E_U > 0`$ across $`k`$ periods of length $`P`$ must satisfy*

```math
\frac{E}{E_U} \ge \frac{k P}{C R},
```

   *ruling out nontrivial globally periodic solutions in this spatially decaying weak branch.*
2. *(Sharpness of linear order and boundary stress-gradient identity.) The finite-cycle rotating family of Theorem 3.1 satisfies $`0 \le e, Z \le s/16`$ for small $`\delta_k`$ and achieves the matching two-sided order $`c_A k \le E/E_U \le C_A k`$ (as $`E \le C\delta^2(L + 1)`$ and $`E_U \ge c_A\delta^2`$, allowing amplitude $`\delta_k`$ to decrease with $`k`$). Integrating the virial identity over one period $`[0, P]`$ of an exact recurrence in $`U`$ gives*

```math
\int_0^P\int_U \bigl[e - 2b - Z(B - W)\bigr]\,d^3x\,dt = \int_0^P\int_{\partial U}\bigl[x\cdot T\nu + Y\cdot M N_\nu\bigr]\,dS\,dt.
```

   *In the weak regime with $`E_U > 0`$, the left-hand side is strictly positive, proving that $`p\cdot\nu \equiv 0`$ does not remove external support via boundary stress and gradients.*

**Theorem 3.3 (Converse Pointwise Label Return Without State Recurrence and Almost-Sure Null-Ray Escape):**
1. *(Full label return at different field states.) On the single time-symmetric 3D small-data focusing solution of Theorem 2.3 ($`N(-t, x) = N(t, x)`$, $`\Pi(-t, x) = -\Pi(t, x)`$, $`e(-t, x) = e(t, x)`$, $`p(-t, x) = -p(t, x)`$), uniqueness of the energy-current flow implies*

```math
X_{-T, T}(x) = x \quad \text{for }\mu_{-T}\text{-a.e. } x \text{ and EVERY } T > 0,
```

   *whereas $`\Pi(T) \not\equiv 0`$ for every $`T > 0`$ (since $`\Pi(T) \equiv 0`$ would force a nontrivial periodic small solution of period $`2T`$, contradicting dispersive decay). Shifting both endpoints $`[-T, T]`$ does not imply retention.*
2. *(Almost-sure null-ray escape and signed radial flux deficit.) For every sufficiently small smooth compactly supported 3D Cauchy preparation on the quiet background (including small nonzero initial velocity), the flat-operator Duhamel estimate $`\|F_{\mathcal{Z}}\|_{\dot H^{-1}} \le 2(a + t)\|F_{\mathcal{Z}}\|_2 \le C\lambda^3/(1 + t)`$ for the scaling and boost fields $`\mathcal{Z} \in \{S, K_i\}`$ ($`S = t\partial_t + x\cdot\nabla`$, $`K_i = t\partial_i + x_i\partial_t`$) gives $`\|\mathcal{Z} u\|_2 \le C\lambda(1 + \log(2 + t))`$, whence $`\int(e - p\cdot d)\,dx \le C\lambda^2(1 + \log(2 + t))^2/t^2`$ for $`t \ge 1`$ ($`d = x/\lvert x\rvert`$). Therefore the total signed radial flux deficit is finite:*

```math
\int d\mu_0(y)\int_0^\infty\left(1 - \frac{d}{dt}\lvert X_{0, t}(y)\rvert\right)dt = \int_0^\infty\int_{\mathbb{R}^3}(e - p\cdot d)\,d^3x\,dt < \infty.
```

   *Hence, for almost every initial point $`y`$ with respect to $`\mu_0`$, there exist a finite lag $`\tau_\infty(y) \in L^1(\mu_0)`$ and a limiting unit direction $`d_\infty(y) \in S^2`$ such that as $`t \to +\infty`$,*

```math
\lvert X(t)\rvert = t - \tau_\infty + o(1), \qquad \frac{X(t)}{\lvert X(t)\rvert} \longrightarrow d_\infty \in S^2
```

   *(with tail angular variation $`o(t^{-1/2})`$ from $`\lvert V_\perp\rvert^2 \le 2(1 - V\cdot d)`$, while finite transverse offset from the limiting ray remains `OPEN`). Finiteness of the signed deficit integral with finite initial first moment suffices for almost-sure escape **without** assuming smallness; conversely, any energy group starting in $`B_a`$ and returning to $`B_a`$ after $`T > a`$ incurs deficit at least $`T - a`$ per unit energy (and exactly $`2T`$ across $`[-T, T]`$ in part 1).*

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Package 343)

**Table 4.** Leading-profile angular shear displacement over $`j`$ periods on the analytically certified torus $`U = [0.4, 1.2] \times [-0.2, 0.2] \times S^1`$ (`packet_343/raw/data.json`: `tube`, fine Gauss–Legendre grid $`(1536, 128)`$). Across `72` exact rotating metric jets, determinant and energy identities hold to $`\le 4.441 \times 10^{-16}`$, normal flux $`\le 1.964 \times 10^{-18}`$, canonical/charge identities $`\le 1.388 \times 10^{-17}`$, signed flux $`\le 2.082 \times 10^{-17}`$, period repeat $`\le 1.666 \times 10^{-16}`$, and radial deficit $`\le 9.854 \times 10^{-16}`$. On $`U`$, the boundary stress-gradient virial sum matches $`E_1(U)`$ to $`\le 8.882 \times 10^{-16}`$, displacement identity $`\mathcal{R}_U + \Re B_j = B_0`$ holds to $`\le 4.441 \times 10^{-16}`$, and coarse-to-fine section grid agreement ($`(1280, 96) \to (1536, 128)`$) is $`\le 2.076 \times 10^{-14}`$.

| $`j`$ | $`\mathcal{R}_U(jP)`$ | $`B_0`$ | $`\lvert B_j\rvert`$ | Rotation-minimized $`B_0 - \lvert B_j\rvert`$ |
|---|---|---|---|---|
| `1` | `1.451443317` | `1.615233881` | `1.481167903` | `0.1340659783` |
| `2` | `2.74054279` | `1.615233881` | `1.139498` | `0.4757358813` |
| `8` | `1.725473016` | `1.615233881` | `0.2694215706` | `1.345812311` |
| `32` | `1.555236306` | `1.615233881` | `0.07339636868` | `1.541837513` |
| `128` | `1.62688458` | `1.615233881` | `0.01798766002` | `1.597246221` |
| `512` | `1.614493644` | `1.615233881` | `0.003884733728` | `1.611349148` |

**Table 5.** Leading-order interior ball energy coefficient $`E_1(L) = \frac{4\pi}{3}\int_0^L [r^2(j_1'^2 + j_1^2) + 2 j_1^2]\,dr`$ without outer cutoff collar ($`L = 2\pi k + 5`$, `packet_343/raw/data.json`: `price`, fine panel quadrature $`n = 24`$). Edge identity $`L = 2\pi k + 5`$ holds identically (`0`), $`n = 16 \to 24`$ radial grid agreement is $`\le 1.260 \times 10^{-15}`$ (matching pure-stdlib recomputation to $`\le 1.000 \times 10^{-13}`$), and at $`k = 512`$ the ratio $`E_1(L)/L`$ matches the asymptotic slope $`4\pi/3`$ within relative error $`\le 1.042 \times 10^{-7}`$.

| $`k`$ | $`L = 2\pi k + 5`$ | $`E_1(L)`$ | $`E_1(L)/L`$ | $`E_1(L)/E_1(U)`$ |
|---|---|---|---|---|
| `1` | `11.28318531` | `46.82062078` | `4.149592469` | `247.8655076` |
| `2` | `17.56637061` | `73.30800818` | `4.173201727` | `388.0881191` |
| `8` | `55.26548246` | `231.4120811` | `4.187280573` | `1225.081427` |
| `32` | `206.0619298` | `863.1281216` | `4.188683093` | `4569.347573` |
| `128` | `809.2477193` | `3389.76332` | `4.188783285` | `17945.20004` |
| `512` | `3221.990877` | `13496.24242` | `4.188789769` | `71448.2833` |

**Table 6.** Linearized radial wave signed flux deficit on $`u = [a(r - t) + a(r + t)]/(2r)`$, $`a(s) = s(1 - s^2)_+^{10}`$ (`packet_343/raw/data.json`: `passage`, fine grid $`n = 48`$). Energy conservation holds to $`\le 1.089 \times 10^{-14}`$, flux-sum identity to $`\le 2.177 \times 10^{-14}`$, outgoing moment-deficit balance to $`\le 5.330 \times 10^{-14}`$, incoming balance to $`\le 9.238 \times 10^{-14}`$, symmetric $`[-t, t]`$ deficit identity $`= 2t`$ to $`\le 3.553 \times 10^{-14}`$, and $`n = 32 \to 48`$ grid agreement to $`\le 1.041 \times 10^{-13}`$ (matched by pure-stdlib recomputation to $`\le 1.000 \times 10^{-13}`$).

| $`t`$ | Mean radius $`\langle r\rangle`$ | Instantaneous deficit $`/E`$ | Cumulative on $`[0, t]/E`$ | Symmetric on $`[-t, t]/E`$ |
|---|---|---|---|---|
| `0` | `0.32636179` | `1` | `0` | `0` |
| `0.5` | `0.5425091607` | `0.1262211647` | `0.2838526293` | `1` |
| `1` | `1.015833333` | `0.01833333333` | `0.3105284567` | `2` |
| `2` | `2.007490466` | `0.003874872675` | `0.3188713235` | `4` |
| `4` | `4.003697616` | `9.321785e-04` | `0.3226641741` | `8` |
| `8` | `8.001843006` | `2.308568e-04` | `0.3245187837` | `16` |
| `16` | `16.00092078` | `5.757889e-05` | `0.3254410075` | `32` |

---

<a id="p344"></a>
## 4. Constant 2D Static Stress Tensor, Stress-Anisotropy Response Dichotomy, and Boosted Laboratory-Frame Validation (Package 344)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Pointwise Constancy of $`\mathcal{A} = L g^{-1}`$ on Arbitrary 2D Tori and the Entire Plane, and Area-Response Gram Matrix):**
*Let $`N`$ be a smooth static $`z`$ homogeneous solution of unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ either (a) periodic on an arbitrary 2D lattice $`T^2`$ or (b) defined on the entire plane $`\mathbb{R}^2`$ (with no periodicity, averaging, or initial derivative-bound assumption). In orthonormal planar coordinates $`(x_1, x_2)`$, set $`g = I_2 + dN^{\mathsf{T}} dN`$, $`L = \sqrt{\det g}`$, $`K = L(I + dN\,dN^{\mathsf{T}})^{-1}`$ (on $`T_N S^2`$, $`\det K = 1`$), and $`\mathcal{A} = L g^{-1}`$, so $`T_{ij} = \delta_{ij} - \mathcal{A}_{ij}`$, $`\partial_i\mathcal{A}_{ij} = 0`$, $`\det\mathcal{A} = 1`$, and $`\mathcal{A} > 0`$.*

1. *(Pointwise constancy of $`\mathcal{A}`$.) In both cases (a) and (b), $`\mathcal{A}`$ is **constant throughout the plane**:*
   - *On $`T^2`$:* every nonzero Fourier mode $`\widehat{\mathcal{A}}(q)`$ is proportional to $`q^\perp\otimes q^\perp`$, so quadratic pairings $`(q, -q)`$ contribute zero to the determinant, giving $`\det\langle\mathcal{A}\rangle = \langle\det\mathcal{A}\rangle = 1`$. Normalizing by $`\langle\mathcal{A}\rangle^{-1/2}`$ produces a positive matrix of unit determinant and mean trace $`2`$, forcing $`\mathcal{A} \equiv \langle\mathcal{A}\rangle`$ pointwise.
   - *On all of $`\mathbb{R}^2`$:* symmetry, zero divergence, and simple connectedness yield a smooth strictly convex potential $`f : \mathbb{R}^2 \to \mathbb{R}`$ with $`H = D^2 f = \mathrm{cof}\,\mathcal{A} > 0`$, $`\det H = 1`$. The Legendre-type map $`y = x + \nabla f(x)`$ is a global diffeomorphism of $`\mathbb{R}^2`$ onto $`\mathbb{R}^2`$ (with inverse found by minimizing strictly convex $`f(x) + \lvert x\rvert^2/2 - y\cdot x`$), and $`w(y) = \nabla f(x) - x`$ has symmetric, traceless, norm-bounded Jacobian $`D_y w = (H - I)(H + I)^{-1}`$ ($`\lvert D_y w\rvert < 1`$). Hence every component of $`D_y w`$ is bounded and harmonic on all of $`\mathbb{R}^2`$, therefore constant by Liouville's theorem, forcing $`H`$ and $`\mathcal{A}`$ constant everywhere. *(Domains with boundary or punctures break the entire-plane step; finite total energy on $`\mathbb{R}^2`$ excludes $`d > 0`$ since $`L \ge b > 1`$.)*
2. *(Instantaneous area-response Gram matrix and harmonic frame.) On $`T^2`$ (where $`\langle\cdot\rangle`$ denotes the periodic cell average; on $`\mathbb{R}^2`$, pointwise constancy of $`\mathcal{A}`$ yields the same principal weight difference $`\Delta = b - b^{-1}`$ for any normalized nonnegative spatial window weight), for planar variations with $`J v = N \times v`$, define the cell-averaged oriented area-response rows $`b_i(V) = \langle\Omega(V, N_i)\rangle`$ ($`\Omega(U, V) = N\cdot(U\times V)`$, $`b_z = 0`$; on Bloch modes $`e^{i(q\cdot x - \nu t)}`$, $`\delta\bar F_{ti} = -i\nu b_i(V)`$ and $`\delta\bar{\mathbf{B}} = i q \times b(V)`$). Using $`J^{\mathsf{T}} K^{-1} J = K`$, $`R_i = -K^{-1} J N_i`$ represents $`b_i(V) = \langle R_i\cdot K V\rangle`$, and the kinetic-norm Gram matrix is*

```math
\mathsf{W}_{ij} = \langle N_i\cdot K N_j\rangle = \langle L\rangle\delta_{ij} - \langle\mathcal{A}_{ij}\rangle.
```

   *In the eigenaxes $`(x, y)`$ of constant $`\mathcal{A} = \mathrm{diag}(b, b^{-1})`$ ($`b \ge 1`$, $`B = b^2`$, $`d = B - 1 \ge 0`$), $`\Delta = \mathsf{W}_{yy} - \mathsf{W}_{xx} = b - b^{-1} = d/b`$. Whenever $`d > 0`$, rescaling $`\xi = x/b, \eta = y`$ turns $`\nabla_i(\mathcal{A}_{ij} N_j) = 0`$ into the harmonic map equation with global oriented frame $`(e_1, e_2 = J e_1)`$ and smooth real function $`u`$ satisfying*

```math
N_\xi = A e_1, \qquad N_\eta = C e_2, \qquad A = \sqrt{d}\sinh u, \qquad C = \sqrt{d}\cosh u, \qquad \omega_\xi = -u_\eta, \qquad \omega_\eta = u_\xi, \qquad u_{\xi\xi} + u_{\eta\eta} = -AC
```

   *(so on $`T^2`$ the cell-averaged section area vanishes, $`\langle AC\rangle = 0`$, even if local area changes sign).*

**Theorem 4.2 (Unified Stress-Anisotropy Dichotomy: Visible Growth and Soft-Response Annihilation at $`\Delta > 0`$ Versus Equal-Weight Branch at $`\Delta = 0`$):**
1. *(Anisotropic visible exponential growth on $`T^2`$ and $`\mathbb{R}^2`$.) Suppose $`\Delta > 0`$ ($`d = b^2 - 1 > 0`$). In rescaled coordinates $`(\xi, \eta)`$ with induced metric $`W I_2`$ ($`W = B + A^2 = 1 + C^2`$) and kinetic weight $`K' = b K = \mathrm{diag}(B, 1)`$, the linearized equation $`K'(\partial_t^2 - \partial_z^2)V + \mathcal{H}' V = 0`$ has exact second-variation form*

```math
\langle V\cdot\mathcal{H}' V\rangle = \langle V\cdot\mathcal{J} V\rangle - \left\langle\frac{\lvert\mathcal{D} V\rvert^2}{W}\right\rangle, \qquad \mathcal{J} = -\nabla_\xi^2 - \nabla_\eta^2 - \mathrm{diag}(C^2, A^2),
```

   *where $`\mathcal{D} V = (N_\xi\cdot\nabla_\xi V - N_\eta\cdot\nabla_\eta V,\; N_\xi\cdot\nabla_\eta V + N_\eta\cdot\nabla_\xi V)`$. On the two area-response trial fields $`X = C e_1`$ and $`Y = A e_2`$ ($`I = \langle\lvert\nabla u\rvert^2/W\rangle`$):*

```math
H_X = -d\langle C^2\rangle - d^2 I < 0, \qquad H_Y = d\langle A^2\rangle - d^2 I = d\left\langle\frac{\lvert\nabla u\rvert^2}{W\cosh^2 u}\right\rangle \ge 0, \qquad M_X = B\langle C^2\rangle, \qquad M_Y = \langle A^2\rangle,
```

   *with $`H_Y > 0`$ for every nonconstant $`u`$. On $`T^2`$, launching $`(V, \dot V)\rvert_0 = (0, X)`$ (and preserving exact zero $`\mathbf{P}, \mathbf{Q}`$ via canonical momentum $`\lambda K X`$) produces strictly positive-weighted growing response $`\delta\bar F_{ty}(t) = B^{-1}\sum_j \lvert\langle X\cdot K' v_j\rangle\rvert^2 c_j(t)`$, forcing a visible unstable eigenmode with*

```math
\sigma_{\max}^2 \ge \frac{d}{B} + \frac{d^2 I}{B\langle C^2\rangle} \ge 1 - b^{-2} = \frac{2\Delta}{\sqrt{4 + \Delta^2} + \Delta},
```

   *persisting for all $`\lvert p\rvert < \sqrt{d/B}`$ and an open neighbourhood of transverse Bloch phases. On the entire plane $`\mathbb{R}^2`$ with bounded $`\lvert\nabla N\rvert`$ (which implies uniform higher derivative bounds by elliptic regularity of $`\Delta N = -\lvert\nabla N\rvert^2 N`$), compact finite-work probes $`Z_R = \chi(\xi/R, \eta/R, z/R) X`$ (or a 7-translate linear combination with zero $`\delta\mathbf{P}, \delta\mathbf{Q}`$) satisfy $`\Lambda_R = (Z_R, (\mathcal{H}' - K'\partial_z^2)Z_R)/(Z_R, K' Z_R) \le -d/B + C_0/R^2 < 0`$ for large $`R`$, yielding signed growth without assuming discrete eigenvalues:*

```math
\frac{\int \chi_R\,\delta F_{ty}(t)\,d\xi\,d\eta\,dz}{\int \chi_R\,\delta F_{ty}(0)\,d\xi\,d\eta\,dz} \ge \cosh\!\left(t\sqrt{-\Lambda_R}\right).
```

2. *(Total annihilation of soft first-order area responses at $`\Delta > 0`$.) On $`T^2`$, let $`V \in \ker\mathcal{H}`$ be **any** smooth periodic zero mode (without assuming completeness of translations). Taking any smooth curve $`N_\tau`$ along $`V`$ (equation residual $`O(\tau^2)`$), the linearized stress tensor $`\delta\mathcal{A}`$ is divergence-free with $`\mathrm{tr}(\mathcal{A}^{-1}\delta\mathcal{A}) = 0`$, forcing $`\delta\mathcal{A}`$ constant. Adapting the harmonic frame to the eigenaxes of $`\langle\mathcal{A}_\tau\rangle`$ gives $`\langle\omega_{i,\tau}\rangle = O(\tau^2)`$ in fixed coordinates, whence by $`d\omega = -N^*\Omega`$:*

```math
b_i(V) = -\left.\partial_\tau\langle\omega_i\rangle\right|_0 = 0 \qquad \forall V \in \ker\mathcal{H}.
```

   *By contour-resolvent perturbation around $`0`$, the near-zero Bloch projector $`P(q)`$ obeys $`\|b P(q)\| \le C\lvert q\rvert`$ (so at unit kinetic displacement norm, spatial area visibility is $`O(\lvert q\rvert^2)`$ and mixed visibility is $`O(\lvert\nu\rvert\lvert q\rvert)`$, nonuniformly as $`d \downarrow 0`$ or cell grows). On the entire plane $`\mathbb{R}^2`$ with bounded $`\lvert\nabla N\rvert`$ and without Bloch bands, for any sequence of uniformly $`C^3`$ bounded variations $`V_j`$ (after factoring $`e^{i(p_j z - \nu_j t)}`$, $`p_j, \nu_j \to 0`$) whose linearized PDE residual and its first derivatives vanish uniformly, every sequence of squares $`Q_j`$ of side $`R_j \to \infty`$ and planar vectors $`q_j \to 0`$ obeys*

```math
\frac{1}{\lvert Q_j\rvert}\int_{Q_j} e^{-i q_j\cdot x}\,\Omega(V_j, N_i)\,d^2x \longrightarrow 0.
```

> [Line omitted in this extract.]

```math
\langle j\rangle, \qquad \langle j\rangle n_z^2,
```

   *so one transverse area polarization vanishes on the entire circle $`n_z = 0`$ (where frequency is zero).*

**Theorem 4.3 (Laboratory-Frame Validation on Boosted Spacelike Helices: Real-Phase Exponential Growth and Analytic Longitudinal Visibility):**
*Consider spacelike helical solutions $`N = (\cos\theta(x)\cos\Phi, \cos\theta(x)\sin\Phi, \sin\theta(x))`$, $`\Phi = ky + \omega t`$, $`\kappa^2 = k^2 - \omega^2 > 0`$, $`k > 0`$, with $`c = \cos\theta`$, $`S = \sqrt{1 + \theta'^2}`$, $`U = \sqrt{1 + \kappa^2 c^2}`$.*

1. *(Admissible elliptic profiles and covariant soft-response ban.) Smooth periodic zero-mean profiles $`\theta(x)`$ obey $`\theta'' = -\kappa^2\sin\theta\cos\theta/B`$ with first integral $`U/S = b`$, $`B = b^2 = 1 + \kappa^2(1 - a^2)`$ ($`a = \sin\theta_m \in [0, 1)`$, $`d = \kappa^2(1 - a^2) > 0`$), and period $`P_x = \frac{4b}{\kappa} K(a^2)`$ (primitive period for $`a \in (0, 1)`$ with $`\theta(x + P_x/2) = -\theta(x)`$, and limiting small-oscillation period $`2\pi b/\kappa`$ at the constant equator $`a = 0`$). In the comoving latitude-phase frame $`(h, \psi)`$, the spacetime area-response covector $`(b_t, b_x, b_y, b_z) = (-\omega\langle c h\rangle, \langle c\theta'\psi\rangle, -k\langle c h\rangle, 0)`$ annihilates the limiting kernel, excluding first-order soft area signals at $`\nu, q \to 0`$ in laboratory coordinates.*
2. *(Direct laboratory real-phase exponential growth.) Naive substitution of a rest-frame growing mode $`e^{\sigma t'}`$ introduces exponential spatial growth in $`y`$. Directly in laboratory time on $`(y, z)`$ independent periodic data, the quadratic action is $`\frac{1}{2}\langle M_h h_t^2 + M_\psi\psi_t^2 - h L_h h - \psi L_\psi\psi\rangle + \langle G h\psi_t\rangle`$ with*

```math
M_h = \frac{1 + k^2 c^2}{SU}, \qquad M_\psi = \frac{c^2 S(1 + k^2 c^2)}{U^3}, \qquad \frac{L_h}{b} = -\partial_x(S^{-2}\partial_x) + (\log U)_{\theta\theta}, \qquad L_\psi = -\partial_x\!\left(\frac{c^2}{SU}\partial_x\right), \qquad G = \frac{\omega (c^2)_\theta}{S U^3}.
```

   *On the invariant block where $`h`$ has period $`P_x/2`$ and $`\psi`$ changes sign under $`x \mapsto x + P_x/2`$ ($`L_\psi > 0`$), eliminating $`\psi = -\lambda(L_\psi + s M_\psi)^{-1} G h`$ for $`e^{\lambda t}`$ ($`s = \lambda^2 \ge 0`$) gives the strictly increasing operator pencil*

```math
F(s) = L_h + s M_h + s G(L_\psi + s M_\psi)^{-1} G, \qquad L_h c = -b d\,c\bigl(U^{-2} + 2\kappa^2\sin^2\theta\,U^{-4}\bigr) < 0.
```

   *Because $`L_h`$ has Morse index exactly one on $`P_x/2`$ periodic functions (for $`a>0`$, choose the upper turning point as origin and use $`L_h\theta' = 0`$ with no interior zeros on $`(0, P_x/2)`$ to obtain a nonnegative Dirichlet subspace of codimension one and use $`c`$ as the negative trial function. For $`a=0`$, $`L_h/b=-\partial_x^2-\kappa^2/B`$ has only the constant negative mode on the half-period), $`F(s)`$ admits a unique simple lower-branch root $`s = \lambda^2 > 0`$, yielding a genuine spatially periodic laboratory-frame growing mode satisfying*

```math
\lambda^2 \ge \frac{-\langle c L_h c\rangle}{\langle M_h c^2\rangle + \langle Gc, L_\psi^{-1} Gc\rangle} > 0
```

   *(exact $`\lambda^2 = \kappa^2/(1 + k^2)`$ at the equator $`a = 0`$, with zero linearized $`E, \mathbf{P}, \mathbf{Q}`$).*
3. *(Analytic longitudinal visibility.) Including $`e^{ipz}`$ ($`\zeta = p^2 \in [0, \lambda_0/b)`$, where $`-\lambda_0 < 0`$ is the unique negative eigenvalue of $`L_h`$) replaces $`L_h \mapsto L_h + \zeta b`$ and $`L_\psi \mapsto L_\psi + \zeta c^2/b`$. Real analyticity of the simple branch $`(s(\zeta), h(\zeta))`$ on $`[0, \lambda_0/b]`$ and strict positivity of $`h(\lambda_0/b) > 0`$ prove that $`W(\zeta) = \lvert\langle c h(\zeta)\rangle\rvert^2`$ has at most finitely many zeros on $`[0, \lambda_0/b]`$; hence for **every** boost speed $`\omega/\kappa`$ the growing mode is visible in $`\delta\bar F_{ty} = -k\sqrt{s}\langle c h\rangle`$ for all sufficiently small nonzero $`0 < \lvert p\rvert < p_0`$. At $`p = 0`$ and fixed rest profile $`(\kappa, a)`$, rescaling $`t_* = \omega^2/(1 + \omega^2) \in [0, 1]`$ and $`\tau = (1 + \omega^2)s`$ preserves positivity and real analyticity up to $`t_* = 1`$ (giving $`\lambda \asymp (1 + \omega^2)^{-1/2}`$), so $`W(0) = 0`$ can occur at most at finitely many boost speeds (whether any such exceptional speed exists remains `OPEN`).*

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Package 344)

**Table 7.** Rest-frame area-response Gram weights, Hessian forms $`H_X, H_Y`$, and instability lower bound $`\sqrt{d}/b`$ on boosted-helix rest profiles (`packet_344/raw/data.json`: `rows` at $`\omega = 0`$, $`n = 256`$). Across all `36` archived rows, exact period matches pure-stdlib AGM $`K(a^2)`$ with residual `0`, stress parameter $`b^2 - 1 - d`$ holds to $`\le 1.333 \times 10^{-15}`$, first integral $`U/S - b`$ to $`\le 8.882 \times 10^{-15}`$, mean area $`\langle AC\rangle`$ to $`\le 1.475 \times 10^{-16}`$, anisotropy $`\mathsf{W}_{yy} - \mathsf{W}_{xx} - d/b`$ to $`\le 6.662 \times 10^{-16}`$, first moment $`H_X + d\langle C^2\rangle + d^2 I`$ to $`\le 7.550 \times 10^{-15}`$, second moment $`H_Y - d\langle A^2\rangle + d^2 I`$ to $`\le 4.441 \times 10^{-16}`$, normalization $`H_X - b\kappa^2\langle c L_h c\rangle`$ to $`\le 2.221 \times 10^{-16}`$, metric determinant $`D`$ to $`\le 2.935 \times 10^{-12}`$, signed flux to $`\le 5.202 \times 10^{-12}`$, profile derivative to $`\le 7.550 \times 10^{-14}`$, translation $`L_h\theta'`$ to $`\le 7.851 \times 10^{-12}`$, connection to $`\le 2.033 \times 10^{-11}`$, Jacobi check to $`\le 5.250 \times 10^{-11}`$, and full $`3\times 3`$ determinant-action second variation to $`\le 3.765 \times 10^{-8}`$.

| $`\kappa`$ | $`a`$ | $`\mathsf{W}_{xx}`$ | $`\mathsf{W}_{yy}`$ | $`H_X`$ | $`H_Y`$ | Lower bound $`\sqrt{d}/b`$ |
|---|---|---|---|---|---|---|
| `0.75` | `0` | `0` | `0.45` | `-0.31640625` | `0` | `0.6` |
| `0.75` | `0.4` | `0.03627596171` | `0.4256564282` | `-0.2509257999` | `0.01392901945` | `0.566465226` |
| `0.75` | `0.9` | `0.1731096217` | `0.2746939793` | `-0.0335159503` | `0.0168356176` | `0.3107339993` |
| `2` | `0` | `0` | `1.788854382` | `-16` | `0` | `0.894427191` |
| `2` | `0.4` | `0.1499135217` | `1.759061681` | `-13.15965989` | `0.2334924542` | `0.8778622909` |
| `2` | `0.9` | `0.9762288259` | `1.549100381` | `-2.065749636` | `0.4804234767` | `0.6571287407` |

**Table 8.** Laboratory-frame real-phase growing mode at $`p = 0`$ across all `18` tested $`(\kappa, a, \omega/\kappa)`$ combinations (`packet_344/raw/data.json`: `rows`, $`n = 256`$ with $`m = 16`$ and $`m = 32`$ matrix spectral residuals directly from JSON). Across all `18` cases, normalized visibility projection $`\langle c h\rangle/\sqrt{\langle c^2\rangle}`$ is strictly nonzero (`0.9778–1.0000`), exact equator formula matches to $`\le 2.271 \times 10^{-14}`$, Schur bound shortfall is $`\le 2.776 \times 10^{-17}`$ (`0` at rest), $`m = 16 \to 32`$ rate refinement is $`\le 8.216 \times 10^{-14}`$, visibility refinement is $`\le 8.882 \times 10^{-16}`$, matrix spectral residual is $`\le 1.126 \times 10^{-13}`$, and independent pure-stdlib shifted off-grid strong-form PDE verification (`verify_paper_xci.py`, $`2n`$ nodes shifted by `0.375` grid steps) confirms visibility reconstruction to $`\le 1.222 \times 10^{-15}`$ and off-grid differential PDE residuals $`\le 4.912 \times 10^{-7}`$ at $`m = 16`$ dropping to $`\le 1.152 \times 10^{-13}`$ at $`m = 32`$.

| $`\kappa`$ | $`a`$ | $`\omega/\kappa`$ | Schur lower bound | Spectral $`\lambda`$ | Normalized visibility | Spectral residual ($`m = 16`$) | Spectral residual ($`m = 32`$) |
|---|---|---|---|---|---|---|---|
| `0.75` | `0` | `0` | `0.6` | `0.6` | `1` | `1.271e-14` | `1.039e-16` |
| `0.75` | `0` | `1` | `0.5144957554` | `0.5144957554` | `1` | `7.219e-17` | `1.776e-14` |
| `0.75` | `0` | `4` | `0.2307692308` | `0.2307692308` | `1` | `5.529e-17` | `2.880e-16` |
| `0.75` | `0.4` | `0` | `0.5743830069` | `0.5746483548` | `0.9998880615` | `9.857e-15` | `1.519e-14` |
| `0.75` | `0.4` | `1` | `0.4716252249` | `0.4823921085` | `0.9999726696` | `3.643e-15` | `9.231e-15` |
| `0.75` | `0.4` | `4` | `0.1943801186` | `0.2060711079` | `0.9999561615` | `1.118e-14` | `2.550e-14` |
| `0.75` | `0.9` | `0` | `0.323688496` | `0.3257200663` | `0.9992829107` | `6.869e-15` | `2.503e-15` |
| `0.75` | `0.9` | `1` | `0.2199811471` | `0.226139515` | `0.9999676523` | `4.916e-15` | `7.285e-16` |
| `0.75` | `0.9` | `4` | `0.07303547461` | `0.07519234076` | `0.9987766952` | `1.268e-14` | `1.474e-14` |
| `2` | `0` | `0` | `0.894427191` | `0.894427191` | `1` | `2.929e-16` | `2.421e-14` |
| `2` | `0` | `1` | `0.6666666667` | `0.6666666667` | `1` | `2.599e-16` | `9.526e-14` |
| `2` | `0` | `4` | `0.2407717062` | `0.2407717062` | `1` | `2.048e-16` | `6.229e-15` |
| `2` | `0.4` | `0` | `0.9064981699` | `0.9087979587` | `0.9993358474` | `6.975e-16` | `7.298e-15` |
| `2` | `0.4` | `1` | `0.6752837414` | `0.6785421565` | `0.9993133155` | `1.012e-14` | `1.302e-16` |
| `2` | `0.4` | `4` | `0.2437348766` | `0.2455146736` | `0.9992885684` | `1.579e-14` | `5.049e-14` |
| `2` | `0.9` | `0` | `0.7557263434` | `0.8288158155` | `0.9778538668` | `2.327e-14` | `1.068e-13` |
| `2` | `0.9` | `1` | `0.5378395802` | `0.5935634179` | `0.9823945907` | `1.563e-14` | `3.261e-14` |
| `2` | `0.9` | `4` | `0.1855440868` | `0.2038618017` | `0.9870372117` | `2.920e-14` | `1.126e-13` |

---

<a id="p345"></a>
## 5. Dual 1D Conserved Currents, Nonlinear Orbital Locking, Close Opposite-Velocity Pairs, and Complete Work-Label Replacement (Package 345)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Dual 1D Conserved Currents, Exact Proportionality, Nonlinear Orbital Locking, and Joint-Necessity Counterexamples):**
*Work in $`1 + 1`$ active dimensions (per unit transverse area) of unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ over the uniform equatorial rotor $`N_\infty(t) = (\cos at, \sin at, 0)`$ ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, axis $`b = e_3`$), with $`V = N_t`$, $`Y = N_x`$, $`D = (1 + \lvert Y\rvert^2)(1 - \lvert V\rvert^2) + (V\cdot Y)^2 > 0`$, $`\Pi = \mathcal{L}_V`$, total energy density $`h = (1 + \lvert Y\rvert^2)/\sqrt{D} = e + 1`$, momentum density $`p = -\Pi\cdot Y`$, axial Noether current $`q = (N\times\Pi)_3`$, $`j = (N\times\mathcal{L}_Y)_3`$, excess work $`w = h - s - aq`$, and work flux $`F = p - aj`$, on the uniformly regular branch where $`A = (1 + p)/h`$ and $`B = (1 - p)/h`$ lie in a compact subinterval of $`(0, 1)`$ and equal $`s`$ outside finite free trains.*

> [Line omitted in this extract.]

```math
\frac{w_1\,dx - F_1\,dt}{a} = r\,dX - l\,dT, \qquad r = 1 - e_3\cdot(n\times n_T), \qquad l = e_3\cdot(n\times n_X), \qquad \mathcal{M} = \int r\,dX,
```

```math
\epsilon = \frac{\phi_T^2 + \phi_X^2}{2} + 1 - \cos\phi, \qquad \pi = -\phi_T\phi_X, \qquad \tau = \frac{\phi_T^2 + \phi_X^2}{2} - 1 + \cos\phi, \qquad \mathcal{H} = \int\epsilon\,dX, \qquad \mathcal{P} = \int\pi\,dX,
```

   *with $`r_T + l_X = 0`$, $`\lvert l\rvert \le r`$, $`\epsilon_T + \pi_X = 0`$, $`\pi_T + \tau_X = 0`$, and $`\lvert\pi\rvert \le \epsilon`$. For any moving window $`[Z(T) - L, Z(T) + L]`$ and either current $`(f, g) \in \{(r, l), (\epsilon, \pi)\}`$ with $`B_f = \int_{Z - L}^{Z + L}(X - Z)f\,dX`$, exact integration by parts gives*

```math
\int_{T_0}^{T_1}\int_{Z - L}^{Z + L}(g - Z' f)\,dX\,dT = \bigl[B_f\bigr]_{T_0}^{T_1} + \int_{T_0}^{T_1}\bigl[(X - Z)(g - Z' f)\bigr]_{Z - L}^{Z + L}\,dT.
```

2. *(Exact moving-transition proportionality and nonlinear orbital locking.) For smooth unit-winding states with finite $`(\mathcal{M}, \mathcal{H})`$ ($`\phi(-\infty) = 0, \phi(+\infty) = 2\pi`$, vanishing far fluxes), set $`v = \mathcal{P}/\mathcal{H}`$ ($`\lvert v\rvert < 1`$), $`R = \sqrt{1 - v^2}`$, $`\delta = \mathcal{H} - v\mathcal{P} - 8R`$, and $`\mu = \lvert\mathcal{M} - 2R\rvert`$. The exact Bogomolny identity*

```math
2\delta = \int_{\mathbb{R}}\bigl[(\phi_T + v\phi_X)^2 + (R\phi_X - 2\sin(\phi/2))^2\bigr]\,dX \ge 0
```

   *attains equality precisely, up to a constant axial phase, on the moving transition $`n_1 + i n_2 = e^{iT}(v + i R\tanh y)`$, $`n_3 = -R\,\mathrm{sech}\,y`$ ($`y = (X - vT - X_0)/R`$), on which **both currents are strictly proportional as differential forms**:*

```math
(r, l) = \mathrm{sech}^2 y\,(1, v) = \frac{R^2}{4}(\epsilon, \pi), \qquad \mathcal{M} = 2R, \qquad \mathcal{H} = \frac{8}{R}, \qquad \mathcal{P} = \frac{8v}{R},
```

   *travelling at physical speed $`sv`$ on cleared plateaus (zero excess $`E, P`$, axial charge $`-2R`$, internal work $`2aR`$). Now fix any speed margin $`\lvert v\rvert \le v_* < 1`$. For $`0 < \delta \ll 1`$, $`L = 2 + \lvert\log\delta\rvert`$, and $`\rho_L = L\sqrt{\delta}`$, the clipped first-moment equation $`\int \mathrm{clip}(X - Z, -L, L)\epsilon(T, X)\,dX = 0`$ defines a unique smooth centre $`Z(T)`$ (avoiding finite-first-moment assumptions) satisfying, with constants $`c = c(v_*)`$ independent of time, profile, and tail distance,*

```math
\lvert Z' - v\rvert \le c\delta, \qquad \int_{\lvert X - Z\rvert > L}\epsilon\,dX \le c\delta, \qquad \int_{\lvert X - Z\rvert > L} r\,dX \le \mu + c\rho_L,
```

   *and whenever $`\mu + \rho_L \ll 1`$,*

```math
\left\|\epsilon - \frac{4}{R^2} g_Z\right\|_1 + \left\|\pi - \frac{4v}{R^2} g_Z\right\|_1 \le c\sqrt{\delta}, \qquad \|r - g_Z\|_1 + \|l - v g_Z\|_1 \le c\sqrt{\mu + \rho_L}, \qquad g_Z = \mathrm{sech}^2\!\left(\frac{X - Z}{R}\right).
```

   *Because $`X = Z(T)`$ is strictly subluminal and constant $`t`$ slices have slope $`\lvert T'(X)\rvert \le \beta < 1`$, the exterior bounds transfer directly to laboratory slices $`t = \mathrm{const}`$ upon expanding the window radius to $`L/(1 - \beta)`$ (and physical length factor $`\sup(A + B)/(C_A + C_B)`$): all labels farther from the two extreme levels of their respective current than its exterior error bound remain inside the tube throughout any finite interval, even under total-work label replacement. (Global budget inputs $`\delta, \mu`$ or boundary flux accounting are required — a single local window snapshot does not determine global integrals.)*

3. *(Joint-necessity counterexamples.) Neither small $`\delta`$ alone nor small $`\mu`$ alone locks both currents. Taking a compactly truncated static transition ($`\mathcal{H} \to 8, \mathcal{M} \to 2`$) plus a distant right-hand perturbation $`\phi = 2\pi`$, $`\phi_T = -2 f'(X)`$ (odd compact smooth $`f`$ for zero transverse charge) adds $`r = 1 - \cos f, l = 0, \epsilon = 2(f')^2, \pi = 0`$. Scaling $`f = L^{-1/2} F((X - X_L)/L)`$ ($`L \to \infty`$) produces arbitrarily small $`\delta = O(L^{-2})`$ with finite exterior work $`\int r \to \frac{1}{2}\int F^2 > 0`$; conversely, scaling $`f = \sqrt{h} F((X - X_h)/h)`$ ($`h \downarrow 0`$) gives $`\int r = O(h^2)`$ ($`\mu \to 0`$) with finite exterior angular integral $`\int\epsilon = 2\int(F')^2 > 0`$.*

**Theorem 5.2 (Identical-Budget Phase-Matched Closure, Arbitrarily Close Opposite-Velocity Pairs with Antipodal Wake, and Complete Total-Work Replacement):**
> [Line omitted in this extract.]

```math
E_A = E_B = e > a(R + \alpha_v), \qquad h_A = h_B = -2se, \qquad g_A = 2R - 2ae - 2\alpha_v, \qquad g_B = 2R - 2ae + 2\alpha_v, \qquad T_0 = ae - R,
```

*yielding exact global budgets $`E = W = 2e`$, $`\mathbf{P} = \mathbf{Q} = 0`$ on every time slice (even during train overlap).*

1. *(Arbitrarily close opposite-velocity Cauchy pairs and antipodal equatorial wake.) Place the two trains at sufficiently negative arguments of $`\xi,\zeta`$ so that they leave the central strip for $`t\ge0`$. With primitives measured from minus infinity, the central strip has $`T=at+R-ae`$, $`x=s\sigma`$ and $`X=a\sigma-2\alpha_v+X_0`$. Here the translation $`X_0`$ is absorbed into the coordinate, so $`y=(X-vT)/R`$. Setting $`v = \pm u`$ ($`u > 0`$ arbitrarily small) with $`X_0 = 2\alpha_v + v(R - ae)`$ places both initial transitions at $`x = 0`$ with identical winding $`d = 1`$, identical $`E, \mathbf{P}, \mathbf{Q}, \mathcal{M}, \mathcal{H}`$, identical central initial densities $`w_1 = \frac{a^2}{s}\mathrm{sech}^2 y`$ and $`\epsilon`$, opposite $`\mathcal{P}, l`$, and for every integer $`j \ge 0`$*

```math
\|N_+(0) - N_-(0)\|_{H^{j+1}(\mathbb{R})} + \|\Pi_+(0) - \Pi_-(0)\|_{H^j(\mathbb{R})} \le C_j u.
```

   *At $`t = D_0/(s u)`$ ($`D_0 \gg L \gg s/a`$), the two transitions stand at $`\pm D_0`$: in the right window $`[D_0 - L, D_0 + L]`$, the $`+u`$ solution carries fraction $`\tanh(aL/(sR))`$ of both $`\mathcal{M}`$ and $`\mathcal{H}`$, while the $`-u`$ solution carries at most $`\frac{1}{2}[1 - \tanh(a(2D_0 - L)/(sR))]`$ — order-one separation in time $`O(1/u)`$ driven by opposite initial flux. As $`aD_0/(sR)\to\infty`$ at the vacated origin $`x = 0`$, both currents vanish exponentially while the equatorial longitudes differ by $`\alpha_u + \alpha_{-u} = \pi`$ (antipodal wake $`N_+ \cdot N_- \to -1`$) relative to identical outer rotors.*
2. *(Complete total-work label replacement during moving-transition crossing.) Splitting off a zero-charge right-moving free train $`C`$ with $`(h_C, g_C) = -2J(s, a)`$, $`J > 2aR`$ ($`E_C = W_C = J`$, $`P_C = sJ`$, $`Q_{3C} = 0`$, $`e > J + a(R + \alpha_v)`$) and adjusting $`B`$ by $`-(h_C, g_C)`$ preserves the exact global budgets $`E = W = 2e`$, $`\mathbf{P} = \mathbf{Q} = 0`$. Crossing the moving transition imparts*

```math
\Delta T = -aJ, \qquad \Delta X = 0, \qquad \Delta x_{\mathrm{center}} = -svJ,
```

   *and shifts the left-accumulated $`w_0`$ primitive across the transition window by $`-J`$ while leaving the $`w_1`$ primitive interval (length $`\le 2aR < J`$) unchanged. Therefore the initial and final **total-work ($`w = w_0 + w_1`$) label intervals are strictly disjoint** (positive label gap), whereas the cumulative internal labels are $`R(1+\tanh y)`$ and $`4(1+\tanh y)/R`$. Thus every level of either current initially in a tube $`y_1<y<y_2`$ stays in that tube throughout the encounter. (Choosing $`aJ = 2\pi n`$ eliminates the net asymptotic phase shift while leaving the spatial delay $`\Delta x_{\mathrm{center}} = -svJ`$ intact for $`v \neq 0`$.)*

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Package 345)

**Table 9.** Arbitrarily close opposite-velocity Cauchy pairs ($`v = \pm u`$, $`a = 0.8`$, $`s = 0.6`$, $`e = 6`$, $`J = 2.5`$, `packet_345/raw/data.json`: `pairs` at $`n = 18`$). At $`t = J + 10/(su)`$, the transitions sit at $`x = \pm 10`$; the right-window $`[7, 13]`$ share of the $`-u`$ branch is evaluated via the positive-square formula $`(a^2/s)(N_3/R)^2`$ (matching the analytic tail $`(1 + e^{34a/(sR)})^{-1} - (1 + e^{46a/(sR)})^{-1}`$ to relative error $`\le 1.100 \times 10^{-14}`$, whereas direct charge subtraction loses FP64 precision at $`\le 1.066 \times 10^{-15}`$). Late wake dot product $`N_+ \cdot N_-`$ at $`x = 0`$ certifies antipodal phase opposition ($`\alpha_u + \alpha_{-u} = \pi`$).

| $`u`$ | Initial max diff | Late time $`t`$ | Right share ($`+u`$) | Right share ($`-u`$) | Wake $`N_+ \cdot N_-`$ at $`x = 0`$ |
|---|---|---|---|---|---|
| `0.04` | `0.1066663248` | `419.1666667` | `0.9993335822` | `1.977944e-20` | `-0.99999999997949` |
| `0.02` | `0.05333316104` | `835.8333333` | `0.999330372` | `2.032566e-20` | `-0.99999999997914` |
| `0.01` | `0.02666658035` | `1669.166667` | `0.9993295679` | `2.046440e-20` | `-0.99999999997905` |

**Table 10.** Passing zero-charge free-train crossing ($`J = 2.5 > 2aR`$) and complete total-work label replacement across all six moving branches (`packet_345/raw/data.json`: `pairs` at $`n = 18`$). Across all slices and both quadrature orders ($`n = 12, 18`$), crossing-contact alignment holds to $`\le 2.177 \times 10^{-14}`$, pointwise unit/tangent/signed/work/current/angle/$`h`$ checks to $`\le 3.109 \times 10^{-15}`$, conserved global budgets ($`E = W = 12, P = 0, \mathbf{Q} = 0, W_1 = 2aR, \mathcal{H} = 8/R, \mathcal{P} = 8v/R, d = 1`$) to $`\le 9.557 \times 10^{-13}`$, grid agreement $`n = 12 \to 18`$ to $`\le 1.123 \times 10^{-12}`$, late-time exact match `0`, total/train label shifts $`= J`$ to $`\le 2.168 \times 10^{-13}`$, inner work-label invariance to $`\le 1.180 \times 10^{-13}`$, and exact inner label formula to $`\le 1.211 \times 10^{-13}`$.

| $`v`$ | Crossing time $`t_{\mathrm{cross}}`$ | Sampled $`\min D`$ | $`W_1`$ | Angular $`\mathcal{H}`$ | Angular $`\mathcal{P}`$ | Total-work label gap |
|---|---|---|---|---|---|---|
| `0.04` | `132.9896768` | `0.2102709543` | `1.598719488` | `8.00640769` | `0.3202563076` | `0.9023459275` |
| `-0.04` | `122.3533883` | `0.2102709525` | `1.598719488` | `8.00640769` | `-0.3202563076` | `0.9023459275` |
| `0.02` | `130.1678043` | `0.2102709514` | `1.599679968` | `8.00160048` | `0.1600320096` | `0.9013912226` |
| `-0.02` | `124.8560444` | `0.2102709513` | `1.599679968` | `8.00160048` | `-0.1600320096` | `0.9013912226` |
| `0.01` | `128.7996237` | `0.2102709513` | `1.599919998` | `8.00040003` | `0.0800040003` | `0.9011526397` |
| `-0.01` | `126.1445406` | `0.2102709513` | `1.599919998` | `8.00040003` | `-0.0800040003` | `0.9011526397` |

**Table 11.** Perturbed unit-winding transition clipped-moment centre velocity control (`packet_345/raw/data.json`: `shapes` at $`n = 18`$, $`v_0 = 0.3`$). The Bogomolny square identity matches $`\delta`$ to $`\le 2.513 \times 10^{-15}`$, gap identity is exact (`0`), window width $`L = 2 + \lvert\log\delta\rvert`$ holds to $`\le 8.882 \times 10^{-16}`$, $`n = 12 \to 18`$ shape grid agreement is $`\le 6.120 \times 10^{-12}`$ (matched by pure-stdlib Gauss–Legendre recomputation to $`\le 1.000 \times 10^{-12}`$), and every observed centre speed error $`\lvert Z' - v\rvert`$ lies strictly below the exterior-tail upper bound $`(1 + \lvert v\rvert)(\mathcal{H} - \mathcal{H}_{\mathrm{in}})/\mathcal{H}_{\mathrm{in}}`$.

| Amplitude $`d_{\mathrm{amp}}`$ | Type $`i`$ | $`v = \mathcal{P}/\mathcal{H}`$ | $`\delta`$ | Clipped centre $`Z`$ | Speed error $`\lvert Z' - v\rvert`$ | Exterior upper bound |
|---|---|---|---|---|---|---|
| `0.1` | `0` | `0.2662349162` | `0.001134060041` | `0` | `6.882258e-10` | `2.580937e-08` |
| `0.1` | `1` | `0.3032171187` | `0.001517220502` | `-0.003425396046` | `1.193365e-10` | `4.834181e-08` |
| `0.05` | `0` | `0.2832571588` | `0.0002902767064` | `0` | `1.950490e-11` | `1.494951e-09` |
| `0.05` | `1` | `0.3016236556` | `0.0003792958131` | `-0.001730198756` | `3.294642e-12` | `2.641164e-09` |

---

## 6. Tier III — Exclusions, Negative Controls, and `OPEN` Ledger

### 6.1 Exhaustive Exclusions and Negative Controls (`REJECTED.md`, Packages 342–345)

No mid-run correction notes (`CORRECTION.md`) were required across Packages 342–345. Every item recorded in `packet_342..345/REJECTED.md` (`23` exclusions total) is listed explicitly below:

- **Package 342 (`packet_342/REJECTED.md`, `6` items):**
  1. *Infinite total work is required for assembly:* refuted by the finite-work azimuthal ring (Theorem 2.2) and independently by the symmetry-free 3D small-data focusing pair (Theorem 2.3).
  2. *Any shrinking cross-section is a 3D point clump:* in Theorem 2.2, every ball of radius $`L = o(R)`$ carries vanishing fraction $`O(L/R)`$ of total work.
  3. *Future focusing versus dispersion is determined by pointwise $`N`$, $`e`$, $`D`$, spatial stresses, and global integrals:* refuted by the time-reversed pairs in Theorems 2.2 and 2.3 (identical pointwise snapshots and global budgets, opposite $`\Pi`$; moreover, zero initial flux $`b = 0`$ does not prevent subsequent compression).
  4. *Eternal weak-map retention of a positive time-averaged energy share inside a fixed or subluminal moving ball:* excluded by Theorem 2.1(2) within its uniform $`(e_*, Z_*, v)`$ hypothesis (rare returns remain unexcluded).
  5. *Emptying of a fixed window proves dispersion:* refuted by the width-preserving ground-state ring control $`w = e^{iT} Q`$ in Theorem 2.2(3), which drifts off the initial circle while preserving its profile on controlled intervals (limit order and time horizon are essential).
  6. *Radial acceleration requires nonzero global vector momentum:* refuted by Theorem 2.2(1), where azimuthal stress $`T_{\varphi\varphi}`$ drives $`\dot P_\rho > 0`$ at identically zero azimuthal energy flux $`p_\varphi \equiv 0`$ and zero global $`\mathbf{P}`$.
- **Package 343 (`packet_343/REJECTED.md`, `6` items):**
  1. *Exact recurrence of $`(N, \Pi)`$ with zero boundary energy flux implies pointwise energy-label return:* refuted for arbitrary finite cycle count $`k`$ by Theorem 3.1(2), even after minimizing over rigid rotations of the frame.
  2. *Pointwise return of all energy labels implies state recurrence:* refuted by Theorem 3.3(1), where $`X_{-T, T}(x) = x`$ a.e. on every $`[-T, T]`$ in one solution while $`\Pi(T) \neq \Pi(-T)`$.
  3. *Arbitrarily long label-return intervals in a single solution imply retention:* refuted by Theorem 3.3(1)–(2) (shifting both endpoints $`[-T, T]`$ coexists with almost-sure null-ray escape from any fixed start).
  4. *Zero boundary energy flux implies no interaction with the exterior:* refuted by the boundary virial identity of Theorem 3.2(2), which has a strictly positive boundary stress-gradient integral already in the weak regime.
  5. *External preparation cost relative to retained energy can be uniformly bounded across arbitrary cycle counts:* contradicted by Theorem 3.2(1) under spatial decay $`0 \le e, Z \le s/16`$ for constant retained $`E_U > 0`$ at fixed ball radius and period (not claimed without spatial decay or on strong branches).
  6. *Finiteness of the signed radial flux deficit is necessary for every form of escape:* only sufficiency for Theorem 3.3(2) is proved; necessity in full generality is not established, and averaged flux measurements do not recover individual streamline angles.
- **Package 344 (`packet_344/REJECTED.md`, `6` items):**
  1. *Cell averaging can hide local stress anisotropy across differently oriented patches of a static 2D map:* excluded by pointwise constancy of $`\mathcal{A}`$ on both $`T^2`$ and $`\mathbb{R}^2`$ in Theorem 4.1(1) (domains with boundary are not covered).
  2. *Two nonzero instantaneous area-response rows imply two soft propagating modes:* at $`d > 0, A \not\equiv 0`$ both Gram weights are positive yet all zero-mode area responses vanish (Theorem 4.2(2)), and positivity of $`H_Y`$ does not imply stability of states carrying that readout.
  3. *Exponential growth is necessarily hidden from an averaged area-response instrument:* refuted by Theorem 4.2(1) ($`T^2`$ and $`\mathbb{R}^2`$) and Theorem 4.3(3) (laboratory boosted helices).
  4. *Lorentz-boosting a rest-frame growing mode suffices to prove spatially periodic laboratory-frame growth:* naive boosting turns $`e^{\sigma t'}`$ into an exponentially growing function of $`y`$; direct laboratory-frame proof is provided by Theorem 4.3(2).
  5. *Any periodic zero-mean profile $`\theta(x)`$ is an admissible helical background:* admissibility requires the exact ODE $`\theta'' = -\kappa^2\sin\theta\cos\theta/B`$ (Theorem 4.3(1)); off-shell profiles cannot be interpreted as free modes of an exact background.
  6. *At equal nonzero weights ($`\Delta = 0`$), two soft area-response waves propagate in all directions:* Theorem 4.2(3) loses one transverse polarization on the entire circle $`n_z = 0`$, group transport is strictly along $`z`$, and only $`\mathcal{H} \ge 0`$ (permitting secular drift) is proved.
- **Package 345 (`packet_345/REJECTED.md`, `5` items):**
  1. *Complete replacement of total-work labels proves loss of the moving state:* refuted by Theorem 5.2(2), where total-work ($`w`$) label intervals become strictly disjoint while both internal currents stay locked inside the moving transition tube.
  2. *Direction of motion is determined by global $`(E, P, \mathbf{Q}, d, \mathcal{M}, \mathcal{H})`$ and central densities alone:* refuted by the arbitrarily close opposite-velocity pair of Theorem 5.2(1) (differing in initial fluxes while preserving uniqueness of Cauchy evolution).
  3. *Small $`\delta`$ alone or small $`\mu`$ alone locks both conserved currents:* refuted by the broad and narrow distant-perturbation counterexamples of Theorem 5.1(3) (and neither peak tracking nor an unclipped first moment is used as a stable centre).
  4. *A zero or negative floating-point difference after catastrophic cancellation certifies a physical zero or sign change:* in `packet_345/raw/data.json`, both direct charge subtraction and the positive-square formula are preserved, with the latter valid specifically on cleared plateaus of the exact profile.
  5. *An equatorial phase shift without current measurement distinguishes a wake from transport:* derivative-angle winding and target longitude measure distinct observables; constant phase plateaus carry zero $`r`$ and $`\epsilon`$.

### 6.2 Complete `OPEN` Ledger (Table 12)

**Table 12.** All `18` open pure-PDE problems recorded verbatim in scope across `packet_342..345/OPEN.md`.

| ID | Pkg | Archive Source | Concise Pure-PDE Open Problem Statement | Status |
|---|---|---|---|---|
| `OPEN-342.1` | 342 | `packet_342/OPEN.md` | At fixed azimuthal index $`m`$, determine whether cross-sectional compression in the meridional ring equation reaches the regime where the weak-map bound fails before unloading begins (tracking tube width, independent centre, $`\min D`$, boundary inflow, and local $`g`$ budget; note the ball-weighted budget does not automatically transfer to a long tube). | `OPEN` |
| `OPEN-342.2` | 342 | `packet_342/OPEN.md` | Stability of azimuthal-ring compression against azimuthal modulations at the cross-sectional thickness scale, and whether simultaneous 3D compression from zero initial velocity everywhere can occur (the 3D pair uses prepared inward motion). | `OPEN` |
| `OPEN-342.3` | 342 | `packet_342/OPEN.md` | For arbitrary strong fields, whether negative local $`g`$ contributions can sustain a positive energy share over long times while maintaining regularity; strong maps leaving a hemisphere and non-quiet asymptotic backgrounds remain open. | `OPEN` |
| `OPEN-342.4` | 342 | `packet_342/OPEN.md` | Uniform limit of a single sequence up to the envelope breakdown time $`T \uparrow T_c`$, as well as singularity formation, reflection, exact periodic remnants, or global scattering for general full-PDE solutions. | `OPEN` |
| `OPEN-343.1` | 343 | `packet_343/OPEN.md` | Optimal minimal total energy required for a prescribed $`k`$ period local recurrence history at a fixed nonzero retained energy $`E_U`$ without the spatial-decay hypothesis $`0 \le e, Z \le s/16`$ (where the rotating family allows decreasing amplitude with $`k`$). | `OPEN` |
| `OPEN-343.2` | 343 | `packet_343/OPEN.md` | Existence of a global strong finite-energy periodic solution with zero external energy flux and no global pointwise return of energy labels (the rotating construction only provides an arbitrarily long causally shielded finite interval). | `OPEN` |
| `OPEN-343.3` | 343 | `packet_343/OPEN.md` | Breaking axial symmetry: whether a free 3D solution can sustain internal energy-label permutation without invariant circles (requiring mean-square displacement and nested-domain checks separating external replacement). | `OPEN` |
| `OPEN-343.4` | 343 | `packet_343/OPEN.md` | Whether small-data 3D evolution forces a finite transverse displacement of almost every energy-current streamline relative to its asymptotic null ray (finite radial lag and limiting direction follow from the deficit integral, but transverse integrability after subtracting the ray is unproved). | `OPEN` |
| `OPEN-343.5` | 343 | `packet_343/OPEN.md` | What fraction of total energy-current transport labelling is operationally readable by a separate weak probe wave of the same field without recording the full field history. | `OPEN` |
| `OPEN-344.1` | 344 | `packet_344/OPEN.md` | What replaces pointwise constancy of $`\mathcal{A}`$ and zero-mode annihilation for genuinely 3D static maps (where $`\det(L g^{-1}) = L`$) or genuinely non-stationary backgrounds that cannot be reduced to statics by a Lorentz boost. | `OPEN` |
| `OPEN-344.2` | 344 | `packet_344/OPEN.md` | Near-isotropic small $`\Delta`$ / long-period / low-frequency crossover where the soft-projection bound is nonuniform: whether a visible soft signal can persist long before exponential growth dominates at fixed probe wavelength across angles. | `OPEN` |
| `OPEN-344.3` | 344 | `packet_344/OPEN.md` | Whether there exists even a single exceptional boost speed with exact zero laboratory visibility $`W(0) = 0`$ at $`p = 0`$ for a nontrivial helical profile (finiteness is proved and non-vanishing is verified on the sampled set; small nonzero $`p`$ is settled). | `OPEN` |
| `OPEN-344.4` | 344 | `packet_344/OPEN.md` | Full spectral structure on the non-periodic entire plane $`\mathbb{R}^2`$ at equal weights ($`\Delta = 0`$) beyond translations, control of spatially unbounded variation amplitudes, and whether joint multi-component stress-energy readouts distinguish modes invisible to averaged area response. | `OPEN` |
| `OPEN-344.5` | 344 | `packet_344/OPEN.md` | Nonlinear reconfiguration rate and final asymptotic state seeded by the negative quadratic form, as well as the inverse problem of generating extended backgrounds from localized initial data. | `OPEN` |
| `OPEN-345.1` | 345 | `packet_345/OPEN.md` | Under slow transverse modulation of a 1D moving transition, compute the source terms of both 1D current balances directly on the full field to determine which balance first leaks along the layer and the time scale of loss of orbital locking. | `OPEN` |
| `OPEN-345.2` | 345 | `packet_345/OPEN.md` | Sharp admissible region of $`(\mathcal{H}, \mathcal{P}, \mathcal{M})`$ for phase-closed unit-winding states and sharpness of the logarithmic factor $`L = 2 + \lvert\log\delta\rvert`$ in the locking error $`\rho_L = L\sqrt{\delta}`$. | `OPEN` |
| `OPEN-345.3` | 345 | `packet_345/OPEN.md` | On a finite spatial aperture with known boundary inflows, establish a quantitative horizon of unambiguous forecast without prior knowledge of distant global budgets (given the separate-tail counterexamples). | `OPEN` |
| `OPEN-345.4` | 345 | `packet_345/OPEN.md` | For two opposite-winding transitions in the zero-total-winding sector, establish an analogous retention criterion for both packets after overlap (the close pair compares two distinct single-winding launches). | `OPEN` |

---
