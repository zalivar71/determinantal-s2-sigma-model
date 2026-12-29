# Study LXXXIII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, Symbol Conventions, and Verification Architecture

All continuum theorems and numerical controls in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (flat signature $`-+++`$, $`c = 1`$) at its pure root branch $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N, \qquad D = -\det(g) = \det(A)\bigl(1 - V^{\mathsf{T}} A^{-1} V\bigr) > 0,
```

where $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ is a smooth unit-vector field ($`\lvert N\rvert = 1`$), $`V = N_t`$, $`N_i = \partial_i N`$, $`A = I + \sum_i N_i N_i^{\mathsf{T}}`$, $`M = A - V V^{\mathsf{T}}`$ (with $`\det M = D`$ and $`d = \sqrt{D}`$ when disambiguated from differentials), and $`\Lambda = \sqrt{D}\,M^{-1}`$ (satisfying $`\det\Lambda = 1`$ on the two-dimensional tangent plane $`T_N S^2`$). The exact Euler–Lagrange equation and Legendre-dual densities and fluxes are

```math
g^{\mu\nu}\bigl(N_{\mu\nu} + N\,N_\mu \cdot N_\nu\bigr) = 0, \qquad \Pi = \Lambda N_t = \rho A^{-1} V, \qquad \rho = 1 + e = \frac{\det A}{\sqrt{D}} = \sqrt{\det A + \Pi^{\mathsf{T}} A \Pi},
```

```math
S_i = -\Pi \cdot N_i, \qquad \mathbf{q} = N \times \Pi, \qquad \mathbf{j}_i = -N \times \Lambda N_i, \qquad q = K \cdot \Pi = \mathbf{e}_3 \cdot \mathbf{q}, \qquad j_i^{(3)} = -K \cdot \Lambda N_i,
```

where $`K = \mathbf{e}_3 \times N`$. On a quiet spatial limit ($`a = 0`$), $`e = \rho - 1`$ and $`T_{ij} = (1 - \sqrt{D})\delta_{ij} + N_i \cdot \Lambda N_j`$; on a homogeneous equatorial rotor background $`N_b(t) = (\cos a t, \sin a t, 0)`$ with $`0 < \lvert a\rvert < 1`$ and $`s = \sqrt{1 - a^2}`$ (denoted $`\nu`$ in Section 2 where $`a`$ marks the stereographic colour level), the background densities are $`\rho_{\mathrm{bg}} = 1/s`$, $`q_{\mathrm{bg}} = a/s`$, the excess charge is $`\delta q = q - a/s`$, the free-energy / work density relative to the rotor is $`w = \rho - a q - s \ge 0`$, and the background-subtracted spatial stress tensor is $`T_{ij} = (s - \sqrt{D})\delta_{ij} + N_i \cdot \Lambda N_j`$. The exact local conservation laws $`\partial_t \rho + \partial_i S_i = 0`$, $`\partial_t S_j + \partial_i T_{ij} = 0`$, $`\partial_t \mathbf{q} + \partial_i \mathbf{j}_i = 0`$, and $`\partial_t w + \partial_i(S_i - a j_i^{(3)}) = 0`$ hold identically for every smooth solution with $`D > 0`$.

To prevent any symbol collision across Sections 1–6, every section-local quantity carries an explicit disambiguated symbol:
- **Global:** $`D = -\det g > 0`$, $`A = I + \sum_i N_i N_i^{\mathsf{T}}`$, $`M = A - V V^{\mathsf{T}}`$, $`\Lambda = \sqrt{D}\,M^{-1}`$, $`\Pi = \Lambda N_t`$, $`\rho = 1 + e`$, $`S_i = -\Pi \cdot N_i`$, $`K = \mathbf{e}_3 \times N`$, $`q = K \cdot \Pi`$, $`j_i^{(3)} = -K \cdot \Lambda N_i`$, Hopf invariant $`H`$.
- **Section 2 (Package 310):** stereographic coordinate $`W`$ ($`N = (2\,\mathrm{Re}\,W, 2\,\mathrm{Im}\,W, 1 - \lvert W\rvert^2)/(1 + \lvert W\rvert^2)`$ on the quiet branch, and the rotated equatorial chart $`N = \mathcal{R}_3(\nu t)(1 - \lvert W\rvert^2, -2\,\mathrm{Im}\,W, 2\,\mathrm{Re}\,W)/(1 + \lvert W\rvert^2)`$ on the rotor branch), small thickness $`\epsilon > 0`$, amplitude $`\eta = \epsilon^{3/2}`$, gap parameter $`g = 1/4`$, saddle level $`h_* = 1/3`$, initial level $`h_i = 2/5`$, $`T = g + h_i`$, target colour scale $`a = 2 e^{-1/h_*} = 2 e^{-3}`$, measurement colour $`p = \eta a`$, radial profile $`A_{310}(r) = \exp[-r^2/(1 - r^2)]`$ ($`r < 1`$), cutoff $`d(x) = 1 - S(\lvert x\rvert - 4)`$, bump $`\beta(r) \ge 0`$ on $`a/12 < A_{310} < a/6`$, smooth step $`S(w) = b_S(w)/(b_S(w) + b_S(1 - w))`$, angular modulator $`\vartheta_b(u) = H_S(u) - b L_S(u)`$ (with $`H_S`$, $`L_S`$ distinct from the Hopf index $`H`$), sign label $`\sigma \in \{\pm 1\}`$, quadrature constants $`I_1, I_2, I(b), H_0, L_0, b_*, b_{\mathrm{rot}}`$, rotor speed $`\nu \in (-1, 1)`$ ($`s = \sqrt{1 - \nu^2}`$), spatial singular-value squares $`X \ge Y \ge 0`$, $`F = \sqrt{XY}`$, $`P = \lvert\Pi\rvert`$, component $`\Pi_X`$ along the $`X`$-eigendirection.
- **Section 3 (Package 311):** small parameter $`h = \sqrt{\epsilon}`$ ($`\eta = h^3`$), transverse coordinates $`Y = (y, z)`$, operators $`B = \partial_x`$, $`A_{\mathrm{op}} = \nabla_Y`$, $`L = \partial_t + B`$, $`Z = (h^2 B, \partial_y, \partial_z)`$, linear comparison wave $`V`$, nonlinear remainder $`w = W - V`$, front-envelope majorant $`a(u)`$ ($`u = \lvert x\rvert - t`$), continuous Lipschitz weight $`\omega = \exp[\int_{-\infty}^{\lvert x\rvert - t} h^{-2} a(s)^2\,ds]`$, slow transverse-spreading time $`v = h^2 t \in (0, S]`$, front coordinate $`u = (x - t)/h^2`$, paraxial limit $`U_v(u, Y)`$, unitary propagator $`\mathcal{U}_v`$, even/odd combinations $`V_c = (V^+ + V^-)/2`$, $`V_d = (V^+ - V^-)/2`$, $`q_o = (q^+ - q^-)/2`$, far-zone angle $`b = Y/v`$, ray moment $`m(\lambda) = \int A_{310} e^{i\beta\lambda}\,dY`$, $`H_{\mathrm{ray}}(q_f) = q_f\,m(\vartheta_{b_*}(q_f))`$.
- **Section 4 (Package 312):** rotor speed $`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, root density $`d = \sqrt{D}`$, co-rotating velocity $`u = V - a K`$, $`z = N_3`$, $`r = \sqrt{1 - z^2}`$, $`R = \Pi \cdot u`$, $`U = u^{\mathsf{T}}\Lambda u`$, $`C = \mathrm{tr}[(I - a^2 K K^{\mathsf{T}})\Lambda] - 2s`$, $`C_0 = C - a^2 z^2\Lambda_{ee}`$, reference $`\Lambda_0 = \mathrm{diag}(1/s, s)`$, period $`T > 0`$, four-flux $`\mathcal{E} = (\rho, S)`$, relative phase $`\psi = \arg(N_1 + i N_2) - a t`$, branch-cut hypersurface $`\Sigma`$, window trace load $`\mathcal{B} = [\mathrm{tr}\,T]`$, equatorial contrast variables $`\delta = \psi_t`$, $`p = \nabla\psi`$, $`B_{\mathrm{eq}} = 1 - a\phi_t = s^2 - a\delta`$, $`\xi = B_{\mathrm{eq}}/(s d)`$, $`Y_{\mathrm{eq}} = (\xi - 1)/(\xi + 1)`$, $`G = [\lvert p\rvert^2/d]`$; small-amplitude cycle parameters $`f = \arcsin N_3`$, $`\epsilon = \sup(\lvert f\rvert + \lvert\partial f\rvert + \lvert\partial\psi\rvert)`$, resonant frequency $`\omega = 2\pi n/T`$, detuning $`\ell = \omega - a`$, static local tilt $`\beta(x) = (\beta_1, \beta_2)`$, residual latitude $`g(t, x)`$, phase $`\chi(t, x)`$.
- **Section 5 (Package 313):** causal energy-flow velocity $`b = S/\rho`$ and trajectories $`\dot{X} = b(t, X)`$ ($`X(0, y) = y`$), integer winding record $`n(y) \in \mathbb{Z}`$, weighted total record $`\mathcal{I} = \int n(y)\rho(0, y)\,dy`$, endpoint action-cost function $`\mathcal{C}(r_0, r_T, \lvert\Phi\rvert, T)`$ with $`r_{\mathrm{opt}} = \min(r_0, r_T, 2 a T/\Phi^2)`$; small live rotor $`j_b = a/s = h^2`$, $`a = h^2/\sqrt{1 + h^4}`$, northern horizontal coordinates $`(N_1, N_2) = h(X_{\mathrm{f}}, Y_{\mathrm{f}})`$, conjugate momenta $`(p_1, p_2)`$, radial profile $`\xi(R)`$ with Laplacian floor $`\Delta\xi \ge -1/2`$ ($`R \ge 3`$), threshold parameter $`\delta`$ and excess $`\mu = \delta - \delta_*`$, outer meridian transition scale $`L_b(T)`$, homogeneous internal reference $`w_{\mathrm{ref}} = \sqrt{1 + h^2} - \sqrt{1 + h^4}`$, linear wave $`U = B_{\mathrm{lin}}(t) + F`$ ($`B_{\mathrm{lin}}(t) = (t, -1)`$), cubic remainder $`I = U_3 - U_{3,\mathrm{ref}}`$, free-wave moments $`M = (M_1, M_2) = (4\pi)^{-1}\int F_1\,dx`$ and $`\mathcal{L}_F = \int\det(F_0, F_1)\,dx`$, late-window $`O(h^4)`$ coefficients $`Q_4, W_4`$.

Throughout this monograph, three epistemic tiers are strictly separated:
- **Tier I (Exact Continuum Theorems, Theorems 2.1–5.2):** Every regularity/linking/separation theorem, exact joint length–charge work identity, nonlinear moving-front persistence estimate, paraxial completeness and fixed-ball evanescence bound, single-ray dual-sign theorem, rotor virial and polar-cut balance, equatorial contrast $`> 4`$ obstruction, inverse-square small-amplitude period bound, causal flow-weighted memory identity, universal winding action-cost inequality, pointwise-neutral polar-birth construction, and exact $`O(h^4)`$ plus $`O(h^4/t)`$ late-window decoupling theorem is derived strictly inside unmodified $`\mathcal{L}_0`$ with complete hypotheses, exact signs, and explicit limit orders.
> [Line omitted in this extract.]
- **Tier III (Exclusions, Negative Controls, and `OPEN` Ledger, Section 6 & Table 13):** Every rejected mechanism, logged numerical exceedance (including the Package 310 `64`-vs-`128` finite-layer grid exceedance resolved on `128`-vs-`256`, the Package 312 rejected pre-correction lift bound, and the Package 313 diagnostic central-difference `48`-vs-`96` exceedance resolved by the independent explicit-derivative verification), negative control, and all `17` open dynamical problems across Packages 310–313 are recorded transparently with verified `packet_310..313/OPEN.md` archive paths inside `PAPER_LXXXIII_PRIMARY_INPUTS.zip`.

---

<a id="p310"></a>
## 2. Regular-Fibre Birth, Signed Vacuum-Gap Separation, and Joint Length–Charge Cost (Package 310)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Regularity Obstruction, Linking Decomposition, Free $`H = +1`$ Saddle Separation, and Opposite Signed Axial Transfer):**
*Work in open $`\mathbb{R}^3`$ with one limiting colour on each time slice ($`W_\infty = 0`$ in the north-pole chart on the quiet branch with internal axis $`\mathbf{e}_3 = N_\infty`$; rotated equatorial chart $`N = \mathcal{R}_3(\nu t)(1 - \lvert W\rvert^2, -2\,\mathrm{Im}\,W, 2\,\mathrm{Re}\,W)/(1 + \lvert W\rvert^2)`$ on the rotor branch with $`0 < \lvert\nu\rvert < 1`$, $`s = \sqrt{1 - \nu^2}`$, and $`\mathbf{e}_3 \perp N_{\mathrm{bg}}`$). All maps solve the unmodified $`\mathcal{L}_0`$ Euler–Lagrange equation with $`D > 0`$ everywhere.*

1. *(Regular-fibre persistence, rank-one saddle admissibility, and linking decomposition.)* For any colour $`p \neq N_\infty`$, if the preimage family $`N(t, \cdot)^{-1}(p)`$ remains inside a compact set of spatially regular points on a closed time interval, the normal colour transport $`N_t + d_x N(U) = 0`$ ($`U \perp \ker d_x N`$) extends locally to a smooth vector field whose flow acts as a diffeomorphism on $`N^{-1}(p)`$ and on a uniform neighbourhood of nearby colours — **excluding any change in component count without a spatial critical event, boundary exit, loss of infinity condition, or loss of smoothness**. At a spatial rank-one critical point (non-zero spatial column of length $`b`$ along the first orthonormal target axis, velocity $`(v_1, v_2)`$),

```math
D = (1 + b^2)(1 - v_2^2) - v_1^2 > 0
```

   *admits $`v_2 \neq 0`$ (preserving full spacetime rank two so the spacetime colour surface is locally a smooth graph $`t = T(X, Y)`$, yielding circle birth/death or a saddle reconnection depending on the Hessian signature of $`T`$ and global connectivity outside the saddle). For any regular $`p`$ and nearby regular $`p'`$ shifting components $`K_i \mapsto K'_i`$, the full Hopf invariant decomposes as*

```math
H = \sum_i h_i + 2\sum_{i < j} L_{ij}, \qquad h_i = \mathrm{lk}(K_i, K'_i), \qquad L_{ij} = \mathrm{lk}(K_i, K_j),
```

   *with no separate conservation law for individual self-linkings $`h_i`$ across a saddle ($`H = 1`$ splitting into two components with $`h_1 = 1`$ enforces $`h_2 = -2 L_{12}`$, and genuine separation into disjoint balls enforces $`L_{12} = 0`$; assigning an autonomous Hopf index to a region requires a constant-colour boundary zone enabling continuation, in which case indices add and any region mapping into a single stereographic chart has $`H = 0`$).*
2. *(Free $`H = +1`$ single-saddle separation across an exact vacuum gap.)* Set $`g = 1/4`$, $`h_* = 1/3`$, $`h_i = 2/5`$, $`T = g + h_i`$, $`a = 2 e^{-1/h_*} = 2 e^{-3}`$, $`\eta = \epsilon^{3/2}`$, $`p = \eta a`$, $`A_{310}(r) = \exp[-r^2/(1 - r^2)]`$ ($`r < 1`$, zero for $`r \ge 1`$), $`d(x) = 1 - S(\lvert x\rvert - 4)`$, $`G = 1`$ for $`A_{310} \ge a/3`$ and $`0`$ for $`A_{310} \le a/4`$, smooth bump $`\beta(r) \ge 0`$ supported in $`a/12 < A_{310} < a/6`$ ($`\max\beta < \pi/4`$), smooth step $`f(s) = e^{-1/s}`$ on $`(0, 1/2]`$ rising smoothly to $`1`$ at $`s = 2`$, and smooth angular modulator $`\vartheta_b(u) = H_S(u) - b L_S(u)`$ ($`H_S = 1 - S((u - 1/5)/(7/10))`$, $`L_S = 4 H_S(1 - H_S)`$). At the separation slice $`t = 0`$, set in the two halves $`j = \pm 1`$, $`s_j = j x/\epsilon - g`$, $`\sigma = \pm 1`$,

```math
W = \eta d(x) A_{310}(r)(1 + i z G)\,f(s_j)\exp\bigl[i j \sigma \beta(r)\vartheta_b(f(s_j))\bigr], \qquad W_t = -\epsilon^{-1}\partial_{s_j} W \quad (d \text{ held fixed}),
```

   *leaving an exact vacuum strip $`\lvert x\rvert \le g\epsilon`$. On a straight left-oval arc inside $`-3 < x < -2, y > 0`$ ($`W - p = \eta B_0`$), insert one static positive meridian twist $`W = p + (\eta + \rho_G) B_0 / G_1`$ with $`G_1 = 1 + \psi(y, z)(e^{2\pi i S(-x - 2)} - 1)`$ and smooth cutoff $`\rho_G = \rho(\lvert G_1\rvert^2) \ge 0`$ equal to `1` for $`\lvert G_1\rvert \le 1/2`$ and `0` for $`\lvert G_1\rvert \ge 3/4`$ (using the inverse chart $`1/W = G_1/[p G_1 + (\eta + \rho_G)B_0]`$ near $`G_1 = 0`$), assigning $`H_{\mathrm{left}} = +1`$ and $`H_{\mathrm{right}} = 0`$ with uniform spatial derivative bounds as $`\eta \downarrow 0`$. Integrating backward under unmodified $`\mathcal{L}_0`$ to $`t_i = -\epsilon T`$ (and reading forward from $`t_i`$ to $`t = 0`$ by exact time-reversibility), the rescaled edge field $`w = W/\eta`$ in $`(X, \tau) = (x/\epsilon, t/\epsilon)`$ obeys $`\|w - w_0\|_{C^2} = O(\epsilon)`$ with $`D = 1 + O(\epsilon) > 0`$ uniformly on the edge strip and $`N(t) - N(0) = O(\epsilon^2 + \epsilon\eta) = o(\eta)`$ in $`C^2`$ away from the edges. Along the leading level $`A_{310}(\lvert y\rvert)[f(h + X) + f(h - X)] = a`$ ($`h = -g - \tau`$), a **unique non-degenerate spatial saddle** occurs at $`(X, y, z) = (0, 0, 0)`$, $`h = h_*`$ (with $`\partial_h = 2 f'(h_*) > 0`$, $`\partial_X^2 = 2 f''(h_*) > 0`$, $`\partial_y^2 = -2 a < 0`$, $`\partial_z(\mathrm{Im}\,w_0) = a`$), splitting one connected $`H = +1`$ loop at $`t_i`$ into two vacuum-separated loops ($`H_{\mathrm{left}} = +1`$, $`H_{\mathrm{right}} = 0`$) at $`t_* = -\epsilon(g + h_*) + O(\epsilon^2)`$ (persisting across a small open neighbourhood of nearby colours around $`p`$ and keeping an open shrinking vacuum gap $`\lvert x\rvert < g\epsilon - \lvert t\rvert`$ for at least $`\lvert t\rvert < g\epsilon`$ within the smoothness interval, with leading moving-layer profiles continuing for any fixed number $`M`$ of thicknesses $`M\epsilon`$ at sufficiently small $`\epsilon`$, without claiming infinite-time separation at fixed $`\epsilon`$).
3. *(Exact bilateral initial neutrality, matched global budgets, opposite quiet axial signs, and distinct linear rotor channel.)* Adding a static compact $`Q_2`$-cancelling momentum perturbation $`\Pi = -\gamma(Q_{2,\mathrm{edges}}/\int\gamma)(\mathbf{e}_2 \times N)`$ on $`1 < \lvert x\rvert < 3/2`$, $`a/12 < A_{310} < a/6`$ (which cannot reach $`x = 0`$ on $`[t_i, 0]`$, carries $`q = 0`$ on $`t = 0`$, and preserves $`D > 0`$), and noting that on $`X = 0`$ one has $`f(h) \le f(h_i) = e^{-5/2} < 1/5`$ (where $`\vartheta_b \equiv 1`$), the exact half-space charge transfer across $`x = 0`$ and final right-half charge obey

```math
Q_+(0) - Q_+(t_i) = -4\sigma\eta^2 f(h_i)^2 I_2 + O(\epsilon\eta^2), \qquad Q_+(0) = 4\sigma\eta^2 I_1(H_0 - b L_0) + O(\epsilon\eta^2),
```

   *where $`I_1 = \int A_{310}^2 \beta\,dy\,dz > 0`$, $`I_2 = \int A_{310}^2\sin(2\beta)\,dy\,dz > 0`$, $`H_0 = \int_0^1 2 u H_S(u)\,du`$, and $`L_0 = \int_0^1 2 u L_S(u)\,du > 0`$. Since $`\partial_b[Q_+(t_i)/(4\sigma\eta^2)] = -I_1 L_0 + O(\epsilon) < 0`$, a unique common root $`b_\epsilon = b_* + O(\epsilon)`$ near $`b_* = [H_0 + f(h_i)^2 I_2 / I_1]/L_0`$ yields **exact bilateral initial neutrality** $`Q_+(t_i) = Q_-(t_i) = 0`$ and exact global vanishing $`\mathbf{P} = \mathbf{J} = \mathbf{Q} = 0`$ with identically equal energy $`E`$ and initial boost moment across $`\sigma = \pm 1`$, while reversing $`\sigma`$ flips the separated right-half charge $`Q_+(0)`$ by exact $`(z \mapsto -z, W \mapsto \bar{W})`$ isometry near the angular ring without altering the nearby preimage geometry around $`p`$ (and setting $`\beta \equiv 0`$ gives exact zero transfer). On a live equatorial rotor $`0 < \lvert\nu\rvert < 1`$ ($`s = \sqrt{1 - \nu^2}`$, rotated equatorial chart, edge velocities scaled by $`W_t \mapsto s W_t`$, $`\tau = s t/\epsilon`$, $`\vartheta_j(u) = H_S(u) + b_j(1 - H_S(u))`$, $`O_\nu(\sqrt{\epsilon})`$ edge remainder, and co-rotating frame comparison), the dominant transfer shifts to a **linear** phase-shift channel:*

```math
\delta Q_+(0) = \frac{2\sigma\eta}{s^2} I(b_+) + O_\nu(\epsilon^2), \qquad \delta Q_+(0) - \delta Q_+(-\epsilon T/s) = \frac{4\sigma\eta}{s^2} f(h_i) I(1) + O_\nu(\epsilon^2), \qquad I(b) = \int A_{310}\sin(b\beta)\,dy\,dz,
```

   *admitting bilateral zero initial excess (via the simple root $`b_+ = b_{\mathrm{rot}} + O_\nu(\sqrt{\epsilon})`$ around $`I(b_{\mathrm{rot}}) = 2 f(h_i) I(1)`$ plus a compact $`Q_3`$-balancing momentum patch away from $`p`$) and opposite outgoing signs across $`\sigma = \pm 1`$ (without establishing equality of the remaining global budgets on the rotor branch, and non-uniform as $`s \to 0`$). Crucially, the transferred axial sign resides in the outer small $`A_{310}`$ angular ring rather than on the isolated preimage $`N^{-1}(p)`$.*

**Theorem 2.2 (Exact Pointwise and Integrated Joint Length–Charge Work Bound, Scaling Infimum, and Pointwise Saddle Sign):**
*Let $`X \ge Y \ge 0`$ be the squared spatial singular values of $`d_x N`$ at a point of a smooth map $`N : \mathbb{R}^{1,3} \to S^2`$, set $`F = \sqrt{XY}`$, $`P = \lvert\Pi\rvert`$, and let $`\Pi_X`$ denote the component of $`\Pi`$ along the $`X`$-eigendirection on $`T_N S^2`$.*

1. *(Exact algebraic identity and additive joint work bound.)* From $`(1 + e)^2 = (1 + X)(1 + Y) + (1 + Y)P^2 + (X - Y)\Pi_X^2`$, the exact non-negative identity

```math
(1 + e)^2 - \bigl(\sqrt{1 + P^2} + F\bigr)^2 = \bigl(\sqrt{X} - \sqrt{Y(1 + P^2)}\bigr)^2 + (X - Y)\Pi_X^2 \ge 0
```

   *holds pointwise without eliminating $`\Pi`$ (independent of eigenbasis when $`X = Y`$). Consequently, for any equatorial rotor speed $`\lvert\nu\rvert < 1`$ ($`s = \sqrt{1 - \nu^2}`$, $`q = K \cdot \Pi`$, $`\lvert K\rvert \le 1`$), the relative work density $`w = e + 1 - s - \nu q`$ obeys the sharp additive lower bound*

```math
w = e + 1 - s - \nu q \ge F + \sqrt{1 + P^2} - s - \nu q \ge F + \sqrt{1 + q^2} - s - \nu q,
```

   *which integrates over any finite measurable region $`\mathcal{O}`$ of volume $`V = \mathrm{vol}(\mathcal{O})`$ by the coarea formula on regular points (critical values having zero $`S^2`$-area) and strict convexity of $`q \mapsto \sqrt{1 + q^2}`$ to*

```math
W_{\mathcal{O}} \ge \int_{S^2} \mathrm{length}\bigl(N^{-1}(p) \cap \mathcal{O}\bigr)\,dA_p + V\left[\sqrt{1 + \left(\frac{\nu}{s} + \frac{\delta Q_{\mathcal{O}}}{V}\right)^2} - \frac{1}{s} - \nu\,\frac{\delta Q_{\mathcal{O}}}{V}\right],
```

   *with exact coefficient $`1`$ on the colour-length integral for all $`\lvert\nu\rvert < 1`$ (strengthening the weaker $`s`$-prefactor bound obtained by minimizing $`\Pi`$ alone). Equality in the algebraic step requires $`X = Y(1 + P^2)`$ and $`(X - Y)\Pi_X^2 = 0`$; equality in the second step requires $`P = \lvert q\rvert`$ (equatorial image and $`\Pi \parallel K`$ whenever $`P > 0`$), which cannot hold simultaneously with spatial rank two on an open set, while the two extremes are saturated separately by the transverse conformal static Hopf map ($`\Pi = 0, F > 0`$) and homogeneous equatorial momentum shifts ($`F = 0, q = \mathrm{const}`$). Minimizing $`\sqrt{1 + P^2} - \nu K \cdot \Pi`$ over $`\Pi`$ gives the alternative orientation lower bound $`w \ge F + \sqrt{s^2 + \nu^2 N_3^2} - s`$ (not added a third time to the charge bound).*
2. *(Zero-infimum scaling limits when volume or charge is unconstrained, and local saddle density.)* In the quiet separation sequence of Theorem 2.1, $`\lvert Q_+(0)\rvert = 4 f(h_i)^2 I_2 \eta^2(1 + O(\epsilon))`$ and $`E_+(0) = \Theta(\eta^2/\epsilon) = \Theta(\epsilon^2)`$; preparing new Cauchy data on spatial scale $`l \downarrow 0`$ followed by $`\epsilon \downarrow 0`$ drives total $`H = +1`$ energy $`\le C(l^2 + l) \to 0`$ while colour-area visibility shrinks as $`\eta^2`$. Likewise, without holding $`V`$ fixed, a pair of separated balls of radius $`L \to \infty`$ on $`H = 0`$ realizes any fixed finite $`Q_3`$ at $`\mathbf{P} = \mathbf{J} = 0`$ with energy $`O(L^{-1}) \to 0`$. At a single spatial rank-one saddle event in the local frame of Theorem 2.1(1), $`q = [K_1 v_1 + (1 + b^2) K_2 v_2]/\sqrt{D}`$, so a non-zero tangential component $`K_1`$ lets the free tangent drift $`v_1`$ flip the pointwise density sign at fixed fold orientation without determining the integrated fragment charge.*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 310)

*Table 1. Connectivity switch across the unique spatial saddle of Theorem 2.1(2) (`packet_310/raw/controls.json`, key `geometry.levels`, all `10` rows on $`n \in \{600, 1200\}`$ grids and levels $`h \in \{0.4, 0.35, 0.32, 0.2, -0.25\}`$ straddling $`h_* = 1/3`$). Above $`h_*`$ the axis level has `1` super-level interval; below $`h_*`$ it splits cleanly into `2` intervals. Accompanying finite-difference saddle-jet checks (`geometry.jets`) match $`(27 a, -2 a, 9 a)`$ with errors refining `4×` per step halving: $`\le 2.420 \times 10^{-5}`$ (`h = 0.002`), $`\le 6.049 \times 10^{-6}`$ (`h = 0.001`), and $`\le 1.513 \times 10^{-6}`$ (`h = 0.0005`), while frame-winding controls (`geometry.frame`, $`n \in \{32, 64\}`$, $`k \in \{-1, 0, +1\}`$) confirm exact integer winding to $`< 10^{-12}`$.*

| Grid $`n`$ | $`h`$ | Intervals $`> a`$ | Center $`- a`$ | Min Margin |
|---|---|---|---|---|
| `600` | `0.4` | `1` | `0.06459586051` | `0.06459586051` |
| `600` | `0.35` | `1` | `0.0152911018` | `0.0152911018` |
| `600` | `0.32` | `2` | `-0.01170026949` | `0.0006066925862` |
| `600` | `0.2` | `2` | `-0.08609824274` | `0.001847527001` |
| `600` | `-0.25` | `2` | `-0.09957413674` | `0.001847527001` |
| `1200` | `0.4` | `1` | `0.06459586051` | `0.06459586051` |
| `1200` | `0.35` | `1` | `0.0152911018` | `0.0152911018` |
| `1200` | `0.32` | `2` | `-0.01170026949` | `0.0006066925862` |
| `1200` | `0.2` | `2` | `-0.08609824274` | `0.0008000132926` |
| `1200` | `-0.25` | `2` | `-0.09957413674` | `0.0008000132926` |

*Table 2. Plane-transfer and finite right-layer axial charge certificates at $`\epsilon = 6.25 \times 10^{-5}`$ on the $`N = 256`$ quadrature grid (`packet_310/raw/controls.json`, key `trials[2].rows`, all `8` fine $`\epsilon`$ rows). Rows with $`\nu = 0`$ are normalized by $`\eta^2`$ (quiet quadratic mechanism); rows with $`\nu \in \{\pm 0.6, 0.9\}`$ are normalized by $`\eta`$ (rotor linear mechanism). Across $`\epsilon \in \{10^{-3}, 2.5 \times 10^{-4}, 6.25 \times 10^{-5}\}`$, plane-flux relative error refines `4×` per quartering to $`\le 1.686 \times 10^{-8}`$ and right-layer finite $`\epsilon`$ relative deviation halves linearly to $`\le 1.616 \times 10^{-3}`$ (with `128`-vs-`256` finite-layer grid discrepancy $`\le 1.022 \times 10^{-8}`$, resolving the preregistered `64`-vs-`128` exceedance $`1.828 \times 10^{-5}`$ documented in `packet_310/ADDITIONAL.md`, and overall $`\min D = 0.189692249586 \ge 0.1896`$). Note that these quadrature certificates evaluate the leading asymptotic balance parameters rather than a full 3D Cauchy integration.*

| $`\nu`$ | $`\sigma`$ | Leading Limit | Plane Transfer | Right Layer | $`\min D`$ |
|---|---|---|---|---|---|
| `0` | `-1` | `1.621509236e-07` | `1.621509208e-07` | `1.621509236e-07` | `0.9999999275` |
| `0` | `1` | `-1.621509236e-07` | `-1.621509208e-07` | `-1.621509236e-07` | `0.9999999275` |
| `0.6` | `-1` | `-0.0001348248358` | `-0.000134824835` | `-0.0001346070199` | `0.6399058282` |
| `0.6` | `1` | `0.0001348248358` | `0.000134824835` | `0.0001350426484` | `0.6399366433` |
| `-0.6` | `-1` | `-0.0001348248358` | `-0.000134824835` | `-0.0001350426484` | `0.6399366433` |
| `-0.6` | `1` | `0.0001348248358` | `0.000134824835` | `0.0001346070199` | `0.6399058282` |
| `0.9` | `-1` | `-0.0004541468154` | `-0.0004541468134` | `-0.0004534291878` | `0.189923039` |
| `0.9` | `1` | `0.0004541468154` | `0.0004541468134` | `0.0004548644124` | `0.1899482212` |

*Table 3. Convergence of all `9` leading quadrature constants across $`N \in \{64, 128, 256\}`$ (`packet_310/raw/controls.json`, key `trials[*].coeff`). Inter-grid relative discrepancy drops from $`\le 7.118 \times 10^{-10}`$ (`64`-vs-`128`) to $`\le 4.663 \times 10^{-14}`$ (`128`-vs-`256`), and independent pure-stdlib Gauss–Legendre plus bisection recomputation agrees across all grids to relative error $`\le 7.118 \times 10^{-10}`$ (and $`\le 3.1 \times 10^{-14}`$ at $`N = 256`$). The zero-angle control satisfies $`\lvert I(0)\rvert < 10^{-15}`$.*

| Constant | $`N = 64`$ | $`N = 128`$ | $`N = 256`$ |
|---|---|---|---|
| $`I_1`$ | `3.391620983e-06` | `3.391620983e-06` | `3.391620983e-06` |
| $`I_2`$ | `6.016332704e-06` | `6.016332704e-06` | `6.016332704e-06` |
| $`I(1)`$ | `0.0002628004397` | `0.0002628004397` | `0.0002628004397` |
| $`H_0`$ | `0.3156901679` | `0.315690168` | `0.315690168` |
| $`L_0`$ | `0.2904278216` | `0.2904278215` | `0.2904278215` |
| $`b_*`$ | `1.128137393` | `1.128137394` | `1.128137394` |
| $`b_{\mathrm{rot}}`$ | `0.1594911822` | `0.1594911822` | `0.1594911822` |
| $`-4 f(h_i)^2 I_2`$ | `-1.621509236e-07` | `-1.621509236e-07` | `-1.621509236e-07` |
| $`4 f(h_i) I(1)`$ | `8.628789492e-05` | `8.628789492e-05` | `8.628789492e-05` |

*Table 4. Pointwise verification of the exact joint length–charge identity and work lower bound of Theorem 2.2(1) (`packet_310/raw/controls.json`, key `algebra`, all `6` test jets). Rows `0`, `1`, and `4` saturate $`w = w_{\mathrm{bound}} = \sqrt{XY} + \sqrt{1 + q^2} - \sqrt{1 - \nu^2} - \nu q`$ (respectively $`X = Y(1 + q^2), p = 0`$; conformal static $`X = Y, p = q = 0`$; and homogeneous equatorial $`X = Y = 0, p = 0`$), while rows `2`, `3`, and `5` display strict positive slack (including sign asymmetry under $`(p, q) \mapsto (-p, -q)`$ at $`\nu = 0.75`$ and rank-one $`Y = 0`$ consistency). Independent pure-stdlib recomputation confirms all algebraic identities to $`\le 6.662 \times 10^{-15}`$.*

| $`X`$ | $`Y`$ | $`p`$ | $`q`$ | $`\nu`$ | $`D`$ | $`e`$ | $`w`$ | $`w_{\mathrm{bound}}`$ |
|---|---|---|---|---|---|---|---|---|
| `4` | `1` | `0` | `1.732050808` | `0.2` | `6.25` | `3` | `2.673793941` | `2.673793941` |
| `2` | `2` | `0` | `0` | `0` | `9` | `2` | `2` | `2` |
| `1` | `0.04` | `1` | `2` | `0.75` | `0.5250485437` | `1.870540019` | `0.7091021911` | `0.2746301497` |
| `1` | `0.04` | `-1` | `-2` | `0.75` | `0.5250485437` | `1.870540019` | `3.709102191` | `3.27463015` |
| `0` | `0` | `0` | `-0.7` | `-0.4` | `0.6711409396` | `0.2206555616` | `0.02414042258` | `0.02414042258` |
| `3` | `0` | `0.4` | `-0.3` | `0.99` | `3.382663848` | `1.174856317` | `2.330788957` | `1.199963291` |

---

<a id="p311"></a>
## 3. Nonlinear Persistence to Transverse-Spreading Scale, Fixed-Ball Evanescence, and Opposite Local Signs on One Ray (Package 311)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Weighted Moving-Front Nonlinear Persistence up to $`t \le S/h^2`$, Paraxial Front Completeness, and Core-Shielded Escaping-Sign Conservation):**
*Take the quiet separation-slice Cauchy data of Theorem 2.1(2)–(3) at $`t = 0`$ with $`h = \sqrt{\epsilon}`$, $`\eta = h^3`$, $`Y = (y, z)`$, $`B = \partial_x`$, $`A_{\mathrm{op}} = \nabla_Y`$, $`Z = (h^2 B, \partial_y, \partial_z)`$, and $`b_\epsilon = b_* + O(h^2)`$:*

```math
W(0) = h^3 \sum_j d(x) F_j^\sigma(j x/h^2, Y), \qquad W_t(0) = -h \sum_j (F_j^\sigma)' + h^3 c_h,
```

*for either the two-edge weak problem ($`j = \pm 1`$, omitting the $`x < -2`$ twist) or the right-only extension ($`j = +1`$), where $`V`$ solves the free linear wave equation $`V_{tt} = \Delta V`$ with the same initial data and $`w = W - V`$ is the nonlinear remainder.*

1. *(Weighted moving-front bootstrap and low-frequency $`L^2`$ control.)* On each half-space ($`L = \partial_t + B`$ for $`x \ge 0`$, reflected for $`x < 0`$), spherical-mean and Bessel-kernel estimates control all derivatives $`Z^\gamma V`$ uniformly across both own and counter-propagating edges, with the front majorant ($`u = \lvert x\rvert - t`$)

```math
a(u) = C_{S,m}\Bigl\{(1 + u^2/h^4)^{-3/8} + h^2(1 + h^4 u^2)^{-1}\Bigr\}, \qquad \int a^2\,du \le C_{S,m} h^2, \qquad \lvert a'\rvert \le C a/h^2,
```

   *bounding $`\lvert Z^\gamma B V\rvert/h`$ up to order $`m + 3`$. Testing the stereographic graph equation $`g^{\mu\nu}(W_{\mu\nu} + \Gamma(W)[W_\mu, W_\nu]) = 0`$ ($`g^{-1} = \eta^{-1} - C`$, $`C^{\mu\nu} = (\partial^\mu W)^{\mathsf{T}} M \partial^\nu W`$, with $`M = (G_{\mathrm{st}}^{-1} + \partial W\,\eta^{-1}\partial W^{\mathsf{T}})^{-1}`$ and $`G_{\mathrm{st}} = 4 I/(1 + \lvert W\rvert^2)^2`$) against $`\omega\,\partial_t Z^\gamma w`$ with the continuous Lipschitz moving weight*

```math
\omega(t, x) = \exp\!\left(\int_{-\infty}^{\lvert x\rvert - t} h^{-2} a(s)^2\,ds\right)
```

   *(which absorbs the sharp $`h^{-2} a^2 \lvert L Z^\gamma w\rvert^2`$ commutator terms without incurring an $`\exp(O(h^{-2}))`$ blowup) and controlling low frequencies via the exact divergence form $`\partial_\mu(\sqrt{D}\,g^{\mu\nu} W_\nu) = -\sqrt{D}\,g^{\mu\nu}\Gamma(W)[W_\mu, W_\nu]`$ with $`L^{6/5} \hookrightarrow \dot{H}^{-1}`$, for every finite $`S > 0`$ and fixed $`m \ge 8`$ there exists $`h_0(S, m) > 0`$ such that for all $`0 < h < h_0`$, the exact unmodified $`\mathcal{L}_0`$ solution exists smoothly on $`[0, S/h^2]`$ and obeys*

```math
\sup_{0 \le t \le S/h^2}\left(\|w\|_2 + \sum_{\lvert\gamma\rvert \le m}\|\partial Z^\gamma w\|_2\right) \le C_{S,m} h^4, \qquad \|w\|_\infty \le C_{S,m} h^4, \qquad D = 1 + O_S(h^2).
```

2. *(Paraxial front limit, unitary energy exhaustion, and core-shielded escaping axial charge.)* In the scaling limit $`h \downarrow 0`$, $`t \to \infty`$, $`h^2 t \to v \in (0, \infty)`$ at $`x = t + h^2 u`$ (writing $`F = C_F + i\sigma D_0`$ for the limiting $`b_*`$ right profile), spherical averages and the nonlinear bound give

```math
h^{-3} W \longrightarrow U_v(u, Y) = -\frac{1}{2\pi v}\int_{\mathbb{R}^2} F'\!\left(u + \frac{\lvert Y - Y'\rvert^2}{2v}, Y'\right)dY', \qquad h^{-1}(W_x, W_t) \longrightarrow (U_{v,u}, -U_{v,u}),
```

   *with $`h^{-2}(e, S_x) \to 4\lvert U_{v,u}\rvert^2 (1, 1)`$, $`h^{-4}(q, j_x^{(3)}) \to -4\,\mathrm{Im}(\overline{U_v} U_{v,u})(1, 1)`$, and exact Fourier-unitary propagation $`U_{v,u} = \mathcal{U}_v F'`$, $`(U_v^+ - U_v^-)/2 = i\mathcal{U}_v D_0`$ where $`\widehat{\mathcal{U}_v f}(k, \xi) = \exp[-i v\lvert\xi\rvert^2/(2k)]\hat{f}(k, \xi)`$ ($`k \neq 0`$). By unitarity and positivity of energy, the two moving front windows exhaust 100% of the leading conserved energy $`8 h^4 \|F'\|_2^2`$, leaving $`\|\partial V\|_2 = o_R(1) h^2 + o_h(h^2)`$ outside expanding $`(u, Y)`$-windows. For any bounded smooth right-half mask $`\chi`$ (with bounded $`\partial_x\chi`$) or sharp half-space $`x > x_0 \ge 0`$ separated by $`\gg h^2`$ from both fronts, the odd channel $`q_o = (q^+ - q^-)/2`$ obeys*

```math
\int \chi q_o = -8\int \chi\,\mathrm{Im}(\overline{V_d}\,B V_c) + o(h^6)
```

   *(and identically for $`j_{x,o}`$). Because the $`H = +1`$ twist of Theorem 2.1(2) sits in $`x < -2`$ and causal cones of $`g`$ lie inside the flat lightcone, the full $`H = +1`$ solution coincides **identically** with the two-edge weak solution throughout $`x > t - 2`$. Hence on every core-shielded sector $`x > t - d`$ ($`0 < d < 2`$, $`t > d`$), the full leading axial charge persists without loss:*

```math
h^{-6} Q_o \longrightarrow -8\,\mathrm{Im}\langle i D_0, C_F'\rangle = -4 f(2/5)^2 \int A_{310}^2\sin(2\beta)\,dY < 0.
```

   *(Using the right-only extension alone would only shield $`x > t - g h^2`$, which is too narrow; retaining the left weak edge is essential, and its opposite initial velocity $`W_t = +W_x`$ causes its leading forward contribution to cancel in the paraxial limit.)*

**Theorem 3.2 (Uniform Fixed-Ball Evanescence Without Subtraction, Colour-Fibre Disappearance, Angular-Cone Completeness, and Opposite Local Signs on a Single Ray):**
*Under the setting of Theorem 3.1, fix $`v \ge 1`$ and evaluate at $`t = v/h^2`$ (restricting every measurement ball and supremum to the core-shielded region $`x > t - 2`$ for the full $`H = +1`$ Cauchy problem).*

1. *(Uniform fixed-ball evanescence and disappearance of the measurement colour.)* Applying Kirchhoff's formula and the $`O(R^2)`$ spherical-cap area bound to the compactly supported linear data yields $`\|V\|_\infty \le C h/t`$, $`\|\partial V\|_\infty \le C/(h t)`$, and $`\sup_c \int_{B_R(c)} \lvert\partial V\rvert \le C R^2 h/t`$. Combined with the nonlinear $`O_v(h^4)`$ remainder of Theorem 3.1(1), uniformly over **all** ball centers $`c \in \mathbb{R}^3`$ (without requiring window symmetry or subtracting $`\sigma = \pm 1`$ runs),

```math
\limsup_{h \downarrow 0}\frac{\|W(t)\|_\infty}{h^3} \le \frac{C}{v}, \qquad \limsup_{h \downarrow 0} h^{-4}\sup_c \int_{B_R(c)} e(t) \le \frac{C_R}{v^2}, \qquad \limsup_{h \downarrow 0} h^{-6}\sup_c \int_{B_R(c)}\bigl(\lvert q\rvert + \lvert\mathbf{j}^{(3)}\rvert\bigr)(t) \le \frac{C_R}{v^2},
```

   *with constants independent of $`v`$ ($`C_R = C R^2`$, excluding even a hidden opposite-sign dipole pair of leading order inside any moving fixed-radius ball). Choosing $`v > 2C/a_{310}`$ and then $`h`$ sufficiently small forces $`\lvert W\rvert < p/2`$ throughout the shielded sector: the entire measurement colour $`p = h^3 a_{310}`$ and its $`O(h^3)`$ neighbourhood disappear completely even while the sector still carries the full $`O(h^6)`$ axial charge of Theorem 3.1(2). On the isolated $`H = 0`$ weak map, the transition from a non-empty regular $`p`$-oval to the empty level enforces at least one finite-time spatial criticality while $`D > 0`$ everywhere (on the full $`H = +1`$ map, exit across $`x = t - 2`$ is also kinematically permitted).*
2. *(Expanding angular-cone recovery vs. fixed-transverse dilution.)* In the paraxial limit, $`\|U_v(\cdot, Y)\|_{L^1_u} + \|\partial_u U_v(\cdot, Y)\|_{L^\infty_u} \le C/v`$, so any fixed transverse area $`B_{\mathrm{area}}`$ receives at most $`O(B_{\mathrm{area}}/v^2)`$ energy and sign even when integrated over all longitudinal $`u`$ and centred on an energy maximum. Conversely, in expanding angular coordinates $`Y = v b`$, $`u = s - v\lvert b\rvert^2/2`$ (area growing as $`v^2`$), $`v U_v \to -(2\pi)^{-1}\int F'(s - b \cdot Y', Y')\,dY'`$ recovers 100% of the leading energy and odd-channel charge by Plancherel's theorem.
3. *(Opposite local signs along a single escaping ray.)* Along the central far-zone ray $`b = 0`$ at $`\sigma = +1`$ (for the Theorem 2.1 profile with $`\max\beta \le 1/2`$, where $`G`$ and $`\beta`$ have disjoint supports and $`i z G`$ integrates to zero), set $`q_f = f(s - g)`$, $`m(\lambda) = \int A_{310} e^{i\beta\lambda}\,dY`$, and $`H_{\mathrm{ray}}(q_f) = q_f\,m(\vartheta_{b_*}(q_f))`$. The rescaled far-zone charge density is

```math
\lim_{v \to \infty}\lim_{h \downarrow 0} \frac{v^2}{h^4}\,q = -\pi^{-2}(q_f')^3\,\mathrm{Im}\bigl(\overline{H_{\mathrm{ray}}'} H_{\mathrm{ray}}''\bigr).
```

   *Because $`1/4 < b_* < 3.5`$ places the interior minimum $`\lambda_* = -b_* + 1/2 - 1/(16 b_*) \in (-\pi, 0)`$ with $`\vartheta_{b_*}' = 0`$, $`\vartheta_{b_*}'' > 0`$, at $`\lambda_*`$ one has $`\mathrm{Im}(\overline{H_{\mathrm{ray}}'} H_{\mathrm{ray}}'') > 0`$ (strictly **negative** charge density), whereas immediately to the right of $`q_f = 1/5`$ the flat start of $`S`$ yields $`\vartheta_{b_*} \to 1`$, $`\vartheta_{b_*}'' < 0`$, $`\vartheta_{b_*}'/\vartheta_{b_*}'' \to 0`$, giving $`\mathrm{Im}(\overline{H_{\mathrm{ray}}'} H_{\mathrm{ray}}'') < 0`$ (strictly **positive** charge density). By continuity, open angular and lag windows on one single outgoing side carry **both signs** of charge and longitudinal flux even though the integrated half-space charge is strictly negative.*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 311)

*Table 5. Finite $`\epsilon`$ spherical-mean convergence to the paraxial front limit of Theorem 3.1(2) along the central axis $`Y = 0`$ at $`\sigma = +1`$, $`N = 256`$ (`packet_311/raw/controls.json`, key `trials[1].front`, all `12` rows for $`\sigma = +1`$). Rows with $`\epsilon = 0`$ give the exact paraxial limit; notably, all three sampled axis points exhibit strictly **positive** local axial density $`-4\,\mathrm{Im}(\bar{U} U') > 0`$ despite the strictly negative total half-space integral $`-1.621509236 \times 10^{-7}`$ at $`\sigma = +1`$ (confirming Theorem 3.2(3)). Independent pure-stdlib verification confirms `b_*` error $`\le 2.088 \times 10^{-14}`$, ring-charge error $`\le 1.983 \times 10^{-19}`$, limit agreement $`\le 2.002 \times 10^{-8}`$, `128`-vs-`256` front grid diff $`\le 2.146 \times 10^{-8}`$, minimum `4×` convergence ratio $`4.00000745272 \ge 4.000`$, exact left-edge cancellation and right-edge doubling at $`\epsilon = 0`$ (`0` residual), exact $`\sigma \mapsto -\sigma`$ conjugation symmetry (`0` residual), and local jet determinant/flux/symbol checks (`jets`, `18` rows) to $`\le 6.662 \times 10^{-16}`$ with $`\min D = 0.999948079901 \ge 0.9999`$.*

| $`v`$ | $`u`$ | $`\epsilon`$ | $`\mathrm{Re}\,U`$ | $`\mathrm{Im}\,U`$ | $`4\lvert U'\rvert^2`$ | $`-4\,\mathrm{Im}(\bar{U} U')`$ |
|---|---|---|---|---|---|---|
| `0.25` | `-0.6` | `0.02` | `-0.03900068514` | `-9.238689506e-05` | `0.107263437` | `0.0001693656507` |
| `0.25` | `-0.6` | `0.01` | `-0.0387691611` | `-9.306788853e-05` | `0.1066088327` | `0.0001591296144` |
| `0.25` | `-0.6` | `0.005` | `-0.03871154763` | `-9.322190871e-05` | `0.1064465351` | `0.0001566553412` |
| `0.25` | `-0.6` | `0` | `-0.03869236678` | `-9.327184409e-05` | `0.1063925554` | `0.0001558380157` |
| `1` | `0.65` | `0.02` | `-0.1078675867` | `-1.484662826e-05` | `0.005194598175` | `0.0002224376447` |
| `1` | `0.65` | `0.01` | `-0.1078562768` | `-1.485472786e-05` | `0.005187325674` | `0.0002222015516` |
| `1` | `0.65` | `0.005` | `-0.1078534498` | `-1.485675041e-05` | `0.005185508708` | `0.0002221425634` |
| `1` | `0.65` | `0` | `-0.1078525075` | `-1.485742438e-05` | `0.005184903156` | `0.0002221229037` |
| `4` | `1` | `0.02` | `-0.03446698425` | `6.387102153e-06` | `0.04745676591` | `4.219677859e-05` |
| `4` | `1` | `0.01` | `-0.03446670637` | `6.386931407e-06` | `0.04745612768` | `4.219576852e-05` |
| `4` | `1` | `0.005` | `-0.0344666369` | `6.386888721e-06` | `0.04745596813` | `4.219551601e-05` |
| `4` | `1` | `0` | `-0.03446661375` | `6.386874493e-06` | `0.04745591494` | `4.219543184e-05` |

*Table 6. Analytic Gaussian benchmark at $`u = 0`$, $`N = 256`$ (`packet_311/raw/controls.json`, key `trials[1].gauss`, all `6` rows for $`v = 2^k`$, $`k = 0, \dots, 5`$). Both rescaled densities $`v^2 e \to 4`$ and $`v^2 q \to -4`$ confirm exact $`O(v^{-2})`$ fixed-area dilution (Theorem 3.2(2)), while angular-cone integration (`trials[*].far`, $`N \in \{128, 256\}`$) recovers the exact total energy $`6\pi^{3/2} = 33.409967981`$ and total charge $`-8\pi^{3/2} = -44.5466239747`$ to $`\le 1.457 \times 10^{-12}`$. Independent pure-stdlib `erfcx` recomputation confirms field errors $`\le 2.819 \times 10^{-13}`$ and current errors $`\le 7.623 \times 10^{-13}`$.*

| $`v`$ | $`\mathrm{Re}\,U`$ | $`\mathrm{Im}\,U`$ | $`\mathrm{Re}\,U'`$ | $`\mathrm{Im}\,U'`$ | $`v^2 e`$ | $`v^2 q`$ |
|---|---|---|---|---|---|---|
| `1` | `-0.6556795424` | `-0.3443204576` | `0.3443204576` | `-0.3443204576` | `0.9484526201` | `-1.37728183` |
| `2` | `-0.4213692293` | `-0.1572615414` | `0.1572615414` | `-0.3145230828` | `1.978495393` | `-2.516184663` |
| `4` | `-0.2366523829` | `-0.05339046835` | `0.05339046835` | `-0.2135618734` | `3.101389816` | `-3.416989974` |
| `8` | `-0.1231319633` | `-0.01494429394` | `0.01494429394` | `-0.1195543515` | `3.71624317` | `-3.825739248` |
| `16` | `-0.06225866599` | `-0.00386134408` | `0.00386134408` | `-0.06178150527` | `3.923829117` | `-3.954016337` |
| `32` | `-0.0312195714` | `-0.0009737153522` | `0.0009737153522` | `-0.03115889127` | `3.980593671` | `-3.988338083` |

---

<a id="p312"></a>
## 4. Rotor-Background Virial Obstructions, Polar Cut Fluxes, Equatorial Contrast, and Small-Amplitude Period Lower Bound (Package 312)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Rotor-Background Stress Trace, Pole-Regularized Virial Floor, and Polar-Thread Phase-Cut Balance):**
*Let $`N : \mathbb{R}^{1,3} \to S^2`$ be a smooth $`\mathcal{L}_0`$ solution ($`d = \sqrt{D} > 0`$) on a homogeneous equatorial rotor background $`N_b = (\cos a t, \sin a t, 0)`$ ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$). Define $`u = N_t - a K`$, $`z = N_3`$, $`r = \sqrt{1 - z^2}`$, $`R = \Pi \cdot u`$, $`U = u^{\mathsf{T}}\Lambda u`$, $`C = \mathrm{tr}[(I - a^2 K K^{\mathsf{T}})\Lambda] - 2s \ge 2(\sqrt{s^2 + a^2 z^2} - s) \ge 0`$, $`w = \rho - a q - s = d - s + R \ge 0`$, $`T_{ij} = (s - d)\delta_{ij} + N_i \cdot \Lambda N_j`$, and four-flux $`\mathcal{E} = (\rho, S)`$. Denote spacetime integration over a moving domain $`\Omega(t)`$ (normal wall speed $`b`$, $`X = x - c(t)`$) or a full relative cycle of period $`T > 0`$ ($`\mathcal{R}_3(-a t)(N, \Pi)`$ periodic with period $`T`$, finite total work $`W = \int w`$, uniform approach of $`(N, \partial N)`$ to the rotor at infinity) by brackets $`[\,\cdot\,]`$.*

1. *(Exact trace identity and window balance.)* Pointwise without periodicity assumptions,

```math
\mathrm{tr}\,T = 3 R - U - C - w = 2 U + 3 a K \Lambda u - C - w.
```

   *On any moving window $`\Omega(t)`$, $`\mathcal{B} := [\mathrm{tr}\,T] = \Delta\int_\Omega X \cdot S + [\dot{c}\cdot S] + \int dt\int_{\partial\Omega} X \cdot (T n - b S)`$ (note that vanishing boundary work and charge fluxes do **not** eliminate $`\mathcal{B}`$). On a full stationary localized relative cycle on open $`\mathbb{R}^3`$, the linear far-field pressure $`(a/s)\psi_t\delta_{ij}`$ integrates to zero over one period and the quadratic tail is controlled by $`w`$, giving $`\mathcal{B} = 0`$ and all six tensor virials $`[N_i \cdot \Lambda N_j] = \delta_{ij}[d - s]`$.*
2. *(Cayley–Hamilton pole-regularized bound, Wirtinger floor, and corrected pole-free bound.)* Setting $`C_0 = C - a^2 z^2\Lambda_{ee} \ge 0`$ and $`\Lambda_0 = \mathrm{diag}(1/s, s)`$ in the $`(e = K/r, \perp)`$ frame ($`\det\Lambda = 1`$), the exact Cayley–Hamilton identity $`(\Lambda - \Lambda_0)\Lambda^{-1}(\Lambda - \Lambda_0) = (C_0/s)\Lambda_0`$ gives $`\lvert K(\Lambda - \Lambda_0)u\rvert \le (r/s)\sqrt{C_0 U}`$ and hence

```math
w + \mathrm{tr}\,T + a^2 z^2\Lambda_{ee} + \left(\sqrt{C_0} - \frac{3 a r}{2s}\sqrt{U}\right)^2 \le \left(2 + \frac{9 a^2 r^2}{4 s^2}\right)U + \frac{3 a}{s} K \cdot u.
```

   *This immediately implies three obstructions (with no assumption on Hopf index $`H`$):*
   - *Rigid co-rotation ($`u \equiv 0`$) gives $`\mathrm{tr}\,T = -w - C \le 0`$, excluding every non-trivial localized open-space relative cycle (including rigidly co-rotating polar threads).*
   - *For any full relative cycle with $`L_* = \sup \lambda_{\max}(\Lambda^{-1}) < \infty`$ and $`[w] > 0`$, the periodic Wirtinger inequality on the equatorial loop area $`\int K \cdot u\,dt`$ enforces*

```math
\frac{[U]}{[w]} \ge \left(2 + \frac{9 a^2}{4 s^2} + \frac{3 a T L_*}{2\pi s}\right)^{-1}
```

*(and $`[U] \ge [w]/(2 + 9a^2/(4s^2))`$ whenever the integrated equatorial area $`[K \cdot u] \le 0`$; $`L_*`$ is finite for each smooth cycle without uniformity across all solutions).*
   - *Away from poles ($`r \ge r_0 > 0`$ everywhere, so the phase lift has zero temporal winding by continuity from infinity), the corrected exact dual-norm identity $`s^2 r^2 \|\Lambda K - e/(sr)\|_{\Lambda^{-1}}^2 = C - z^2(1 + s^2 r^2)l + 2 s z^2 = [(1 - s r^2 l)^2 + k^2]/l`$ ($`l = \Lambda_{ee}, k = \Lambda_{e\perp}`$) implies $`a^2\|\Lambda K - e/(sr)\|_{\Lambda^{-1}}^2 \le (a^2 + s^2 z^2)C/(s^2 r^2)`$, yielding the **period-independent** bound*

```math
[w] \le \left(2 + \frac{9(1 - s^2 r_0^2)}{4 s^2 r_0^2}\right)[U]
```

*(replacing an earlier pre-correction formula that omitted $`2 s z^2`$; see Section 6).*
3. *(Energy-path phase-cut balance and exact conformal polar-thread cylinder.)* Pointwise everywhere (including across poles), $`s^2\delta q - a w = q - a\rho = (\rho K \cdot u + S_i K \cdot N_i) - a\rho z^2`$. On $`r > 0`$, $`s^2\delta q - a w = \mathcal{E}^\mu\partial_\mu\psi - q z^2/r^2`$ with $`\psi = \arg(N_1 + i N_2) - a t`$. Choosing a regular branch cut $`\gamma`$ with oriented spacetime hypersurface $`\Sigma`$ (terminating on regular spacetime polar threads where $`q = O(r)`$, $`d\psi = O(1/r)`$ are locally integrable with zero singular source on the thread),

```math
s^2[\delta q] - a[w] + \left[\frac{q z^2}{r^2}\right] = \Delta\int_\Omega \rho\psi_\gamma + \int dt\int_{\partial\Omega}\psi_\gamma(S \cdot n - b\rho) + 2\pi\int_\Sigma \mathcal{E}^\mu d\Sigma_\mu,
```

   *which on a full localized open-space relative cycle (with conserved $`Q = \int\delta q`$ and uniform $`\psi \in L^6`$ in the tail) simplifies to $`s^2 T Q = a T W - [q z^2/r^2] + 2\pi\int_\Sigma \mathcal{E}^\mu d\Sigma_\mu`$: pole-free non-winding cycles require $`[q z^2/r^2] > a T W`$ for $`Q < 0`$ (forcing $`Q = a W/s^2`$ at $`z = 0`$), whereas polar threads contribute the physical energy-density-weighted cut flux $`2\pi\int_\Sigma \mathcal{E}^\mu d\Sigma_\mu`$ (non-quantized and independent of admissible cut choice once boundary terms vanish). On the exact local solution $`f = 2\arctan(R/L)`$, $`\phi = \theta + a(t - Z)`$ ($`L > 0`$, $`\ell = 2 L/(L^2 + R^2)`$, $`M = (1 + \ell^2)I`$, $`\Lambda = I`$, $`u = 0`$), integrating over a cylinder of radius $`B`$ and length $`2\pi/a`$ yields zero net boundary work/charge flux yet, **per unit time and length** (setting $`b_{\mathrm{c}} = B^2/L^2`$, $`I_\ell = 4\pi b_{\mathrm{c}}/(1 + b_{\mathrm{c}})`$, and $`R_{\mathrm{int}} = 4\pi L^2[\ln(1 + b_{\mathrm{c}}) + (1 + b_{\mathrm{c}})^{-1} - 1]`$), strictly non-zero cut flux $`2\pi\int_\Sigma \mathcal{E}^\mu d\Sigma_\mu = -a I_\ell - a^3 R_{\mathrm{int}} < 0`$ and non-zero integrated boundary trace load $`[\mathrm{tr}\,T]_{\mathrm{unit}} = 3(s - 1)\pi B^2 - I_\ell + a^2 R_{\mathrm{int}} < 0`$ (embeddable on a finite time interval into an $`H = 0`$ rotor-asymptotic Cauchy datum by finite speed).*

**Theorem 4.2 (Equatorial Contrast $`> 4`$ Obstruction, Travelling-Pulse Counterexample, Small-Amplitude Frequency Concentration, and Inverse-Square Period Lower Bound):**
*Under the open-space relative-cycle hypotheses of Theorem 4.1 at fixed $`0 < a < 1`$:*

1. *(Equatorial large-contrast obstruction and travelling-phase pulse counterexample.)* On the exact equatorial invariant sector $`N = (\cos\phi, \sin\phi, 0)`$ with smooth periodic lift $`\psi = \phi - a t`$, set $`\delta = \psi_t`$, $`p = \nabla\psi`$, $`B_{\mathrm{eq}} = 1 - a\phi_t = s^2 - a\delta`$, and $`G = [\lvert p\rvert^2/d]`$. Combining the two conserved currents $`J = (\phi_t, -p)/d`$ and $`\mathcal{E} = (1 + \lvert p\rvert^2, -\phi_t p)/d`$ via $`(J - a\mathcal{E})\cdot d\psi = (\delta^2 - s^2\lvert p\rvert^2)/d = (B_{\mathrm{eq}}^2 - s^2 d^2)/d`$ with $`[\mathrm{tr}\,T] = 3[s - d] + G = 0`$ yields the exact identity

```math
\left[\frac{(B_{\mathrm{eq}} - s d)^2}{d}\right] = \frac{2}{3} s^2 G, \qquad \left[\frac{p_i p_j}{d}\right] = \frac{G}{3}\delta_{ij}.
```

   *Whenever $`G > 0`$ and $`B_{\mathrm{eq}} > 0`$ everywhere, setting $`\xi = B_{\mathrm{eq}}/(s d)`$ and $`Y_{\mathrm{eq}} = (\xi - 1)/(\xi + 1)`$ yields $`\langle Y_{\mathrm{eq}}\rangle_t - \langle Y_{\mathrm{eq}}\rangle_x = 2/3`$, forcing the **strict** contrast bound (equality being impossible by continuity and spatial decay)*

```math
\frac{\sup \xi}{\inf \xi} > 4 \qquad \text{or else} \qquad \sup \phi_t \ge \frac{1}{a} \quad (\text{which requires } \lvert p\rvert^2 > a^{-2} - 1).
```

   *Conversely, for any smooth compact $`F`$ with $`s + a F' > 0`$, the exact travelling-phase pulse $`\phi = a t + F(x - s t)`$ ($`d = s + a F'`$, $`\xi \equiv 1`$) satisfies $`Q = a W/s^2`$ with zero co-moving boundary flux and $`[\mathrm{tr}\,T] = G = W > 0`$ per unit transverse area and time, proving that $`Q/W = a/s^2`$ alone does not distinguish a localized cycle from a free travelling wave.*
2. *(Small-amplitude full-sphere concentration and inverse-square period lower bound.)* For any non-trivial smooth localized relative cycle on the full sphere $`N = (\cos f\cos(a t + \psi), \cos f\sin(a t + \psi), \sin f)`$ with $`\epsilon = \sup_{t, x}(\lvert f\rvert + \lvert\partial f\rvert + \lvert\partial\psi\rvert) \ll_a 1`$ (uniform in $`T`$, with no restriction on the number of harmonics or amplitude of $`\psi`$, and assuming uniform $`\psi \in L^6`$ in the tail), setting $`F_{\mathrm{n}}^2 = \|f_t\|_2^2 + a^2\|f\|_2^2 + s^2\|\nabla f\|_2^2`$, $`P_{\mathrm{n}}^2 = s^{-2}\|\psi_t\|_2^2 + \|\nabla\psi\|_2^2`$, $`X_{\mathrm{n}}^2 = F_{\mathrm{n}}^2 + P_{\mathrm{n}}^2`$, $`G_{\mathrm{n}} = s^2\|\nabla f\|_2^2 + \|\nabla\psi\|_2^2`$, and $`\nu_n = 2\pi n/T`$ gives (with the $`Q/W`$ ratio holding whenever total $`Q`$ exists)

```math
G_{\mathrm{n}} + P_{\mathrm{n}}^2 \le C_a\epsilon^2 X_{\mathrm{n}}^2, \qquad T W = \frac{a^2}{s}\|f\|_2^2 + O_a(\epsilon^2 X_{\mathrm{n}}^2), \qquad \frac{Q}{W} = -\frac{1}{a} + O_a(\epsilon^2), \qquad \sum_n \lvert\nu_n^2 - a^2\rvert T\|f_n\|_{L^2_x}^2 \le C_a\epsilon^2 X_{\mathrm{n}}^2
```

   *(in particular $`Q < 0`$ whenever $`Q`$ exists, opposite in sign to the travelling pulse, and at least one harmonic lies within $`\lvert\nu_n^2 - a^2\rvert \le C_a\epsilon^2`$). Picking that resonant frequency $`\omega = 2\pi n/T`$ ($`\ell = \omega - a = O_a(\epsilon^2)`$) and splitting off the static local axis tilt $`\beta(x)`$ by exact implicit-function decomposition*

```math
N = R_{a t + \chi - \theta} B(\beta(x)) R_\theta n(g), \qquad n(g) = (\cos g, 0, \sin g), \qquad \int_0^T g(t, x)(\sin\theta, \cos\theta)\,dt = 0 \quad (\theta = \omega t),
```

   *setting $`\mathscr{L} = s - d`$, $`P_0 = s^{-2}\|\chi_t\|_2^2 - \|\nabla\chi\|_2^2`$, $`F_0 = \|g_t\|_2^2 - a^2\|g\|_2^2 - s^2\|\nabla g\|_2^2`$, $`D_0 = a\ell\|\beta\|_2^2 - \frac{1}{2} s^2\|\nabla\beta\|_2^2`$, $`G_0 = \|\nabla\chi\|_2^2 + s^2\|\nabla g\|_2^2 + \frac{1}{2} s^2\|\nabla\beta\|_2^2`$, $`L_{\mathrm{n}} = \|g_t\|_2^2 + a^2\|g\|_2^2`$, $`J_{\mathrm{n}} = G_0 + \|\chi_t\|_2^2 + \lvert\ell\rvert\|\beta\|_2^2`$, and $`B_1 = \epsilon J_{\mathrm{n}} + \epsilon\sqrt{J_{\mathrm{n}} L_{\mathrm{n}}} + \epsilon^2 L_{\mathrm{n}}`$, the exact action and spatial-stress expansion $`2s[\mathscr{L}] = P_0 + F_0 + D_0 + O_a(B_1)`$ and $`s[\sum_i N_i\Lambda N_i] = G_0 + O_a(B_1)`$ (after exact removal of the total time derivative $`2a\chi_t(\cos\lvert\beta\rvert - 1)`$) implies $`J_{\mathrm{n}} \le C_a\epsilon^2 L_{\mathrm{n}}`$. Testing $`g`$ with the sign multiplier $`\mathrm{sgn}(\nu_k^2 - a^2)`$ on the non-resonant harmonics ($`\lvert\nu_k^2 - a^2\rvert \ge c(a)(1 + \nu_k^2)/(1 + T)`$ while $`T\lvert\ell\rvert \to 0`$) forces $`L_{\mathrm{n}} \le C_a(1 + T)\epsilon^2 L_{\mathrm{n}}`$, proving the **strengthened inverse-square period lower bound** (without assuming existence of $`Q`$ or claiming sharpness of $`c_a`$):*

```math
T \epsilon^2 \ge c_a > 0 \qquad (0 < \epsilon < \epsilon_a).
```

   *Thus no arbitrarily weak localized stationary relative cycle can exist at fixed winding count or with $`T\epsilon^2 \to 0`$ (whether exactly tuned $`\ell = 0`$ or slightly detuned of either sign); only the slow-modulation band $`T\epsilon^2 = \Omega(1)`$ (where neighbouring harmonics enter the $`O(\epsilon^2)`$ window), finite-amplitude / polar-thread states, or drifting bodies remain open.*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 312)

*Table 7. Exact conformal polar-thread cylinder verification at $`N = 96`$ (`packet_312/raw/controls.json`, key `cylinder[4:]`, all `4` fine-grid rows for $`L = 0.8, B = 1.3`$, per unit time and length, cut flux pre-multiplied by $`2\pi`$). Both windings $`\pm 1`$ satisfy $`s^2 Q - a W + \mathrm{Lat.} - \mathrm{Cut} = 0`$ and $`\mathrm{tr}\,T = \mathrm{Caps} + \mathrm{Wall} < 0`$, confirming that omitting the polar cut flux produces an $`O(1)`$ error (`-6.453` to `-10.738`) while winding reversal flips $`S_\theta`$ without changing the cut contribution. Independent pure-stdlib verification confirms analytical cylinder errors $`\le 3.020 \times 10^{-14}`$ and `48`-vs-`96` grid diff $`\le 4.086 \times 10^{-14}`$.*

| $`a`$ | Wind | $`W`$ | $`Q`$ | Lat. Term | Cut Flux | $`\mathrm{tr}\,T`$ | Caps | $`S_\theta`$ | Wall | $`\min D`$ |
|---|---|---|---|---|---|---|---|---|---|---|
| `0.6` | `-1` | `10.17652198` | `-1.246721479` | `0.4503277409` | `-6.453487194` | `-10.65909029` | `-8.535373656` | `3.454984343` | `-2.123716634` | `2.166085907` |
| `0.6` | `1` | `10.17652198` | `-1.246721479` | `0.4503277409` | `-6.453487194` | `-10.65909029` | `-8.535373656` | `-3.454984343` | `-2.123716634` | `2.166085907` |
| `0.86` | `-1` | `11.71465543` | `-5.027243363` | `0.645469762` | `-10.73822808` | `-13.54299091` | `-8.343007374` | `4.952144224` | `-5.19998354` | `2.166085907` |
| `0.86` | `1` | `11.71465543` | `-5.027243363` | `0.645469762` | `-10.73822808` | `-13.54299091` | `-8.343007374` | `-4.952144224` | `-5.19998354` | `2.166085907` |

*Table 8. Exact travelling equatorial phase-pulse counterexample at $`N = 192`$ per unit transverse area and time (`packet_312/raw/controls.json`, key `pulse[4:]`, all `4` fine-grid rows). Both $`F`$-signs satisfy $`s^2 Q = a W`$, $`[\mathrm{tr}\,T] = G = W > 0`$, vanishing co-moving work and charge window fluxes, and $`\xi \equiv 1`$ to $`\le 7.772 \times 10^{-16}`$ (`96`-vs-`192` grid diff $`\le 2.138 \times 10^{-15}`$).*

| $`a`$ | Sign | $`W`$ | $`Q`$ | $`\mathrm{tr}\,T`$ | $`G`$ | Max $`W`$-Flux | Max $`Q`$-Flux | $`\max\lvert\xi - 1\rvert`$ | $`\min D`$ |
|---|---|---|---|---|---|---|---|---|---|
| `0.6` | `-1` | `0.06948627163` | `0.06514337966` | `0.06948627163` | `0.06948627163` | `2.38524e-16` | `4.996e-16` | `3.33067e-16` | `0.392410198` |
| `0.6` | `1` | `0.06948627163` | `0.06514337966` | `0.06948627163` | `0.06948627163` | `2.38524e-16` | `4.996e-16` | `3.33067e-16` | `0.392410198` |
| `0.86` | `-1` | `0.02157422039` | `0.0712512655` | `0.02157422039` | `0.02157422039` | `1.94235e-16` | `7.77156e-16` | `5.55112e-16` | `0.1596618993` |
| `0.86` | `1` | `0.02157422039` | `0.0712512655` | `0.02157422039` | `0.02157422039` | `1.94235e-16` | `7.77156e-16` | `5.55112e-16` | `0.1596618993` |

*Table 9. Tilt-frame action and spatial-stress expansion verification at $`N = 96`$, $`\epsilon = 0.005`$ (`packet_312/raw/controls.json`, key `tilt`, all `12` fine-grid fine $`\epsilon`$ rows; detuning sign $`j \in \{-1, 0, +1\}`$, $`m = 0`$ pure homogeneous tilt, $`m = 1`$ mixed mode). Pure untuned tilt ($`m = 0, j = 0`$) vanishes to $`\le 9.679 \times 10^{-17}`$; detuned pure tilt ($`m = 0, j = \pm 1`$) matches $`a j \epsilon^2 b^2`$ with opposite signs and quartic error; mixed modes refine with minimum ratio $`7.71228181644 \ge 7.712`$ (`48`-vs-`96` grid diff $`\le 4.528 \times 10^{-17}`$, independent frame recomputation error $`\le 6.384 \times 10^{-16}`$). Across all `64` jet controls and `16` equatorial-phase controls (`jets`, `phase`), independent pure-stdlib verification confirms `graph`/`cycle` $`\le 1.777 \times 10^{-15}`$, `energy_path` $`\le 8.882 \times 10^{-16}`$, `det_one` $`\le 4.885 \times 10^{-15}`$, `sign` $`\le 3.553 \times 10^{-15}`$, corrected `lift` $`\le 3.553 \times 10^{-14}`$ (versus rejected pre-correction discrepancy `0.393445927234` first / `35.2949139012` max), `phase` $`\le 5.590 \times 10^{-14}`$, and overall $`\min D = 0.0975 \ge 0.0975`$.*

| $`a`$ | $`j`$ | $`m`$ | Action | Quad. Lead | Grad. | Grad. Lead | Action Err. | Grad. Err. |
|---|---|---|---|---|---|---|---|---|
| `0.6` | `-1` | `0` | `-2.399946371e-10` | `-2.4e-10` | `0` | `0` | `5.36287e-15` | `0` |
| `0.6` | `-1` | `1` | `-1.315284214e-05` | `-1.31360499e-05` | `2.630659556e-05` | `2.63075e-05` | `1.67922e-08` | `9.04443e-10` |
| `0.6` | `0` | `0` | `4.255854928e-17` | `0` | `0` | `0` | `4.25585e-17` | `0` |
| `0.6` | `0` | `1` | `-1.31513288e-05` | `-1.31345375e-05` | `2.630659514e-05` | `2.63075e-05` | `1.67913e-08` | `9.0486e-10` |
| `0.6` | `1` | `0` | `2.400046902e-10` | `2.4e-10` | `0` | `0` | `4.6902e-15` | `0` |
| `0.6` | `1` | `1` | `-1.314981539e-05` | `-1.313302505e-05` | `2.630659472e-05` | `2.63075e-05` | `1.67903e-08` | `9.05278e-10` |
| `0.86` | `-1` | `0` | `-3.439945391e-10` | `-3.44e-10` | `0` | `0` | `5.46087e-15` | `0` |
| `0.86` | `-1` | `1` | `3.7715122e-05` | `3.737077113e-05` | `1.599399387e-05` | `1.601085e-05` | `3.44351e-07` | `1.68561e-08` |
| `0.86` | `0` | `0` | `6.963723103e-17` | `0` | `0` | `0` | `6.96372e-17` | `0` |
| `0.86` | `0` | `1` | `3.771885847e-05` | `3.737446925e-05` | `1.599399313e-05` | `1.601085e-05` | `3.44389e-07` | `1.68569e-08` |
| `0.86` | `1` | `0` | `3.440045504e-10` | `3.44e-10` | `0` | `0` | `4.55037e-15` | `0` |
| `0.86` | `1` | `1` | `3.772259506e-05` | `3.737816746e-05` | `1.59939924e-05` | `1.601085e-05` | `3.44428e-07` | `1.68576e-08` |

---

<a id="p313"></a>
## 5. Causal Flow-Weighted Polar-Passage Memory, Pointwise-Neutral Birth/Disappearance, and Exact Late-Window Decoupling (Package 313)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Causal Energy-Flow Winding Record, Conservation Law, and Universal Action Cost of Registered Winding):**
*Let $`N : [0, T] \times \mathbb{R}^3 \to S^2`$ be a smooth $`\mathcal{L}_0`$ solution with $`D > 0`$ approaching a homogeneous equatorial rotor $`0 < a < 1`$ ($`s = \sqrt{1 - a^2}`$) at spatial infinity. Define the energy-flow velocity field $`b = S/\rho`$ and characteristics $`\dot{X}(t, y) = b(t, X(t, y))`$, $`X(0, y) = y`$ (which satisfy $`\lvert b\rvert^2 + \lvert(\partial_t + b \cdot \nabla)N\rvert^2 = V^{\mathsf{T}} A^{-1} V < 1`$, $`(\partial_t + b \cdot \nabla)N = \Pi/\rho`$, and exact measure transport $`\rho(t, X)\det X_y = \rho(0, y)`$).*

1. *(Flow-weighted integer winding record and spacetime balance.)* Assume the initial and final slices $`t = 0, T`$ are pole-free ($`N_3^2 < 1`$) with unique relative phase lifts $`\psi_0, \psi_T`$ normalized to the same background branch at spatial infinity, and any intermediate polar locus is a compact regular spacetime surface (whose projection to initial labels $`y`$ has measure zero). Then for almost every $`y \in \mathbb{R}^3`$,

```math
n(y) = \frac{1}{2\pi}\left\{\int_0^T\left(\frac{q}{\rho(1 - N_3^2)} - a\right)\bigl(t, X(t, y)\bigr)\,dt - \psi_T\bigl(X(T, y)\bigr) + \psi_0(y)\right\} \in \mathbb{Z}, \qquad \mathcal{I} = \int_{\mathbb{R}^3} n(y)\rho(0, y)\,dy
```

   *is locally constant outside the projected polar locus, vanishes identically when no poles occur on a compactly perturbed history, is strictly conserved (together with the energy weights of each integer level set) under subsequent pole-free evolution, adds along concatenated intervals with pole-free junctions (allowing later passages to cancel earlier ones), and obeys the exact spacetime identity*

```math
2\pi \mathcal{I} = \int_0^T\!\!\int_{\mathbb{R}^3}\left(s^2\delta q - a w + \frac{q N_3^2}{1 - N_3^2}\right)dx\,dt - \Delta\int_{\mathbb{R}^3}\rho(\psi - \psi_\infty)\,dx.
```

   *Crucially, $`n(y)`$ is a **causal-history observable** attached to the flow family $`b`$, not an extra source variable in the Euler–Lagrange equations: transported charge and work inside $`X(t, D)`$ still change freely through $`(j^{(3)} - b\delta q)\cdot\nu`$ and $`(S - a j^{(3)} - b w)\cdot\nu`$.*
2. *(Universal Hamiltonian action cost of registered winding and reversal criteria.)* For any $`0 < a < 1`$ and any flow characteristic with $`v = dN(t, X)/dt = \Pi/\rho`$, the exact Hamiltonian identity

```math
\frac{2 w}{\rho} = \lvert v - a K\rvert^2 + a^2 N_3^2 + \left(\frac{1}{\rho} - s\right)^2 + \frac{\det A - 1 + \Pi^{\mathsf{T}}(A - I)\Pi}{\rho^2}
```

   *splits $`2w/\rho`$ into four non-negative terms. Along any pole-free trajectory with $`r = \lvert K\rvert = \cos f`$, $`r_* = \min_{[0, T]} r`$, and total unwrapped phase excursion $`\Phi = 2\pi n + \psi_T - \psi_0`$, Cauchy–Schwarz and $`\frac{1}{2}(\dot{f}^2 + a^2\sin^2 f) \ge a\lvert\dot{r}\rvert`$ give the endpoint-and-integer action lower bound*

```math
\int_0^T w(t, X)\frac{dt}{\rho(t, X)} \ge a(r_0 + r_T - 2 r_*) + \frac{\Phi^2}{2T} r_*^2 \ge \mathcal{C}(r_0, r_T, \lvert\Phi\rvert, T), \qquad T W \ge \int_D \mathcal{C}\,d\mu,
```

   *where $`d\mu = \rho(0, y)\,dy`$ and $`\mathcal{C}`$ evaluates the quadratic at $`r_{\mathrm{opt}} = \min(r_0, r_T, 2a T/\Phi^2)`$ ($`+\infty`$ for the last argument when $`\Phi = 0`$; for $`\lvert n\rvert \ge k \ge 1`$ with both endpoints in the right half-plane, $`\lvert\Phi\rvert \ge (2k - 1)\pi`$, giving a $`2a`$ plateau at large $`k`$ for equatorial endpoints at fixed $`T`$, whereas the bound naturally weakens when $`a \to 0`$ or endpoints sit near a pole). Independently, from $`\int_0^T (-q)_+/(\rho r^2)\,dt = -a T - \Phi + \int_0^T (q)_+/(\rho r^2)\,dt`$, any right-half-plane trajectory with $`n \le -k`$ and $`(2k - 1)\pi > a T`$ must exhibit strictly negative total $`q`$ at some intermediate time (while $`r_i + r_{i+1} > (1 + a)\Delta t`$ guarantees that a chord between consecutive samples stays outside the pole); neither intermediate reversal nor sample-step safety dictates the late-time sign of $`q`$ or certifies interpolation errors.*

**Theorem 5.2 (Pointwise-Neutral Open-Space Polar Birth/Disappearance and Exact $`O(h^4)`$ plus $`O(h^4/t)`$ Late-Window Decoupling):**
*For $`0 < h \ll 1`$, fix a live equatorial rotor $`j_b = a/s = h^2`$, $`a = h^2/\sqrt{1 + h^4}`$, $`N_b(0) = (0, -1, 0)`$. In northern horizontal coordinates $`(N_1, N_2) = h(X_{\mathrm{f}}, Y_{\mathrm{f}})`$ with conjugate momenta $`(p_1, p_2)`$, set at $`t = 0`$ ($`R = \lvert x\rvert`$, $`Z = x_3`$)*

```math
X_{\mathrm{f}} = \xi(R), \qquad Y_{\mathrm{f}} = -1 + c Z \chi(R), \qquad p_1 = h\,\frac{1 - \xi\zeta}{1 - c Z \chi}, \qquad p_2 = h\zeta(R),
```

*yielding exact pointwise neutrality $`q = -N_2 p_1 + N_1 p_2 = h^2`$ everywhere, where $`\chi = 1`$ on $`R \le 3`$ and $`0`$ for $`R \ge 4`$, $`\zeta`$ drops smoothly from $`1`$ to $`0`$ far outside $`\mathrm{supp}(\xi, \chi)`$, and $`\xi(R) = -\int_R^\infty L(u)u^{-2}\,du`$ agrees with $`\mathrm{const} + B_\delta R^2 + D_4 R^4`$ ($`B_\delta = (-1 - \delta - 4 D_4)/2`$, $`D_4 = 3/20`$) on $`R \le 5`$ with compact smooth cutoff chosen so that $`\Delta\xi = L'/R^2 \ge -1/2`$ for all $`R \ge 3`$ (ensuring at $`c = 0`$ that $`U_1(1, x) = R^2 - \delta`$ for $`R \le 4`$ and $`U_1(1, x) \ge 5/6`$ outside).*

1. *(Open-space $`H = 0`$ continuation, exact global neutrality, and threshold polar spheres.)* Beyond $`R_0 > \mathrm{rad\,supp}\,\zeta + 2T + 3`$, continue smoothly along the meridian $`N = (0, -\sin f, \cos f)`$, $`f = \arcsin h + (\pi/2 - \arcsin h) S((R - R_0)/L_b)`$, $`\Pi = (h^2/\sin f)\mathbf{e}_1`$ (exact pointwise $`q \equiv h^2`$), choosing $`L_b(T)`$ large first and then $`h`$ small so the outer wave satisfies $`N_2 < 0`$ everywhere up to any fixed finite horizon $`T`$ with $`D > 0`$. Pairing with a spatially inverted, $`N_3`$-reflected southern copy on the $`Z`$-axis separated by $`> 2 R_{\mathrm{out}} + 2T + 2`$ gives an exact open-space $`H = 0`$ datum with $`\delta q(0, x) \equiv 0`$, $`\Delta\mathbf{Q} = \mathbf{P} = \mathbf{J} = 0`$, and (by adding balanced remote equatorial $`\pm\lambda\gamma\mathbf{e}_3`$ impulses) identically equalized total work $`W`$ across distinct preparations. Inside the northern core (and by mirror symmetry inside the southern core), for fixed small $`c > 0`$ and small $`h`$, the exact solution obeys $`(X_{\mathrm{f}}, Y_{\mathrm{f}}) = U + h^2 U_3 + O_T(h^4)`$: below threshold $`\delta < \delta_*(c, h) = O(c + h^2)`$, no pole occurs ($`\mathcal{I}_{\mathrm{core}} = \mathcal{I} = 0`$); for small $`\mu = \delta - \delta_* > 0`$, each core produces a single smooth spacetime polar sphere (manifesting in space as birth, motion, and disappearance of one smooth polar circle per core — two polar circles total across the paired neutral datum), imprinting $`n = -1`$ inside and $`n = 0`$ outside with per-core weighted record

```math
\mathcal{I}_{\mathrm{core}} = -\rho(0, y_*)\,\frac{4\pi}{3}\,\frac{(2\lambda\mu)^{3/2}}{\sqrt{\det H_{\mathrm{Hess}}}} + o(\mu^{3/2}) \qquad \bigl(\lambda = -\partial_\delta X_{\min} > 0\bigr),
```

   *where $`H_{\mathrm{Hess}}`$ denotes the spatial Hessian of $`X_{\mathrm{f}}`$ on the $`Y_{\mathrm{f}} = 0`$ graph in flow-label coordinates $`y`$ at the critical minimum $`y_*`$ (giving total weighted record $`\mathcal{I} = 2\mathcal{I}_{\mathrm{core}}`$ for the paired neutral datum), while total $`q/h^2 = X_{\mathrm{f}}(1 + O(h^2))`$ briefly turns negative inside each core.*
2. *(Exact $`O(h^4)`$ and $`O(h^4/t)`$ late-window decoupling from the polar passage.)* In the nested-horizon limit — fixing an arbitrary late finite time $`t`$ inside the northern plateau with $`\mathrm{rad\,supp}\,\zeta`$ and outer transition radius $`R_0(t)`$ chosen large enough to shield the past lightcone up to $`t`$, taking $`h \downarrow 0`$ first, and then sending $`t \to \infty`$ along nested causal intervals (rather than fixing a single compact body at fixed $`h`$) — after the linear wave $`F`$ (compact data $`F_0 = (\xi, c Z\chi)`$, $`F_1 = ((1 - \xi\zeta)/(1 - c Z\chi) - 1, \zeta)`$, moments $`M = (M_1, M_2) = (4\pi)^{-1}\int F_1\,dx`$ and $`\mathcal{L}_F = \int\det(F_0, F_1)\,dx`$) leaves any fixed central ball (compared against the homogeneous internal great-circle control $`w_{\mathrm{ref}} = \sqrt{1 + h^2} - \sqrt{1 + h^4}`$, $`q_{\mathrm{ref}} = h^2`$), exact past-lightcone integration of the cubic root source $`(\partial_t^2 - \Delta)U_3 = U(\partial^\mu U \cdot \partial_\mu U) - (\partial^\mu U \cdot \partial^\nu U)\partial_{\mu\nu} U`$ (using exact cancellation of the collinear null Hessian contractions at $`O(r^{-1})`$ and vanishing angular average $`\overline{P_2} = 0`$) gives uniformly on fixed central balls:

```math
\lim_{h \downarrow 0}\frac{\delta q(t, x)}{h^4} = \frac{M_2}{2} - \frac{\mathcal{L}_F}{2\pi t} + O(t^{-2}), \qquad \lim_{t \to \infty}\lim_{h \downarrow 0}\frac{w(t, x) - w_{\mathrm{ref}}}{h^4} = 0.
```

   *For the pointwise-neutral family, $`\det(F_0, F_1) = F_0^2 - F_1^1`$ with odd $`F_0^2`$ gives $`\mathcal{L}_F = -4\pi M_1`$, so $`\lim_{h\downarrow 0}\delta q(t, x)/h^4 = M_2/2 + 2 M_1/t + O(t^{-2})`$ (identical across $`n = -1`$ and $`n = 0`$ points, while total $`q`$ returns to the positive $`O(h^2)`$ plateau). Crucially, both $`M_1`$ and $`M_2`$ can be independently sign-flipped or simultaneously zeroed by far-shell adjustments ($`\xi_{\mathrm{out}} = c_* L^{-3}\gamma(R/L)`$ with $`L \gg 1`$, and a still farther $`\zeta`$-shell) that do not enter the causal cone of the polar sphere: the integer record $`n = -1`$ and polar geometry remain unchanged while the $`O(h^4)`$ and $`O(h^4/t)`$ late-window charge signals disappear or reverse.*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 313)

*Table 10. Phase-winding counter across the central polynomial threshold at $`c = 0`$, $`N = 512`$ intervals (`packet_313/raw/controls.json`, key `turns[12:]`, all `12` fine-grid rows). Below threshold ($`\delta = -0.0625`$) every radius gives $`n = 0`$ (to machine precision $`\le 2.221 \times 10^{-16}`$); above threshold ($`\delta = +0.0625`$) interior radii $`R < 1/4`$ ($`R \in \{0, 0.125\}`$) register exact $`n = -1`$ while exterior radii $`R > 1/4`$ stay at $`n = 0`$, with all sample angular steps strictly bounded below $`\pi/2`$ (worst step across `256` and `512` grids $`0.300165735155`$, minimum modulus $`0.0354672046882`$). Accompanying `levels` (`28` rows) and `jets` (`24` rows) controls confirm exact level/metric/Pi/flow/causal/neutral/rotation/work/price/mirror identities to $`\le 3.620 \times 10^{-13}`$ with $`\min D = 1.00027827465 \ge 1.000`$.*

| $`\delta`$ | $`R`$ | $`n`$ | $`\min\lvert(X_{\mathrm{f}}, Y_{\mathrm{f}})\rvert`$ | Max Step (rad) |
|---|---|---|---|---|
| `-0.0625` | `0` | `-6.1844119e-17` | `0.04754145888` | `0.1039038398` |
| `-0.0625` | `0.125` | `-6.6261556e-17` | `0.05894310399` | `0.08392209782` |
| `-0.0625` | `0.5` | `-8.8348741e-18` | `0.2086916132` | `0.02463766795` |
| `-0.0625` | `1` | `-8.1722586e-17` | `0.4472714041` | `0.0162603235` |
| `-0.0625` | `2` | `8.6140023e-17` | `0.7102409153` | `0.02150259028` |
| `-0.0625` | `3` | `3.3130778e-17` | `4.866999976` | `0.001029932412` |
| `0.0625` | `0` | `-1` | `0.04757056134` | `0.1140484844` |
| `0.0625` | `0.125` | `-1` | `0.03546720469` | `0.1514687253` |
| `0.0625` | `0.5` | `-7.0678993e-17` | `0.1273371449` | `0.04112401685` |
| `0.0625` | `1` | `-7.2887711e-17` | `0.4018173188` | `0.0180008348` |
| `0.0625` | `2` | `8.6140023e-17` | `0.6643227251` | `0.0249996494` |
| `0.0625` | `3` | `6.4052837e-17` | `4.419596759` | `0.001175155411` |

*Table 11. Central late-window $`O(h^4)`$ excess-charge coefficient $`Q_4`$ and work-difference coefficient $`W_4`$ across radial profiles $`k \in \{0, -17/12, -17/6\}`$ ($`t = 512`$, `packet_313/raw/controls.json`, key `cone`) and newly preregistered $`k \in \{1/2, -1\}`$ ($`t = 768`$, `packet_313/raw/extra.json`) at $`N = 96`$. All five rows match the analytic expansion $`M_2/2 + 2 M_1/t`$ of Theorem 5.2(2) to $`\le 1.276 \times 10^{-7}`$ (including the zero-leading-moment case $`k = -17/12`$, where the $`1/t`$ term explains the residual to $`5.804 \times 10^{-9}`$, and the two new profiles showing $`O(t^{-2})`$ error reduction ratio $`3.98338769911 \ge 3.983`$ between $`t = 384`$ and $`t = 768`$), while $`W_4 \to 0`$ cleanly (`cone` `48`-vs-`96` grid diff $`\le 4.056 \times 10^{-14}`$, `extra` `48`-vs-`96` grid diff $`\le 6.874 \times 10^{-12}`$).*

| $`k`$ | $`t`$ | $`Q_4`$ | Lead Limit | $`1/t`$ Corr. | Post-Corr. Err. | $`W_4`$ |
|---|---|---|---|---|---|---|
| `0` | `512` | `0.09064418539` | `0.09093129093` | `-0.0002872330453` | `1.27502e-07` | `2.796904109e-10` |
| `-1.416666667` | `512` | `-0.0001188492495` | `0` | `-0.0001188550532` | `5.80375e-09` | `1.787691403e-11` |
| `-2.833333333` | `512` | `-0.09088175689` | `-0.09093129093` | `4.952293885e-05` | `1.11011e-08` | `2.044140826e-10` |
| `0.5` | `768` | `0.1227936698` | `0.1230246877` | `-0.000231107048` | `8.91457e-08` | `1.421164019e-10` |
| `-1` | `768` | `0.02663225799` | `0.02674449733` | `-0.0001122519947` | `1.26552e-08` | `1.43568851e-11` |

*Table 12. Independent explicit-derivative cross-check resolving the diagnostic central-difference discrepancy (`packet_313/raw/extra.json` vs. `packet_313/raw/explicit.json` at $`N = 128`$, all `8` rows of `extra.json`). On the newly preregistered $`t \in \{384, 768\}`$ profiles, the diagnostic central-difference column $`Q_4`$ (FD) exhibits a `48`-vs-`96` inter-grid gap of $`1.72104878959 \times 10^{-9} \le 1.722 \times 10^{-9}`$ (exceeding the strict $`10^{-9}`$ grid target while staying within its $`10^{-7}`$ tolerance against complex-step $`Q_4`$, max $`\le 4.346 \times 10^{-9}`$). The preregistered independent explicit $`t`$-derivative quadrature (`packet_313/RECHECK.md`, `packet_313/raw/explicit.json`, independently recomputed from scratch in pure Python stdlib to $`\le 4.917 \times 10^{-14}`$) achieves `64`-vs-`128` grid diff $`\le 5.205 \times 10^{-14}`$ and matches the primary complex-step $`Q_4`$ across all `25` `(k, t)` cases to $`\le 1.116 \times 10^{-11}`$ (and $`\le 3.560 \times 10^{-14}`$ across the `8` rows below).*

| $`N`$ | $`k`$ | $`t`$ | $`Q_4`$ (CS) | $`Q_4`$ (Exp.) | $`\lvert\mathrm{CS} - \mathrm{Exp.}\rvert`$ | $`Q_4`$ (FD) | $`\lvert\mathrm{CS} - \mathrm{FD}\rvert`$ | $`W_4`$ |
|---|---|---|---|---|---|---|---|---|
| `48` | `0.5` | `384` | `0.1225628309` | `0.1225628309` | `5.27356e-15` | `0.1225628307` | `2.39881e-10` | `1.134496618e-09` |
| `48` | `0.5` | `768` | `0.1227936698` | `0.1227936698` | `1.51684e-14` | `0.1227936742` | `4.34566e-09` | `1.421052112e-10` |
| `48` | `-1` | `384` | `0.02652004375` | `0.02652004375` | `1.36696e-14` | `0.02652004283` | `9.22823e-10` | `1.144031383e-10` |
| `48` | `-1` | `768` | `0.02663225799` | `0.02663225799` | `3.55965e-14` | `0.02663226179` | `3.79249e-09` | `1.436972506e-11` |
| `96` | `0.5` | `384` | `0.1225628309` | `0.1225628309` | `1.0561e-14` | `0.1225628309` | `8.0444e-11` | `1.134511709e-09` |
| `96` | `0.5` | `768` | `0.1227936698` | `0.1227936698` | `3.30291e-15` | `0.1227936725` | `2.6246e-09` | `1.421164019e-10` |
| `96` | `-1` | `384` | `0.02652004375` | `0.02652004375` | `3.63598e-15` | `0.02652004236` | `1.3983e-09` | `1.144002678e-10` |
| `96` | `-1` | `768` | `0.02663225799` | `0.02663225799` | `1.55535e-14` | `0.02663226086` | `2.86831e-09` | `1.43568851e-11` |

---

## 6. Tier III — Exclusions, Negative Controls, and Complete `OPEN` Ledger

Across Packages 310–313, every failed mechanism, logged discrepancy, and boundary of validity is preserved explicitly:

- **Package 310 exclusions and logged grid recheck (`packet_310/REJECTED.md`, `packet_310/ADDITIONAL.md`):** (i) Changing the number of colour components without a spatial critical event on a compact regular preimage family is excluded; (ii) mutual linking alone does not fix the self-linking of a newly split loop, and no region carries an autonomous Hopf index without a constant-colour boundary continuation; (iii) one identical saddle bridge produces opposite outgoing signs for $`\sigma = \pm 1`$ and exact zero for $`\beta \equiv 0`$ with identical nearby preimage geometry around $`p`$; (iv) the earlier $`s`$-prefactor coarea estimate was strictly sharpened to coefficient `1` and summed with the volume–charge bound in Theorem 2.2(1); and (v) the `64`-vs-`128` finite-layer grid test exceeded $`10^{-6}`$ ($`1.828 \times 10^{-5}`$) due to cancellation of large terms, prompting the preregistered $`N = 256`$ run (`128`-vs-`256` passing at $`1.022 \times 10^{-8}`$), while all finite $`\epsilon`$ quadrature tables use the leading balance parameter rather than a full 3D Cauchy solver.
- **Package 311 exclusions and negative controls (`packet_311/REJECTED.md`):** (i) Continuing only the right half shields only $`x > t - g\epsilon`$, requiring both weak halves to shield $`x > t - d`$ ($`0 < d < 2`$); (ii) turning off the angular ring $`\beta \equiv 0`$ annihilates the leading axial charge identically by $`z`$-reflection plus conjugation; (iii) observing opposite local signs along one outgoing ray (Theorem 3.2(3) and Table 5) does not imply two autonomous localized objects; (iv) sharp spatial indicators slicing the $`O(\epsilon)`$ front retain boundary polarization terms; and (v) an unweighted flat-propagator energy estimate fails to reach $`t = O(\epsilon^{-1})`$ without the moving $`a^2/h^2`$ front weight.
- **Package 312 exclusions and logged formula correction (`packet_312/REJECTED.md`):** (i) An initial pre-correction pole-free lift bound in commit `c64c83a43` omitted $`2 s z^2`$ when clearing denominators (producing discrepancies `0.393445927234` first / `35.2949139012` max on the jet suite) and was explicitly retired in favour of the verified identity and bound of Theorem 4.1(2) (matching to $`\le 3.553 \times 10^{-14}`$), leaving all other Package 312 theorems unaffected; (ii) zero net boundary work and charge fluxes over a finite window do not enforce $`[\mathrm{tr}\,T] = 0`$ (demonstrated by the exact polar-thread cylinder); (iii) omitting the polar branch cut creates an $`O(1)`$ balance error; (iv) the travelling equatorial pulse replicates $`Q = a W/s^2`$ with zero co-moving window flux yet is an unconstrained passing wave; and (v) uniform static tilt must be isolated before inverting the temporal operator at near-resonance.
- **Package 313 exclusions and logged FD recheck (`packet_313/REJECTED.md`, `packet_313/RECHECK.md`):** (i) Passing below threshold $`\delta < \delta_*`$ eliminates the polar sphere ($`n = 0`$) while preserving the $`O(h^4)`$ late-window charge sign, whereas modifying the far $`\zeta`$-shell reverses or cancels the late-window charge without altering $`n = -1`$ — excluding any direct equivalence between integer $`n`$ and late-window charge or autonomous persistence; (ii) initial pointwise excess neutrality ($`\delta q = 0`$) does not prevent transient reversal of total $`q`$ in the core or its later return to $`+O(h^2)`$; (iii) mere radial monotonicity of $`\xi`$ does not prevent negative spherical-mean derivatives, necessitating the exterior Laplacian floor $`\Delta\xi \ge -1/2`$; (iv) single-chord angular sampling without a pole-clearance margin cannot certify arbitrary histories; and (v) the diagnostic central-difference column of `extra.json` exceeded $`10^{-9}`$ across `48`-vs-`96` ($`1.722 \times 10^{-9}`$), so it is rejected as a $`10^{-9}`$-reproducible column while the independent explicit $`t`$-derivative quadrature (`explicit.json`, `64`-vs-`128` diff $`\le 5.205 \times 10^{-14}`$, agreement with primary complex-step $`Q_4`$ $`\le 1.116 \times 10^{-11}`$) confirms the full analytical expansion.

*Table 13. Complete Tier III `OPEN` ledger across Packages 310–313 (`17` open problems; every primary archive path is verified verbatim inside `PAPER_LXXXIII_PRIMARY_INPUTS.zip`).*

| ID | Pkg | Status | Primary Archive Path | Open Problem Statement |
|---|---|---|---|---|
| `O310-1` | `310` | `open` | `packet_310/OPEN.md` | Measure total axial charge independently in the co-moving wave-layer window versus a small tube around newly split regular preimages at late times, and determine whether long-time interaction can transfer charge into a finite-cost remnant after the free layer departs. |
| `O310-2` | `310` | `open` | `packet_310/OPEN.md` | Extend separation control beyond fixed multiples of thickness $`\epsilon`$ at fixed finite $`\epsilon`$, accounting for 3D spreading, core back-reaction, possible return, and spontaneous emission of such fronts from an autonomous core excitation without pre-prepared meeting edges. |
| `O310-3` | `310` | `open` | `packet_310/OPEN.md` | Determine whether already mutually linked branches (e.g., $`L_{12} = 1, h_2 = -2`$) can untangle through critical values into the same vacuum-separated final state while preserving required global budgets. |
| `O310-4` | `310` | `open` | `packet_310/OPEN.md` | Strengthen quiet bilateral neutrality to pointwise initial neutrality under the same separation mechanism, and on the rotor branch establish full equality of all global budgets, fixed-laboratory-colour tracking, and the joint $`s \to 0`$ limit. |
| `O310-5` | `310` | `open` | `packet_310/OPEN.md` | For fixed non-zero $`\lvert Q\rvert`$, volume $`V`$, and observable colour band, determine the sharp work gap above the additive length–charge lower bound of Theorem 2.2(1) when inhomogeneous rearrangement is allowed (whether infimum sequences can approach the bound). |
| `O311-1` | `311` | `open` | `packet_311/OPEN.md` | Determine whether a real outgoing current from the $`H = +1`$ core overtakes lagging fixed-angle rays on times $`t = O(\epsilon^{-2})`$ when the angular window enters $`x \le t - 2`$, by comparing full $`H = +1`$ and two-edge weak evolutions across the full moving boundary. |
| `O311-2` | `311` | `open` | `packet_311/OPEN.md` | Obtain $`S`$-uniform nonlinear bounds and global scattering at fixed finite $`\epsilon > 0`$ rather than sequential limits $`h \downarrow 0`$ at fixed $`S`$. |
| `O311-3` | `311` | `open` | `packet_311/OPEN.md` | Characterize subleading-order charge carriers, possible later refocusing that recreates colour threads, alternative Cauchy data sharing the same global budgets, and extensions to live rotors, $`\alpha > 0`$, or Milne backgrounds. |
| `O311-4` | `311` | `open` | `packet_311/OPEN.md` | Locate and classify the final spatial critical event where the isolated $`H = 0`$ level $`p`$ empties, and track neighbouring preimages for colours dynamically rescaled with the decaying front amplitude. |
| `O312-1` | `312` | `open` | `packet_312/OPEN.md` | Analyze the slow-modulation band $`T\epsilon^2 = \Theta(1)`$ where multiple neighbouring temporal harmonics enter the $`O(\epsilon^2)`$ window around $`a`$: derive the coupled slow-axis and phase-current effective action (freeing the mean phase) and test whether their joint virial permits stationary localization. |
| `O312-2` | `312` | `open` | `packet_312/OPEN.md` | Establish existence or non-existence (and stability) of finite-amplitude open-space relative cycles with polar threads satisfying all six tensor virials simultaneously, with finite computed cut flux, vanishing boundary terms, and periodic return of both $`(N, \Pi)`$. |
| `O312-3` | `312` | `open` | `packet_312/OPEN.md` | Derive separate bounds for drifting profiles, non-closed quasiperiodic motion, degenerate polar loci, and spatially periodic boxes, as well as the decay time of separated fragments and connection to $`H = 1`$. |
| `O312-4` | `312` | `open` | `packet_312/OPEN.md` | Investigate the non-uniform limits $`a \to 0`$ and $`a \to 1`$, non-zero $`\alpha`$, inhomogeneous backgrounds, and topological class transitions. |
| `O313-1` | `313` | `open` | `packet_313/OPEN.md` | Perform the repeated live-rotor test at fixed finite $`a`$ **after** the outer meridian front arrives: keep identical $`\xi`$ on the event cone, cancel both free-wave moments $`(M_1, M_2)`$, compare against a pole-free equal-budget control, and track lateral fluxes, relative work, and supremum ball work. |
| `O313-2` | `313` | `open` | `packet_313/OPEN.md` | Compute the next $`O(t^{-2})`$ late-window order when $`M = 0`$ and determine whether it depends only on smooth free-wave moments/correlations or isolates an intrinsic signature of the polar passage insensitive to remote start adjustments. |
| `O313-3` | `313` | `open` | `packet_313/OPEN.md` | Determine whether a subsequent weak probe can locally read out the flow-weighted integer record $`n`$ without access to causal history, and find the sharp minimum of the integrated winding action cost of Theorem 5.1(2) under single-map constraints. |
| `O313-4` | `313` | `open` | `packet_313/OPEN.md` | Extend the polar-birth construction to arbitrary finite rotor speeds $`a`$, polar-region formation from two initially separated weak waves, sustained autonomous body formation, non-zero Hopf index $`H`$, and higher stiffness $`\alpha > 0`$. |

---
