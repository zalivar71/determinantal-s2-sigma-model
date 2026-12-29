# Study XL

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model, Conventions, and Strict Tier Separation

Throughout this monograph, we work in $`(1+3)`$-dimensional flat spacetime $`\mathbb{R}^{1+3}`$ with signature $`(-, +, +, +)`$ and target manifold $`S^2 \subset \mathbb{R}^3`$. In latitude-longitude coordinates $`N = (\cos l \cos\theta, \cos l \sin\theta, \sin l)`$ (valid away from the poles $`\cos l = 0`$), the determinantal invariant is
```math
D = (1 + l_\mu l^\mu)(1 + \cos^2 l\,\theta_\mu \theta^\mu) - \cos^2 l\,(l_\mu \theta^\mu)^2,
```
where index contractions use $`\eta^{\mu\nu}`$. The axial symmetry $`\theta \mapsto \theta + \mathrm{const}`$ yields the conserved current
```math
J^\mu = -2F'_\alpha(D)\cos^2 l\,\bigl[(1 + l_\lambda l^\lambda)\theta^\mu - (l_\lambda \theta^\lambda)l^\mu\bigr], \qquad \partial_\mu J^\mu = 0,
```
and the reduced action density relative to the homogeneous equatorial background $`\theta_0 = at`$ ($`D \equiv b = 1 - a^2 > 0`$, $`s = \sqrt{b}`$) is $`\mathcal{L}_\alpha = -[F_\alpha(D) - F_\alpha(b)]`$, with $`F_\alpha(D) = (\sqrt{D} + \alpha D)/(1 + 2\alpha)`$, $`\alpha \ge 0`$. The background charge density is $`j(a) = a f`$ with $`f = 2F'_\alpha(b) = (s^{-1} + 2\alpha)/(1 + 2\alpha)`$, $`m = j'(a) = (s^{-3} + 2\alpha)/(1 + 2\alpha)`$, $`g = F''_\alpha(b) = -[4s^3(1 + 2\alpha)]^{-1}`$, and linear phase-wave speed $`c = \sqrt{f/m} = s\sqrt{(1 + 2\alpha s)/(1 + 2\alpha s^3)} \ge s`$. Reduced work is $`W = E - aQ`$ (with background vacuum density subtracted), variational momentum is $`P_i = -\int \pi \cdot \partial_i N\,d^3x`$ (or its background-subtracted improved representative with $`-\int j_b \partial_i\psi\,d^3x`$ removed), and $`B = W - sP`$.

We enforce a strict three-tier epistemic boundary:

- **Tier I (Section 2, Theorems 1.1–1.6):** Exact continuum identities, inequalities, existence proofs, and conditional asymptotic laws derived directly from the PDE and action, with every hypothesis and convention stated explicitly.
- **Tier II (Section 3, Tables 1–6):** Verified finite-element (FE orders 4–5), spectral/quadrature, and unconstrained axisymmetric meridian GPU/CPU certificates bound directly to the archived JSON files in `PAPER_XL_PRIMARY_INPUTS.zip`.
- **Tier III (Section 4, Table 7):** Explicit `OPEN` ledger recording every unresolved continuum or asymptotic problem, with archive provenance.

---

## 2. Tier I: Exact Continuum Theorems

### Theorem 1.1 (Hyperboloid Canonical Decomposition, Killing-Barrier Breakdown, Phase-Boundary Invariance, Comoving Transport, and Spline-Tail Divergence)

> [Line omitted in this extract.]

Consider the future-cone background $`\tau^3 j(a(\tau)) = C`$ ($`C > 0`$) in comoving hyperboloid coordinates $`t = \tau\cosh\rho\cosh\zeta`$, $`x_3 = \tau\cosh\rho\sinh\zeta`$, $`r_\perp = \tau\sinh\rho`$, with $`R = \tau_0\sinh\rho`$, $`z = \tau_0\zeta`$, $`A = \tau/\tau_0`$, $`\eta = \tau_0\log A`$, $`h^2 = 1 + R^2/\tau_0^2`$, metric
```math
ds^2 = -d\tau^2 + A^2\Bigl(\frac{dR^2}{h^2} + h^2 dz^2 + R^2 d\theta^2\Bigr), \qquad dV = A^3 R\,dR\,dz\,d\theta,
```
and field representation $`N = (\cos l\cos(\Phi + \psi), \cos l\sin(\Phi + \psi), \sin l)`$ with $`d\Phi/d\tau = a(\tau)`$ on the chart $`\cos l \neq 0`$. Let $`B`$ denote the $`2\times 3`$ spatial-derivative matrix in the local orthonormal frame, $`u = (l_\tau, \cos l\,(a + \psi_\tau))^T`$, $`u_0 = (0, a\cos l)^T`$, $`\delta u = u - u_0`$, $`C_{\mathrm{adj}} = \mathop{\mathrm{adj}}\nolimits(I + BB^T)`$, $`d_s = \det(I + BB^T)`$, $`D = d_s - u^T C_{\mathrm{adj}} u`$, and $`\Pi = 2F'_\alpha(D) C_{\mathrm{adj}} u`$.

1. **Exact canonical inversion and nonnegative reduced work.** For any canonical momentum $`\Pi`$ and spatial gradient $`B`$, $`t = \sqrt{D} > 0`$ is uniquely determined by the strictly increasing equation
   ```math
   t^2 + (1 + 2\alpha)^2 \frac{(\Pi^T C_{\mathrm{adj}}^{-1}\Pi)\,t^2}{(1 + 2\alpha t)^2} = d_s.
   ```
   With $`t_0 = \sqrt{d_s - u_0^T C_{\mathrm{adj}} u_0}`$, the reduced work density $`w = F_\alpha(D) - F_\alpha(s^2) + \Pi\cdot(u - u_0)`$ admits the exact nonnegative decomposition
   ```math
   (1 + 2\alpha)w = (t_0^2 - s^2)\Bigl(\frac{1}{t_0 + s} + \alpha\Bigr) + \frac{(t_0 - t)^2}{2t} + \Bigl(\frac{1}{2t} + \alpha\Bigr)\delta u^T C_{\mathrm{adj}}\,\delta u \ge 0.
   ```
2. **Breakdown of the global Killing-weighted barrier on a finite-$`\tau_0`$ hyperboloid.** Let $`m_l = A^3\Pi_1`$, $`n_\psi = A^3\cos l\,\Pi_2 - j(a_0)`$, and let $`p_K = -m_l l_z - n_\psi \psi_z`$ be the improved $`z`$-translation Killing density. Define $`P_K := \int (p_K/A)\,dV_0`$, so $`A P_K = \int p_K\,dV_0`$ is conserved on integrable slices with vanishing boundary flux and $`B_K = W - s P_K`$, while the local orthonormal momentum density is $`p_{\mathrm{orth}} = p_K/(Ah)`$ with $`B_{\mathrm{orth}} = W - s\int p_{\mathrm{orth}}\,dV_0`$. Then:
   - For the instantaneous quadratic reduced work $`2w_2 = m\psi_\tau^2 + f\lvert\nabla\psi\rvert^2 + f(l_\tau^2 + s^2\lvert\nabla l\rvert^2 + a^2 l^2)`$ and orthonormal momentum $`p_2 = -m\psi_\tau\nabla\psi - f l_\tau\nabla l`$, the local bound $`w_2 \ge s\lvert p_2\rvert`$ holds pointwise (since $`f/m \ge s^2`$), yielding $`W \ge s\lvert P_K\rvert/\sup h`$ on any bounded aperture.
   - Globally on any finite-$`\tau_0`$ hyperboloid slice,
     ```math
     \inf_{\text{weak packets}} \frac{W}{\lvert P_K\rvert} = 0,
     ```
     attained by localized high-frequency latitude packets (or thin axisymmetric rings) centered at $`R_0/\tau_0 \to \infty`$, where $`w/\lvert p_{\mathrm{orth}}\rvert \to s`$ but $`p_K/A = h(R_0)p_{\mathrm{orth}}`$.
   - At arbitrary finite amplitude on any aperture, the Killing and orthonormal deficits obey the exact identity
     ```math
     B_K - B_{\mathrm{orth}} = -s\int \bigl(1 - h^{-1}\bigr)\frac{p_K}{A}\,dV_0.
     ```
3. **Local work balance, phase-boundary source invariance, curvature sensitivity, comoving transport, and finite characteristic lead.**
   - Writing $`W_{\mathrm{dens}} = A^3 w`$, the exact local balance law is
     ```math
     \partial_\eta W_{\mathrm{dens}} + \mathop{\mathrm{div}}\nolimits S = -\frac{\sigma}{\tau_0} - a_\eta n_\psi, \qquad a_\eta = -\frac{3j(a)}{\tau_0 j'(a)}, \qquad \partial_\eta p_K + \mathop{\mathrm{div}}\nolimits T = 0.
     ```
     On a flat traveling slice ($`\psi_\tau = -v\psi_z`$), defining $`\sigma_{\mathrm{imp}} = \sigma + 3jv\psi_z`$ and $`q_{\mathrm{imp}} = n_\psi + j'v\psi_z`$ leaves the work-balance source **pointwise invariant**:
     ```math
     \sigma_{\mathrm{imp}} - 3\frac{j}{j'}\,q_{\mathrm{imp}} = \sigma - 3\frac{j}{j'}\,n_\psi.
     ```
   - With $`k = \tau_0^{-2}`$ and fixed initial map and canonical momentum densities (under an integrable majorant, e.g., compact support or uniform dipole gradient decay),
     ```math
     \left.\frac{\partial B_K}{\partial k}\right|_{k=0} = \frac{1}{2}\int R^2(\Pi_{RR} - \Pi_{zz})\,dV.
     ```
   - For a smooth comoving aperture $`\Gamma(l/(A r_0))`$ following the field barycenter $`z_c(\eta)`$, explicit $`A`$-factors cancel pointwise in $`\partial_\eta(A P_{Ar_0})`$, so $`P_{r_0}(0) - A P_{Ar_0}(\eta)`$ equals the exact accumulated outward improved momentum flux across the expanding sphere (including center motion).
   - Relative to the prescribed grid drift $`v_g(a) = s(a) - [s(a_0) - v_0](a/a_0)^2`$, the total future comoving characteristic lead of both homogeneous exterior branches ($`i = z, \psi`$) is finite:
     ```math
     L_i = \frac{\tau_0}{3}\int_0^{a_0} \bigl(c_i(a) - v_g(a)\bigr)\frac{j'(a)}{j(a)}\,da < \infty.
     ```
4. **Exterior compactified-spline divergence and distant zero-momentum sign flip.** Under compactification $`u = R/(R + L)`$ with $`f_i(1, z) = 0`$, a smooth element interpolant satisfies $`l(R, z) = L_1(z)/R + O(R^{-2})`$, $`\psi(R, z) = L_2(z)/R + O(R^{-2})`$ with $`L_i = -L\partial_u f_i(1, z)`$. On a flat background of speed $`v`$, the $`dR/R`$ reduced-work coefficient on a finite-$`z`$ strip is
   ```math
   C_{\mathrm{strip}} = \pi\int \Bigl[f(v^2 + s^2)(L_1')^2 + f a_0^2 L_1^2 + (mv^2 + f)(L_2')^2\Bigr]\,dz.
   ```
   Whenever any integrand term is nonzero on an interval, the literal exterior continuation has logarithmically divergent total work. Moreover, adding a distant compact pure-phase perturbation with unchanged canonical momentum densities has pointwise $`p_K \equiv 0`$, $`Q = 0`$, $`H = 0`$, and continuously tunable $`W > 0`$, so the global sign of $`B_K`$ can be flipped at fixed total $`P`$ without altering data in the causal past of the core.

*Proof sketch.* Part (1) follows by completing the square in $`w`$ using $`D = d_s - u^T C_{\mathrm{adj}} u`$ and $`t_0^2 - s^2 \ge 0`$. Part (2) follows from the principal symbol $`\omega^2 = a^2 + s^2\lvert k\rvert^2`$ in the orthonormal frame and scaling $`p_K/A = h(R_0)p_{\mathrm{orth}}`$ with $`h(R_0) \to \infty`$ as $`R_0/\tau_0 \to \infty`$. Part (3) differentiates the Legendre transform with respect to $`A`$ and $`k = \tau_0^{-2}`$ at fixed canonical momenta, substitutes $`3(j/j')(j'v\psi_z) = 3jv\psi_z`$, and notes $`c_i(a) - v_g(a) = O(a^2)`$ against $`j'/j = O(a^{-1})`$. Part (4) substitutes the $`1/R`$ trace expansion into the positive quadratic work functional $`w_2`$. $`\square`$

---

### Theorem 1.2 (Simple-Fold Work/Charge Scaling, Fixed-Charge Negative-Index Invariance, and Higher Azimuthal Block Monotonicity)

> [Line omitted in this extract.]

1. **Conditional simple-fold work and charge asymptotics.** Suppose a smooth stationary family on a common lab-frame boundary representative satisfies $`dI = -P\,dv - Q\,da`$ and $`dW = v\,dP - Q\,da`$, and exhibits a simple fold $`P(v_*, a) = P_*(a)`$ with $`P_v(v_*, a) = 0`$, $`P_{vv}(v_*, a) > 0`$, and $`\partial_a P_*(a) \neq 0`$. Setting $`\delta = P - P_* > 0`$ and denoting fast-minus-slow branch differences by $`\Delta`$, Taylor expansion gives $`v_\pm = v_* \pm \sqrt{2\delta/P_{vv}} + O(\delta)`$ and (using $`Q_v = P_a`$ and $`P_v(v_*) = 0`$)
   ```math
   \Delta W = \frac{4}{3}\sqrt{\frac{2}{P_{vv}}}\,\delta^{3/2} + o(\delta^{3/2}), \qquad
   \Delta Q = 2\,\partial_a P_*\sqrt{\frac{2}{P_{vv}}}\,\delta^{1/2} + o(\delta^{1/2}).
   ```
   Consequently, $`\Delta Q/\Delta W \sim 3\partial_a P_*/(2\delta)`$ satisfies $`\lvert\Delta Q/\Delta W\rvert \to \infty`$ as $`\delta \downarrow 0`$ (tending to $`+\infty`$ if $`\partial_a P_* > 0`$ and to $`-\infty`$ if $`\partial_a P_* < 0`$). Because the linear oscillatory charge-per-work ratio of both free polarizations is bounded above and below at fixed $`0 < \lvert a\rvert < 1`$ (Theorem 1.3), there exists a punctured neighborhood $`0 < \delta < \delta_0`$ in which no direct equal-momentum transition between the two stationary fold points can emit solely quadratic oscillatory wave budgets with complete relaxation to the slower point. By contrast, on an exterior region coinciding with the uniform equatorial background, a compact momentum perturbation $`L^{-3}q\,h((x - x_0)/L)`$ ($`\int h = 1`$) shifts $`Q`$ by an arbitrary $`q`$ at fixed $`P`$ ($`\delta P = 0`$) with added work $`O(q^2/L^3) \to 0`$; matching common total $`(P, Q)`$ between two infinite-tail stationary maps additionally combines smooth far-tail truncation (with vanishing $`(I, P, Q)`$ cutoff error) and a compact core momentum adjustment along $`\partial_z N`$ before shifting $`Q`$ in the exterior vacuum (yielding regular nonstationary Cauchy data).
2. **Fixed-momentum reduced Hessian and fixed-charge negative-index invariance.** On a fixed lab slice with $`I(x, V)`$ obtained by eliminating $`u = a e_3 \times N - V\cdot\nabla N`$, $`M_f = -I_{VV} > 0`$, the fixed-momentum second variation is $`K_P = I_{xx} + P_x^T M_f^{-1} P_x`$ and satisfies $`dP/dv = M_f + P_x I_{xx}^{-1} P_x^T`$ on nondegenerate sheets. Let a smooth stationary profile on open $`\mathbb{R}^3`$ satisfy $`\nabla N \to 0`$, equatorial asymptotic limit $`Z = e_3 \times N`$ ($`\lvert Z\rvert \to 1`$), strict canonical normality, and uniform boundedness of the kinetic second derivative $`\partial_{\pi\pi} H`$ on distant shells. Then on localized variations and their form-norm closure, imposing the additional global constraint $`\delta Q = 0`$ **preserves the exact strict negative Morse index** of the $`\delta P = 0`$ constrained second variation.
3. **Exact azimuthal splitting and reduction of $`\lvert m\rvert \ge 2`$ blocks.** For an axisymmetric $`m = 0`$ equilibrium with $`v^2 < 1 - a^2`$ and $`C = \cos^2 l > 0`$, in boosted coordinates ($`l`$ spatial, $`\theta = \omega t' + h`$, $`\omega = a/\sqrt{1 - v^2}`$) the stationary determinant is $`D = (1 - \omega^2 C)(1 + \lvert\nabla l\rvert^2) + C(\lvert\nabla h\rvert^2 + \lvert\nabla l \times \nabla h\rvert^2)`$. Adding azimuthal gradient components $`(t, u)`$ at fixed $`l`$ adds exactly
   ```math
   \Delta_{\mathrm{az}} D = (1 - \omega^2 C)t^2 + C u^2 + C\lvert t\nabla h - u\nabla l\rvert^2 \ge 0
   ```
   with zero cross-term against the meridional first variation. Thus in orthonormal azimuthal Fourier modes $`m`$, the second-variation form decomposes as $`K_m = K_{\mathrm{mer}} + m^2 A`$ with $`A \ge 0`$ (on smooth off-axis compactly supported tests and their form closure). For every $`\lvert m\rvert \ge 2`$, $`\delta\mathbf{P} \equiv \mathbf{0}`$ by angular orthogonality, so nonnegativity of the continuum $`\lvert m\rvert = 2`$ block excludes negative directions in all $`\lvert m\rvert \ge 2`$ blocks at fixed 3-vector $`\mathbf{P}`$.

*Proof sketch.* Part (1) integrates $`v_+ - v_-`$ in $`\delta'`$ and integrates $`Q_v = P_a`$ across $`[v_-, v_+]`$. For Part (2), construct a smooth ring momentum perturbation $`h_L = c_L L^{-3}\chi(x/L)Z`$ on $`L < \lvert x\rvert < 2L`$ with $`\int h_L\cdot Z = 1`$, $`\delta P(h_L) = o(1)`$, and kinetic norm $`O(L^{-3})`$; cancel the $`o(1)`$ momentum using compactly supported $`\zeta(x)\partial_i N`$ (invertible Gram matrix for any nontrivial localized map) and normalize to obtain $`g_L`$ with $`\delta P(g_L) = 0`$, $`\delta Q(g_L) = 1`$, and vanishing kinetic norm as $`L \to \infty`$. Replacing any basis $`\{X_i\}`$ of a finite-dimensional strictly negative $`\delta P = 0`$ subspace by $`X_i - \delta Q(X_i)g_L`$ preserves the Gram matrix of the second variation in the limit $`L \to \infty`$. Part (3) expands $`D`$ directly in $`(t, u)`$ using $`1 - \omega^2 C > 0`$ and $`2F'_\alpha(D) > 0`$. $`\square`$

---

### Theorem 1.3 (Two-Polarization Linear Wave-Budget Cone, Complete-Scattering Infimum, and Exact Ballistic Second-Moment Spread)

> [Line omitted in this extract.]

Consider the quadratic fluctuation Lagrangian $`2L_2 = f(y_t^2 - b\lvert\nabla y\rvert^2 - a^2 y^2) + m\psi_t^2 - f\lvert\nabla\psi\rvert^2`$ with zero mean-phase rate ($`\partial_t\bar\psi = 0`$).

1. **Exact two-polarization modal budget cone.** Each monochromatic mode of wavevector $`\xi`$ and frequency $`\nu > 0`$ satisfies $`\mathbf{p}/w = \xi/\nu`$ and $`q_{\mathrm{osc}}/w = -\partial_a\log\nu\rvert_\xi`$. Setting $`u = \mathbf{p}/w`$ and $`h = q_{\mathrm{osc}}/w`$:
   - For the latitude branch ($`\nu^2 = a^2 + b\lvert\xi\rvert^2`$), the closure of all diagonal budgets at $`w > 0`$ is $`\lvert u\rvert^2 - 1 \le ah \le a^2/b`$ (with strict inequalities $`\lvert u\rvert^2 - 1 < ah < a^2/b`$ for nonzero finite-$`L^2`$ packets whenever $`a \neq 0`$, $`0 < \lvert a\rvert < 1`$; at $`a = 0`$, $`ah = a^2/b = 0`$ and $`\lvert u\rvert < 1`$).
   - For the phase branch ($`\nu = c\lvert\xi\rvert`$, $`h_\psi = -\partial_a\log c`$), the closure is the disk $`\lvert u\rvert \le 1/c`$, $`h = h_\psi`$.
   - The joint two-polarization cone is the convex hull of these two sections. Writing $`t = 2\alpha`$,
     ```math
     ah_\psi - (c^{-2} - 1) = \frac{3t(1 - s^2)^2}{2s(1 + ts)(1 + ts^3)} \ge 0, \qquad
     ah_\psi - \frac{a^2}{b} = \frac{t(1 - s^2)(1 - 3s^2 - 2ts^3)}{2s(1 + ts)(1 + ts^3)}.
     ```
     Hence the lower paraboloid $`\lvert u\rvert^2 - 1 \le ah`$ is sharp for all mixtures, and whenever $`1 - 3s^2 - 2ts^3 \le 0`$ (weak rotation, including $`a = 0.00784, \alpha = 0.003095`$), the entire phase disk lies inside the closed latitude section.
2. **Complete diagonal oscillatory dispersal infimum and phase/angle caps.** On the weak-rotation regime ($`a > 0`$, $`ah_\psi \le a^2/b`$), the sharp infimum of reduced work required to disperse total $`(P, Q)`$ exclusively via diagonal oscillatory wave modes (with zero mean-phase rate) is
   ```math
   W_{\mathrm{waves}}(P, Q) = \max\Biggl\{\frac{\sqrt{a^2 Q^2 + 4\lvert P\rvert^2} - aQ}{2},\; \frac{bQ}{a}\Biggr\}.
   ```
   If a state with $`(W, P, Q)`$ has $`W(W + aQ) < P^2`$, complete weak dispersal without a compact nonlinear remnant requires a negative mean-phase charge satisfying
   ```math
   Q_{\mathrm{mean}} = Q - Q_{\mathrm{osc}} \le Q - \frac{P^2/W - W}{a}.
   ```
   Moreover, if the mean-phase work vanishes, the deficit $`B = W - sP > 0`$ bounds the phase-wave work fraction by $`\mu_\psi \le (B/W)/(1 - s/c)`$ whenever $`c > s`$ (equivalently $`\alpha > 0, a \neq 0`$), and bounds the work fraction outside a forward cone of half-angle $`0 < \theta_0 \le \pi/2`$ by $`\mu_{\theta > \theta_0} \le (B/W)/(1 - \cos\theta_0)`$: for every $`\theta \in [\theta_0, \pi]`$ and $`\kappa \in \{s\lvert\xi\rvert/\nu,\, s/c\} \subset [0, 1]`$, since $`\cos\theta \le \cos\theta_0`$ and $`\cos\theta_0 \ge 0`$, we have $`\kappa\cos\theta \le \kappa\cos\theta_0 \le \cos\theta_0`$ and hence $`1 - \kappa\cos\theta \ge 1 - \cos\theta_0 > 0`$ uniformly across $`[\theta_0, \pi]`$ (including backward directions $`\cos\theta < 0`$).
3. **Exact lower-paraboloid identity and ballistic second-moment spread.** For any normalized spectral work measure $`d\mu`$ with phase share $`\mu_\psi`$ and $`U = \xi/\nu`$,
   ```math
   1 + \frac{a q_{\mathrm{osc}}}{w} - \lvert u\rvert^2 = \int \lvert U - u\rvert^2\,d\mu + \mu_\psi\bigl(1 + ah_\psi - c^{-2}\bigr) \ge 0.
   ```
   For any smooth rapidly decaying free latitude packet with energy center $`x_c(t)`$,
   ```math
   \dot{x}_c = b\,\frac{\mathbf{p}}{w}, \qquad
   \lim_{t \to \infty} \frac{\int \lvert x - x_c(t)\rvert^2 w_z(t, x)\,dx}{t^2 w} = b^2\biggl(1 + \frac{a q_{\mathrm{osc}}}{w} - \Bigl\lvert\frac{\mathbf{p}}{w}\Bigr\rvert^2\biggr),
   ```
   while for a pure phase packet $`\dot{x}_c = c^2\mathbf{p}/w`$ and the ballistic spread coefficient is $`c^2 - c^4\lvert\mathbf{p}/w\rvert^2`$.

*Proof sketch.* Part (1) follows from $`\partial_a\log\nu\rvert_\xi = a(1 - \lvert\xi\rvert^2)/\nu^2`$ (latitude, giving $`ah = -a\partial_a\log\nu\rvert_\xi = \lvert u\rvert^2 - 1`$) and direct differentiation of $`c^2 = f/m`$, plus convexity of $`\lvert\cdot\rvert^2`$. Part (2) solves $`(W + aQ)W \ge P^2`$ and $`aQ \le (a^2/b)W`$ for $`W`$. Part (3) applies Plancherel's theorem to $`x`$ times the linear energy components $`(y_t, \sqrt{b}\nabla y, ay)`$; the dominant $`t\nabla\nu = tbU`$ term yields the variance of $`bU`$ about $`bu`$, while $`\exp(\pm 2it\nu)`$ cross-terms vanish after division by $`t^2`$. $`\square`$

---

### Theorem 1.4 (Exact 1D Traveling Planar Layer and Pointwise Longitudinal Stress-Energy Cancellation at $`\alpha = 0`$)

> [Line omitted in this extract.]

Let $`\alpha \ge 0`$, $`0 < \lvert v\rvert < s`$, $`a \neq 0`$, $`\Gamma = (1 - v^2)^{-1/2}`$, $`X = \Gamma(x - vt)`$, $`t' = \Gamma(t - vx)`$, $`\omega = a\Gamma`$, $`K = \omega v`$, and $`U_0 = 1 - \omega^2 = (b - v^2)/(1 - v^2) > 0`$.

1. **Existence for all $`\alpha \ge 0`$ and explicit $`\alpha = 0`$ solution.** For every $`\alpha \ge 0`$, $`0 < \lvert v\rvert < s`$, $`a \neq 0`$, the 1D traveling ansatz $`y = y(X)`$, $`\theta = \omega t' + h(X)`$ ($`h'(\pm\infty) = K`$) admits a smooth homoclinic planar layer with exponential equatorial tails ($`y(\pm\infty) = 0`$) and $`D \ge U_0 > 0`$ everywhere, determined by the two first integrals $`f_D C h' = f_b K`$ and $`f_D(D - U) - F_\alpha(D) = f_b K^2 - F_\alpha(b)`$ ($`C = \cos^2 y`$, $`U = 1 - \omega^2 C`$, $`f_D = 2F'_\alpha(D)`$). At $`\alpha = 0`$, the solution is explicit:
   ```math
   \sin y(X) = \pm Z\mathop{\mathrm{sech}}\nolimits(\beta X), \qquad Z = \sqrt{1 - \frac{v^2}{b}}, \qquad \beta = \frac{\sqrt{b\omega^2 - K^2}}{U_0},
   ```
   with exact asymptotic phase jump and canonical surface charge
   ```math
   \Delta\psi = 2\mathop{\mathrm{sgn}}\nolimits(av)\arctan\frac{\sqrt{b - v^2}}{\lvert v\rvert}, \qquad
   Q_\Sigma = -2\mathop{\mathrm{sgn}}\nolimits(a)\sqrt{1 - \frac{v^2}{b}}.
   ```
2. **Exact stress-energy relations and $`\alpha = 0`$ pointwise longitudinal cancellation.** For the local excess stress-energy tensor $`\delta T^{\mu\nu}`$ (background subtracted pointwise), conservation and asymptotic matching yield $`\delta T'^{X0} = \delta T'^{XX} = 0`$ in the layer frame and $`\delta T^{0x} = v\,\delta T^{00}`$, $`\delta T^{xx} = v^2\,\delta T^{00}`$ in the lab frame for all $`\alpha \ge 0`$. At $`\alpha = 0`$,
   ```math
   \sqrt{D} - s = \frac{s\omega^2\sin^2 y}{U_0}, \qquad \delta J'^0 = -\frac{s\omega\sin^2 y}{U_0},
   ```
   so $`\delta T'^{00} = \omega\,\delta J'^0 + (\sqrt{D} - s) \equiv 0`$. Hence the **entire longitudinal excess stress-energy block vanishes pointwise** in both frames ($`\delta T^{00} = \delta T^{0x} = \delta T^{xx} \equiv 0`$, lab momentum $`P_\Sigma = 0`$), while the surface reduced work is strictly positive, $`W_\Sigma = -a Q_\Sigma = 2\lvert a\rvert\sqrt{1 - v^2/b} > 0`$, the transverse excess stress is $`\delta T^{yy} = \delta T^{zz} = -(\sqrt{D} - s) < 0`$, and the phase-subtracted momentum is $`\widetilde{P}_\Sigma = j_b\Delta\psi`$. At $`v = 0`$, the Cartesian target limit is the smooth kink $`y(x) = 2\arctan\exp(\lvert a\rvert(x - x_0)/s)`$ with $`\delta T^{00} \equiv 0`$, $`W_\Sigma = 2\lvert a\rvert`$, and $`\Delta\psi \equiv \pi \pmod{2\pi}`$.

*Proof sketch.* For $`\alpha > 0`$, eliminating $`h'`$ from the strictly convex function $`F_\alpha(U + U(y')^2 + C(h')^2) - J h'`$ ($`J = f_b K`$) produces a reduced Hamiltonian whose zero-velocity potential $`H_0(C)`$ satisfies $`H_0'(1) > 0`$, $`H_0(C) \to +\infty`$ as $`C \downarrow 0`$, and a unique interior minimum and simple turning root $`H_0(C_*) = H_0(1)`$. At $`\alpha = 0`$, $`t_D = sU/U_0`$ and $`h' - K = K\tan^2 y/U_0`$ yield the explicit $`\mathop{\mathrm{sech}}\nolimits`$ profile and pointwise identity $`\omega\,\delta J'^0 + (\sqrt{D} - s) = 0`$. $`\square`$

---

### Theorem 1.5 (Second-Order Mean-Phase Current and Anisotropic Dipole Tail of a Narrow Latitude Envelope)

> [Line omitted in this extract.]

Let $`0 < \lvert a\rvert < 1`$ ($`a \neq 0`$), and let a leading-order free latitude wavepacket $`y`$ have narrow spectral support centered at $`\xi`$ with group velocity $`V = b\xi/\nu`$ ($`\nu = \sqrt{a^2 + b\lvert\xi\rvert^2}`$). At second order in amplitude, the cycle-averaged mean phase $`\bar\psi`$ satisfies
```math
m\bar\psi_{tt} - f\Delta\bar\psi = -\partial_t\langle q_z\rangle - \nabla\cdot\langle\mathbf{j}_z\rangle,
```
where $`q_z = af(\lvert\nabla y\rvert^2 - y^2) + 2ag D_2`$, $`\mathbf{j}_z = -af y_t\nabla y`$, and $`D_2 = -y_t^2 + b\lvert\nabla y\rvert^2 + a^2 y^2`$. On the leading slow envelope scale, the comoving residual phase current is
```math
\langle\mathbf{j}_z\rangle - V\langle q_z\rangle = \frac{a\xi}{\nu^3}\,\langle w_z\rangle.
```
For a smooth compactly supported or rapidly decaying uniformly translating envelope $`w_z(X)`$ ($`X = x - Vt`$), the elliptic matrix $`A = f\mathbf{1} - m V V^T`$ is strictly positive definite (since $`\lvert V\rvert < s \le c`$ for $`a \neq 0`$; at $`a = 0`$ with $`\xi \neq 0`$, $`\lvert V\rvert = s = c = 1`$, $`A`$ degenerates, and the source $`a\xi/\nu^3`$ vanishes), the spatial source has zero total integral, and the decaying solution satisfies
```math
\bar\psi(X) = -\biggl(\frac{a\xi}{\nu^3}\int w_z\,d^3X\biggr)\cdot\nabla G_A(X) + O(\lvert X\rvert^{-3}), \qquad
G_A(X) = \frac{1}{4\pi\sqrt{\det A}\,\sqrt{X^T A^{-1} X}}.
```
In particular, $`\bar\psi = O(r^{-2})`$ and $`\nabla\bar\psi = O(r^{-3})`$ spatially, giving $`O(t^{-2})`$ and $`O(t^{-3})`$ decay after steady passage past a fixed point with $`V \neq 0`$ (modulo history-dependent retarded fronts from finite-time preparation). $`\square`$

---

### Theorem 1.6 (Two-Wave Sum-Harmonic Resonance, Exact Quadratic Source Null, Fourth-Order Shift, and Overlap Transverse Metric)

> [Line omitted in this extract.]

Consider two oblique monochromatic latitude waves $`y = A_1 e^{i\theta_1} + A_2 e^{i\theta_2} + \mathrm{c.c.}`$ with $`\theta_j = (\pm p, 0, k)\cdot x - \nu t`$ and $`\nu^2 = a^2 + b(p^2 + k^2)`$.

1. **Sum-harmonic phase resonance.** The sum harmonic $`\theta_1 + \theta_2 = 2kz - 2\nu t`$ lies on the free phase dispersion cone $`\omega_{\mathrm{sum}} = c\lvert k_{\mathrm{sum}}\rvert`$ if and only if
   ```math
   (c^2 - b)k^2 = a^2 + bp^2, \qquad c^2 - b = \frac{2\alpha a^2}{m(1 + 2\alpha)}.
   ```
   At $`\alpha = 0`$ with $`a \neq 0`$, resonance is impossible; for every $`\alpha > 0, a \neq 0`$, it defines a smooth branch $`k = k(p)`$.
2. **Exact quadratic source null with sign reversal.** The divergence of the intrinsic latitude current on the sum harmonic divided by $`iA_1 A_2`$ is
   ```math
   \frac{(\partial_t q_\Sigma + \partial_z j_{\Sigma, z})}{i A_1 A_2} = 4a\nu\biggl[m - \frac{2\alpha p^2}{1 + 2\alpha}\biggr],
   ```
   which vanishes **identically** on the resonance curve at
   ```math
   p_0^2 = 1 + \frac{1}{2\alpha s^3},
   ```
   and reverses sign across $`p = p_0`$.
3. **Fourth-order persistence and implicit-function null shift.** For prescribed sinusoidal latitude inputs $`y = 2\epsilon(\cos\theta_1 + \cos\theta_2)`$ along $`k = k(p)`$, the sum-harmonic current divergence divided by $`i\epsilon^2`$ expands analytically as $`C_2(p) + \epsilon^2 C_4(p) + O(\epsilon^4)`$ with $`C_2'(p_0) = -16a\nu\alpha p_0/(1 + 2\alpha) \neq 0`$. By the analytic implicit function theorem, the nearest current-harmonic null shifts at order $`\epsilon^2`$ as
   ```math
   p(\epsilon) = p_0 - \epsilon^2\,\frac{C_4(p_0)}{C_2'(p_0)} + O(\epsilon^4),
   ```
   so at fixed $`p = p_0`$ an $`O(\epsilon^4)`$ source persists whenever $`C_4(p_0) \neq 0`$.
4. **Overlap transverse induced metric vs. free phase wave.** On the sum harmonic, the transverse induced-metric difference is $`g_{xx} - g_{yy} = 2p^2 A_1 A_2`$, which vanishes outside the overlap of finite envelopes. By contrast, a free linear phase wave produces $`\delta g_{0i} = a\partial_i\psi`$ and $`\delta g_{ij} = 0`$, carrying no independent linear transverse traceless spatial metric perturbation. $`\square`$

---

## 3. Tier II: Verified Numerical, FE, Quadrature, and Nonlinear Meridian Tables

Every decimal, scientific-notation, and row/column integer parameter entry across Tables 1–6 (certified by exhaustive per-token float and inequality/integer/operator sweeps), together with the integer `deep-4096` event windows, the Table 6 exact quadratic null limit (`0`) and amplitude-scaling ratios (`64×` / `8×`), and strict `\le` outward upper-bound inequality-direction checks in Table 4, is bound directly to the primary JSON certificates bundled in `PAPER_XL_PRIMARY_INPUTS.zip` and verified by `verify_paper_xl.py`.

### Table 1: Hyperboloid Free-History Release of the $`H = 0`$ Profile (Archive 143)

Parameters: $`\alpha = 0.003095`$, $`a_0 = 0.18`$, unprojected axial two-field meridian evolution (`measurements.json`, `tail.json`, `stationary_match.json`).

| Diagnostic / Series | History $`C^{1/3}`$ / Collar $`L`$ | Epoch ($`\Delta\tau`$ or $`a`$) | Measured Budgets / Quantities | Notes / Provenance |
|---|---|---|---|---|
| `surf` finest ($`r = 12`$) | `32` | $`a = 0.10`$, $`\Delta\tau = 12.460`$ | $`W = 5.898257`$, $`P = 5.946688`$, share $`95.667\%`$ | `measurements.json` (`surf-4-32`); out $`W = 0.181019`$, vol $`-1.242364`$ |
| `surf` finest ($`r = 12`$) | `256` | $`a = 0.10`$, $`\Delta\tau = 99.684`$ | $`W = 5.908402`$, $`P = 5.938481`$, share $`95.438\%`$ | `measurements.json` (`surf-4-256`); out $`W = 0.189025`$, vol $`-1.245531`$ |
| Smooth finite collar ($`r = 12`$, lvl 3) | `32`, $`L = 120`$ / $`300`$ | $`a = 0.10`$, $`\Delta\tau = 12.460`$ | $`W = 5.898370`$, $`P = 5.946796`$ (both $`L`$) | Identical to 5 decimals; flat zeros $`0.16625, 0.13878`$ ($`L=120`$) and $`0.16685, 0.13823`$ ($`L=300`$) |
| Common-clock comparison ($`r = 12`$) | `32` (lvl 3) vs `256` (lvl 3) | $`\Delta\tau = 140.000`$ | $`W = 0.333796`$ ($`15.366\%`$) vs $`W = 5.402362`$ ($`93.473\%`$) | Constant control (`0`, lvl 2): $`W = 7.344028`$ ($`98.227\%`$) |
| Late wide-domain ($`r = 12`$) | `32` (lvl 3) vs `256` (lvl 3) | $`\Delta\tau = 156.880`$ | $`W = 0.231149`$ ($`11.555\%`$) vs $`W = 5.199357`$ ($`92.483\%`$) | `32` at $`a = 0.00338`$: $`P = 0.231194`$, flux $`+1.4459 \times 10^{-2}/\eta`$ |
| Comoving sphere outflow ($`A = 3`$) | `32`, $`r : 12 \to 36`$ | $`\Delta\tau = 112.734`$ | Outward $`AP`$: $`+10.6284\%`$ (lvl 3), $`+9.2455\%`$ (lvl 2) | `measurements.json` (`comoving`); pure geometric expansion ruled out |
| Exterior spline-tail strip | Orders `3` and `4` | Flat slice $`a_0 = 0.18`$ | $`C_{\mathrm{strip}} = 1.176 \times 10^{-4}`$ (ord 3), $`4.449 \times 10^{-6}`$ (ord 4) | `tail.json`; $`L_2'(0.02917) = 1.420 \times 10^{-3}`$ (ord 4) |
| `deep-4096` weak $`B_K`$ sign changes | `4096`, $`L = 300`$ | $`\eta \in [98, 186]`$ (lvl 2) / $`[112, 172]`$ (lvl 3) | $`\min B_K = -1.140 \times 10^{-7}`$ (lvl 2), $`-4.880 \times 10^{-8}`$ (lvl 3) | Both sign flips occur before first flat landmark $`\eta = 188.00`$; second landmark $`651.28`$ unreached |

### Table 2: Stationary $`H = 0`$ Fold Geometry, Equal-Charge Pair, and Fixed-$`\mathbf{P}`$ Spectrum (Archive 144)

Parameters: $`a = 0.00784`$, $`\alpha = 0.003095`$, $`H = 0`$ (`fold4.json`, `fold5.json`, `fold_law.json`, `charge_window.json`, `cutoff.json`).

| Point / Quantity | FE Order | $`P`$ | $`Q`$ / $`B`$ | $`R_\perp`$ ($`\sin^4 l`$) / Velocity $`v`$ | Fixed-$`\mathbf{P}`$ Spectrum ($`0+, 1-, 2+`$) / Fold Law |
|---|---|---|---|---|---|
| `fast` ($`P = 6`$ saddle) | `5` | `6.00000000` | $`Q = 0.047033524`$, $`B = +3.086108 \times 10^{-8}`$ | $`R_\perp = 55.78678`$, $`v = 0.9999692563`$ | $`0+ : -0.1463167`$, $`1- : +0.4441267`$, $`2+ : +0.3698327`$ |
| `slow` ($`P = 6`$ broad) | `5` | `6.00000000` | $`Q = 0.047045863`$, $`B = -1.776589 \times 10^{-8}`$ | $`R_\perp = 60.22657`$, $`v = 0.9999691520`$ | $`0+ : +0.1130946`$, $`1- : +0.4403494`$, $`2+ : +0.3795161`$ |
| `threshold` ($`B = 0`$) | `5` | `5.83513027` | $`Q = 0.045748722`$, $`B = +1.101 \times 10^{-16}`$ | $`R_\perp = 59.97819`$, $`v = 0.9999691660`$ | $`0+ : +0.1050073`$, $`1- : +0.4402600`$, $`2+ : +0.3790790`$ |
| `fold` ($`P_v = 0`$) | `5` | `5.25151603` | $`Q = 0.041162079`$, $`B = +4.316068 \times 10^{-8}`$ | $`R_\perp = 57.91684`$, $`v = 0.9999692309`$ | $`P_{vv} = 7.8617 \times 10^{14}`$, $`Q_v = 0.608794`$, $`\partial_a P_* = 0.608756`$ |
| Equal-charge pair (`equal`) | `5` | `5.25509745` | $`Q = 0.04119019125`$, $`\Delta W = 1.44215 \times 10^{-11}`$ | $`R_\perp = 57.7528`$ (fast), $`58.0818`$ (slow) | `charge_window.json`; distinct non-equivalent pair at matched $`(P, Q)`$ |
| $`P = 6`$ fast-minus-slow gap | `5` | `6.0` | $`\Delta Q = -1.23386 \times 10^{-5}`$, $`\Delta W = 4.86270 \times 10^{-8}`$ | Min $`\lvert Q_{\mathrm{mean}}\rvert = 6.13619 \times 10^{-6}`$ | `fold_law.json`; pure-phase target $`P' = 5.8369473`$ |
| Mode cutoff Rayleigh quotient | `5` | `6.0` (`fast`) | $`R_c = 6 : +1.01952`$, $`R_c = 18 : -0.143757`$ | Lost norm: $`5.298 \times 10^{-3}`$ ($`R_c=6`$), $`2.197 \times 10^{-4}`$ ($`R_c=18`$) | `cutoff.json`; $`R_c = 6`$ flips sign, $`R_c = 18`$ preserves negative mode |

### Table 3: Two-Sign Unconstrained Axisymmetric Saddle Release and Aperture Control (Archive 144)

Unconstrained meridian evolution from the $`P = 6`$ saddle with compact $`R_c = 18`$ mode perturbation (`measurements.json`, `recoil.json`, `aperture_control.json`, `holdout.json`, `flux.json`, `terminal_readback.json`).

| Run / Comparison | Mesh $`n`$ / Sign | Epoch $`T`$ / Window | Aperture ($`S`$ or $`R`$) | Measured $`W`$, $`P`$, $`Q_{\mathrm{imp}}`$ / Error | Notes / Provenance |
|---|---|---|---|---|---|
| Positive branch (`v-0.83`) | `12` / `+1` | $`T = 72`$ | $`S = 3`$ (covered) | $`W = 5.835876`$, $`P = 5.836055`$, $`Q_{\mathrm{imp}} = 0.045765`$ | `n=16`: $`W = 5.839059`$, $`P = 5.839238`$; $`Q_{\mathrm{can}} = -58.56 / -62.11`$ |
| Positive branch (`wide-K`) | `12` / `+1` | $`T = 120`$ | $`S = 7`$ (covered) | $`W = 5.863741`$, $`P = 5.863922`$, $`Q_{\mathrm{imp}} = 0.046002`$ | $`Q_{\mathrm{can}} = -24.232`$; peak latitude $`3.046 \times 10^{-3}`$ |
| Terminal readback (`+1` vs `-1`) | `16` / `+1` & `-1` | $`T = 120`$ | Narrow $`R = 3`$ | `+1`: $`P = 5.135496`$; `-1`: $`P = 0.241347`$ (peak $`2.321 \times 10^{-5}`$) | `terminal_readback.json`; `n=12` `-1`: $`P = 0.238786`$, peak $`2.324 \times 10^{-5}`$ |
| Recoil velocity shift | `12` / `16` (`+1`) | $`T \in [44, 68]`$ | $`S = 3`$ (covered) | $`\Delta v = -9.2682 \times 10^{-8}`$ (`n=12`), $`-9.2755 \times 10^{-8}`$ (`n=16`) | `recoil.json`; mean $`P_{S=3} = 5.83832`$ (`n=12`), $`5.83845`$ (`n=16`) |
| Same-aperture FE5 templates | FE `5` | Stationary | $`S = 3`$ | `saddle` $`5.996330`$, `broad6` $`5.967456`$, `predicted` $`5.834567`$, `pure_phase` $`5.810044`$ | `aperture_control.json` ($`n = 96`$); removes full-vs-aperture mismatch |
| Holdout field RMS (`wide-K`) | `12` / `+1` | $`T = 120`$ | $`S = 3`$ (covered) | `saddle` $`0.6992/0.7584`$, `broad6` $`0.0618/0.0821`$, `predicted` $`0.01028/0.02433`$, `pure_phase` $`0.01647/0.02431`$ | `holdout.json` (lat/lon relative RMS); spatial shift only |
| Outgoing flux (`-1` dispersal) | `12` / `16` (`-1`) | $`T \in [20, 40]`$ | $`R = 5`$ (`far`) | Total $`W = 2.136864`$ (`n=12`), $`2.126916`$ (`n=16`); phase share $`2.200 \times 10^{-4}`$ / $`2.234 \times 10^{-4}`$ | `flux.json`; $`99.98\%`$ latitude-dominated outgoing flux |

### Table 4: Complete Oscillatory Dispersal Cost and Ballistic Second-Moment Spread (Archive 144)

Parameters: $`P = 6`$ stationary points at $`a = 0.00784, \alpha = 0.003095`$ (`dispersal.json`), and free-packet Fourier spread (`spread.json`).

| Test / Branch | Order / Grid $`n`$ | Discriminant / Target | Measured Cost / Spread | Cap / Exact Agreement |
|---|---|---|---|---|
| Complete dispersal (`fast`, recomputed) | FE `5` | $`W(W + aQ) - P^2 = -2.286297 \times 10^{-9}`$ | $`\Delta W_{\text{no mean}} = 1.905247 \times 10^{-10}`$, $`Q_{\mathrm{mean}} \le -4.860473 \times 10^{-8}`$ | Phase cap $`\le 0.027207`$, $`1^\circ`$ cap $`\le 3.378 \times 10^{-5}`$ |
| Complete dispersal (`fast`, sealed 128) | FE `6` | $`W(W + aQ) - P^2 = -2.286297 \times 10^{-9}`$ | $`\Delta W_{\text{no mean}} = 1.905247 \times 10^{-10}`$, $`Q_{\mathrm{mean}} \le -4.860473 \times 10^{-8}`$ | Agrees across FE orders 4, 5, 6 |
| Complete dispersal (`slow`, recomputed) | FE `5` | $`W(W + aQ) - P^2 = -5.420606 \times 10^{-9}`$ | $`\Delta W_{\text{no mean}} = 5.633780 \times 10^{-4}`$, $`\Delta W_{\text{with mean}} = 1.776589 \times 10^{-8}`$ | $`Q_{\mathrm{mean}} \le -1.152375 \times 10^{-7}`$ |
| Ballistic spread (latitude) | `28` / `44` | Budget $`b^2(1 + aq_{\mathrm{osc}}/w - \lvert u\rvert^2) = 0.0272848174`$ (`n=44`) | Fourier quadrature $`0.0272848174`$ (`n=44`), $`0.0272846993`$ (`n=28`) | Exact to 13+ digits (`spread.json`) |
| Ballistic spread (phase) | `28` / `44` | Budget $`c^2 - c^4\lvert u\rvert^2 = 0.0313771540`$ (`n=44`) | Fourier quadrature $`0.0313771540`$ (`n=44`), $`0.0313770177`$ (`n=28`) | Exact to 13+ digits (`spread.json`) |

### Table 5: 1D Traveling Planar Layer and Direct $`4 \times 4`$ Longitudinal Stress Verification (Archive 144)

Parameters: $`a = 0.4`$, $`v = 0.50408333`$ (`layer.json`, `layer_stress.json`; direct $`4 \times 4`$ matrix inversion, $`n = 48`$ quadrature).

| $`\alpha`$ | $`\Delta\psi`$ | $`Q_\Sigma`$ | $`W_\Sigma`$ | $`\Delta E`$ | Lab $`P`$ | $`\Delta T^{yy}`$ | Phase-Subtracted $`\widetilde{P}_\Sigma`$ |
|---|---|---|---|---|---|---|---|
| `0.0` | `1.97686418` | `-1.67032931` | `0.66813172` | $`3.947 \times 10^{-15}`$ | $`2.242 \times 10^{-15}`$ | `-0.66813172` | `0.86277426` |
| `0.003095` | `1.97701449` | `-1.66963344` | `0.66813140` | $`2.78027 \times 10^{-4}`$ | $`1.40149 \times 10^{-4}`$ | `-0.66806076` | `0.86253686` |
| `0.1` | `1.98054913` | `-1.65060559` | `0.66806092` | $`7.81869 \times 10^{-3}`$ | $`3.94127 \times 10^{-3}`$ | `-0.66607420` | `0.85629663` |
| `0.5` | `1.98573305` | `-1.60642639` | `0.66755702` | $`2.49865 \times 10^{-2}`$ | $`1.25953 \times 10^{-2}`$ | `-0.66120796` | `0.84306435` |

*(Note: At $`\alpha = 0`$, $`\Delta E`$ and $`P`$ vanish to machine precision $`10^{-15}`$ while $`W_\Sigma = -a Q_\Sigma = 0.66813172`$ and $`\Delta T^{yy} = -W_\Sigma`$; at $`\alpha > 0`$, $`P = v\,\Delta E`$ holds to machine precision.)*

### Table 6: Two-Wave Oblique Sum-Harmonic Current and Fourth-Order Resonant-Null Shift (Archive 144)

Parameters: $`a = 0.4`$, $`\alpha = 0.5`$, resonant null $`p_0 = \sqrt{1 + (2\alpha s^3)^{-1}} = 1.51621767`$ (`wave_source.json`, `resonant_null.json`).

| Transverse $`p`$ / Test | Amplitude $`\epsilon`$ | Sum Current / $`(i\epsilon^2)`$ | Exact Quadratic Limit | Transverse $`(g_{xx} - g_{yy})/\epsilon^2`$ | Fourth-Order Shift / Diagnostics |
|---|---|---|---|---|---|
| `0.8` (sign `+1`) | `0.00075` | `+4.0072241` | `+4.0072269` | `+1.280000` | Positive side of $`p_0`$; sign flip under second-wave reversal |
| `1.5162177` ($`p_0`$) | `0.006` / `0.00075` | $`+6.5606 \times 10^{-3}`$ / $`+1.0248 \times 10^{-4}`$ | `0` | `+4.597832` | Scales as $`\epsilon^2`$ ($`64\times`$ drop for $`8\times`$ amplitude drop) |
| `2.3` (sign `+1`) | `0.00075` | `-18.559915` | `-18.560672` | `+10.580000` | Negative side of $`p_0`$ (exact sign reversal) |
| Resonant-null root $`p(\epsilon)`$ | `0.006` | $`p = 1.51673561`$ | $`p_0 = 1.51621767`$ | $`\min D = 0.838795`$ | $`(p - p_0)/\epsilon^2 = 14.3872`$, $`C_4^{\mathrm{meas}} = 182.2399`$ |
| Resonant-null root $`p(\epsilon)`$ | `0.00075` | $`p = 1.51622575`$ | $`p_0 = 1.51621767`$ | $`\min D = 0.839981`$ | $`(p - p_0)/\epsilon^2 = 14.3656`$ vs exact $`14.3652`$; $`C_4 = 182.1826`$ |

---

## 4. Tier III: Explicit `OPEN` Ledger

### Table 7: Open Problems and Provenance

| ID | Open Problem | Provenance |
|---|---|---|
| **O1** | Asymptotic bound-state $`W`$ and $`P`$ remaining on the hyperboloid free histories after all forward and lateral waves separate (finite-time runs retain active boundary flux and comoving momentum outflow). | Archive 143 (`RESULT.md#OPEN` item 1; `source table`) |
| **O2** | Existence of a finite-work continuum exterior tail for the stationary $`H = 0`$ sheet and the exact continuum sign of the $`10^{-6}`$-level global difference $`B_K`$ on that map (compactified splines exhibit $`1/R`$ lateral traces). | Archive 143 (`RESULT.md#OPEN` item 2; `EXTERIOR.md`) |
| **O3** | Existence of two genuine dynamic sign changes of $`B_K`$ on a quasi-static finite-work hyperboloid continuation with resolution, aperture, and far-collar error margins below the signal (`deep-4096` did not reach the second landmark). | Archive 143 (`RESULT.md#OPEN` item 3; `TABLES.md`) |
| **O4** | Rigorous continuum existence of the two stationary $`H = 0`$ fold branches and continuum Morse-index validation across all variations (including continuum nonnegativity of the $`\lvert m\rvert = 2`$ block beyond discrete FE checks). | Archive 144 (`RESULT.md#OPEN` item 1; `FOLD.md`, `ANGULAR.md`) |
| **O5** | Infinite-time scattering outcomes for both perturbation signs of the $`P = 6`$ saddle, exact asymptotic momentum of the broad-branch remnant, and infinite-aperture canonical vs. improved charge. | Archive 144 (`RESULT.md#OPEN` item 2; `OBSERVED.md`) |
| **O6** | Complete future-null-infinity radiation diagram including the mean-phase current, quantitative post-exchange polarization split, and whether full nonlinear mutual scattering preserves or lifts the resonant-null shift. | Archive 144 (`RESULT.md#OPEN` item 3; `NULL.md`, `COMPLETE-SCATTERING.md`) |

---
