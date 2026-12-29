# Study LXXII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, Symbol Conventions, and Verification Architecture

All dynamical, variational, spectral, and topological results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (flat signature $`-+++`$, $`c = 1`$) with fixed dimensionless parameter $`\alpha \ge 0`$:

```math
\mathcal{L}_\alpha(N, \partial N) = F_\alpha(1) - F_\alpha(D), \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha} = l_\alpha\sqrt{D} + \beta D, \qquad \beta = \frac{\alpha}{1 + 2\alpha} \in \bigl[0, \tfrac{1}{2}\bigr), \qquad l_\alpha = 1 - 2\beta,
```

where $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ is a smooth unit-vector field ($`\lvert N\rvert = 1`$) and the tangent-plane determinant on $`T_N S^2`$ is

```math
C = I + V V^{\mathsf{T}} - N_t N_t^{\mathsf{T}}, \qquad V = (N_x, N_y, N_z), \qquad D = \det_{\tan}(C) = -\det(\eta + dN^{\mathsf{T}} dN) > 0.
```

Setting $`M = 2 F'_\alpha(D)\,\mathrm{adj}(C)`$ (so at the pure square-root limit $`\alpha = 0`$, $`M = \mathrm{adj}(C)/\sqrt{D} = \sqrt{D}\,C^{-1}`$), the canonical momentum, energy (work) density, momentum / energy-flux density, Noether $`SO(3)`$ charge density, spatial angular current, complex structure on $`T_N S^2`$, and pulled-back unit-sphere area 2-form ($`\int_{S^2}\omega = 4\pi`$) are

```math
\Pi = M N_t, \qquad e = \Pi \cdot N_t - \mathcal{L}_\alpha, \qquad S_i = -\Pi \cdot N_i, \qquad \mathbf{q} = N \times \Pi, \qquad \mathbf{j}_i = -N \times M N_i, \qquad J v = N \times v, \qquad F_{\mu\nu} = N \cdot (N_\mu \times N_\nu),
```

with transverse Jacobian $`j = F_{xy} = N \cdot (N_x \times N_y)`$ and Euler–Lagrange equation equal to the $`T_N S^2`$-projection of $`\partial_t \Pi - \partial_i(M N_i) = 0`$.

To prevent any symbol collision across Sections 1–6, every section-local quantity carries an explicit disambiguated symbol: $`l_\alpha = 1 - 2\beta`$ is the global root weight; $`b_{\mathrm{s}}`$ denotes the meridional shape coordinate (never a background determinant); $`(\gamma_0, \gamma_1, \gamma_2, \gamma_3, \gamma_4)`$ denote the Taylor coefficients of $`f(b_0 + \xi)`$ (stored as `a, b, c, d, e` in `packet_266/raw/words.json`); $`V_{\mathrm{sh}}`$ and $`D_{\mathrm{vir}}`$ denote the reduced shape potential and virial-pressure sign constant in Section 3 (distinct from $`V = (N_x, N_y, N_z)`$ and $`D = \det_{\tan} C`$); $`P_{\mathrm{tr}}, Q_{\mathrm{tr}}`$ and $`P_{\mathrm{pl}}, Q_{\mathrm{pl}}`$ denote transverse shift waveforms (distinct from total momentum $`\mathbf{P}`$ and total Noether charge $`\mathbf{Q}`$); $`p_{\mathrm{w}}, l_{\mathrm{w}}`$ denote lightcone wave frequencies; and $`\beta_{\mathrm{g}} = k/\omega`$ and $`b_{\mathrm{sp}} = \tau_{\mathrm{p}}^2\lambda/4`$ denote group velocity and dimensionless spectral parameter in Section 5 (distinct from $`\beta = \alpha/(1 + 2\alpha)`$).

Throughout this monograph, three epistemic tiers are strictly separated:
- **Tier I (Exact Continuum Theorems, Theorems 2.1–5.2):** Every energy estimate, double-shuffle identity, analytic non-vanishing proof, virial-pressure bound, spectral sum rule, escaping-front balance, and continuous-spectrum threshold theorem is derived from scratch strictly inside unmodified $`\mathcal{L}_\alpha`$ with complete hypotheses, explicit symmetry classes, and exact limit orders.
> [Line omitted in this extract.]
- **Tier III (Exclusions, Negative Controls, and `OPEN` Ledger, Section 6 & Table 11):** Every rejected hypothesis, archived pre-correction axis-permutation error (`packet_268/raw/rejected.json`), negative control, and open dynamical problem across Packages 266–269 is recorded transparently with verified `packet_266..269/` archive paths inside `PAPER_LXXII_PRIMARY_INPUTS.zip`.

---

<a id="p266"></a>
## 2. Free Neutral-Return Collisions, Sixth-Order Shape Imprints, and External Probe Readout (Package 266)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Square-Torus Holomorphic Support, Exact One-Way Waves, Constant-Kernel $`C_4`$ Gap, and Uniform $`O(h^2)`$ Slow-Limit Reduction at $`\alpha = 0`$):**
*Let $`\alpha = 0`$ ($`\mathcal{L}_0 = 1 - \sqrt{D}`$) on $`X \times \mathbb{R}_z`$, where $`X = \mathbb{C}/(\mathbb{Z} + i\mathbb{Z})`$ is the unit square flat torus with no interior boundary conditions, and let $`w_0(\zeta) = \wp(\zeta)`$ ($`\zeta = x + i y`$) be the degree-2 square-lattice Weierstrass elliptic function. For complex parameter $`p = b_{\mathrm{s}} + i\phi \in \mathbb{C}`$ ($`b_{\mathrm{s}} \in \mathbb{R}`$ the meridional shape coordinate, baseline $`b_0 \in \mathbb{R}`$), define the smooth degree-2 map $`m_p = N(e^p w_0)`$ via stereographic projection $`N(w) = (2\Re w, 2\Im w, 1 - \lvert w\rvert^2)/(1 + \lvert w\rvert^2)`$, together with the positive real-analytic metric inertia and logarithmic half-slope*

```math
I(b_{\mathrm{s}}) = \int_X (1 - m_{p,3}^2)\,dx\,dy = \int_X \mathrm{sech}^2\bigl(b_{\mathrm{s}} + \log\lvert w_0\rvert\bigr)\,dx\,dy, \qquad f(b_{\mathrm{s}}) = \frac{I'(b_{\mathrm{s}})}{2 I(b_{\mathrm{s}})}.
```

*Then:*

1. *(Exact one-way waves and budgets per transverse period.) Every static slice $`m_p`$ satisfies $`\int_X j = 8\pi`$, $`J m_x = m_y`$ away from the four branch points, and excess work density $`\mathcal{E} = \int (e - j)\,dx\,dy\,dz = 0`$. For any smooth complex waveform $`p = p(h(t - \epsilon z))`$ ($`\epsilon = \pm 1`$, $`h > 0`$) taking the constant value $`b_0`$ outside a compact interval, longitudinal columns cancel identically in $`C`$ and in the Euler–Lagrange equation, giving an exact smooth solution of the full nonlinear PDE with*

```math
D = (1 + j)^2, \qquad M = I_2, \qquad \Pi = N_t, \qquad e - j = \epsilon S_z = \lvert N_t\rvert^2, \qquad \mathbf{j}_z = \epsilon\mathbf{q}.
```

   *Because $`w_0(i\zeta) = -w_0(\zeta)`$, the configuration preserves joint $`C_4`$ symmetry (quarter-turn in $`X`$ paired with a $`\pi`$-rotation about $`e_3`$ in $`S^2`$), which annihilates transverse integrals of $`S_\perp`$ and $`\mathbf{q}_\perp`$, while $`\lvert\partial_{b_{\mathrm{s}}} m_p\rvert^2 = \lvert\partial_\phi m_p\rvert^2 = 1 - m_{p,3}^2`$ and $`\partial_\phi m_p = J\partial_{b_{\mathrm{s}}} m_p`$ yield the exact per-period budgets*

```math
\mathcal{E} = \epsilon P_z = h \int I(b_{\mathrm{s}})\,\lvert p'(s)\rvert^2\,ds, \qquad Q_3 = \int I(b_{\mathrm{s}})\,\phi'(s)\,ds.
```

   *In particular, a closed loop in $`(b_{\mathrm{s}}, \phi)`$ does not automatically satisfy $`Q_3 = 0`$; however, the double square loop $`\mathcal{T} = \mathcal{S}\cdot\overline{\mathcal{S}}`$ — traversing the unit square $`\mathcal{S}`$ (steps $`1, i, -1, -i`$) followed by its complex conjugate (reflection across the real axis) $`\overline{\mathcal{S}}`$ (steps $`1, -i, -1, i`$) with flat-ended smooth schedules (e.g. derivative proportional to $`\exp[-1/(s(1 - s))]`$ on each side) and amplitude $`\delta > 0`$ added to $`b_0`$ — cancels $`Q_3`$ identically by opposite reflections on the two halves, preserves $`\mathcal{E}`$ under full path reversal $`\mathcal{T}^{-1}`$, and yields two counter-propagating pairs $`(\mathcal{T}, \mathcal{T})`$ and $`(\mathcal{T}, \mathcal{T}^{-1})`$ with identical total work $`\mathcal{E} > 0`$ and exact $`\mathbf{Q} = \mathbf{P} = 0`$ (with every individual entry returning all arrows and momenta identically to $`m_{b_0}`$).*
2. *(Constant $`C_4`$-equivariant kernel and uniform $`O(h^2)`$ approximation of full nonlinear dynamics.) Introduce slow coordinates $`T = h t`$, $`Z = h z`$, $`u = T - Z`$, $`v = T + Z`$, and fix any finite slow time interval on which the Goursat problem*

```math
p_{uv} + f(\Re p)\,p_u p_v = 0, \qquad f(b_{\mathrm{s}}) = \frac{I'(b_{\mathrm{s}})}{2 I(b_{\mathrm{s}})},
```

   *admits a smooth solution remaining in a compact subset of parameter space (guaranteed for small amplitudes by contraction along characteristics, with $`I(\Re p)\lvert p_u\rvert^2`$ independent of $`v`$ and $`I(\Re p)\lvert p_v\rvert^2`$ independent of $`u`$). Writing the full field without constraint as $`N = R_p(\exp_{m_0} y)`$ ($`R_p : w \mapsto e^p w`$, $`y \in \Gamma(m_0^* T S^2)`$), the static excess identity $`\sqrt{1 + \lvert N_x\rvert^2 + \lvert N_y\rvert^2 + j^2} - 1 - j = \lvert N_x + J N_y\rvert^2 / (\sqrt{1 + \lvert N_x\rvert^2 + \lvert N_y\rvert^2 + j^2} + 1 + j)`$ gives transverse Hessian $`D_X^* A_{\mathrm{H}}(p, x) D_X`$ with $`D_X = \nabla_x + J\nabla_y`$ along $`m_0`$ and uniformly positive elliptic coefficient $`A_{\mathrm{H}} = G_{\mathrm{c}}/(1 + j_p)`$ ($`G_{\mathrm{c}} = \lvert d R_p\rvert_{\mathrm{conf}}^2`$). In the $`C_4`$-invariant class (preserved by uniqueness of smooth Cauchy evolution), meromorphic variations have poles of order at most $`4`$ at the origin with degrees $`\equiv 2 \pmod 4`$, leaving exclusively multiples of $`\wp`$: thus $`\ker D_X`$ is **constant** and spanned exactly by the two directions $`(\partial_{b_{\mathrm{s}}}, \partial_\phi)`$, with a uniform spectral gap on its unweighted $`L^2`$-orthogonal complement. Constructing the formal $`O(h^4)`$ correction $`y_a`$ (via $`p + h^2 p_2`$ and elliptic inversion for $`h^2 y_2 + h^4 y_4`$, vanishing identically prior to collision) reduces the physical $`L^2`$-residual on each slice to $`\mathcal{R} = O(h^{11/2})`$. Adding the null-Lagrangian term $`\eta j`$ ($`0 < \eta < 2 c`$, where $`c = \inf A_{\mathrm{H}} > 0`$) makes the first-order system strictly symmetric hyperbolic locally; for $`k \ge 7`$, elliptic regularity on $`L_{\mathrm{ell}} = D_X^* A_{\mathrm{H}} D_X - G_{\mathrm{c}}\partial_z^2`$ and exact-coefficient energy $`\mathcal{H}_{\mathrm{err}} \asymp Y_{\mathrm{err}}^2`$ yield $`X_k \le C(Y_{\mathrm{err}}/h + \mathcal{R} + X_k^2)`$ and $`\partial_t\sqrt{\mathcal{H}_{\mathrm{err}}} \le C h\sqrt{\mathcal{H}_{\mathrm{err}}} + C\mathcal{R}`$ under the bootstrap $`X_k \le h^3`$, closing at $`Y_{\mathrm{err}} = O(h^{9/2})`$, $`X_k = O(h^{7/2})`$ over $`t = O(h^{-1})`$ with $`D`$ uniformly bounded away from zero. Consequently, on every fixed smooth slow interval and for sufficiently small $`h > 0`$, the full nonlinear PDE solution exists smoothly and satisfies uniformly*

```math
N = m_p + O(h^2), \qquad (N_t, N_z) = h(\partial_T m_p, \partial_Z m_p) + O(h^3).
```

   *(Constants are not claimed uniform as $`X`$ expands, as $`p \to \infty`$, or as slow time $`T \to \infty`$.)*

**Theorem 2.2 (Double-Shuffle Collision Expansion, Non-Vanishing of the Sixth-Order Coefficient, and External Probe Readout):**
*In the slow-limit Goursat equation $`p_{uv} + f(\Re p) p_u p_v = 0`$ of Theorem 2.1, expand $`Z_{\mathrm{p}} = p - b_0`$ with closed boundary paths $`Z_{\mathrm{p}}(u, 0) = \lambda_L X_{\mathrm{path}}(u)`$, $`Z_{\mathrm{p}}(0, v) = \mu_R Y_{\mathrm{path}}(v)`$ ($`\lambda_L, \mu_R \ge 0`$, $`\sigma_{\mathrm{amp}} = \lambda_L + \mu_R`$) and write the Taylor expansion of $`f`$ about $`b_0`$ as $`f(b_0 + \xi) = \gamma_0 + \gamma_1\xi + \gamma_2\xi^2 + \gamma_3\xi^3 + \gamma_4\xi^4 + \cdots`$ (denoted `a, b, c, d, e` in `packet_266/raw/words.json`). Then:*

1. *(Double-shuffle recursion and exact leading far-corner imprints.) After both compact fronts depart, $`p_u = 0`$ and $`p_v = 0`$ in the central post-collision rectangle, so $`p \equiv p_*`$ is constant there and independent of monotonic schedule reparametrizations along $`u`$ or $`v`$. Expanding $`Z_{\mathrm{p}}`$ in iterated integrals $`L_U, R_V`$ (newest letter on the left, factoring out $`i^{\# y(UV)}`$) yields the finite shuffle recursion $`z_{i U, j V} = -[(\gamma_0 + \gamma_1 r + \gamma_2 r^{\star 2} + \cdots) \star D_i z \star \widetilde{D}_j z]_{U, V}`$, where $`r`$ annihilates odd $`y`$-words. For the unit square $`\mathcal{S}`$ (first non-zero layer $`y x - x y`$) and the charge-neutral double loop $`\mathcal{T} = \mathcal{S}\cdot\overline{\mathcal{S}}`$ (first two layers zero, third layer $`-y y x + 2 y x y - x y y`$, reversing sign under $`\mathcal{T}^{-1}`$), the far-corner shift $`p_* - b_0`$ satisfies*

```math
\begin{aligned}
(\mathcal{S}, \mathcal{S}): &\quad \lambda_L^2 \mu_R^2\bigl[A_{\mathrm{col}} + O(\sigma_{\mathrm{amp}})\bigr], & A_{\mathrm{col}} &= 2\gamma_2 - 2\gamma_0\gamma_1 = -I K', \\
(\mathcal{S}, \mathcal{T}): &\quad i\,\lambda_L^2 \mu_R^3\bigl[M_{\mathrm{mix}} + O(\sigma_{\mathrm{amp}})\bigr], & M_{\mathrm{mix}} &= \gamma_0 A_{\mathrm{col}} - \gamma_1^2 = 2\gamma_0\gamma_2 - 2\gamma_0^2\gamma_1 - \gamma_1^2, \\
(\mathcal{T}, \mathcal{T}^{\pm 1}): &\quad \pm \lambda_L^3 \mu_R^3\bigl[B_{\mathrm{col}} + O(\sigma_{\mathrm{amp}})\bigr], & B_{\mathrm{col}} &= 8\gamma_0^3\gamma_1 - 12\gamma_0^2\gamma_2 + 6\gamma_0\gamma_3 - 2\gamma_1\gamma_2 = f A'_{\mathrm{col}} - (4 f^2 + f') A_{\mathrm{col}},
\end{aligned}
```

   *where $`K = -f'/I`$ is the Gaussian curvature of $`I(db_{\mathrm{s}}^2 + d\phi^2)`$ (in particular $`\gamma_4`$ cancels identically in $`B_{\mathrm{col}}`$). Any path retraced identically back along itself has zero non-empty iterated integrals and produces exact zero shift ($`p_* - b_0 \equiv 0`$). For equal-amplitude neutral collisions $`(\mathcal{T}, \mathcal{T}^{\pm 1})`$ at $`\lambda_L = \mu_R = \delta`$, the central-strip imprint is*

```math
b_* - b_0 = \pm B_{\mathrm{col}}\,\delta^6 + O(\delta^7), \qquad \phi_* = O(\delta^7),
```

   *changing sign upon reversing the orientation of one loop at identical total work and exact $`\mathbf{Q} = \mathbf{P} = 0`$.*
2. *(Analytic proof that $`B_{\mathrm{col}} \not\equiv 0`$.) Since $`I(b_{\mathrm{s}}) > 0`$ is real-analytic (extending to the strip $`\lvert\Im b_{\mathrm{s}}\rvert < \pi/2`$), assuming $`B_{\mathrm{col}} \equiv 0`$ yields $`A_{\mathrm{col}} = c_0 f I^2`$ on intervals where $`f \neq 0`$, hence $`K' = -c_0 I'/2`$ and globally $`K = k_0 + k_1 I`$. Integrating $`f' = -I(k_0 + k_1 I)`$ with $`2 f \to -1`$ as $`x = e^{-b_{\mathrm{s}}} \to 0`$ gives $`4 f^2 = 1 - 4 k_0 I - 2 k_1 I^2`$, so $`Y_{\mathrm{inv}} = 1/I`$ obeys $`Y''_{\mathrm{inv}} = Y_{\mathrm{inv}} - 2 k_0`$, forcing $`I = x/(p_0 + q_0 x + r_0 x^2)`$ ($`p_0, r_0 > 0`$). However, because $`\wp`$ has a double zero at the square center with $`C_4`$-symmetric inverse branches $`\pm\sqrt{w}\,h(w^2)`$ ($`h(0) \neq 0`$), angular integration produces the radial measure $`(d_0 + d_4 r^4 + O(r^8))\,dr`$ and hence*

```math
I(b_{\mathrm{s}}) = \int_X \frac{4 x^2 \lvert w_0\rvert^2}{(x^2 + \lvert w_0\rvert^2)^2}\,dx\,dy = c_1 x + c_2 x^2 + c_4 x^4 + c_5 x^5 + c_6 x^6 + O(x^8), \qquad c_1 > 0,
```

   *with **zero** $`x^3`$ and $`x^7`$ coefficients. Vanishing of $`x^3`$ in $`x/(p_0 + q_0 x + r_0 x^2)`$ forces $`q_0^2 = p_0 r_0`$, which makes the $`x^7`$ coefficient equal to $`(q_0/p_0)^6/p_0 \neq 0`$ (from $`1/(1 + t + t^2) = (1 - t)/(1 - t^3)`$), a contradiction. Therefore, outside a discrete set of baseline values $`b_0`$, one has simultaneously $`B_{\mathrm{col}}(b_0) \neq 0`$, $`A_{\mathrm{col}}(b_0) \neq 0`$, and $`I'(b_0) \neq 0`$ — and because $`m(b_{\mathrm{s}}) = \int_X (m_p)_3`$ satisfies $`m'(b_{\mathrm{s}}) = -I(b_{\mathrm{s}}) < 0`$, the length of the mean target vector changes strictly whenever $`m(b_0) \neq 0`$, which cannot be mimicked by any global target isometry, lattice translation, or front delay.*
3. *(External trailing-probe readout without polarization assumption.) Launch a weak charge-neutral trailing right-mover $`p = b_0 + i\eta_{\mathrm{pr}} g(u)`$ (smooth compact real $`g`$, separated behind the first right-mover before collision) so that it crosses the already-departed left-mover and enters the central strip. Because $`\partial_v\bigl(I(b_{\mathrm{s}})\lvert p_u\rvert^2\bigr) = 0`$, the metric norm of $`p_u`$ is conserved across the departing left front even though its direction may rotate by parallel transport. Forming the two-component field-and-momentum readout*

```math
R_1 = -h^{-1}\partial_t\int_X N_3\,dx\,dy, \qquad R_2 = h^{-1}\int_X (N \times \Pi)_3\,dx\,dy,
```

   *gives $`(R_1, R_2) = I(b_{\mathrm{s}})(b_{\mathrm{s}, u}, \phi_u) + O(h^2)`$ in the probed central strip and $`O(h^2)`$ in the unprobed baseline. Measuring the Euclidean norm of the baseline-subtracted doublet at any point where $`g'(u) \neq 0`$ yields (with finite-parameter error $`O(\lvert\eta_{\mathrm{pr}}\rvert) + O(h^2/\lvert\eta_{\mathrm{pr}}\rvert)`$, e.g. simultaneous regime $`\lvert\eta_{\mathrm{pr}}\rvert = o(\delta^6)`$, $`h^2 = o(\lvert\eta_{\mathrm{pr}}\rvert\delta^6)`$)*

```math
\lim_{\eta_{\mathrm{pr}} \to 0}\lim_{h \to 0} \frac{\lvert R_{\mathrm{probe}} - R_{\mathrm{base}}\rvert}{I(b_0)\lvert\eta_{\mathrm{pr}} g'\rvert} = \sqrt{\frac{I(b_*)}{I(b_0)}} = 1 \pm \frac{I'(b_0)\,B_{\mathrm{col}}(b_0)}{2 I(b_0)}\,\delta^6 + O(\delta^7).
```

   *Single-entry controls and retraced-path controls return exact ratio $`1`$; reversing one neutral loop reverses the leading sign without changing input work or amplifying probe energy.*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 266)

*Table 1. Square-torus metric moments, collision coefficients $`(A_{\mathrm{col}}, M_{\mathrm{mix}}, B_{\mathrm{col}})`$, and trailing-probe relative shifts across $`b_0 \in \{0, -1, -2\}`$ and midpoint-grid resolutions $`n \in \{48, 96\}`$ (`packet_266/raw/cell.json`). Across all $`15`$ primary entries per row, the $`n = 48`$ vs $`96`$ scaled difference satisfies $`\le 6.219 \times 10^{-8}`$ (preregistered gate $`2 \times 10^{-4}`$), with true relative differences on $`(A_{\mathrm{col}}, M_{\mathrm{mix}}, B_{\mathrm{col}}, I' B_{\mathrm{col}}/(2 I))`$ bounded by $`\le 5.535 \times 10^{-6}`$ at $`b_0 = 0`$, $`\le 2.361 \times 10^{-14}`$ at $`b_0 = -1`$, and $`\le 3.706 \times 10^{-13}`$ at $`b_0 = -2`$. Signs correspond to $`(\mathcal{T}, \mathcal{T})`$; reversing one loop flips the leading sign of the final three columns.*

| $`b_0`$ | $`n`$ | $`I(b_0)`$ | $`I'(b_0)`$ | $`A_{\mathrm{col}}`$ ($`\mathcal{S},\mathcal{S}`$, ord. 4) | $`M_{\mathrm{mix}}`$ ($`\Im`$, $`\mathcal{S},\mathcal{T}`$, ord. 5) | $`B_{\mathrm{col}}`$ ($`\mathcal{T},\mathcal{T}`$, ord. 6) | $`I'(b_0) B_{\mathrm{col}}`$ (`probe`) | $`I'(b_0) B_{\mathrm{col}} / (2 I(b_0))`$ |
|---|---|---|---|---|---|---|---|---|
| `0` | `48` | `0.190841072306` | `-0.172401818027` | `0.0229256885325` | `-0.0134935515095` | `0.00561276152365` | `-0.000967650290828` | `-0.00253522546047` |
| `0` | `96` | `0.190841072306` | `-0.172401818024` | `0.0229256879373` | `-0.0134935512281` | `0.0056127925876` | `-0.000967655646292` | `-0.00253523949168` |
| `-1` | `48` | `0.428984936511` | `-0.284207834239` | `0.140622728772` | `-0.0956719966587` | `0.0188140650992` | `-0.00534710469507` | `-0.00623227558823` |
| `-1` | `96` | `0.428984936511` | `-0.284207834239` | `0.140622728772` | `-0.0956719966587` | `0.0188140650992` | `-0.00534710469507` | `-0.00623227558823` |
| `-2` | `48` | `0.602994511845` | `0.0389219656169` | `-0.0329918261019` | `-0.200207198047` | `-3.75002931902e-05` | `-1.45958512217e-06` | `-1.21028060248e-06` |
| `-2` | `96` | `0.602994511845` | `0.0389219656169` | `-0.0329918261019` | `-0.200207198047` | `-3.75002931902e-05` | `-1.45958512217e-06` | `-1.21028060248e-06` |

*Table 2. Complete Taylor coefficients $`(\gamma_0, \gamma_1, \gamma_2, \gamma_3, \gamma_4)`$ of $`f(b_0 + \xi) = I'(b_0 + \xi)/(2 I(b_0 + \xi))`$ (`packet_266/raw/cell.json`, corresponding to symbols `a, b, c, d, e` in `packet_266/raw/words.json`, which certifies exact shuffle formulas `22: -2*a*b + 2*c`, `23_im: -2*a**2*b + 2*a*c - b**2`, `33: 8*a**3*b - 12*a**2*c + 6*a*d - 2*b*c`, independently confirmed by direct piecewise-linear rectangle integration in `verify_paper_lxxii.py` including reversal $`(\mathcal{T}, \mathcal{T}^{-1}) \mapsto -B_{\mathrm{col}}`$ and retracing $`(\mathcal{T}, [1, -1]) \mapsto 0`$). Note the complete cancellation of $`\gamma_4`$ (`e`) in $`B_{\mathrm{col}}`$.*

| $`b_0`$ | $`n`$ | $`\gamma_0`$ (`a`) | $`\gamma_1`$ (`b`) | $`\gamma_2`$ (`c`) | $`\gamma_3`$ (`d`) | $`\gamma_4`$ (`e`) |
|---|---|---|---|---|---|---|
| `0` | `48` | `-0.451689502537` | `-0.0560201629859` | `0.0367665638174` | `-0.0185259601855` | `0.00753372228379` |
| `0` | `96` | `-0.451689502528` | `-0.0560201628754` | `0.0367665634693` | `-0.0185259713806` | `0.00753366010189` |
| `-1` | `48` | `-0.331256193458` | `-0.221562286529` | `0.143705244035` | `-0.0402169744074` | `-0.0174800866492` |
| `-1` | `96` | `-0.331256193458` | `-0.221562286529` | `0.143705244035` | `-0.0402169744074` | `-0.0174800866492` |
| `-2` | `48` | `0.032273897069` | `-0.446253765527` | `-0.0308982611462` | `0.140842601199` | `0.021133071465` |
| `-2` | `96` | `0.032273897069` | `-0.446253765527` | `-0.0308982611462` | `0.140842601199` | `0.021133071465` |

---

<a id="p267"></a>
## 3. Lifted Support at $`\alpha > 0`$, Post-Collision Wake Work, and Small-Energy Virial-Pressure Dispersion (Package 267)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Square-Torus Antipodal Exclusion, Triangular-Torus Lifting at $`\alpha > 0`$, Joint-Limit Reduction, and Positive Post-Collision Wake Energy):**
*Consider $`\alpha > 0`$ ($`\beta = \alpha/(1 + 2\alpha) \in (0, 1/2)`$) on $`X \times \mathbb{R}_z`$ with area-normalized transverse averages $`\langle\cdot\rangle = \lvert X\rvert^{-1}\int_X (\cdot)\,dx\,dy`$ and degree-2 static support ($`\int_X j = 8\pi`$):*

1. *(Failure of unlifted holomorphic supports and square-torus symmetry exclusion.) On any static holomorphic map $`m`$ ($`C = (1 + j) I`$, $`M = (1 + 2\beta j) I`$), the tangential Euler–Lagrange residual is $`2\beta\,dm(\nabla j)`$, which cannot vanish identically on any open regular set (otherwise the pulled-back round metric would be flat); its leading static excess density above $`j`$ is $`\beta j^2`$. On the symmetric square torus $`w = \wp(\zeta)/\wp(1/2)`$ (branch values $`0, \infty, 1, -1`$), half-shift $`(1 + i)/2`$ acts as $`-1/w`$, combining with complex conjugation into the target antipode $`N \mapsto -N`$, while the two independent half-shifts act as target half-turns. In the fixed-point class of these joint symmetries plus spatial inversion, all eight root zero modes (two translations, three rotations, three conformal boosts $`P_m e = e - (e \cdot m) m`$) are eliminated, yielding a unique smooth lifted static branch $`m_\beta = m + O(\beta)`$. Because **every** space-time dependent global target rotation commutes with the antipode, pure rotational inputs preserve this symmetry class across smooth Cauchy evolution, forcing $`\langle N\rangle \equiv 0`$ identically and excluding all three conformal shape modes (reducing polar-axis rotations in the joint limit to a free constant-inertia wave equation for the angle alone).*
2. *(Triangular-torus lifting and joint-limit coupled wave system.) On the triangular torus $`X_{\triangle} = \mathbb{C}/(\mathbb{Z} + e^{i\pi/3}\mathbb{Z})`$, normalize the holomorphic degree-2 cover $`m`$ so its four critical values form a regular tetrahedron with $`m_1 m_2 m_3 > 0`$ at vertices. Half-shifts and $`2\pi/3`$-rotation generate the tetrahedral group; together with spatial inversion all eight root zero modes are removed, yielding a unique smooth lifted static branch $`m_\beta = m + O(\beta)`$ (whose branch-value set admits no antipodal symmetry). Directing the rotation axis $`e_* = (1, 1, 1)/\sqrt{3}`$ toward one vertex preserves the joint $`2\pi/3`$-rotation and spatial inversion, leaving exactly two soft modes: global rotation $`\theta`$ and vertex-directed conformal boost $`b_{\mathrm{s}}`$ acting on $`m`$ via $`c_{\mathrm{v}} = e_* \cdot m`$, $`d_{\mathrm{s}} = \cosh b_{\mathrm{s}} + c_{\mathrm{v}}\sinh b_{\mathrm{s}}`$,*

```math
e_* \cdot m_{b_{\mathrm{s}}, \theta} = \frac{c_{\mathrm{v}}\cosh b_{\mathrm{s}} + \sinh b_{\mathrm{s}}}{d_{\mathrm{s}}}, \qquad (m_{b_{\mathrm{s}}, \theta})_\perp = \frac{R_{e_*}(\theta)\,m_\perp}{d_{\mathrm{s}}}.
```

   *Every one-way profile $`N = R_{e_*}(\theta(h(t \mp z))) m_\beta`$ solves the full $`\alpha > 0`$ nonlinear PDE identically with rotational inertia $`I_\beta = \langle(e_* \times m_\beta) \cdot M_\beta (e_* \times m_\beta)\rangle = 2/3 + O(\beta)`$, per-area work $`\mathcal{E} = h I_\beta \int(\theta')^2`$, $`P_z = \pm\mathcal{E}`$, $`P_\perp = 0`$, and $`\mathbf{Q} = I_\beta e_* \int\theta'`$. Setting $`J_2 = \langle j_m^2\rangle`$, $`\langle f\rangle_+ = \langle j_m^2 f\rangle/J_2`$, $`I_0 = 2/3`$, and joint scaling*

```math
h^2 = 4\beta J_2, \qquad T = h t, \qquad Z = h z, \qquad y_{\mathrm{s}} = \int_0^{b_{\mathrm{s}}}\sqrt{\frac{I(s)}{I_0}}\,ds, \qquad G(y_{\mathrm{s}}) = \frac{I(b_{\mathrm{s}})}{I_0}, \qquad V_{\mathrm{sh}}(y_{\mathrm{s}}) = \frac{\langle d_{\mathrm{s}}^{-4}\rangle_+ - 1}{4 I_0},
```

   *where $`I(b_{\mathrm{s}}) = \langle(1 - c_{\mathrm{v}}^2) d_{\mathrm{s}}^{-2}\rangle`$, $`G(0) = 1`$, $`V_{\mathrm{sh}}(0) = V'_{\mathrm{sh}}(0) = 0`$, $`V''_{\mathrm{sh}}(0) = 1`$ (physical soft-mode gap squared $`h^2 + O(h^4)`$), the full nonlinear PDE solution with smooth compact return rotational inputs on $`m_\beta`$ (zero initial shape deformation) exists on every fixed smooth slow interval of the reduced system*

```math
y_{\mathrm{s}, TT} - y_{\mathrm{s}, ZZ} + V'_{\mathrm{sh}}(y_{\mathrm{s}}) = \tfrac{1}{2} G'(y_{\mathrm{s}})(\theta_T^2 - \theta_Z^2), \qquad (G\theta_T)_T - (G\theta_Z)_Z = 0,
```

   *and satisfies uniformly $`N = m_{b_{\mathrm{s}}(y_{\mathrm{s}}), \theta} + O(h^2)`$, $`(N_t, N_z) = h(\partial_T, \partial_Z) m_{b_{\mathrm{s}}(y_{\mathrm{s}}), \theta} + O(h^3)`$ (by adding the $`O(h^6)`$ tail of the static-branch displacement $`r_{\mathrm{bg}} = \exp_m^{-1} m_\beta = O(h^2)`$ beyond its first two $`h^2`$-expansion terms — orthogonal to both soft modes — so volume residuals vanish identically outside the lightcone and only the fixed $`L^2`$-complement of the root kernel is inverted). On any fixed slow window $`W \subset \mathbb{R}_Z`$, the exact field energy excess, axial flux, and Noether charge obey*

```math
\mathcal{E}_W = I_0 h \int_W \mathcal{H}\,dZ + O(h^3), \qquad \langle S_z\rangle = I_0 h^2 \mathcal{S}_{\mathrm{red}} + O(h^4), \qquad \langle\mathbf{q}\rangle = h I_0 e_* G\theta_T + O(h^3),
```

   *where $`\mathcal{H} = \frac{1}{2}[y_{\mathrm{s}, T}^2 + y_{\mathrm{s}, Z}^2 + G(\theta_T^2 + \theta_Z^2)] + V_{\mathrm{sh}}(y_{\mathrm{s}})`$, $`\mathcal{S}_{\mathrm{red}} = -y_{\mathrm{s}, T} y_{\mathrm{s}, Z} - G\theta_T \theta_Z`$, and $`\mathcal{H}_T + \mathcal{S}_{\mathrm{red}, Z} = 0`$ exactly.*
3. *(Strictly positive post-collision wake energy and sign reversal.) Colliding two compact return rotational pulses $`y_{\mathrm{s}} = 0`$, $`\theta = \delta[F(u) + \sigma F(v)]`$ ($`\sigma = \pm 1`$, smooth real $`F \ge 0`$ not identically zero with $`\mathrm{supp}\,F \subset [0, 1]`$, exact $`\mathbf{Q} = \mathbf{P} = 0`$) gives $`\theta = \delta[F(u) + \sigma F(v)] + O(\delta^3)`$ and $`y_{\mathrm{s}} = \sigma\delta^2 Y_{\mathrm{wk}} + O(\delta^4)`$, where $`(4\partial_u\partial_v + 1) Y_{\mathrm{wk}} = 2\ell F'(u) F'(v)`$ with $`\ell = G'(0) = 3\langle c_{\mathrm{v}}^3\rangle > 0`$. Integrating by parts twice in the post-front region $`u, v > 1`$ yields*

```math
Y_{\mathrm{wk}}(T, Z) = -\frac{\ell}{8}\int_0^1\!\int_0^1 F(s) F(r)\,J_0\!\left(\sqrt{(u - s)(v - r)}\right) ds\,dr.
```

   *(Setting $`V_{\mathrm{sh}} \equiv 0`$ reduces $`Y_{\mathrm{wk}}`$ identically to zero after both fronts pass.) On $`T = 3/2, \lvert Z\rvert \le 1/4`$, the Bessel argument is at most $`3/2`$, so $`J_0 \ge 1 - 9/16 > 0`$ and $`Y_{\mathrm{wk}} < 0`$ strictly throughout the strip, proving strictly positive post-front wake energy on both slow windows $`W`$ and fixed physical segments $`\lvert z\rvert \le R`$ (choosing small $`\delta > 0`$ first, then $`h = o(\delta^2)`$):*

```math
\frac{\mathcal{E}_W}{I_0 h} = \delta^4 C_W(T) + O_T(\delta^6 + h^2), \qquad C_W(T) = \frac{1}{2}\int_W (Y_{\mathrm{wk}, T}^2 + Y_{\mathrm{wk}, Z}^2 + Y_{\mathrm{wk}}^2)\,dZ > 0, \qquad \langle N \cdot e_*\rangle = I_0\sigma\delta^2 Y_{\mathrm{wk}} + O_T(\delta^4 + h^2).
```

   *Reversing one input ($`\sigma \mapsto -\sigma`$) flips the shape readout $`\langle N \cdot e_*\rangle`$ at identical leading energy. As $`T \to \infty`$ at fixed $`Z`$ (for the leading $`\delta \to 0`$ coefficient), stationary phase gives*

```math
Y_{\mathrm{wk}} = -\frac{\ell}{8}\sqrt{\frac{2}{\pi T}}\,\Re\!\bigl\{e^{i(T - \pi/4)} A_{\mathrm{wk}}^2\bigr\} + O(T^{-3/2}), \qquad C_W(T) = \frac{\lvert W\rvert \ell^2 \lvert A_{\mathrm{wk}}\rvert^4}{64\pi T} + O(T^{-2}), \qquad A_{\mathrm{wk}} = \int_0^1 F(s) e^{-i s/2}\,ds.
```

**Theorem 3.2 (Exact Rational Virial-Pressure Positivity and Small-Energy Nonlinear No-Trapping Theorem in the Joint Limit):**
*Consider the full coupled nonlinear joint-limit system of Theorem 3.1 with smooth finite-energy data ($`E = \int_{\mathbb{R}} \mathcal{H}\,dZ`$, $`y_{\mathrm{s}} \to 0`$ as $`\lvert Z\rvert \to \infty`$) without any small-velocity or single-harmonic assumption:*

1. *(Exact rational sign certification.) Writing $`x_k = \langle c_{\mathrm{v}}^k\rangle`$, $`p_k = \langle c_{\mathrm{v}}^k\rangle_+`$ ($`x_1 = p_1 = 0`$, $`x_2 = p_2 = 1/3`$) and*

```math
\ell = 3 x_3, \qquad m_{\mathrm{q}} = \frac{1 - 9 x_4}{2}, \qquad s_3 = -\frac{15 p_3}{2}, \qquad d_4 = \frac{3(35 p_4 - 59/9)}{8},
```

   *inversion of $`y_{\mathrm{s}} = \int_0^{b_{\mathrm{s}}}\sqrt{I(s)/I_0}\,ds`$ yields $`V'_{\mathrm{sh}}(y_{\mathrm{s}}) = y_{\mathrm{s}} + a_{\mathrm{sh}} y_{\mathrm{s}}^2 + c_3 y_{\mathrm{s}}^3 + O(y_{\mathrm{s}}^4)`$ with*

```math
a_{\mathrm{sh}} = 3\Bigl(s_3 - \frac{\ell}{4}\Bigr), \qquad c_3 = 4\Bigl[\frac{\ell^2 - m_{\mathrm{q}}}{6} + \frac{\ell^2}{32} - \frac{3\ell s_3}{4} + d_4\Bigr], \qquad D_{\mathrm{vir}} = \frac{c_3}{2} - \frac{5 a_{\mathrm{sh}}^2}{9}.
```

   *By tetrahedral symmetry, $`\langle c_{\mathrm{v}}^3\rangle = 2\langle m_1 m_2 m_3\rangle/\sqrt{3}`$ and $`\langle c_{\mathrm{v}}^4\rangle = (1 - 2\langle m_1^4\rangle)/3`$ for both measures. Applying exact rational interval arithmetic (`fractions.Fraction`) to the five certified integer sums on $`n = 128`$ (`packet_267/BASE.json`, denominator $`D_{\mathrm{int}} = 10^{15}`$, pre-normalization error budget $`E_{\mathrm{cert}} = 3 \times 10^{-5}`$, $`1.732050 < \sqrt{3} < 1.732051`$) rigorously proves*

```math
x_3 \in (0.0540, 0.0542), \quad p_3 \in (-0.0289, -0.0286), \quad x_4 \in (0.2110, 0.2113), \quad p_4 \in (0.1963, 0.1967), \quad D_{\mathrm{vir}} \ge \frac{45178627}{240000000} \ge 0.1882442791 > 0.18.
```

2. *(Cubic elimination by spatial mollification and nonlinear time-average decay.) Relabel $`(T, Z) \to (t, z)`$, $`u = y_{\mathrm{s}}`$, $`H_{\theta} = \theta_t^2 + \theta_z^2`$, $`\epsilon_E = \sqrt{E}`$, and fix $`R \ge 1`$, $`\chi = \mathrm{sech}^2(z/R)`$, $`[f] = \int_0^T\int \chi f\,dz\,dt`$, $`L_E = E(R + T/R)`$, $`M_E = [u_z^2 + u^4 + H_\theta]`$. For small $`E`$, $`\|u\|_\infty \le C\sqrt{E}`$ keeps the trajectory inside $`V_{\mathrm{sh}} \asymp u^2, G \asymp 1`$. Weighting the momentum law by $`R\tanh(z/R)`$ and the $`u`$-equation by $`\chi u`$ yields the virial-pressure identity*

```math
2[u_z^2] + [G H_\theta] + \frac{a_{\mathrm{sh}}}{3}[u^3] + \frac{c_3}{2}[u^4] = O(L_E + \epsilon_E M_E).
```

   *To eliminate $`[u^3]`$ without dropping it by amplitude or assuming small velocity peaks, introduce inside the proof the purely spatial mollification $`v = K * u`$ (smooth even $`K \ge 0`$, $`\mathrm{supp}\,K \subset [-1, 1]`$, $`\int K = 1`$), which obeys $`\|v\|_\infty + \|v_t\|_\infty + \|v_z\|_\infty + \|v_{tt}\|_\infty \le C\epsilon_E`$, $`[u^k] = [v^k] + O(\epsilon_E M_E + L_E)`$ ($`k = 3, 4`$), and $`v_{tt} - v_{zz} + V'_{\mathrm{sh}}(v) = D_{\mathrm{mol}}`$ with $`[\lvert D_{\mathrm{mol}}\rvert] \le C([H_\theta] + [u_z^2])`$. Testing against $`v^2, v^3, v_t^2`$ gives $`[v^3] + a_{\mathrm{sh}}[v^4] = 2[v v_t^2]`$, $`3[v^2 v_t^2] = [v^4]`$, and $`[v v_t^2] + a_{\mathrm{sh}}[v^2 v_t^2] = 0`$ up to $`O(L_E + \epsilon_E M_E)`$, whence $`[u^3] = -(5 a_{\mathrm{sh}}/3)[u^4] + O(L_E + \epsilon_E M_E)`$ and therefore*

```math
2[u_z^2] + [G H_\theta] + D_{\mathrm{vir}}[u^4] \le C(L_E + \epsilon_E M_E) \implies M_E \le C E\bigl(R + T/R\bigr)
```

   *for sufficiently small $`E > 0`$ by $`D_{\mathrm{vir}} > 0.18`$. Setting $`R = \sqrt{T}`$ ($`T \ge 1`$), applying Cauchy–Schwarz to $`[u^2]`$, and localizing the $`u`$-equation on a double window proves the unconditional small-energy time-average decay*

```math
\frac{1}{T}\int_0^T\int_W \mathcal{H}\,dZ\,dT' \le C_W\bigl(E T^{-1/2} + \sqrt{E}\,T^{-1/4}\bigr) \longrightarrow 0 \qquad (T \to \infty).
```

   *In particular, no small non-trivial localized time-periodic solution exists (even modulo global target rotations). By Lorentz boosting the reduced system (which multiplies energy by at most $`\gamma(1 + \lvert v_{\mathrm{win}}\rvert)`$ for compactly supported data), the identical vanishing time-average holds along every fixed subluminal strip $`\lvert v_{\mathrm{win}}\rvert < 1`$ for sufficiently small $`E`$ depending on $`v_{\mathrm{win}}`$. (This rules out persistent trapping in the nonlinear joint limit — sequential order $`h \downarrow 0`$ then $`T \to \infty`$ — without ruling out isolated late recurrences or deciding fixed $`\alpha`$ infinite-time behavior.)*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 267)

*Table 3. Exact integer-sum rational certificate (`packet_267/BASE.json`, grid $`n = 128`$, scale denominator $`D_{\mathrm{int}} = 10^{15}`$, pre-normalization error budget $`E_{\mathrm{cert}} = 3 \times 10^{-5}`$) establishing strict outward-certified moment intervals and exact rational lower bound $`D_{\mathrm{vir}} \ge 45178627/240000000 \ge 0.1882442791 > 0.18`$ in pure `fractions.Fraction` arithmetic.*

| Integer-Sum Slot | Exact Integer Value (`BASE.json`) | Scaled Mean $`S_i / (n^2 D_{\mathrm{int}})`$ | Derived Quantity | Certified Outward Interval / Lower Bound |
|---|---|---|---|---|
| `sums[0]` ($`t_{\mathrm{sum}}`$) | `767783948052649510` | `0.04686181323563535` | $`x_3 = 2\langle m_1 m_2 m_3\rangle/\sqrt{3}`$ | `(0.0540, 0.0542)` |
| `sums[1]` ($`d_{\mathrm{sum}}`$) | `3002525161991932192` | `0.1832595924067341` | $`x_4 = (1 - 2\langle m_1^4\rangle)/3`$ | `(0.2110, 0.2113)` |
| `sums[2]` ($`Z_{\mathrm{sum}}`$) | `22391007312699422676` | `1.366638629925502` | $`D_{\mathrm{vir}} = c_3/2 - 5 a_{\mathrm{sh}}^2/9`$ | `>= 0.1882442791` |
| `sums[3]` ($`v_{\mathrm{sum}}`$) | `-557303915543892336` | `-0.03401513156395827` | $`p_3 = 2\langle j_m^2 m_1 m_2 m_3\rangle/(J_2\sqrt{3})`$ | `(-0.0289, -0.0286)` |
| `sums[4]` ($`f_{\mathrm{sum}}`$) | `4595741781223388560` | `0.2805018177016229` | $`p_4 = (1 - 2\langle j_m^2 m_1^4\rangle/J_2)/3`$ | `(0.1963, 0.1967)` |

*Table 4. Triangular-torus quadrature moments and joint-limit nonlinear potential coefficients across $`n \in \{24, 48\}`$ nodes per period (`packet_267/raw/cell.json`; JSON key `b` corresponds to $`c_3`$, `y` to $`p_k`$, `slope` to $`\ell`$, `sign` to $`D_{\mathrm{vir}}`$). All moments lie strictly inside the rational intervals of Table 3, with $`n = 24`$ vs $`48`$ maximum true relative difference $`\le 4.951 \times 10^{-11}`$ across $`(J_2, \ell, m_{\mathrm{q}}, a_{\mathrm{sh}}, c_3, D_{\mathrm{vir}})`$ and Cauchy-integral check residual $`\le 1.664 \times 10^{-12}`$.*

| $`n`$ | Degree | $`J_2`$ | $`x_3`$ | $`p_3`$ | $`x_4`$ | $`p_4`$ | $`\ell`$ | $`m_{\mathrm{q}}`$ | $`a_{\mathrm{sh}}`$ | $`c_3`$ | $`D_{\mathrm{vir}}`$ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `24` | `2` | `1022.9319278` | `0.054111360972` | `-0.028740070624` | `0.21116027173` | `0.19650037127` | `0.16233408292` | `-0.45022122278` | `0.52490102686` | `0.69897232809` | `0.19641889294` |
| `48` | `2` | `1022.9319278` | `0.054111360972` | `-0.028740070624` | `0.21116027173` | `0.19650037127` | `0.16233408292` | `-0.45022122278` | `0.52490102686` | `0.69897232811` | `0.19641889295` |

*Table 5. Post-collision leading wake amplitude $`Y_{\mathrm{wk}}(T, 0)`$, time derivative $`\partial_T Y_{\mathrm{wk}}(T, 0)`$, energy decomposition on the window $`W = [-1/4, 1/4]`$ (shape, kinetic, gradient, total $`C_W(T)`$, normalized by $`I_0 h \delta^4`$), boundary fluxes $`S_{\mathrm{left}}, S_{\mathrm{right}}`$ (normalized by $`I_0 h^2 \delta^4`$, positive along $`+z`$), and product $`T \cdot C_W(T)`$ for $`F(x) = \exp(4 - 1/[x(1 - x)])`$ at $`\sigma = +1`$ across $`T \in \{1.5, 2, 4, 8, 16, 32, 64\}`$ and $`n \in \{48, 80\}`$ (`packet_267/raw/wake.json`). Maximum $`n = 48`$ vs $`80`$ true relative difference across all non-zero columns is $`\le 4.145 \times 10^{-14}`$; axis-parity residual $`\lvert Y_{\mathrm{wk}, Z}(T, 0)\rvert \le 1.356 \times 10^{-20}`$; flux antisymmetry $`\lvert S_{\mathrm{left}} + S_{\mathrm{right}}\rvert \le 1.059 \times 10^{-22}`$; energy decomposition residual $`\le 5.295 \times 10^{-23}`$; and $`T \cdot C_W(T)`$ converges to the stationary-phase limit $`\lvert W\rvert\ell^2\lvert A_{\mathrm{wk}}\rvert^4/(64\pi) = 1.4086525219 \times 10^{-6}`$.*

| $`T`$ | $`n`$ | $`Y_{\mathrm{wk}}(T, 0)`$ | $`\partial_T Y_{\mathrm{wk}}(T, 0)`$ | Shape Work | Kinetic Work | Gradient Work | Total $`C_W(T)`$ | $`S_{\mathrm{left}}`$ | $`S_{\mathrm{right}}`$ | $`T \cdot C_W(T)`$ |
|---|---|---|---|---|---|---|---|---|---|---|
| `1.5` | `48` | `-0.0022890567155` | `0.0013124434711` | `1.3257946742e-06` | `4.3298466531e-07` | `9.1506455759e-09` | `1.7679299851e-06` | `-4.3990394661e-07` | `4.3990394661e-07` | `2.6518949777e-06` |
| `1.5` | `80` | `-0.0022890567155` | `0.0013124434711` | `1.3257946742e-06` | `4.3298466531e-07` | `9.1506455759e-09` | `1.7679299851e-06` | `-4.3990394661e-07` | `4.3990394661e-07` | `2.6518949777e-06` |
| `2` | `48` | `-0.0015333296664` | `0.0016642944097` | `5.9676720169e-07` | `6.9649625215e-07` | `6.547856819e-09` | `1.2998113107e-06` | `-4.7221237645e-07` | `4.7221237645e-07` | `2.5996226213e-06` |
| `2` | `80` | `-0.0015333296664` | `0.0016642944097` | `5.9676720169e-07` | `6.9649625215e-07` | `6.547856819e-09` | `1.2998113107e-06` | `-4.7221237645e-07` | `4.7221237645e-07` | `2.5996226213e-06` |
| `4` | `48` | `0.001129762779` | `0.00041244431127` | `3.1837946052e-07` | `4.3380292163e-08` | `7.7656917599e-11` | `3.618374096e-07` | `-1.3116461727e-08` | `1.3116461727e-08` | `1.4473496384e-06` |
| `4` | `80` | `0.001129762779` | `0.00041244431127` | `3.1837946052e-07` | `4.3380292163e-08` | `7.7656917599e-11` | `3.618374096e-07` | `-1.3116461727e-08` | `1.3116461727e-08` | `1.4473496384e-06` |
| `8` | `48` | `-0.00079288154239` | `0.0004014928673` | `1.5738504846e-07` | `4.0107448464e-08` | `1.4667868806e-11` | `1.9750716479e-07` | `-5.2731622354e-09` | `5.2731622354e-09` | `1.5800573183e-06` |
| `8` | `80` | `-0.00079288154239` | `0.0004014928673` | `1.5738504846e-07` | `4.0107448464e-08` | `1.4667868806e-11` | `1.9750716479e-07` | `-5.2731622354e-09` | `5.2731622354e-09` | `1.5800573183e-06` |
| `16` | `48` | `0.00032465750231` | `0.00049770493699` | `2.6296300439e-08` | `6.1992500046e-08` | `5.3905558266e-12` | `8.829419104e-08` | `-4.0117454553e-09` | `4.0117454553e-09` | `1.4127070566e-06` |
| `16` | `80` | `0.00032465750231` | `0.00049770493699` | `2.6296300439e-08` | `6.1992500046e-08` | `5.3905558266e-12` | `8.829419104e-08` | `-4.0117454553e-09` | `4.0117454553e-09` | `1.4127070566e-06` |
| `32` | `48` | `-0.00032193264785` | `-0.00026918197532` | `2.5895816233e-08` | `1.8129819902e-08` | `3.8149051694e-13` | `4.4026017626e-08` | `-5.7694810785e-10` | `5.7694810785e-10` | `1.408832564e-06` |
| `32` | `80` | `-0.00032193264785` | `-0.00026918197532` | `2.5895816233e-08` | `1.8129819902e-08` | `3.8149051694e-13` | `4.4026017626e-08` | `-5.7694810785e-10` | `5.7694810785e-10` | `1.408832564e-06` |
| `64` | `48` | `-0.00029575853741` | `-3.3145919139e-05` | `2.1867470825e-08` | `2.7547094713e-10` | `1.4343023252e-15` | `2.2142943207e-08` | `-4.375332577e-12` | `4.375332577e-12` | `1.4171483652e-06` |
| `64` | `80` | `-0.00029575853741` | `-3.3145919139e-05` | `2.1867470825e-08` | `2.7547094713e-10` | `1.4343023252e-15` | `2.2142943207e-08` | `-4.375332577e-12` | `4.375332577e-12` | `1.4171483652e-06` |

---

<a id="p268"></a>
## 4. Visible-Shear Spectral Coupling, Exact Half-Shift Charge Prohibition, and Sign-Selectable Two-Band Reference Correlation (Package 268)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Pure-Translation Visible Inputs, Exact Half-Shift Vector Charge Prohibition, Second-Order Shear Source, and Exact Spectral Sum Rule):**
*On the triangular torus $`X_{\triangle} = \mathbb{C}/(\mathbb{Z} + \tau_{\triangle}\mathbb{Z})`$ ($`\tau_{\triangle} = e^{i\pi/3}`$, mean Jacobian $`J_0 = \langle j\rangle = 8\pi/\Im\tau_{\triangle} = 16\pi/\sqrt{3}`$) with open axis $`\mathbb{R}_z`$ and tetrahedral degree-2 holomorphic support $`m`$ represented via even and odd theta sums $`a, b`$ of $`\sum_{k \in \mathbb{Z}} e^{i\pi\tau_{\triangle} k^2/2 + 2\pi i k(x + i y)}`$, let $`u = t - z`$, $`v = t + z`$, and launch two purely translational compact inputs $`N = m(\mathbf{x} - \delta P_{\mathrm{tr}}(u))`$ and $`N = m(\mathbf{x} - \delta Q_{\mathrm{tr}}(v))`$ ($`P_{\mathrm{tr}}, Q_{\mathrm{tr}} \in C_c^\infty(\mathbb{R}; \mathbb{C})`$, zero input target rotation, initially disjoint supports, equal entry work so total $`\mathbf{P} = 0`$):*

1. *(Exact one-way translations and exact sectional vector-charge prohibition.) Each individual wave solves the full PDE identically (for all $`\alpha \ge 0`$ on the corresponding exact support $`m_\beta`$) with $`D = D[m] \ge 1`$, $`\langle(-F_{ty}, F_{tx})\rangle = \delta J_0 P'_{\mathrm{tr}}`$, $`\langle S_\perp\rangle = \delta T_{\mathrm{tr}} P'_{\mathrm{tr}}`$, $`\langle e - e_m\rangle = \langle S_z\rangle = \delta^2 T_{\mathrm{tr}} \lvert P'_{\mathrm{tr}}\rvert^2`$ ($`T_{\mathrm{tr}} = J_0`$ at $`\alpha = 0`$). Under half-shifts $`1/2`$ and $`\tau_{\triangle}/2`$, $`m`$ transforms by target half-turns about the third and first axes respectively (note the axis-ordering correction archived in `packet_268/AXES.md` and `raw/rejected.json`). Both joint half-shifts hold for pure-translation Cauchy data and are preserved by smooth uniqueness; because no non-zero vector is fixed simultaneously by two orthogonal half-turns, the sectional averages of the vector Noether charge and all three spatial currents vanish identically everywhere:*

```math
\langle\mathbf{q}(t, \cdot, z)\rangle = 0, \qquad \langle\mathbf{j}_i(t, \cdot, z)\rangle = 0 \qquad \forall\,(t, z),\; i \in \{x, y, z\}.
```

   *In contrast, define the reference-registered correlation $`\mathcal{C}(t, z) = \langle m(\mathbf{x}) \cdot \mathbf{q}(t, \mathbf{x}, z)\rangle`$ against the fixed rest map $`m`$ (distinct from $`N \cdot \mathbf{q} \equiv 0`$ and not a global conservation law). For any purely one-axis straight translation along $`x`$ or $`y`$, transverse reflection preserves the input while reversing the axial charge $`\mathbf{q}`$, enforcing $`\mathcal{C} \equiv 0`$ identically even during single-wave passage.*
2. *(Exact second-order shear wave equation and spectral sum rule at $`\alpha = 0`$.) Subtracting the kinematic superposition $`m(\mathbf{x} - \delta P_{\mathrm{tr}}(u) - \delta Q_{\mathrm{tr}}(v))`$, the second-order tangent perturbation $`Y_{\mathrm{sh}}`$ along $`m`$ solves the exact complex-linear ($`i \leftrightarrow J`$) Jacobi wave equation*

```math
(\partial_t^2 - \partial_z^2 + L_{\mathrm{J}}) Y_{\mathrm{sh}} = (P'_{\mathrm{tr}} Q'_{\mathrm{tr}})\,A_{\mathrm{sh}}, \qquad L_{\mathrm{J}} = \mathcal{D}^*(1 + j)^{-1}\mathcal{D}, \qquad \mathcal{D} = \nabla_x + J\nabla_y,
```

   *with traceless-shear source*

```math
A_{\mathrm{sh}} = -2\!\left[\nabla_x\frac{m_x}{1 + j} - \nabla_y\frac{m_y}{1 + j}\right] = -\frac{4\nabla_x m_x}{(1 + j)^2}, \qquad \lvert A_{\mathrm{sh}}\rvert^2 = \frac{4\lvert\nabla j\rvert^2}{j(1 + j)^4}.
```

   *Using the holomorphic Liouville identity $`\Delta\log j = -2 j + 4\pi\sum_r d_r\delta_r`$ and integrating by parts against the primitive $`[1 - (1 + j)^{-3}]/3`$ (which vanishes at every zero of $`j`$) yields the **exact all-spectrum sum rule***

```math
\sum_{\mu^2} a_\mu^2 = \|A_{\mathrm{sh}}\|^2 = \|J A_{\mathrm{sh}}\|^2 = \frac{8}{3}\bigl\langle j\bigl[1 - (1 + j)^{-3}\bigr]\bigr\rangle > 0, \qquad (A_{\mathrm{sh}}, J A_{\mathrm{sh}}) = 0,
```

   *where $`a_\mu = \|\mathsf{P}_{\mu^2} A_{\mathrm{sh}}\|`$ are the projections onto distinct eigenspaces of $`L_{\mathrm{J}}`$. Because $`A_{\mathrm{sh}}`$ is even under spatial inversion and lies in the trivial character of both joint half-shifts (whereas translations are odd and the other six root zero modes carry non-trivial half-shift characters), $`L_{\mathrm{J}}`$ has a **strictly positive spectral gap** $`\mu^2 \ge \mu_{\min}^2 > 0`$ in this sector, so $`Y_{\mathrm{sh}}`$ is a genuine hard internal deformation (measurable via $`(1 + j)^{-1}\lvert N_x + J N_y\rvert^2`$) that cannot be removed by translations, time shifts, or global target rotations. Outside the lightlike entry strips,*

```math
\langle e - e_m\rangle = \tfrac{1}{2}\delta^4\bigl(\|Y_{\mathrm{sh}, t}\|^2 + \|Y_{\mathrm{sh}, z}\|^2 + (Y_{\mathrm{sh}}, L_{\mathrm{J}} Y_{\mathrm{sh}})\bigr) + O(\delta^5), \qquad \langle S_z\rangle = -\delta^4(Y_{\mathrm{sh}, t}, Y_{\mathrm{sh}, z}) + O(\delta^5), \qquad \mathcal{C} = \delta^4(J Y_{\mathrm{sh}}, Y_{\mathrm{sh}, t}) + O(\delta^5).
```

**Theorem 4.2 (Universal Subluminal Excitation and Sign-Selectable Two-Band Reference Correlation from Sequential Single-Axis Trains):**
*Decomposing $`Y_{\mathrm{sh}} = \sum_\mu y_\mu e_\mu`$ over the canonical orthonormal pairs $`(e_\mu, J e_\mu)`$ ($`a_\mu > 0`$, free of degeneracy-basis ambiguity), each post-source mode evolves as $`y_\mu = \int [A_\mu(k) e^{i k z - i\omega t} + B_\mu(k) e^{-i k z + i\omega t}]\,\frac{dk}{2\pi}`$ with $`\omega = \sqrt{k^2 + \mu^2}`$, $`p_{\mathrm{w}} = (\omega + k)/2`$, $`l_{\mathrm{w}} = (\omega - k)/2`$, and $`A_\mu(k) = \frac{i a_\mu}{4\omega}\widehat{P'_{\mathrm{tr}}}(p_{\mathrm{w}})\widehat{Q'_{\mathrm{tr}}}(l_{\mathrm{w}})`$, $`B_\mu(k) = \frac{-i a_\mu}{4\omega}\widehat{P'_{\mathrm{tr}}}(-p_{\mathrm{w}})\widehat{Q'_{\mathrm{tr}}}(-l_{\mathrm{w}})`$. Then:*

1. *(Strict positivity in every open velocity band.) Testing the fourth-order densities against any smooth non-negative window $`\chi(z/t)`$ supported strictly inside $`(-1, 1)`$ yields as $`t \to \infty`$ the spectral sums with measure $`\chi(k/\omega)\,dk/(2\pi)`$ of*

```math
E_k = \omega^2(\lvert A_\mu\rvert^2 + \lvert B_\mu\rvert^2), \qquad P_k = \frac{k}{\omega} E_k, \qquad C_k = \omega(\lvert B_\mu\rvert^2 - \lvert A_\mu\rvert^2).
```

   *For every non-trivial compact pair $`(P_{\mathrm{tr}}, Q_{\mathrm{tr}})`$, the entire functions $`\widehat{P'_{\mathrm{tr}}}`$, $`\widehat{Q'_{\mathrm{tr}}}`$ cannot vanish on any interval; strict monotonicity of $`p_{\mathrm{w}}, l_{\mathrm{w}}`$ implies strictly positive work and transverse deformation in every non-empty open subluminal velocity band (while at any fixed $`z`$, $`Y_{\mathrm{sh}}`$ and its first derivatives decay as $`O(t^{-1/2})`$, and stretching carrier-free smooth profiles suppresses output work faster than any power of inverse length because $`4 p_{\mathrm{w}} l_{\mathrm{w}} = \mu^2`$).*
2. *(Independent sign selection in right and left bands without circular input.) Pick any eigenvalue $`\mu > 0`$ with $`a_\mu > 0`$ and any frequency ratio $`n_{\mathrm{f}} > 3`$, and set $`l_0 = \mu/(2\sqrt{n_{\mathrm{f}}})`$, $`p_0 = n_{\mathrm{f}} l_0`$, $`k_0 = p_0 - l_0`$, $`\omega_0 = p_0 + l_0`$, $`v_0 = (n_{\mathrm{f}} - 1)/(n_{\mathrm{f}} + 1)`$. For a smooth positive envelope $`f_{\mathrm{env}}`$ supported on $`[0, 1]`$, form the sequential single-axis back-and-forth trains with delay $`D_{\mathrm{del}} = 2 R_{\mathrm{tr}}`$ ($`2 R_{\mathrm{tr}} l_0 = \pi/2 + 2\pi j_{\mathrm{int}}`$, $`j_{\mathrm{int}} \to \infty`$):*

```math
H_R(s) = f_{\mathrm{env}}(s/R_{\mathrm{tr}})(\cos p_0 s + \cos l_0 s), \qquad P_{\mathrm{tr}}(s) = H_R(s) + i\sigma_{\mathrm{R}} H_R(s - D_{\mathrm{del}}), \qquad Q_{\mathrm{tr}}(s) = H_R(s) + i\rho_{\mathrm{L}} H_R(s - D_{\mathrm{del}}), \qquad \sigma_{\mathrm{R}}, \rho_{\mathrm{L}} \in \{+1, -1\}.
```

   *Each entry finishes its $`x`$-step before starting its $`y`$-step (zero signed path area, identically zero individual $`\mathcal{C}`$, exact $`\mathbf{Q} = \mathbf{P} = 0`$, equal input work across all four sign choices). Summing over **all** spectral levels (including degeneracies) inside narrow smooth velocity windows $`\chi`$ around $`+v_0`$ and $`-v_0`$ (with $`\chi(\pm v_0) = 1`$ and $`\mathrm{supp}\,\chi \subset (-1, 1) \setminus \{0\}`$) eliminates all high-frequency and mixed oscillatory terms strictly for $`n_{\mathrm{f}} > 3`$ (since $`\mathrm{supp}\,\widehat{W} \subset [-1 - 1/n_{\mathrm{f}}, 1 + 1/n_{\mathrm{f}}]`$ for $`W(s) = \lvert\widehat{f_{\mathrm{env}}}(s)\rvert^2 \lvert\widehat{f_{\mathrm{env}}}(s/n_{\mathrm{f}})\rvert^2`$), yielding*

```math
\lim_{R_{\mathrm{tr}} \to \infty}\frac{\omega_0 C_R^+}{E_R^+} = \rho_{\mathrm{L}}\,\chi_{n_{\mathrm{f}}}, \qquad \lim_{R_{\mathrm{tr}} \to \infty}\frac{\omega_0 C_R^-}{E_R^-} = \sigma_{\mathrm{R}}\,\chi_{n_{\mathrm{f}}}, \qquad \chi_{n_{\mathrm{f}}} = \frac{\int W(s)\cos(2 s/n_{\mathrm{f}})\,ds}{\int W(s)\,ds} \in (0, 1), \qquad \lim_{n_{\mathrm{f}} \to \infty}\chi_{n_{\mathrm{f}}} = 1,
```

   *with $`\lim_{R_{\mathrm{tr}}\to\infty} E_R^\pm / R_{\mathrm{tr}}^3 = \frac{1}{32} a_\mu^2 p_0^2 l_0^2 (1 + 1/n_{\mathrm{f}})\int W(s)\frac{ds}{2\pi} > 0`$. Thus the right-window sign is controlled solely by the second step of the left-moving entry ($`\rho_{\mathrm{L}}`$), and the left-window sign solely by the second step of the right-moving entry ($`\sigma_{\mathrm{R}}`$), giving reflection-invariant relative sign $`\sigma_{\mathrm{R}}\rho_{\mathrm{L}} = \pm 1`$ (whereas single-axis entries without second steps give $`C_R^\pm = 0`$). For any fixed $`n_{\mathrm{f}} > 3`$, choosing finite $`R_{\mathrm{tr}}`$, then finite dispersal time $`t`$, then sufficiently small $`\delta > 0`$ realizes both strict sign configurations in the full $`\alpha = 0`$ PDE and — by smooth dependence of the lifted support $`m_\beta`$ and finite-time Cauchy flow — persists at sufficiently small $`\alpha > 0`$ (without claiming uniform nonlinear depletion control or an $`\alpha > 0`$ asymptotic ratio theorem; $`\chi_{n_{\mathrm{f}}} \to 1`$ measures circular-polarization fraction $`\lvert\omega C_k\rvert/E_k \le 1`$, not input-energy conversion efficiency).*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 268)

*Table 6. Triangular-torus visible-shear source Gram matrix, exact spectral sum-rule right-hand side $`\frac{8}{3}\langle j[1 - (1 + j)^{-3}]\rangle`$, minimum determinant $`\min D`$, mean Jacobian $`\langle j\rangle = 16\pi/\sqrt{3}`$, corrected half-shift residual (`packet_268/raw/cell.json`), and archived pre-correction rejected half-shift axis-permutation error (`packet_268/raw/rejected.json`, SHA-256 `fe470ca29bc89056...`) across $`n \in \{96, 192\}`$. At $`n = 192`$, the sum-rule true relative discrepancy is $`\le 3.674 \times 10^{-15}`$ ($`\le 6.577 \times 10^{-7}`$ at $`n = 96`$), orthogonality $`\lvert(A_{\mathrm{sh}}, J A_{\mathrm{sh}})\rvert \le 2.415 \times 10^{-16}`$, and maximum symmetry/CR/charge residual across all six diagnostics is $`\le 3.801 \times 10^{-15}`$ (vs. rejected pre-correction residual $`1.9999991732 > 1.9`$, preserved verbatim while all non-`halves` fields match identically).*

| $`n`$ | Degree | $`\min D`$ | $`\langle j\rangle`$ | $`\lVert A_{\mathrm{sh}}\rVert^2`$ | $`\lVert J A_{\mathrm{sh}}\rVert^2`$ | $`(A_{\mathrm{sh}}, J A_{\mathrm{sh}})`$ | Sum-Rule RHS | Corrected `halves` Err. | Rejected `halves` Err. |
|---|---|---|---|---|---|---|---|---|---|
| `96` | `2` | `1.0613121438` | `29.020789828` | `77.371215136` | `77.371215136` | `-2.3744186992e-16` | `77.371266017` | `2.5635618994e-15` | `1.9999980489` |
| `192` | `2` | `1.0151570293` | `29.020789828` | `77.371266019` | `77.371266019` | `2.4147128862e-16` | `77.371266019` | `3.8001224599e-15` | `1.9999991732` |

*Table 7. Two-band dispersive reference-correlation polarization limits $`\omega_0 C_R^\pm / E_R^\pm`$ for $`f_{\mathrm{env}}(s) = \exp(4 - 1/[s(1 - s)])`$ at $`\sigma_{\mathrm{R}} = +1`$ across frequency ratios $`n_{\mathrm{f}} \in \{4, 8, 16, 32\}`$ and quadrature resolutions $`n \in \{48, 80\}`$ (`packet_268/raw/bands.json`). High-frequency and mixed oscillatory terms (`high`, `mix1`, `mix2`) vanish identically (`0`) for every $`n_{\mathrm{f}} > 3`$; maximum $`n = 48`$ vs $`80`$ true relative difference is $`\le 2.960 \times 10^{-15}`$; and independent Fourier-representation verification confirms `base`/`low`/ratio to $`\le 1.649 \times 10^{-13}`$, exact sign reversal ($`\rho_{\mathrm{L}} = \pm 1`$) to $`\le 1.771 \times 10^{-13}`$, and single-axis zero control ($`\eta = 0`$) to exact `0`.*

| $`n_{\mathrm{f}}`$ (`N`) | $`n`$ | $`v_0`$ | Denom. $`/ (2\pi)`$ (`base`) | Num. $`/ (2\pi)`$ (`low`) | Right ($`\rho_{\mathrm{L}} = -1`$) | Left ($`\rho_{\mathrm{L}} = -1`$) | Both ($`\rho_{\mathrm{L}} = +1`$) |
|---|---|---|---|---|---|---|---|
| `4` | `48` | `0.6` | `0.041480552292` | `0.0018316330622` | `-0.044156429` | `0.044156429` | `0.044156429` |
| `4` | `80` | `0.6` | `0.041480552292` | `0.0018316330622` | `-0.044156429` | `0.044156429` | `0.044156429` |
| `8` | `48` | `0.77777777778` | `0.042306096668` | `0.020697625828` | `-0.48923506204` | `0.48923506204` | `0.48923506204` |
| `8` | `80` | `0.77777777778` | `0.042306096668` | `0.020697625828` | `-0.48923506204` | `0.48923506204` | `0.48923506204` |
| `16` | `48` | `0.88235294118` | `0.042519228539` | `0.035636704661` | `-0.83813149687` | `0.83813149687` | `0.83813149687` |
| `16` | `80` | `0.88235294118` | `0.042519228539` | `0.035636704661` | `-0.83813149687` | `0.83813149687` | `0.83813149687` |
| `32` | `48` | `0.93939393939` | `0.042572950305` | `0.040736457565` | `-0.95686245077` | `0.95686245077` | `0.95686245077` |
| `32` | `80` | `0.93939393939` | `0.042572950305` | `0.040736457565` | `-0.95686245077` | `0.95686245077` | `0.95686245077` |

---

<a id="p269"></a>
## 5. Open-Plane Sectional Axial Noether Charge Separation, Escaping-Front Cancellation, and Continuous-Spectrum Threshold Reversal (Package 269)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Open-Plane Degree-2 Radial Support, Absence of Radial Eigenvalues, Escaping-Front Cancellation of Third-Order Coupling, and Fourth-Order Half-Space Charge Balance):**
*Let $`\alpha = 0`$ ($`\mathcal{L}_0 = 1 - \sqrt{D}`$) on the open transverse plane $`\mathbb{R}^2 \times \mathbb{R}_z`$ with degree-2 radial holomorphic support*

```math
w = \left(\frac{x + i y}{L_{\mathrm{w}}}\right)^2, \qquad m = \frac{(2\Re w, 2\Im w, 1 - \lvert w\rvert^2)}{1 + \lvert w\rvert^2}, \qquad s = \frac{x^2 + y^2}{L_{\mathrm{w}}^2}, \qquad g_{\mathrm{w}}(s) = \frac{4}{(1 + s^2)^2}, \qquad j = \frac{4 s g_{\mathrm{w}}}{L_{\mathrm{w}}^2}, \qquad r_{\mathrm{w}} = 1 + j,
```

*so $`\int_{\mathbb{R}^2} j = 8\pi`$, $`C_m = r_{\mathrm{w}} I`$, $`M_m = I`$, $`m - m_\infty = O(\lvert\mathbf{x}\rvert^{-2})`$, and $`dm = O(\lvert\mathbf{x}\rvert^{-3})`$ ($`m_\infty = -e_3`$, the south pole). For smooth real even $`\rho \in C_c^\infty([-1, 1])`$ with $`\int_{-1}^1 \rho = 1`$, amplitude $`\varepsilon > 0`$, scale $`c_{\mathrm{amp}} > 0`$, duration $`\tau_{\mathrm{p}} > 0`$, and real parameter $`\eta_{\mathrm{c}} \in \mathbb{R}`$, launch two counter-propagating pure translations ($`u = t - z`$, $`v = t + z`$):*

```math
P_{\mathrm{pl}}(u) = c_{\mathrm{amp}}\bigl(\rho + i\eta_{\mathrm{c}}\rho'\bigr)(u/\tau_{\mathrm{p}}), \qquad Q_{\mathrm{pl}}(v) = \overline{P_{\mathrm{pl}}(v)}, \qquad N_{\mathrm{init}} = m\bigl(\mathbf{x} - \varepsilon(P_{\mathrm{pl}}(u) + Q_{\mathrm{pl}}(v))\bigr).
```

*Define the full-plane sectional axial Noether charge, axial current, half-space charge, and lightcone combinations*

```math
q_{\mathrm{ax}}(t, z) = \int_{\mathbb{R}^2}(N \times M N_t)_3\,d^2 x, \qquad l_{\mathrm{ax}}(t, z) = -\int_{\mathbb{R}^2}(N \times M N_z)_3\,d^2 x, \qquad K_{\mathrm{ax}}(t, z) = \int_z^\infty q_{\mathrm{ax}}(t, z')\,dz', \qquad R_{\mathrm{ax}} = \frac{q_{\mathrm{ax}} + l_{\mathrm{ax}}}{2}, \qquad S_{\mathrm{ax}} = \frac{q_{\mathrm{ax}} - l_{\mathrm{ax}}}{2}.
```

*Then:*

1. *(Exact single-wave budgets, parity selection rules, and finite-time convergence.) Each individual wave solves the full PDE identically with $`D = r_{\mathrm{w}}^2`$, $`\int_{\mathbb{R}^2}(F_{yt}, F_{tx}) = 8\pi\varepsilon P'_{\mathrm{pl}}`$ (or $`8\pi\varepsilon Q'_{\mathrm{pl}}`$), zero total sectional vector Noether charge by oddness of derivatives, zero total momentum for the pair, and single-wave work $`E_{\mathrm{in}} = 8\pi\varepsilon^2 c_{\mathrm{amp}}^2 \tau_{\mathrm{p}}^{-1}\int(\rho'^2 + \eta_{\mathrm{c}}^2\rho''^2)`$. Joint $`(y, z)`$-reflection conjugates $`w`$, making $`q_{\mathrm{ax}}`$ odd in $`z`$ and $`l_{\mathrm{ax}}`$ even in $`z`$; transverse inversion $`(x, y) \mapsto (-x, -y)`$ reverses $`\varepsilon \mapsto -\varepsilon`$ without acting on $`S^2`$, forcing $`q_{\mathrm{ax}}, l_{\mathrm{ax}}`$ to be **even in $`\varepsilon`$** (eliminating the general cubic mechanism of `packet_269/FIRST.md`); and $`\eta_{\mathrm{c}} = 0`$ enforces $`q_{\mathrm{ax}} \equiv l_{\mathrm{ax}} \equiv 0`$ by $`y`$-reflection. On every fixed finite time interval, symmetric hyperbolic energy estimates (using $`2 d(J a, b)`$ with $`0 < d < 2/\sup r_{\mathrm{w}}`$) propagate the $`O((1 + \lvert\mathbf{x}\rvert)^{-3})`$ spatial decay to all parametric derivatives at $`\varepsilon = 0`$, ensuring absolute convergence of transverse integrals and zero lateral flux at spatial infinity.*
2. *(Radial spectral structure and absence of positive eigenvalues.) In shifted coordinates $`N = n(t, \mathbf{x} - \varepsilon(P_{\mathrm{pl}} + Q_{\mathrm{pl}}), z)`$ with $`n = \exp_m(\varepsilon^2 h + \varepsilon^3 Z + \varepsilon^4 W + \cdots)`$, the second-order tangent field $`h`$ (radial in the complex tangent coordinate $`\delta w`$, zero before contact) solves*

```math
(4\partial_u\partial_v + H_{\mathrm{rad}}) h = -4 P'_{\mathrm{pl}} Q'_{\mathrm{pl}}\,D_0, \qquad H_{\mathrm{rad}} f = -\frac{4}{L_{\mathrm{w}}^2 g_{\mathrm{w}}}\partial_s\!\left(\frac{g_{\mathrm{w}} s}{r_{\mathrm{w}}}\partial_s f\right), \qquad D_0 = r_{\mathrm{w}}^{-2}\nabla_x m_x = \frac{2(1 - 3 s^2)}{L_{\mathrm{w}}^2(1 + s^2) r_{\mathrm{w}}^2},
```

   *where $`H_{\mathrm{rad}} = \mathcal{D}^* r_{\mathrm{w}}^{-1}\mathcal{D}`$ is self-adjoint on $`L^2(\mathbb{R}^2; \pi L_{\mathrm{w}}^2 g_{\mathrm{w}}\,ds)`$. Its kernel in the radial sector consists solely of constants, while the exact divergence identity*

```math
g_{\mathrm{w}} D_0 = \frac{1}{2}\partial_s\!\left(\frac{j}{r_{\mathrm{w}}}\right), \qquad \int_0^\infty g_{\mathrm{w}} D_0\,ds = 0, \qquad \int_0^\infty \lambda^{-1}\,d\sigma_{\mathrm{rad}}(\lambda) < \infty,
```

   *proves that the spectral measure $`d\sigma_{\mathrm{rad}}(\lambda) = d(D_0, \mathsf{P}_{[0, \lambda]} D_0)_{\mathbb{R}^2}`$ has no atom at $`\lambda = 0`$, finite inverse first moment (since $`\int (j/r_{\mathrm{w}})^2 r_{\mathrm{w}}/(g_{\mathrm{w}} s)\,ds < \infty`$), finite positive moments of all orders, and non-zero $`D_1 = H_{\mathrm{rad}} D_0`$. Transforming the radial ODE into Liouville normal form $`y = \int_0^{\lvert\mathbf{x}\rvert}\sqrt{r_{\mathrm{w}}}\,d\rho`$, $`\psi = (a b)^{1/4} f`$ (with $`a = \rho g_{\mathrm{w}} / r_{\mathrm{w}}`$, $`b = \rho g_{\mathrm{w}}`$) produces an $`O(y^{-2})`$ integrable potential tail, forcing every non-zero solution at $`\lambda > 0`$ to oscillate with non-zero asymptotic amplitude outside $`L^2(dy)`$: hence $`H_{\mathrm{rad}}`$ has **no positive eigenvalues** in the radial sector.*
3. *(Exact lightcone balance and cancellation of localized terms and third-order field $`Z`$.) By $`\partial_v R_{\mathrm{ax}} + \partial_u S_{\mathrm{ax}} = 0`$ and zero pre-collision charge, $`K_{\mathrm{ax}}(t, z) = \frac{1}{2}\bigl[\int_{-\infty}^u R_{\mathrm{ax}}(a, v)\,da - \int_{-\infty}^v S_{\mathrm{ax}}(u, b)\,db\bigr]`$, which annihilates every exact gradient (making $`[\varepsilon^2] K_{\mathrm{ax}} = 0`$ and eliminating $`W`$ at fourth order). Along the escaping-front vertical strip $`u > \tau_{\mathrm{p}}`$ ($`P'_{\mathrm{pl}} = 0`$), modulo exact gradients,*

```math
[\varepsilon^4] S_{\mathrm{ax}} = \int_{\mathbb{R}^2} e_3 \cdot \bigl\{h \times h_v + m \times \mathcal{M}[h] h_v\bigr\}\,d^2 x - Q'_{\mathrm{pl}, i} T_i[Z] + \mathcal{R}_{\mathrm{fr}}, \qquad \lvert\mathcal{R}_{\mathrm{fr}}\rvert \le C_m \lvert Q'_{\mathrm{pl}}\rvert^2 \|h_u\|_{L^2(\mathbb{R}^2)},
```

   *where $`\mathcal{M}[h] = -r_{\mathrm{w}}^{-1}(\sum_{i=x,y}\nabla_i h \otimes m_i + m_i \otimes \nabla_i h)_0`$ and $`T_i[Z] = \delta_m\int e_3 \cdot (n \times M_{\mathrm{stat}} n_i)\,d^2 x[Z]`$. In the spectral representation $`\widehat{h}(u, l_{\mathrm{w}}; \lambda) = -(i/l_{\mathrm{w}}) e^{-i\lambda u/(4 l_{\mathrm{w}})}\widehat{P'_{\mathrm{pl}}}(\lambda/(4 l_{\mathrm{w}}))\widehat{Q'_{\mathrm{pl}}}(l_{\mathrm{w}})`$, absence of atoms plus Riemann–Lebesgue in $`1/l_{\mathrm{w}}`$ drives every localized weight $`b h, b\nabla h, b h_v \to 0`$ in $`L^2(dv; \mathbb{R}^2)`$ as $`u \to +\infty`$, eliminating both $`m_3 + 1`$ and the $`\mathcal{M}[h]`$ term even in $`L^1(dv)`$. On the strip $`u > 2\tau_{\mathrm{p}}, \lvert v\rvert \le \tau_{\mathrm{p}}`$, representing $`\int_0^\infty J_0(\sqrt{\lambda(u - a) b}) Q'_{\mathrm{pl}}(v - b)\,db`$ as a radial 2D Fourier transform proves $`\|h_u\| \le C u^{-3/2}`$ (eliminating $`\mathcal{R}_{\mathrm{fr}}`$) and shows that the third-order field $`Z`$, solving $`(4\partial_u\partial_v + H_{\mathrm{full}}) Z = \mathcal{B}_{\mathrm{op}}(v) h_u`$, converges strongly in $`L^2(\mathbb{R}^2)`$ for every $`v`$ into $`\ker H_{\mathrm{full}}`$; on $`\ker H_{\mathrm{full}}`$ ($`\mathcal{D} Z = 0`$), linear conformality annihilates the static variation of $`M`$ and annular cutoff integration drives $`T_i[Z] \to 0`$. Combining both escaping sides yields as $`u, v \to +\infty`$*

```math
[\varepsilon^4] K_{\mathrm{ax}}(t, z) = \frac{1}{2}\!\left[-\int_{-\infty}^u \Im(h, h_u)_{\mathbb{R}^2}(a, v)\,da + \int_{-\infty}^v \Im(h, h_v)_{\mathbb{R}^2}(u, b)\,db\right] + o(1),
```

   *where the minus sign on the first integral is fixed by the south-pole limit $`m_\infty = -e_3`$, and the local derivative-transfer coefficient $`c_{23}`$ for $`D_2, D_3`$ ($`D_k = H_{\mathrm{rad}}^k D_0`$) satisfies $`2 m_3 - g_{\mathrm{w}}^{-1}\partial_s(g_{\mathrm{w}} s j / r_{\mathrm{w}}) = 1 + (1 - 4 s^2/(1 + s^2))/r_{\mathrm{w}}^2`$ (whereas omitting $`\mathcal{M}[h]`$ gives the strictly different bare weight $`2 m_3 = 2(1 - s^2)/(1 + s^2)`$, and a local four-window mixed-difference measurement alone cannot fix the half-space charge without evaluating both escaping fronts).*

**Theorem 5.2 (Continuous-Spectrum Charge & Energy Measures, Finite-Duration Sign-Reversal Threshold, Sequential Short-Pulse Limit, and Non-Localization):**
*In the setting of Theorem 5.1, let $`\omega = \sqrt{k^2 + \lambda}`$, $`p_{\mathrm{w}} = (\omega + k)/2`$, $`l_{\mathrm{w}} = (\omega - k)/2`$, $`\beta_{\mathrm{g}} = k/\omega \in (-1, 1)`$, and $`a_\pm = \widehat{P'_{\mathrm{pl}}}(\pm p_{\mathrm{w}})\widehat{Q'_{\mathrm{pl}}}(\pm l_{\mathrm{w}})`$. Then:*

1. *(Exact ray measures for axial charge, work, and axial momentum.) For every ray velocity $`d \in (-1, 1)`$ ($`t \to \infty`$, $`z/t \to d`$),*

```math
\lim_{t \to \infty}[\varepsilon^4] K_{\mathrm{ax}}(t, z) = \int_{\beta_{\mathrm{g}} > d} d\mathfrak{q}, \qquad d\mathfrak{q} = \frac{\lvert a_+\rvert^2 - \lvert a_-\rvert^2}{2\pi\omega}\,dk\,d\sigma_{\mathrm{rad}}(\lambda),
```

   *and on every closed velocity interval strictly inside $`(-1, 1)`$, the fourth-order work and axial-momentum measures are $`d\mathfrak{e} = (\lvert a_+\rvert^2 + \lvert a_-\rvert^2)\frac{dk\,d\sigma_{\mathrm{rad}}}{2\pi} > 0`$ and $`d\mathfrak{p} = \beta_{\mathrm{g}}\,d\mathfrak{e}`$. (Because $`Q_{\mathrm{pl}} = \overline{P_{\mathrm{pl}}}`$, $`d\mathfrak{q}`$ is odd in $`k`$ and the full-line charge integral vanishes identically.)*
2. *(Exact sign-reversal threshold at fixed duration $`\tau_{\mathrm{p}} > 0`$.) Setting $`f_{\rho}(x) = \lvert\widehat{\rho}(x)\rvert^2`$, $`b_{\mathrm{sp}} = \tau_{\mathrm{p}}^2\lambda/4`$, $`x = \tau_{\mathrm{p}} p_{\mathrm{w}}`$, $`\tau_{\mathrm{p}} l_{\mathrm{w}} = b_{\mathrm{sp}}/x`$, we have $`\widehat{P'_{\mathrm{pl}}}(p_{\mathrm{w}}) = -i c_{\mathrm{amp}} \tau_{\mathrm{p}} p_{\mathrm{w}}(1 + \eta_{\mathrm{c}}\tau_{\mathrm{p}} p_{\mathrm{w}})\widehat{\rho}(\tau_{\mathrm{p}} p_{\mathrm{w}})`$ and*

```math
\lvert a_+\rvert^2 - \lvert a_-\rvert^2 = \frac{c_{\mathrm{amp}}^4 \tau_{\mathrm{p}}^4 \lambda^2}{4}\,\eta_{\mathrm{c}}\,\tau_{\mathrm{p}} k\,(1 - \eta_{\mathrm{c}}^2 b_{\mathrm{sp}})\,f_{\rho}(x)\,f_{\rho}(b_{\mathrm{sp}}/x).
```

   *Integrating over the right half-space $`\beta_{\mathrm{g}} > 0`$ ($`dk/\omega = dx/x`$) yields*

```math
Q_R^{(4)} = \frac{c_{\mathrm{amp}}^4 \tau_{\mathrm{p}}^4 \eta_{\mathrm{c}}}{8\pi}\bigl(A_{\tau_{\mathrm{p}}} - \eta_{\mathrm{c}}^2 B_{\tau_{\mathrm{p}}}\bigr) = -Q_L^{(4)}, \qquad A_{\tau_{\mathrm{p}}} = \int \lambda^2 I_{\mathrm{sp}}(b_{\mathrm{sp}})\,d\sigma_{\mathrm{rad}} > 0, \qquad B_{\tau_{\mathrm{p}}} = \int \lambda^2 b_{\mathrm{sp}} I_{\mathrm{sp}}(b_{\mathrm{sp}})\,d\sigma_{\mathrm{rad}} > 0,
```

   *where $`I_{\mathrm{sp}}(b_{\mathrm{sp}}) = \int_{\sqrt{b_{\mathrm{sp}}}}^\infty (1 - b_{\mathrm{sp}}/x^2) f_{\rho}(x) f_{\rho}(b_{\mathrm{sp}}/x)\,dx > 0`$. Therefore, for every $`\tau_{\mathrm{p}} > 0`$, the leading half-space axial charge **reverses sign** across the finite threshold $`\eta_* = \sqrt{A_{\tau_{\mathrm{p}}}/B_{\tau_{\mathrm{p}}}} > 0`$ — refuting any naive single-sign winding rule: rescaling $`c_{\mathrm{amp}}^2 = \int(\rho'^2 + \rho''^2)/\int(\rho'^2 + \eta_{\mathrm{c}}^2\rho''^2)`$ produces two collision experiments with identical total budgets and the **same** input winding sign ($`\eta_{\mathrm{c}} > 0`$) yet strictly opposite half-space axial Noether charges.*
3. *(Exact sequential short-pulse limit and pure continuous-radiation non-localization.) As $`\tau_{\mathrm{p}} \downarrow 0`$, dominated convergence and Plancherel's theorem give $`A_{\tau_{\mathrm{p}}} \to \pi\|\rho\|_2^2 \|D_1\|^2`$ and $`B_{\tau_{\mathrm{p}}}/\tau_{\mathrm{p}}^2 \to \frac{1}{4}\pi\|\rho\|_2^2 (D_1, H_{\mathrm{rad}} D_1)`$, proving at $`c_{\mathrm{amp}} = \eta_{\mathrm{c}} = 1`$ the exact sequential limit (note the mandatory $`\tau_{\mathrm{p}}^{-4}`$ normalization verified in `packet_269/SCALE.md` and `raw/pulse.json`)*

```math
\lim_{\tau_{\mathrm{p}} \downarrow 0}\lim_{t \to \infty}\lim_{\varepsilon \to 0} (\varepsilon\tau_{\mathrm{p}})^{-4}\int_{z > 0} q_{\mathrm{ax}}(t, z)\,dz = \frac{1}{8}\|\rho\|_2^2 \|D_1\|^2 > 0, \qquad \lim_{\tau_{\mathrm{p}} \downarrow 0}\tau_{\mathrm{p}}\eta_* = 2\sqrt{\frac{\|D_1\|^2}{(D_1, H_{\mathrm{rad}} D_1)}}.
```

   *Conversely, for every fixed $`\tau_{\mathrm{p}} > 0`$, the measure $`d\mathfrak{q}`$ has **no velocity atoms**: every fixed window or $`o(t)`$-width strip centered on any subluminal ray loses its entire fourth-order charge and work as $`t \to \infty`$ (and as $`\tau_{\mathrm{p}} \downarrow 0`$, the bulk of $`Q_R^{(4)}`$ concentrates toward $`\beta_{\mathrm{g}} \to 1`$, while any fixed interior band contributes only $`O(\tau_{\mathrm{p}}^5)`$). Hence the separated opposite half-space charges at fourth order consist entirely of dispersing continuous radiation, establishing charge separation without localized bound carriers.*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 269)

*Table 8. Open-plane degree-2 radial holomorphic support ($`L_{\mathrm{w}}^2 = 8`$) quadrature certificates across $`n \in \{80, 144\}`$ (`packet_269/raw/radial.json` combined with `L2` from `packet_269/raw/spectral.json`). Coefficients $`c_{23}`$ (`before`, `c23`, `bare`) are normalized by $`\pi L_{\mathrm{w}}^2 = 8\pi`$; `rect` equals $`7\cdot 8\pi c_{23}/1024`$; $`Q_{\mathrm{lim}} = \|\rho\|_2^2 \|D_1\|^2/8`$ is the short-pulse limit normalized by $`(\varepsilon\tau_{\mathrm{p}})^4`$; and $`\lim\tau_{\mathrm{p}}\eta_* = 2\sqrt{\|D_1\|^2/(D_1, H_{\mathrm{rad}} D_1)}`$. At $`n = 144`$, $`\lvert\text{deg} - 2\rvert \le 9.771 \times 10^{-15}`$, zero-mode projection $`\lvert\int g_{\mathrm{w}} D_0\,ds\rvert \le 2.555 \times 10^{-15}`$, derivative-transfer agreement $`\lvert c_{23}^{\mathrm{before}} - c_{23}^{\mathrm{after}}\rvert \le 7.106 \times 10^{-15}`$, omission of $`\mathcal{M}`$-variation shifts $`c_{23}`$ by $`> 0.4569`$, and $`n = 80`$ vs $`144`$ max true relative difference is $`\le 3.427 \times 10^{-13}`$.*

| $`n`$ | Degree | Zero-Mode Proj. | $`\lVert D_1\rVert^2`$ | $`(D_1, H_{\mathrm{rad}} D_1)`$ | $`c_{23}^{\mathrm{before}}`$ | $`c_{23}^{\mathrm{after}}`$ | Bare (no $`\mathcal{M}`$) | `rect` | $`Q_{\mathrm{lim}}`$ | $`\lim\tau_{\mathrm{p}}\eta_*`$ |
|---|---|---|---|---|---|---|---|---|---|---|
| `80` | `1.99999999999999` | `3.3839034005e-15` | `1.5326004327` | `4.3854103342` | `14.0059917` | `14.0059917` | `14.462941813` | `2.4063112845` | `0.12933553997` | `1.1823317434` |
| `144` | `2.00000000000001` | `-2.5549766296e-15` | `1.5326004327` | `4.3854103342` | `14.0059917` | `14.0059917` | `14.462941813` | `2.4063112845` | `0.12933553997` | `1.1823317434` |

*Table 9. Complete continuous-spectrum axial charge kernels (prefactor $`c_{\mathrm{amp}}^4 \tau_{\mathrm{p}}^4 \lambda^2/(8\pi)`$ factored out) and energy kernels (prefactor $`c_{\mathrm{amp}}^4 \tau_{\mathrm{p}}^3 \lambda^2/(16\pi)`$ factored out) across $`b_{\mathrm{sp}} \in \{0.0625, 1, 4\}`$ and $`\eta_{\mathrm{c}} \in \{1, -1, 0\}`$ at two quadrature levels (`packet_269/raw/spectral.json`, all $`18`$ rows). At the fine level $`(240, 320, 144)`$, Parseval discrepancy is $`\lvert\|\rho\|_2^2 - \text{Parseval}\rvert \le 2.866 \times 10^{-13}`$ ($`\le 1.279 \times 10^{-10}`$ at coarse level); at $`b_{\mathrm{sp}} = 1`$, $`\eta_{\mathrm{c}} = \pm 1`$, the charge kernel vanishes to $`\le 2.377 \times 10^{-18}`$ ($`\le 1.609 \times 10^{-17}`$ at coarse level) while energy remains strictly positive ($`4.7493141914`$); $`\eta_{\mathrm{c}} = 0`$ gives exact zero charge with positive energy; $`\eta_{\mathrm{c}} \mapsto -\eta_{\mathrm{c}}`$ reverses charge identically; $`b_{\mathrm{sp}} = 0.0625 \to 4`$ flips the sign of $`Q_R^{(4)}`$ at fixed $`\eta_{\mathrm{c}} = 1`$; and coarse-vs-fine maximum true relative difference on non-zero rows is $`\le 9.348 \times 10^{-7}`$.*

| $`n_\rho`$ | $`m_x`$ | Cap $`x_{\max}`$ | $`\lVert\rho\rVert_2^2`$ (`L2`) | Parseval | $`b_{\mathrm{sp}}`$ | $`\eta_{\mathrm{c}}`$ | Charge Right | Charge Left | Work Right | Work Left |
|---|---|---|---|---|---|---|---|---|---|---|
| `160` | `192` | `96` | `0.67511681301` | `0.67511681288` | `0.0625` | `1` | `1.559025505` | `-1.559025505` | `8.2213768754` | `8.2213768754` |
| `160` | `192` | `96` | `0.67511681301` | `0.67511681288` | `0.0625` | `-1` | `-1.559025505` | `1.559025505` | `8.2213768754` | `8.2213768754` |
| `160` | `192` | `96` | `0.67511681301` | `0.67511681288` | `0.0625` | `0` | `0` | `0` | `2.0764709519` | `2.0764709519` |
| `160` | `192` | `96` | `0.67511681301` | `0.67511681288` | `1` | `1` | `1.6086109756e-17` | `-1.6086109756e-17` | `4.7493097522` | `4.7493097522` |
| `160` | `192` | `96` | `0.67511681301` | `0.67511681288` | `1` | `-1` | `-1.6086109756e-17` | `1.6086109756e-17` | `4.7493097522` | `4.7493097522` |
| `160` | `192` | `96` | `0.67511681301` | `0.67511681288` | `1` | `0` | `0` | `0` | `1.505611547` | `1.505611547` |
| `160` | `192` | `96` | `0.67511681301` | `0.67511681288` | `4` | `1` | `-0.43695444388` | `0.43695444388` | `6.7156056456` | `6.7156056456` |
| `160` | `192` | `96` | `0.67511681301` | `0.67511681288` | `4` | `-1` | `0.43695444388` | `-0.43695444388` | `6.7156056456` | `6.7156056456` |
| `160` | `192` | `96` | `0.67511681301` | `0.67511681288` | `4` | `0` | `0` | `0` | `0.51441942738` | `0.51441942738` |
| `240` | `320` | `144` | `0.67511681301` | `0.67511681301` | `0.0625` | `1` | `1.5590255053` | `-1.5590255053` | `8.2213813154` | `8.2213813154` |
| `240` | `320` | `144` | `0.67511681301` | `0.67511681301` | `0.0625` | `-1` | `-1.5590255053` | `1.5590255053` | `8.2213813154` | `8.2213813154` |
| `240` | `320` | `144` | `0.67511681301` | `0.67511681301` | `0.0625` | `0` | `0` | `0` | `2.0764709523` | `2.0764709523` |
| `240` | `320` | `144` | `0.67511681301` | `0.67511681301` | `1` | `1` | `2.3760643118e-18` | `-2.3760643118e-18` | `4.7493141914` | `4.7493141914` |
| `240` | `320` | `144` | `0.67511681301` | `0.67511681301` | `1` | `-1` | `-2.3760643118e-18` | `2.3760643118e-18` | `4.7493141914` | `4.7493141914` |
| `240` | `320` | `144` | `0.67511681301` | `0.67511681301` | `1` | `0` | `0` | `0` | `1.5056115474` | `1.5056115474` |
| `240` | `320` | `144` | `0.67511681301` | `0.67511681301` | `4` | `1` | `-0.43695444508` | `0.43695444508` | `6.7156100863` | `6.7156100863` |
| `240` | `320` | `144` | `0.67511681301` | `0.67511681301` | `4` | `-1` | `0.43695444508` | `-0.43695444508` | `6.7156100863` | `6.7156100863` |
| `240` | `320` | `144` | `0.67511681301` | `0.67511681301` | `4` | `0` | `0` | `0` | `0.51441942778` | `0.51441942778` |

*Table 10. Direct physical-variable pulse-duration scaling verification at $`p_{\mathrm{w}} = 3/2, l_{\mathrm{w}} = 1/2, c_{\mathrm{amp}} = 1`$ across $`\tau_{\mathrm{p}} \in \{0.25, 2\}`$, $`\eta_{\mathrm{c}} \in \{1, -1, 0\}`$, and $`n_\rho \in \{160, 240\}`$ (`packet_269/raw/pulse.json`, all $`12`$ rows). All non-vanishing entries agree between $`n_\rho = 160`$ and $`240`$ to true relative difference $`\le 8.514 \times 10^{-13}`$, confirming the exact $`\tau_{\mathrm{p}}^4`$ prefactor of Theorem 5.2 (omitting $`\tau_{\mathrm{p}}^4`$ at $`\tau_{\mathrm{p}} = 0.25, \eta_{\mathrm{c}} = 1`$ fails the $`2 \times 10^{-7}`$ gate by $`> 0.52`$) and directly exhibiting the sign flip from $`+0.0020430879373`$ at $`\tau_{\mathrm{p}} = 0.25`$ to $`-24.379732648`$ at $`\tau_{\mathrm{p}} = 2`$ ($`\eta_{\mathrm{c}} = 1`$, where $`\eta_{\mathrm{c}}^2 \tau_{\mathrm{p}}^2 p_{\mathrm{w}} l_{\mathrm{w}} = 3 > 1`$; note at $`\tau_{\mathrm{p}} = 2, \eta_{\mathrm{c}} = 1`$, $`1 - \eta_{\mathrm{c}}\tau_{\mathrm{p}} l_{\mathrm{w}} = 0`$ exactly, leaving only floating-point roundoff $`\le 7.137 \times 10^{-26}`$ in $`\lvert a_+\rvert^2`$).*

| $`n_\rho`$ | $`\tau_{\mathrm{p}}`$ | $`\eta_{\mathrm{c}}`$ | $`\lvert a_+\rvert^2`$ | $`\lvert a_-\rvert^2`$ | $`\lvert a_+\rvert^2 - \lvert a_-\rvert^2`$ |
|---|---|---|---|---|---|
| `160` | `0.25` | `1` | `0.0031028351384` | `0.0010597472011` | `0.0020430879373` |
| `160` | `0.25` | `-1` | `0.0010597472011` | `0.0031028351384` | `-0.0020430879373` |
| `160` | `0.25` | `0` | `0.0021435676719` | `0.0021435676719` | `0` |
| `160` | `2` | `1` | `1.262546245e-26` | `24.379732648` | `-24.379732648` |
| `160` | `2` | `-1` | `24.379732648` | `1.262546245e-26` | `24.379732648` |
| `160` | `2` | `0` | `1.5237332905` | `1.5237332905` | `0` |
| `240` | `0.25` | `1` | `0.0031028351384` | `0.0010597472011` | `0.0020430879373` |
| `240` | `0.25` | `-1` | `0.0010597472011` | `0.0031028351384` | `-0.0020430879373` |
| `240` | `0.25` | `0` | `0.0021435676719` | `0.0021435676719` | `0` |
| `240` | `2` | `1` | `7.1363383565e-26` | `24.379732648` | `-24.379732648` |
| `240` | `2` | `-1` | `24.379732648` | `7.1363383565e-26` | `24.379732648` |
| `240` | `2` | `0` | `1.5237332905` | `1.5237332905` | `0` |

---

## 6. Tier III — Explicit Exclusions, Negative Controls, and `OPEN` Ledger

Across Packages 266–269, the following mechanisms, extrapolations, and naive shortcuts are explicitly **excluded or rejected**:

1. **Package 266 exclusions (`packet_266/REJECTED.md`):** Zero net phase shift over one pulse does not imply zero $`Q_3`$ (the integral $`\int I\,d\phi`$ must vanish); literally retracing a path back along itself annihilates every non-empty iterated integral and leaves zero far-corner shift; global target rotations and front delays cannot reproduce a non-zero change of $`\lvert\int_X m_p\rvert`$ when $`m(b_0) \neq 0`$; comparing only a single probe projection conflates parallel-transport rotation with amplitude shift (hence the two-channel norm is mandatory, and its change does not imply energy amplification); substituting the reduced family without PDE error control is rejected; and torus results are not extrapolated to the full open plane, infinite time at fixed $`h`$, or localized bound objects. No 3D grid evolution was performed.
2. **Package 267 exclusions (`packet_267/REJECTED.md`):** Unlifted holomorphic maps at $`\beta > 0`$ leave a non-zero tangential force $`2\beta\,dm(\nabla j)`$ and are not static solutions; arbitrary $`b_0`$ of Package 266 is not a static equilibrium at $`\beta > 0`$; on the symmetric square torus, antipodal symmetry strictly forbids pure-rotation excitation of the three conformal shape shifts; setting $`V_{\mathrm{sh}} \equiv 0`$ collapses the leading return-pair wake identically to zero; dropping the cubic potential term $`a_{\mathrm{sh}} u^3`$ by amplitude size is mathematically invalid (it shifts $`c_3/2`$ to $`D_{\mathrm{vir}} = c_3/2 - 5 a_{\mathrm{sh}}^2/9`$, and spatial mollification is purely an analytical proof tool); and vanishing time-average energy in a fixed window excludes persistent trapping in the joint limit without asserting monotonic decay, forbidding isolated recurrences, or proving fixed $`\alpha`$ infinite-time dispersal.
3. **Package 268 exclusions (`packet_268/REJECTED.md`, `packet_268/AXES.md`, `packet_268/raw/rejected.json`):** The initial half-shift axis assignment failed the $`10^{-8}`$ gate with relative error $`1.9999991732`$ (`raw/rejected.json`, preserved verbatim) before correction via the theta-sum transformation law; setting the second component of the mixed shear source to zero contradicts the exact sum rule; exact vanishing of $`\langle\mathbf{q}\rangle`$ and $`\langle\mathbf{j}_i\rangle`$ does not forbid hard internal deformations; single-axis straight inputs excite work but leave exact zero fourth-order reference correlation; the reference correlation $`\mathcal{C} = \langle m \cdot \mathbf{q}\rangle`$ is strictly distinct from the integral vector Noether charge; and $`\chi_{n_{\mathrm{f}}} \to 1`$ measures circular-polarization purity rather than input-energy conversion efficiency or finite-amplitude infinite-train depletion.
4. **Package 269 exclusions (`packet_269/REJECTED.md`, `packet_269/SCALE.md`):** On the even open-plane map $`w = ((x + i y)/L_{\mathrm{w}})^2`$, the general cubic mechanism of `FIRST.md` vanishes by planar inversion while fourth-order charge survives; omitting the static $`M`$-variation $`\mathcal{M}[h]`$ changes $`c_{23}`$ from $`14.005991700`$ to $`14.462941813`$ ($`> 0.4569`$ error); an early draft omitted the $`\tau_{\mathrm{p}}^4`$ scaling prefactor (corrected and independently certified via `SCALE.md` and `raw/pulse.json`); any naive single-sign winding rule is refuted by the finite-duration sign-reversal threshold $`\eta_*`$ ($`Q_R^{(4)} \propto A_{\tau_{\mathrm{p}}} - \eta_{\mathrm{c}}^2 B_{\tau_{\mathrm{p}}}`$); and opposite half-space axial charges at fourth order do not establish localized bound carriers because the entire charge measure is purely continuous radiation without velocity atoms.

*Table 11. Complete `OPEN` Ledger across Packages 266–269 (`18` open items). Every archive path is verified inside `PAPER_LXXII_PRIMARY_INPUTS.zip` and every status is strictly `open`.*

| ID | Pkg | Status | Primary Archive Path | Open Problem Statement |
|---|---|---|---|---|
| `O266-1` | `266` | `open` | `packet_266/OPEN.md` | Extend the slow-limit neutral-return collision from a compact torus to the full open plane at finite excess energy by projecting onto square-integrable holomorphic variations and testing whether a uniform spectral gap survives after modding out that kernel. |
| `O266-2` | `266` | `open` | `packet_266/OPEN.md` | Re-derive the slow-limit neutral collision for $`\alpha > 0`$ in the joint scaling $`h^2 \sim \beta`$, where the lifted static shape cost enters the leading equation for $`p`$ with re-verified exact one-way inputs. |
| `O266-3` | `266` | `open` | `packet_266/OPEN.md` | Determine the $`t \to \infty`$ fate at fixed preparation width $`h > 0`$, including stability under breaking $`C_4`$ symmetry, expanding the transverse period, and multiple successive crossings. |
| `O266-4` | `266` | `open` | `packet_266/OPEN.md` | Characterize higher-order imprints or alternative probes at exceptional discrete baselines where $`B_{\mathrm{col}}(b_0) = 0`$ or $`I'(b_0) = 0`$, and classify general charge-neutral loop families beyond $`\mathcal{S}, \mathcal{T}`$. |
| `O266-5` | `266` | `open` | `packet_266/OPEN.md` | For the opposite-orientation neutral pair $`(\mathcal{T}, \mathcal{T}^{-1})`$, determine whether a non-zero integral charge transfer occurs on individual departing half-spaces beyond total-zero cancellation and central-strip shape memory. |
| `O267-1` | `267` | `open` | `packet_267/OPEN.md` | Establish long-time energy dispersal or trapping directly in the full $`\alpha > 0`$ PDE at fixed $`\alpha`$, controlling energy accumulation in hard transverse modes, cubic mode couplings, and temporal resonances beyond static-Hessian inversion. |
| `O267-2` | `267` | `open` | `packet_267/OPEN.md` | Release the joint $`2\pi/3`$-symmetry on the triangular torus so all three lifted conformal-shift components activate, and determine whether the virial-pressure quadratic-plus-quartic form stays strictly positive after eliminating all cubic couplings. |
| `O267-3` | `267` | `open` | `packet_267/OPEN.md` | Determine pointwise nonlinear asymptotics, large-amplitude behavior, arbitrary non-uniformly moving centers, and whether rare late recurrences occur despite zero time-average energy in fixed windows. |
| `O267-4` | `267` | `open` | `packet_267/OPEN.md` | Analyze hard transverse excitations and antipodal-symmetry breaking on the square-torus branch outside the rotational exclusion class, as well as stability under varying torus lattice shape. |
| `O267-5` | `267` | `open` | `packet_267/OPEN.md` | Construct a finite-excess-energy open-plane closure of the triangular lifted support without periodic walls (analogous to open-plane aperture constructions at $`\alpha = 0`$). |
| `O268-1` | `268` | `open` | `packet_268/OPEN.md` | Resolve input-train depletion when train length scales as $`R_{\mathrm{tr}} \sim \delta^{-1}`$ (where output $`\delta^4 R_{\mathrm{tr}}^3`$ catches up with input $`\delta^2 R_{\mathrm{tr}}`$), testing whether independent two-band sign selection survives finite-fraction energy transfer. |
| `O268-2` | `268` | `open` | `packet_268/OPEN.md` | Compute the explicit numerical eigenvalues $`\mu^2`$ and individual spectral weights $`a_\mu^2`$ of $`L_{\mathrm{J}}`$ on the triangular torus verified against the exact sum rule $`\lVert A_{\mathrm{sh}}\rVert^2 = 77.371266019`$. |
| `O268-3` | `268` | `open` | `packet_268/OPEN.md` | Determine asymptotic two-band behavior at fixed $`\alpha > 0`$, where half-shifts still enforce $`\langle\mathbf{q}\rangle = 0`$ but $`J`$ no longer commutes exactly with the full lifted transverse operator, and bound the finite-time persistence radius in $`\alpha`$. |
| `O268-4` | `268` | `open` | `packet_268/OPEN.md` | Determine whether breaking half-shift symmetry or transverse registration converts reference-registered correlation $`\mathcal{C}`$ into net sectional vector Noether charge, and test finite-aperture or open-plane extensions. |
| `O269-1` | `269` | `open` | `packet_269/OPEN.md` | Establish time-uniform control at fixed small $`\varepsilon > 0`$: determine whether the zero-mode component of $`Z`$ or higher-order terms can acquire net axial charge from departing waves by decomposing along a moving holomorphic support. |
| `O269-2` | `269` | `open` | `packet_269/OPEN.md` | Numerically resolve the continuous spectral measure $`d\sigma_{\mathrm{rad}}(\lambda)`$ at finite $`\tau_{\mathrm{p}} > 0`$ to compute the exact finite-duration sign-reversal threshold $`\eta_*(\tau_{\mathrm{p}})`$ and determine the next-order sign right on the threshold. |
| `O269-3` | `269` | `open` | `packet_269/OPEN.md` | Resolve thin-layer charge profiles right on the escaping lightlike fronts individually (where the integrated addition vanishes while internal bipolar cancellation remains possible) and measure transverse vector-charge components on each strip. |
| `O269-4` | `269` | `open` | `packet_269/OPEN.md` | Extend open-plane sectional charge separation to $`\alpha > 0`$, finite longitudinal extent, and closed colour-fibre supports on a homogeneous asymptotic background. |

---
