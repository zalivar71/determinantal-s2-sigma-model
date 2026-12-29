# Study LXXVI

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, Symbol Conventions, and Verification Architecture

All dynamical, variational, spectral, and topological results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (flat signature $`-+++`$, $`c = 1`$) with fixed dimensionless parameter $`\alpha \ge 0`$:

```math
\mathcal{L}_\alpha(N, \partial N) = F_\alpha(1) - F_\alpha(D), \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha} = l_\alpha\sqrt{D} + \beta D, \qquad l_\alpha = \frac{1}{1 + 2\alpha}, \qquad \beta = \alpha l_\alpha \in \bigl[0, \tfrac{1}{2}\bigr),
```

where $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ is a smooth unit-vector field ($`\lvert N\rvert = 1`$) and the tangent-plane determinant on $`T_N S^2`$ is

```math
C = I + \sum_{i=1}^3 N_i N_i^{\mathsf{T}} - N_t N_t^{\mathsf{T}} = G_0 - N_t N_t^{\mathsf{T}}, \qquad D = \det_{\tan}(C) = -\det\bigl(\eta + dN^{\mathsf{T}} dN\bigr) > 0, \qquad A_0 = \det_{\tan}(G_0) = 1 + \sum_{i=1}^3 \lvert N_i\rvert^2 + \lvert B\rvert^2.
```

Setting $`f_D(D) = 2 F'_\alpha(D) = l_\alpha/\sqrt{D} + 2\beta`$ and $`M = f_D(D)\,\mathrm{adj}(C)`$, the canonical momentum, energy density, momentum / energy-flux density, spatial stress tensor, Noether $`SO(3)`$ charge density, spatial angular current, oriented spatial area flux 3-vector, and mixed spacetime area 3-vector are

```math
\Pi = M N_t, \qquad e = \Pi \cdot N_t - \mathcal{L}_\alpha, \qquad S_i = -\Pi \cdot N_i, \qquad T_{ij} = N_i \cdot M N_j + \mathcal{L}_\alpha \delta_{ij},
```

```math
\mathbf{q} = N \times \Pi, \qquad \mathbf{j}_i = -N \times M N_i, \qquad B_i = \tfrac{1}{2}\epsilon_{ijk} N \cdot (N_j \times N_k), \qquad E_i^{\mathrm{ar}} = \mathcal{F}_{ti} = N \cdot (N_t \times N_i),
```

where $`\mathcal{F} = N^* \Omega_{S^2}`$ is the closed pullback area 2-form ($`d\mathcal{F} = 0 \implies \nabla \cdot B = 0,\, \partial_t B + \mathrm{curl}\, E^{\mathrm{ar}} = 0`$), the Euler–Lagrange equation is the $`T_N S^2`$-projection of $`\partial_t \Pi - \partial_i(M N_i) = 0`$, and the exact local conservation laws are $`\partial_t e + \partial_i S_i = 0`$, $`\partial_t S_j + \partial_i T_{ij} = 0`$, and $`\partial_t \mathbf{q} + \partial_i \mathbf{j}_i = 0`$. On the open ellipsoid $`D > 0`$, $`\mathcal{L}_\alpha`$ is strictly convex in $`N_t`$, making the Legendre map $`N_t \mapsto \Pi`$ a global diffeomorphism for every finite $`\alpha \ge 0`$.

To prevent any symbol collision across Sections 1–6, every section-local quantity carries an explicit disambiguated symbol:
- **Global:** $`l_\alpha = (1 + 2\alpha)^{-1}`$, $`\beta = \alpha l_\alpha`$, $`f_D(D) = 2 F'_\alpha(D)`$, total energy $`E = \int e`$, mixed area $`E_i^{\mathrm{ar}} = N \cdot (N_t \times N_i)`$, spatial area $`B_i`$.
- **Section 2 (Package 282):** flat 3-torus scaled by integer $`m`$ (volume $`V`$), zero primary fluxes $`\bar B = 0`$, Hopf invariant $`H = (4\pi)^{-2} \int a_{\mathrm{pot}} \cdot B = m^3 h_0`$ ($`\mathrm{curl}\, a_{\mathrm{pot}} = B`$), uniform comparison rotor speed $`a_{\mathrm{rot}} \in [0, 1)`$ ($`b_{\mathrm{rot}} = 1 - a_{\mathrm{rot}}^2`$, $`q_0 = a_{\mathrm{rot}}(l_\alpha/\sqrt{b_{\mathrm{rot}}} + 2\beta)`$, $`e_0 = a_{\mathrm{rot}} q_0 + F_\alpha(b_{\mathrm{rot}}) - F_\alpha(1)`$), excess work $`W = \int e - V e_0`$, $`M_H = \lvert H\rvert^{3/4}`$, $`X_{\mathrm{grad}} = \sum \lvert V_i\rvert^2`$, $`K_{\mathrm{st}} = f_D(A_0)\,\mathrm{adj}(G_0)`$, $`J v = N \times v`$, spectral weight matrices $`G_{ij} = \langle V_i \cdot K_{\mathrm{st}} V_j\rangle`$ and $`\mathcal{U}_{ij} = \langle J V_i \cdot K_{\mathrm{st}}^{-1} J V_j\rangle`$, mean internal current $`J_x = \langle \mathbf{j}_x\rangle`$, rotation angle $`\theta_{\mathrm{rot}}`$, wavenumber $`k_{\mathrm{rot}}`$, descent constant $`C_{\mathrm{rot}}`$.
- **Section 3 (Package 283):** Bloch wavevector $`k_{\mathrm{bl}} = r n`$, $`b_\mu v = \langle \Omega(v, N_\mu)\rangle`$, $`h_{\mathrm{row}} = -b_0`$, uniformly rotating background $`N = R_{\mathbf{a}}(t) m(x)`$ with $`M_{\mathrm{kin}}, G_{\mathrm{gyr}}, L_{\mathrm{hes}}`$, static weight $`A_{\mathrm{stat}}(r, n) = r^2 h_{\mathrm{row}} L_{\mathrm{hes}}(k_{\mathrm{bl}})^{-1} h_{\mathrm{row}}^*`$, velocity weight $`T_{\mathrm{vel}} = b M_{\mathrm{kin}}^{-1} b^*`$, $`d_{\mathrm{row}} = h_{\mathrm{row}} M_{\mathrm{kin}}^{-1} h_{\mathrm{row}}^*`$; periodic temporal-loop potential $`\Psi_{\mathrm{loop}}`$, cutoff $`\zeta(x/R)`$; traveling equator $`\phi = a_{\mathrm{eq}}(t - z) + p_{\mathrm{ph}}`$, $`u_{\mathrm{lat}} = N_3`$, stiffness ellipsoids $`B_{\mathrm{el}} = I - a_{\mathrm{eq}}^2 e_z e_z^{\mathsf{T}}`$, $`C_{\mathrm{el}} = I - l_\alpha a_{\mathrm{eq}}^2 e_z e_z^{\mathsf{T}}`$, $`\Gamma_{B_{\mathrm{el}}}`$, $`W_D`$, $`\Phi_{\mathrm{el}}`$, combined density $`\mathcal{I}_{\mathrm{comb}} = \Delta q + l_\alpha a_{\mathrm{eq}}(\Delta S_z - a_{\mathrm{eq}}\Delta q)`$.
- **Section 4 (Package 284):** open-space uniform rotor $`0 < a_{\mathrm{rot}} < 1`$, $`b_{\mathrm{rot}} = 1 - a_{\mathrm{rot}}^2`$, $`f_{\mathrm{rot}} = 2 F'_\alpha(b_{\mathrm{rot}})`$, $`q_0 = a_{\mathrm{rot}} f_{\mathrm{rot}}`$, $`\psi = N_1 + i N_2`$, $`u_{\mathrm{lat}} = N_3`$, $`p_{\mathrm{az}} = \mathrm{Im}(\bar\psi\, d\psi)`$, vorticity $`\mathcal{T} = \mathrm{curl}\, p_{\mathrm{az}}/(2\pi) = u_{\mathrm{lat}} B/\pi`$, projected circulation $`v_{\mathrm{proj}}(x, y) = (2\pi)^{-1} \int_{\mathbb{R}} p_{\mathrm{az},z}\,dz`$, selected radius $`R = \sqrt{\lvert P\rvert/(2\pi^2 q_0)}`$, speed $`v_R = \log R/(2 a_{\mathrm{rot}} R)`$, smoothed rescaled vorticity $`J_s(X) = R^2 \mathcal{T}_\ell(R X)`$ (unsmoothed $`J(X) = R^2 \mathcal{T}(R X)`$), trial radius $`A_{\mathrm{ring}}`$, coaxial separation $`d_{\mathrm{pair}}`$, cross-stress flux $`\mathcal{P}_{\mathrm{cross}} = \pi f_{\mathrm{rot}}(1 + \lambda_{\mathrm{prep}}) n_1 n_2 / d_{\mathrm{pair}} + o(d_{\mathrm{pair}}^{-1})`$, exchange branch $`g_{\mathrm{ex}}(p)`$.
- **Section 5 (Package 285):** upper-hemisphere chart $`N = (\mathrm{Re}\, z, \mathrm{Im}\, z, \sqrt{1 - \lvert z\rvert^2})`$, $`r_z = \lvert z\rvert^2`$, $`X_z = dz \cdot d\bar z`$, $`Y_z = dz \cdot dz`$, $`U_z = (dr_z)^2/4`$, $`J_z = (X_z^2 - \lvert Y_z\rvert^2)/4`$, total intensity $`I_{\mathrm{tot}} = \sum_i I_i`$, active spectrum $`\mathcal{S}`$, tetrahedral wavevectors $`k_i/\kappa`$, $`\lvert k_i\rvert = K`$, $`h_{\mathrm{tet}} = 4 K^2/3`$, quartic coupling $`C_{\mathrm{tet}} = -h_{\mathrm{tet}}/2 + (1 + l_\alpha) h_{\mathrm{tet}}^2/4`$, vertex $`G_{\mathrm{vert}}(h_{\mathrm{tet}}; t_{\mathrm{tr}}, u_{\mathrm{tr}})`$, Bloch shift $`q = \varepsilon^m Q + \varepsilon^{2m} V_{\mathrm{tilt}}`$, $`d_{\mathrm{bl}} = \lvert Q\rvert^2/2`$, tilt $`B_{\mathrm{tilt}} = k_1 \cdot V_{\mathrm{tilt}} = -k_2 \cdot V_{\mathrm{tilt}}`$, Krein pencil $`M_{\mathrm{kr}}(\delta)`$, area 1-form $`A_{\mathrm{area}} = \mathrm{Im}(\bar z\, dz)/(1 + \sqrt{1 - \lvert z\rvert^2})`$.

Throughout this monograph, three epistemic tiers are strictly separated:
- **Tier I (Exact Continuum Theorems, Theorems 2.1–5.2):** Every Hopf volume-scaling bound, bounded-barrier release path, spectral-weight sum rule, long-wavelength rotation descent, rotating-background static-sign obstruction, temporal-loop area cost, rank-4 localization criterion, traveling-equator monopole and $`1/r`$ tail exclusion, momentum-selected vortex-ring $`R\log R`$ infimum, translation law, coaxial cross-stress repulsion, pair-exchange concavity, exact tetrahedral travelling-wave existence, $`O(\varepsilon^2)`$ / tilted $`O(\varepsilon^4)`$ and general $`\alpha > 0`$ spectral instability, and Krein-pencil resonant criterion is derived strictly inside unmodified $`\mathcal{L}_\alpha`$ with complete hypotheses and explicit limit orders.
> [Line omitted in this extract.]
- **Tier III (Exclusions, Negative Controls, and `OPEN` Ledger, Section 6 & Table 17):** Every rejected hypothesis, cubic-group zero-stress counterexample, ultraslow-band caveat, FP64 direct-determinant note, slow log-asymptotic caveat, and all `15` open dynamical problems across Packages 282–285 are recorded transparently with verified `packet_282..285/OPEN.md` archive paths inside `PAPER_LXXVI_PRIMARY_INPUTS.zip`.

---

<a id="p282"></a>
## 2. Volume-Scaled Hopf Release, Spectral-Weight Suppression, and Long-Wavelength Rotation Descent (Package 282)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Volume-Scaled $`\lvert H\rvert^{3/4}`$ Hopf Infimum, Omnidirectional Area Floor, and Bounded-Barrier Release Path):**
*Fix an arbitrary lattice shape for a flat 3-torus scaled uniformly by integer $`m \ge 1`$ (volume $`V`$), fix $`\alpha \ge 0`$, an integer Hopf density $`h_0 \neq 0`$, and an average charge density $`q_0 \ge 0`$. Consider all smooth Cauchy data $`(N, \Pi)`$ with $`D > 0`$, zero primary fluxes $`\bar B = 0`$, Hopf invariant $`H = (4\pi)^{-2} \int a_{\mathrm{pot}} \cdot B = m^3 h_0`$ ($`\mathrm{curl}\, a_{\mathrm{pot}} = B`$), zero total momentum $`\int S = 0`$, and $`\int \mathbf{q} = V q_0 e_3`$. Let $`a_{\mathrm{rot}} \in [0, 1)`$ be uniquely determined by $`q_0 = a_{\mathrm{rot}}(l_\alpha/\sqrt{b_{\mathrm{rot}}} + 2\beta)`$ ($`b_{\mathrm{rot}} = 1 - a_{\mathrm{rot}}^2`$), let $`e_0 = a_{\mathrm{rot}} q_0 + F_\alpha(b_{\mathrm{rot}}) - F_\alpha(1)`$ be the energy density of the uniform comparison rotor (not added to the action), and set $`W = \int e - V e_0`$ and $`M_H = \lvert H\rvert^{3/4}`$. Then:*

1. *(Pointwise dual work bound and sharp two-sided $`\lvert H\rvert^{3/4}`$ law.) Testing $`U = a_{\mathrm{rot}}(e_3 \times N)`$ in the strictly convex Legendre dual yields $`D_* = \det(C_0 + G_0 - I) \ge \max\{(c_0 + \lvert B\rvert)^2,\, b_{\mathrm{rot}} + b_{\mathrm{rot}} X_{\mathrm{grad}} + \lvert B\rvert^2 + a_{\mathrm{rot}}^2 N_3^2\}`$ ($`C_0 = I - a_{\mathrm{rot}}^2 (e_3 \times N)(e_3 \times N)^{\mathsf{T}}`$, $`c_0 = \sqrt{\det C_0}`$) and pointwise*

```math
w = e - e_0 - a_{\mathrm{rot}}(q_3 - q_0) \ge F_\alpha(D_*) - F_\alpha(b_{\mathrm{rot}}) \ge l_\alpha \lvert B\rvert + \beta\bigl(\lvert B\rvert^2 + b_{\mathrm{rot}} X_{\mathrm{grad}}\bigr) + \frac{l_\alpha a_{\mathrm{rot}}^2}{2} N_3^2, \qquad \int w = W.
```

   *On the zero-mean subspace, the periodic Biot–Savart kernel of $`\mathrm{curl}(-\Delta)^{-1}`$ decays as $`C/d_{\mathbb{T}^3}(x, 0)^2`$; splitting the Hopf integral at scale $`\delta > 0`$ and noting that longitudinal components of $`B(x)`$ and $`B(y)`$ along any fixed unit vector $`n \in S^2`$ contribute zero to the cross product gives, for **every** $`n \in S^2`$ with $`X_B = \int \lvert B\rvert`$, $`Y_B = \int \lvert B\rvert^2`$, $`X_n = \int \lvert n \times B\rvert`$,*

```math
16\pi^2 \lvert H\rvert \le C\bigl(\delta Y_B + \delta^{-2} X_B X_n\bigr) \implies \lvert H\rvert^3 \le C' Y_B^2 X_B X_n.
```

   *For every fixed $`\alpha > 0`$ and sufficiently large $`m`$, combining this lower bound with a compact Hopf-unit composition of $`s = \lfloor\sqrt{\lvert H\rvert}\rfloor`$ conformal discs inside a ball of radius $`\sqrt{s} = O(m^{3/4})`$ plus $`\lvert H\rvert - s^2 \le 2s`$ unit balls (occupied volume $`O(M_H)`$, bounded gradients, $`\Pi = 0`$ inside the balls, uniform rotor $`\Pi = \chi e_2 V q_0/\int \chi`$ outside) establishes*

```math
c\,\lvert H\rvert^{3/4} \le \inf W \le C\,\lvert H\rvert^{3/4} \qquad (\alpha > 0,\; m \text{ sufficiently large}),
```

   *so the per-volume excess vanishes as $`W/V \asymp V^{-1/4}`$ (while at $`\alpha = 0`$, shrinking a finite set of Hopf balls to radius $`\lambda \downarrow 0`$ gives $`\inf W = 0`$ already on a fixed torus, unattained when $`H \neq 0`$). Furthermore, along **any** sequence with $`W \le C_* M_H`$ at fixed $`\alpha > 0`$, simultaneously*

```math
\int X_{\mathrm{grad}} \le C M_H, \qquad Y_B \le C M_H, \qquad c M_H \le X_n \le X_B \le C M_H \quad (\forall n \in S^2),
```

   *so maintaining $`O(M_H)`$ energy forbids aligning $`B`$ almost parallel to any single axis (and forces support volume $`\ge c M_H`$; existence of a smooth minimizer or single-ball concentration is not claimed).*
2. *(Bounded-barrier smooth release path at exact fixed six integrals.) Let $`(N_{\mathrm{init}}, \Pi_{\mathrm{init}})`$ be any smooth periodic cell repeated $`m`$ times along each axis with $`\bar B = 0`$, $`h_0 \neq 0`$, $`P = 0`$, $`\mathbf{Q} = V q_0 e_3`$, and initial excess density $`w_1 = W_1/V > 0`$. Because $`H \neq 0`$ prevents any non-trivial linear relation $`\partial_v N = e \times N`$ ($`\langle \iota_v(a_{\mathrm{pot}} \wedge \mathcal{F})\rangle = 0`$ forces $`v = 0`$, then $`e = 0`$), the six tangent fields $`T = (-V_i,\, e_a \times N)`$ are linearly independent over constants, giving a strictly positive $`6 \times 6`$ Gram matrix $`M_{ij} = \int T_i \cdot T_j \ge c_L V I`$. Lifting maps with $`\bar B = 0`$ to $`S^3`$ shows any two maps of equal $`H`$ are smoothly homotopic. Choosing a fixed block period $`L`$ with $`w_2(L) < w_1/4`$, sweeping a smooth masked homotopy across half the torus while restoring exact $`(P, \mathbf{Q})`$ via $`\delta\Pi = \sum T_i (M^{-1}\delta)_i`$ (cost $`O_L((1 + r)^2)`$, unneeded at static $`\Pi = 0`$), and iterating on alternating halves with slowly growing $`L'`$ yields for all sufficiently large $`m`$ a continuous smooth path of $`D > 0`$ data preserving $`(H, \bar B = 0, P = 0, \mathbf{Q})`$ identically with*

```math
\max_{t \in [0, 1]} W(t) \le W_1 + C_{\mathrm{start}}, \qquad \frac{W(1)}{V} = o(1),
```

   *where $`C_{\mathrm{start}}`$ is independent of $`m`$ (valid also at $`\alpha = 0`$). This is a barrier bound in initial-data space, not a proof of autonomous constant-energy PDE release or exponential mode growth.*

**Theorem 2.2 (Spectral-Weight Suppression, Non-Stationary Flux Caps, Long-Wavelength Rotation Descent, and Cubic-Group Zero-Stress Counterexample):**
*Under the setting of Theorem 2.1:*

1. *(Exact Parseval sum rules and uniform $`V^{-1/4}`$ suppression.) Define $`K_{\mathrm{st}} = f_D(A_0)\,\mathrm{adj}(G_0)`$, $`J v = N \times v`$, $`G_{ij} = \langle V_i \cdot K_{\mathrm{st}} V_j\rangle`$, and $`\mathcal{U}_{ij} = \langle J V_i \cdot K_{\mathrm{st}}^{-1} J V_j\rangle`$. Since $`J^{\mathsf{T}} K_{\mathrm{st}}^{-1} J = K_{\mathrm{st}}/\det K_{\mathrm{st}}`$ with $`\det K_{\mathrm{st}} = f_D(A_0)^2 A_0 \ge 1`$ and $`\mathrm{tr}\, g \le 4(F_\alpha(A_0) - F_\alpha(1)) \le C_b w`$, every sequence obeying the $`O(M_H)`$ energy bound of Theorem 2.1(1) at fixed $`\alpha > 0`$ satisfies*

```math
c V^{-1/4} I \le \mathcal{U} \le G \le C V^{-1/4} I.
```

   *On any genuine static periodic solution ($`\alpha > 0`$ gives ellipticity and a discrete kinetic-orthonormal Bloch eigenbasis $`L(r n) u_\nu = \omega_\nu^2 K_{\mathrm{st}} u_\nu`$), stripping prefactors from $`\delta\bar S_i = i\omega s_i(u)`$, $`\delta\bar{\mathbf{q}} = -i\omega q(u)`$, and $`\delta\bar B = i r\, n \times b(u)`$ ($`s_i = \langle V_i \cdot K_{\mathrm{st}} u\rangle`$, $`b_i = -\langle J V_i \cdot u\rangle`$) gives exact Parseval identities:*

```math
\sum_\nu s_\nu s_\nu^* = G, \qquad \sum_\nu (n \times b_\nu)(n \times b_\nu)^* = [n]_\times \mathcal{U} [n]_\times^{\mathsf{T}}, \qquad \sum_\nu q_\nu q_\nu^* = \langle (e_a \times N) \cdot K_{\mathrm{st}} (e_b \times N)\rangle_{ab},
```

   *with cross-sums $`(s, b) = 0`$ (at $`\bar B = 0`$), $`(b, q) = 0`$, and $`(s, q) = -\langle \mathbf{j}_i\rangle`$. Thus: (a) on a fixed static period stable on all coverings (giving $`P_0 L_1 P_0 = 0`$), the six translation/rotation zero modes carry the full $`r = 0`$ weight of $`s`$ and $`q`$ (yielding two independent transverse projections of $`s`$ whenever the relaxed acoustic matrix $`P_0(L_2 - L_1 L_0^+ L_1) P_0 > 0`$, without implying strictly two modes or equal speeds) while remaining completely invisible in $`b`$ (requiring three additional zero modes with $`\mathrm{rank}\, b = 3`$ for omnidirectional soft area visibility); and (b) along any volume-released sequence with $`W = O(M_H)`$, the **total** normalized spectral weight of both spatial readouts vanishes uniformly as $`V^{-1/4}`$ in every direction, regardless of extra soft modes or vanishing gaps (a limit on coherent volume-averaged observables, not on local core probes or $`q`$, whose trace stays $`\ge 4\beta`$). Outside stationarity, at $`\mathbf{Q} = 0`$ every smooth history obeys pointwise $`\lvert S\rvert, \lvert B\rvert, \lvert F_{ti}\rvert \le e`$, giving normalized Fourier bounds*

```math
\lvert \widehat{S}\rvert,\; \lvert \widehat{B}\rvert \le \frac{E}{V}, \qquad \lvert \widehat{B}(k, t) - \widehat{B}(k, 0)\rvert \le \lvert k\rvert\lvert t\rvert\,\frac{E}{V},
```

   *while in the nearly empty exterior of the upper construction one can still prepare opposite-sign meridional transport windows (Paper LXXV, Theorem 3.1) reversing $`\Delta Q_{+,3} = \pi\sigma d \varepsilon^2 \int_0^T w(t, d/2)^2\,dt + O_T(\varepsilon^4)`$ at identical $`(H, E, P = 0, \mathbf{Q} = 0)`$.*
2. *(Long-wavelength rotation descent and cubic-group counterexample.) On any static periodic map with $`\Pi = 0`$ (without assuming the Euler–Lagrange equation), let $`J_x = \langle \mathbf{j}_x\rangle = -\langle N \times K_{\mathrm{st}} V_x\rangle`$ along a reciprocal lattice unit direction $`x`$. If $`J_x \neq 0`$, set $`b = -J_x/\lvert J_x\rvert`$, choose unit $`a \perp b`$, and apply on an $`m`$-fold covering ($`m \ge 3`$, $`k_{\mathrm{rot}} = 2\pi/(m L_x)`$) the homotopic target rotation $`N' = R_b(k_{\mathrm{rot}} x) R_a(\theta_{\mathrm{rot}}) R_b(-k_{\mathrm{rot}} x) N`$, which preserves $`H`$, primary fluxes, and $`P = \mathbf{Q} = 0`$. Concavity of $`F_\alpha`$ and exact cancellation of the first harmonic over cells prove*

```math
\frac{E' - E}{V} \le (1 - \cos\theta_{\mathrm{rot}})\bigl(-\lvert J_x\rvert k_{\mathrm{rot}} + C_{\mathrm{rot}} k_{\mathrm{rot}}^2\bigr), \qquad C_{\mathrm{rot}} = \left\langle f_D(A_0)\Bigl(1 + \sum_{i \perp x} \lvert V_i\rvert^2\Bigr)\right\rangle.
```

   *Hence $`J_x \neq 0`$ strictly lowers energy at sufficiently small $`k_{\mathrm{rot}} > 0`$ for every $`\theta_{\mathrm{rot}} \neq 0`$ (and triggers linear exponential instability on any static solution), proving that **static** stability on all coverings requires vanishing of the **entire** mean internal-current matrix $`\langle \mathbf{j}_i\rangle = 0`$ (this test does not apply to rotating solutions). Conversely, placing $`24`$ disjoint Hopf balls related by the proper cubic rotation group $`O \subset SO(3)`$ (trivial stabilizer, constant exterior colour, $`\Pi = 0`$, $`H = \pm 24`$) cancels every first-index mean (including $`\langle \mathbf{j}_i\rangle = 0`$) and, by tuning ball radius at $`\alpha > 0`$ to the internal minimum where the virial trace vanishes, cancels the entire mean stress tensor — yet individual balls still shift freely at zero static cost while collars remain disjoint, proving that zero currents and zero mean stress do **not** certify elastic rigidity.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 1–4)

*Table 1. Periodic degree-`(-2)` Hopf test map on the unit cube ($`n^3`$ midpoint grid, `packet_282/raw/cells.json`, all `6` rows; exact isotropic diagonal components shown, off-diagonals vanish within machine tolerance). At $`n = 32`$, $`\lvert H + 2\rvert \le 1.163 \times 10^{-11}`$, $`\lvert H_{\mathrm{FFT}} + 2\rvert \le 7.867 \times 10^{-12}`$, $`\max\lvert\bar B\rvert \le 2.049 \times 10^{-15}`$, sphere residual $`\le 2.221 \times 10^{-15}`$, and tangency residual $`\le 7.772 \times 10^{-15}`$. This trial slice certifies the algebraic identities and rotation-descent criterion; it is not claimed to be a static PDE solution.*

| $`n`$ | $`\alpha`$ | $`H`$ | $`H_{\mathrm{FFT}}`$ | $`\max\lvert\bar B\rvert`$ | $`\min D`$ | $`\max D`$ | $`E`$ | $`J_{11}`$ | $`p_{\mathrm{str}}`$ | $`G_{11}`$ | $`\mathcal{U}_{11}`$ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `16` | `0` | `-1.999985321` | `-1.9999847427` | `3.2604127731e-15` | `2.2396160285` | `49146.340432` | `41.411843893` | `-0.017265961514` | `-13.96570658` | `27.446137312` | `27.446137312` |
| `16` | `0.003095` | `-1.999985321` | `-1.9999847427` | `3.2604127731e-15` | `2.2396160285` | `49146.340432` | `51.444275839` | `0.14680917465` | `-10.639727981` | `40.804547857` | `19.216643504` |
| `24` | `0` | `-1.9999999867` | `-1.999999989` | `7.996111489e-15` | `1.4964251743` | `52849.173277` | `41.411445024` | `-0.01690353684` | `-13.966149935` | `27.445295089` | `27.445295089` |
| `24` | `0.003095` | `-1.9999999867` | `-1.999999989` | `7.996111489e-15` | `1.4964251743` | `52849.173277` | `51.444152368` | `0.1472064014` | `-10.640077832` | `40.804074536` | `19.215733105` |
| `32` | `0` | `-2` | `-2` | `2.0483289544e-15` | `1.268171923` | `54043.446359` | `41.411429266` | `-0.016873661334` | `-13.966174379` | `27.445254888` | `27.445254888` |
| `32` | `0.003095` | `-2` | `-2` | `2.0483289544e-15` | `1.268171923` | `54043.446359` | `51.444137062` | `0.14723617834` | `-10.640102008` | `40.804035054` | `19.215692607` |

*Table 2. Long-wavelength rotation descent verification at $`\theta_{\mathrm{rot}} = 1/4`$ rad on the periodic Hopf test slice (`packet_282/raw/cells.json`, all `6` rows). For every $`n \in \{16, 24, 32\}`$ and $`\alpha \in \{0, 0.003095\}`$, the exact 4-angle ($`\Delta_4`$) and 8-angle ($`\Delta_8`$) energy increments lie strictly below the analytical Theorem 2.2(2) upper bound and reverse to strictly positive values under opposite orientation $`b \mapsto -b`$ (`Reverse` $`\Delta_8`$). Note that $`J_{11}`$ changes sign between $`\alpha = 0`$ and $`\alpha = 0.003095`$, automatically flipping the optimal descent orientation $`b = -J_x/\lvert J_x\rvert`$.*

| $`n`$ | $`\alpha`$ | $`C_{\mathrm{rot}}`$ | Period $`m`$ | Thm. 2.2(2) Bound | $`\Delta_4`$ | $`\Delta_8`$ | Reverse $`\Delta_8`$ |
|---|---|---|---|---|---|---|---|
| `16` | `0` | `1.6373157118` | `1192` | `-1.415063642e-06` | `-2.5528405448e-06` | `-2.5528405454e-06` | `3.1057876826e-06` |
| `16` | `0.003095` | `2.0113991283` | `173` | `-8.327698938e-05` | `-0.00014732233734` | `-0.00014732233859` | `0.00018419362507` |
| `24` | `0` | `1.6384177093` | `1219` | `-1.3553677864e-06` | `-2.4431894795e-06` | `-2.4431894801e-06` | `2.9739566437e-06` |
| `24` | `0.003095` | `2.0124947562` | `172` | `-8.3684482718e-05` | `-0.00014847110296` | `-0.00014847110445` | `0.00018587440022` |
| `32` | `0` | `1.6384737942` | `1221` | `-1.3505351214e-06` | `-2.4347676343e-06` | `-2.4347676349e-06` | `2.9639466057e-06` |
| `32` | `0.003095` | `2.0125504964` | `172` | `-8.3715986047e-05` | `-0.00014850117385` | `-0.00014850117537` | `0.00018591194177` |

*Table 3. Volume-scaling Hopf assembly arithmetic at $`h_0 = 1`$ (`packet_282/raw/scale.json`, all `9` rows), illustrating $`H = m^3`$, composite disc count $`s = \lfloor\sqrt{H}\rfloor`$, unit-ball remainder $`H - s^2 \le 2s`$, composite ball radius $`\sqrt{s} = O(m^{3/4})`$, and per-volume scaling factor $`M_H/m^3 = m^{-3/4} \to 0`$. Small $`m`$ check the arithmetic; geometric packing inside the $`m`$-torus holds asymptotically.*

| $`m`$ | $`H = m^3`$ | $`s = \lfloor\sqrt{H}\rfloor`$ | Remainder | Radius $`\sqrt{s}`$ | $`M_H / m^3`$ |
|---|---|---|---|---|---|
| `1` | `1` | `1` | `0` | `1` | `1` |
| `2` | `8` | `2` | `4` | `1.4142135624` | `0.5946035575` |
| `3` | `27` | `5` | `2` | `2.2360679775` | `0.43869133765` |
| `4` | `64` | `8` | `0` | `2.8284271247` | `0.35355339059` |
| `8` | `512` | `22` | `28` | `4.6904157598` | `0.21022410381` |
| `16` | `4096` | `64` | `0` | `8` | `0.125` |
| `32` | `32768` | `181` | `7` | `13.453624047` | `0.074325444688` |
| `64` | `262144` | `512` | `0` | `22.627416998` | `0.044194173824` |
| `256` | `16777216` | `4096` | `0` | `64` | `0.015625` |

*Table 4. Pointwise non-stationary flux-bound audit across all `96` kinematic jets (`packet_282/raw/jets.json`: $`\alpha \in \{0, 0.003095\} \times (x, y) \in \{0, 1/3, 2, 5\}^2 \times r \in \{0, 0.5, 0.99\}`$, aggregated into `6` $`(\alpha, r)`$ blocks; all `96` individual rows plus the `24` proper cube rotations of `packet_282/raw/group.json` are independently recomputed in `verify_paper_lxxvi.py`). Every row obeys $`D > 0`$, $`\lvert S\rvert/E \le 0.9762 < 1`$, $`\lvert F_{ti}\rvert/E \le 0.6210 < 1`$, and $`\lvert B\rvert/E \le 1`$ (saturated only at static $`r = 0, \alpha = 0, x = y > 0`$, confirming sharpness of Theorem 2.2(1)).*

| $`\alpha`$ | Speed Ratio $`r`$ | Cases | $`\min D`$ | $`\max E`$ | $`\max(\lvert S\rvert/E)`$ | $`\max(\lvert F_{ti}\rvert/E)`$ | $`\max(\lvert B\rvert/E)`$ |
|---|---|---|---|---|---|---|---|
| `0` | `0` | `16` | `1` | `25` | `0` | `0` | `1` |
| `0` | `0.5` | `16` | `0.75` | `29.022213998` | `0.71681900241` | `0.62078346601` | `0.86140912619` |
| `0` | `0.99` | `16` | `0.0199` | `183.3091133` | `0.97607070421` | `0.13769171722` | `0.13638165364` |
| `0.003095` | `0` | `16` | `1` | `26.92247488` | `0` | `0` | `0.99965834346` |
| `0.003095` | `0.5` | `16` | `0.75` | `31.439781749` | `0.71683010781` | `0.62093728519` | `0.82692735602` |
| `0.003095` | `0.99` | `16` | `0.0199` | `186.29565303` | `0.97618540064` | `0.13548435608` | `0.13419529438` |

---

<a id="p283"></a>
## 3. Longitudinal Static-Sign Obstructions, Temporal-Loop Area Cost, and Traveling-Equator Exclusions (Package 283)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Rotating-Background Spectral Sum Rule, Low-Frequency Longitudinal Leakage, Periodic Temporal-Loop Area Cost, and Rank-4 Localization Criterion):**
*Let the static sign be measured by the subtracted flux of the time-averaged mixed area $`E_i^{\mathrm{ar}} = N \cdot (N_t \times N_i)`$ across large spheres (a testable field observable, not postulated equal to Noether charge). Then:*

1. *(Exact Bloch readout and rotating-background spectral sum rule.) On any smooth spacetime-periodic background, linearizing $`\mathcal{F} = N^*\Omega_{S^2}`$ on Bloch mode $`v e^{i k_{\mathrm{bl}} \cdot x - i\omega t}`$ ($`k_{\mathrm{bl}} = r n`$, $`b_\mu v = \langle \Omega(v, N_\mu)\rangle`$, $`h_{\mathrm{row}} = -b_0`$) yields*

```math
\delta\bar E^{\mathrm{ar}} = -i\omega b v - i k_{\mathrm{bl}} b_0 v, \qquad \delta\bar B = i k_{\mathrm{bl}} \times b v.
```

   *On $`\mathbb{T}^4`$, the constant part of $`\mathcal{F}`$ has vanishing exterior square, so pure spacetime shifts have rank at most $`2`$ (and vanish identically when $`\bar{\mathcal{F}} = 0`$), while target rotations $`e \times N`$ yield exact differentials with zero mean. Now specialize to an exact relatively stationary periodic solution $`N = R_{\mathbf{a}}(t) m(x)`$ with constant angular velocity $`\mathbf{a}`$, $`D > 0`$, and quadratic second-variation equation in the corotating frame*

```math
M_{\mathrm{kin}} \ddot y + G_{\mathrm{gyr}}(k_{\mathrm{bl}}) \dot y + L_{\mathrm{hes}}(k_{\mathrm{bl}}) y = 0, \qquad G_{\mathrm{gyr}}^* = -G_{\mathrm{gyr}}, \qquad \|(y, v)\|_{\mathcal{H}}^2 = \langle y, L_{\mathrm{hes}} y\rangle + \langle v, M_{\mathrm{kin}} v\rangle,
```

   *where $`M_{\mathrm{kin}} = 2 F'_\alpha(D)\,\mathrm{adj}(G_0) - 4 F''_\alpha(D)\bigl(\mathrm{adj}(G_0) U\bigr)\bigl(\mathrm{adj}(G_0) U\bigr)^{\mathsf{T}} > 0`$ (with $`G_0 = I + \sum_{i=1}^3 m_i m_i^{\mathsf{T}}`$ and $`U = \mathbf{a} \times m`$) and $`L_{\mathrm{hes}}(k_{\mathrm{bl}})`$ is uniformly elliptic (guaranteed in the principal symbol by $`\lvert\mathbf{a}\rvert < 1`$), non-negative at $`k_{\mathrm{bl}} = 0`$, and strictly positive at all sufficiently small $`r > 0`$. Then the energy-normalized generator is skew-self-adjoint with compact resolvent and real spectrum $`\{\omega_\nu\}`$, and for $`E_{\mathrm{lin}} = b \dot y + i r n h_{\mathrm{row}} y`$ ($`h_{\mathrm{row}} y = \langle \mathbf{a} \cdot y\rangle`$), $`A_{\mathrm{stat}}(r, n) = r^2 h_{\mathrm{row}} L_{\mathrm{hes}}(k_{\mathrm{bl}})^{-1} h_{\mathrm{row}}^*`$, $`T_{\mathrm{vel}} = b M_{\mathrm{kin}}^{-1} b^*`$, and $`d_{\mathrm{row}} = h_{\mathrm{row}} M_{\mathrm{kin}}^{-1} h_{\mathrm{row}}^*`$, Parseval completeness gives for every cutoff $`\delta > 0`$:*

```math
\sum_\nu E_\nu E_\nu^* = T_{\mathrm{vel}} + A_{\mathrm{stat}} n n^{\mathsf{T}}, \qquad \sum_{\lvert\omega_\nu\rvert > \delta} \lvert i r h_{\mathrm{row}} y_\nu\rvert^2 \le d_{\mathrm{row}}\left(\frac{r}{\delta}\right)^2,
```

```math
\left\|\sum_{\lvert\omega\rvert \le \delta} E_\nu E_\nu^* - \sum_{\lvert\omega\rvert \le \delta} (b v_\nu)(b v_\nu)^* - A_{\mathrm{stat}} n n^{\mathsf{T}}\right\| \le d_{\mathrm{row}}\left(\frac{r}{\delta}\right)^2 + 2\sqrt{\|T_{\mathrm{vel}}\|\, d_{\mathrm{row}}}\,\frac{r}{\delta}.
```

   *Consequently, if $`\liminf_{r \downarrow 0} A_{\mathrm{stat}}(r, n) > 0`$, longitudinal weight **must** appear in the low-frequency free spectrum ($`\delta \to 0, r/\delta \to 0`$) — it cannot remain purely static alongside two purely transverse free waves (which together with $`A_{\mathrm{stat}} > 0`$ force rank $`3`$ of the low-frequency $`E^{\mathrm{ar}}`$ weight matrix; ultraslow $`O(r^2)`$ branches are allowed by the theorem, and mechanical transfer to general non-corotating Floquet pulsations without a proved positive conserved energy is excluded).*
2. *(Exact finite-deformation identity on periodic backgrounds and shell-wise $`L^2`$ temporal-loop area cost.) On any smooth $`T`$-periodic and spatially 3-periodic map $`N_*(t, x)`$ (not even requiring the PDE), $`\overline{E^{\mathrm{ar}}_*} = \epsilon + \nabla\chi(x)`$ with $`\epsilon = \langle E^{\mathrm{ar}}_* \rangle`$ and zero-mean periodic $`\chi`$. Under arbitrary finite exterior target rotations $`R(x)`$, time shifts $`\tau(x)`$, and smooth single-valued spatial shifts $`s(x)`$, $`N_s = R(x) N_*(t + \tau(x), x + s(x))`$ satisfies identically*

```math
\overline{E^{\mathrm{ar}}_s} - \overline{E^{\mathrm{ar}}_*} = \nabla\bigl(\epsilon \cdot s + \chi(x + s) - \chi(x)\bigr).
```

   *For any true $`T`$-periodic exterior field $`N`$ interpolated geodesically from $`N_s`$ via $`N_\lambda`$, the remaining correction is $`\nabla\Psi_{\mathrm{loop}}`$ where $`\Psi_{\mathrm{loop}} = -T^{-1}\int_0^1\!\int_0^T \Omega(\partial_\lambda N_\lambda, \partial_t N_\lambda)\,dt\,d\lambda`$ is the period-averaged area of the strip between temporal loops. If $`\epsilon = 0`$, $`\lvert\nabla s\rvert = o(1)`$, $`\lvert\nabla^2 s\rvert = o(1/\lvert x\rvert)`$ uniformly, and $`\Psi_{\mathrm{loop}} \in L^2`$, then for any smooth radial cutoff $`\zeta`$ ($`1`$ on $`B_1`$, $`0`$ outside $`B_2`$), $`\lim_{R \to \infty} \int \zeta(x/R)\,\mathrm{div}(\overline{E^{\mathrm{ar}}} - \overline{E^{\mathrm{ar}}_*})\,dx = 0`$. Conversely, achieving a non-zero smoothed monopole $`g \neq 0`$ under those geometric hypotheses forces, on every sufficiently large dyadic shell,*

```math
\int_{R < \lvert x\rvert < 2R} \lvert\Psi_{\mathrm{loop}}\rvert^2\,dx \ge \frac{R\,\lvert g\rvert^2}{4\|\Delta\zeta\|_2^2},
```

   *ruling out any background whose normal-to-orbit deformation energy is locally coercive in $`\Psi_{\mathrm{loop}}^2`$ at finite excess energy.*
3. *(Rank-4 criterion for a local static sign without accompanying leading $`B`$.) In any **real** regular long-wavelength soft space $`Z`$ with $`\mathrm{rank}(b) = 3`$ and static asymptotics $`\widehat{E^{\mathrm{ar}}} = i r n h_{\mathrm{row}} y + o(r^{-1})`$, $`\widehat{B} = i r n \times b y + o(r^{-1})`$, demanding both a local $`L^1`$ divergence $`g = \int \mathrm{div}\, E^{\mathrm{ar}} \neq 0`$ ($`\widehat{\rho}(r n) \to g`$ independent of $`n`$) and vanishing leading static spatial area $`r\widehat{B} \to 0`$ forces*

```math
\mathrm{rank}(h_{\mathrm{row}}, b) = 4.
```

   *If $`\mathrm{rank}(h_{\mathrm{row}}, b) \le 3`$ so $`h_{\mathrm{row}} = v^{\mathsf{T}} b`$ with constant real $`v \in \mathbb{R}^3`$, then on the entire plane $`n \perp v`$ one has the quantitative lower bound*

```math
\lvert g\rvert \le \lvert v\rvert \liminf_{r \downarrow 0} r\lvert\widehat{B}(r n)\rvert \qquad (n \perp v),
```

   *even though $`\int_{\partial V} B \cdot n = 0`$ identically. Moreover, for multi-periodic maps $`N = m(\theta)`$ ($`\theta_\lambda = K_{\lambda\mu} x^\mu`$), pure phase shifts remain bounded to rank $`\le 2`$, so rank $`4`$ requires four independent weighted loop-area variations $`b_\mu(V) = \sum_\lambda K_{\lambda\mu} \delta I_\lambda[V]`$ — four periods alone do not suffice.*

**Theorem 3.2 (Traveling Equatorial Rotor: Exact Two-Branch Spectrum, Finite-Budget Monopole Exclusion, and Unconstrained Nonlinear $`1/r`$ Tail Sign-Change Theorem):**
*For any $`0 < a_{\mathrm{eq}} < 1`$ and any finite $`\alpha \ge 0`$, the traveling equatorial rotor $`N = (\sqrt{1 - u_{\mathrm{lat}}^2}\cos\phi, \sqrt{1 - u_{\mathrm{lat}}^2}\sin\phi, u_{\mathrm{lat}})`$ with $`\phi = a_{\mathrm{eq}}(t - z) + p_{\mathrm{ph}}`$ has $`u_{\mathrm{lat}} = p_{\mathrm{ph}} = 0`$ as an exact $`D = 1`$ solution of $`\mathcal{L}_\alpha`$ with zero primary area fluxes and non-zero background $`q = a_{\mathrm{eq}}`$, $`S_z = e = a_{\mathrm{eq}}^2`$. Then:*

1. *(Decoupled quadratic spectrum and forced $`1/R`$ Green response.) Up to a total derivative, the quadratic Lagrangian splits into two linearly stable modes $`\tfrac{1}{2}[w_t^2 - \lvert\nabla w\rvert^2 + d_w(w_t + w_z)^2]`$ with $`(w, d_w) = (u_{\mathrm{lat}}, a_{\mathrm{eq}}^2)`$ and $`(p_{\mathrm{ph}}, l_\alpha a_{\mathrm{eq}}^2)`$, phase speeds*

```math
c_\pm = \frac{d_w \mu \pm \sqrt{1 + d_w - d_w \mu^2}}{1 + d_w} \qquad (\mu = n_z),
```

   *and exact static longitudinal weight $`A_0(n) = a_{\mathrm{eq}}^2/(1 - a_{\mathrm{eq}}^2 \mu^2) > 0`$ (with $`\sum_\pm E_\pm E_\pm^* = \frac{a_{\mathrm{eq}}^2}{1 + a_{\mathrm{eq}}^2} e_z e_z^{\mathsf{T}} + A_0(n) n n^{\mathsf{T}}`$, while $`p_{\mathrm{ph}}`$ is dark in $`\delta E^{\mathrm{ar}}`$). Adding an external compact source $`s`$ to $`-\mathrm{div}(B_{\mathrm{el}}\nabla u_{\mathrm{lat}}) = s`$ ($`B_{\mathrm{el}} = I - a_{\mathrm{eq}}^2 e_z e_z^{\mathsf{T}}`$) yields a $`1/R`$ response $`u_{\mathrm{lat}} \sim (\int s)\Gamma_{B_{\mathrm{el}}}`$ with nonzero spherical flux.*
2. *(Exact finite-budget exclusion of a free monopole.) In the free PDE (no external source $`s`$), suppose outside a ball $`u_{\mathrm{lat}}, p_{\mathrm{ph}}`$ are single-valued, time-periodic (with no extra winding of $`p_{\mathrm{ph}}`$), vanish at infinity with first derivatives, have bounded subtracted integrals $`\int_{\lvert x\rvert < R} \overline{\Delta q}`$ and $`\int_{\lvert x\rvert < R} \overline{\Delta S_z}`$ as $`R \to \infty`$, and satisfy exterior $`\int \overline{\lvert\partial u_{\mathrm{lat}}\rvert^2 + \lvert\partial p_{\mathrm{ph}}\rvert^2} < \infty`$ (which in genuine corotating statics follows automatically from finite subtracted $`E`$ and $`P_z`$ via coercivity of $`e - S_z`$). Because the linear spatial-phase return cancels identically in*

```math
\mathcal{I}_{\mathrm{comb}} = \Delta q + l_\alpha a_{\mathrm{eq}}\bigl(\Delta S_z - a_{\mathrm{eq}}\Delta q\bigr) = -a_{\mathrm{eq}} u_{\mathrm{lat}}^2 + \bigl(1 + l_\alpha a_{\mathrm{eq}}^2\bigr) p_{\mathrm{ph},t} + O\bigl(\lvert\partial u_{\mathrm{lat}}\rvert^2 + \lvert\partial p_{\mathrm{ph}}\rvert^2 + u_{\mathrm{lat}}^2\lvert\partial p_{\mathrm{ph}}\rvert\bigr),
```

   *integrating over space yields $`\int \overline{u_{\mathrm{lat}}^2} < \infty`$, hence $`\Psi = \overline{(a_{\mathrm{eq}} + p_{\mathrm{ph},t}) u_{\mathrm{lat}}} \in L^2`$ (with $`\overline{E^{\mathrm{ar}}} = \nabla\Psi`$), forcing*

```math
\lim_{R \to \infty} \int_{S_R} \overline{E^{\mathrm{ar}}} \cdot n\,dS = 0
```

   *whenever the limit exists (and identically zero smoothed shell limit, for any finite $`\alpha \ge 0`$ and arbitrary strong core).*
3. *(Unconstrained nonlinear $`1/r`$ tail sign-change theorem.) Even after dropping all finite-budget assumptions, suppose outside a ball a corotating stationary free solution admits a homogeneous $`r^{-1}`$ expansion $`u_{\mathrm{lat}} = U_{\mathrm{lat}}(x) + o(r^{-1})`$, $`p_{\mathrm{ph}} = P_{\mathrm{ph}}(x) + o(r^{-1})`$ (two derivatives in order). Because the phase-latitude coupling $`a_{\mathrm{eq}} u_{\mathrm{lat}}^2 p_{\mathrm{ph},z}`$ enters at the exact same $`r^{-3}`$ order as the linear elliptic operators ($`L_{B_{\mathrm{el}}} U_{\mathrm{lat}} + 2 a_{\mathrm{eq}} U_{\mathrm{lat}} P_{\mathrm{ph},z} = 0`$, $`L_{C_{\mathrm{el}}} P_{\mathrm{ph}} = a_{\mathrm{eq}} \partial_z U_{\mathrm{lat}}^2`$), interpolating $`D_s = (1 - s) C_{\mathrm{el}} + s B_{\mathrm{el}}`$ and $`\Phi_{\mathrm{el}} = \int_0^1 W_{D_s}\,ds`$ where for any positive diagonal stiffness $`D = \mathrm{diag}(1, 1, d)`$ one defines $`r_D(x) = \sqrt{x^{\mathsf{T}} D^{-1} x}`$, $`\Gamma_D = (4\pi\sqrt{\det D}\, r_D)^{-1}`$, and $`W_D = -r_D/(8\pi\sqrt{\det D})`$ ($`L_{C_{\mathrm{el}}} \Phi_{\mathrm{el}} = \Gamma_{B_{\mathrm{el}}}`$, $`(W_D)_{zz} = -(x^2 + y^2)/(8\pi d^{3/2} r_D^3) < 0`$) gives, for spherical-shell log coefficient $`[\cdot]`$,*

```math
\bigl[\Gamma_{B_{\mathrm{el}}} P_{\mathrm{ph},z}\bigr] = a_{\mathrm{eq}}\bigl[\Phi_{\mathrm{el},zz} U_{\mathrm{lat}}^2\bigr] < 0 \qquad (U_{\mathrm{lat}} \not\equiv 0).
```

   *In ellipsoid coordinates $`x = B_{\mathrm{el}}^{1/2}\xi`$, $`U_{\mathrm{lat}} = f(\hat\xi)/\lvert\xi\rvert`$ obeys $`-\Delta_{S^2} f + 2 a_{\mathrm{eq}} \lvert\xi\rvert^2 P_{\mathrm{ph},z}(B_{\mathrm{el}}^{1/2}\xi) f = 0`$: if $`f \ge 0`$ were non-trivial, the strong minimum principle would give $`f > 0`$, and dividing by $`f`$ would force $`0 \le \langle \lvert\nabla_{S^2}\log f\rvert^2\rangle = 2 a_{\mathrm{eq}}[\Gamma_{B_{\mathrm{el}}} P_{\mathrm{ph},z}] < 0`$, a contradiction. Therefore **every non-zero leading $`r^{-1}`$ latitude tail must change sign on the sphere**.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 5–8)

*Table 5. Traveling equatorial rotor Hessian finite-difference audit (steps $`10^{-3}, 5 \times 10^{-4}`$), combined density scaling $`R^2 \mathcal{I}_{\mathrm{comb}} \to -a_{\mathrm{eq}}`$ (Theorem 3.2(2)), and 64-vs-32 Gauss–Legendre angular quadrature convergence (`packet_283/raw/helix.json`, all `6` $`(a_{\mathrm{eq}}, \alpha)`$ pairs). Maximum Hessian error shrinks by a factor of $`4`$ to $`\le 1.722 \times 10^{-6}`$ at step $`5 \times 10^{-4}`$, $`R^2\mathcal{I}_{\mathrm{comb}}`$ converges cleanly to $`-a_{\mathrm{eq}}`$ across all $`\alpha`$, and 64-vs-32 angular quadrature difference stays $`\le 1.555 \times 10^{-15}`$.*

| $`a_{\mathrm{eq}}`$ | $`\alpha`$ | Hess. Err. ($`10^{-3}`$) | Hess. Err. ($`5\times 10^{-4}`$) | $`R^2\mathcal{I}`$ ($`R=10`$) | $`R^2\mathcal{I}`$ ($`R=20`$) | $`R^2\mathcal{I}`$ ($`R=40`$) | Ang. Quad. Diff ($`64`$ vs $`32`$) |
|---|---|---|---|---|---|---|---|
| `0.5` | `0` | `2.8125084217e-06` | `7.0327896395e-07` | `-0.48741661683` | `-0.49686930328` | `-0.49921838633` | `4.4408920985e-16` |
| `0.5` | `0.003095` | `2.7952060091e-06` | `6.9895249988e-07` | `-0.48705692804` | `-0.49677906415` | `-0.49919580679` | `4.4408920985e-16` |
| `0.5` | `1` | `9.3749424024e-07` | `2.3444556407e-07` | `-0.44890384513` | `-0.48722287915` | `-0.49680559227` | `3.8857805862e-16` |
| `0.8` | `0` | `6.8880983997e-06` | `1.7219808659e-06` | `-0.79505378431` | `-0.79873009932` | `-0.79968061907` | `1.5543122345e-15` |
| `0.8` | `0.003095` | `6.8457234024e-06` | `1.7113875748e-06` | `-0.79436490421` | `-0.7985578843` | `-0.79963756704` | `1.443289932e-15` |
| `0.8` | `1` | `2.2960334847e-06` | `5.7401279241e-07` | `-0.72258353491` | `-0.78062749357` | `-0.795155875` | `6.6613381478e-16` |

*Table 6. Strict negativity of the ellipsoidal nonlinear tail kernel $`a_{\mathrm{eq}}[\Phi_{\mathrm{el},zz} U_{\mathrm{lat}}^2] < 0`$ (Theorem 3.2(3)) evaluated on trial profiles $`1/r_{B_{\mathrm{el}}}`$ and $`z/r_{B_{\mathrm{el}}}^2`$ (`packet_283/raw/helix.json`, all `18` rows across $`N \in \{16, 32, 64\}`$; these test the kernel sign directly without substituting trial functions as PDE solutions).*

| $`a_{\mathrm{eq}}`$ | $`\alpha`$ | Nodes $`N`$ | RHS ($`1/r_{B_{\mathrm{el}}}`$) | RHS ($`z/r_{B_{\mathrm{el}}}^2`$) |
|---|---|---|---|---|
| `0.5` | `0` | `16` | `-0.22222222222` | `-0.033333333333` |
| `0.5` | `0` | `32` | `-0.22222222222` | `-0.033333333333` |
| `0.5` | `0` | `64` | `-0.22222222222` | `-0.033333333333` |
| `0.5` | `0.003095` | `16` | `-0.22194920342` | `-0.033304071809` |
| `0.5` | `0.003095` | `32` | `-0.22194920342` | `-0.033304071809` |
| `0.5` | `0.003095` | `64` | `-0.22194920342` | `-0.033304071809` |
| `0.5` | `1` | `16` | `-0.19660730704` | `-0.030502570769` |
| `0.5` | `1` | `32` | `-0.19660730704` | `-0.030502570769` |
| `0.5` | `1` | `64` | `-0.19660730704` | `-0.030502570769` |
| `0.8` | `0` | `16` | `-0.74074072142` | `-0.053333370754` |
| `0.8` | `0` | `32` | `-0.74074074074` | `-0.053333333333` |
| `0.8` | `0` | `64` | `-0.74074074074` | `-0.053333333333` |
| `0.8` | `0.003095` | `16` | `-0.73591759845` | `-0.053084895123` |
| `0.8` | `0.003095` | `32` | `-0.7359176168` | `-0.053084858964` |
| `0.8` | `0.003095` | `64` | `-0.7359176168` | `-0.053084858964` |
| `0.8` | `1` | `16` | `-0.44924437983` | `-0.036592986731` |
| `0.8` | `1` | `32` | `-0.44924438227` | `-0.036592979367` |
| `0.8` | `1` | `64` | `-0.44924438227` | `-0.036592979367` |

*Table 7. Exact traveling-equator phase speeds $`c_u^\pm, c_p^\pm`$ and longitudinal mixed-area weight $`n^{\mathsf{T}}(\sum E_\pm E_\pm^*) n`$ at $`\alpha = 0.003095`$ (`packet_283/raw/helix.json`, `8` rows across `4` propagation directions; all `24` rows across $`\alpha \in \{0, 0.003095, 1\}`$ plus the `3` cyclic half-turn matrices of `packet_283/raw/selection.json` are independently verified in `verify_paper_lxxvi.py`).*

| $`a_{\mathrm{eq}}`$ | Direction | $`c_u^-`$ | $`c_u^+`$ | $`c_p^-`$ | $`c_p^+`$ | Longitudinal Weight |
|---|---|---|---|---|---|---|
| `0.5` | `(0, 0, 1)` | `-0.6` | `1` | `-0.60197103941` | `1` | `0.53333333333` |
| `0.5` | `(1, 0, 0)` | `-0.894427191` | `0.894427191` | `-0.8949779437` | `0.8949779437` | `0.25` |
| `0.5` | `(1, 2, -3)` | `-0.99530755636` | `0.67459406606` | `-0.99533515803` | `0.67620201506` | `0.426443769` |
| `0.5` | `(2, -1, 3)` | `-0.67459406606` | `0.99530755636` | `-0.67620201506` | `0.99533515803` | `0.426443769` |
| `0.8` | `(0, 0, 1)` | `-0.21951219512` | `1` | `-0.22244698364` | `1` | `2.1680216802` |
| `0.8` | `(1, 0, 0)` | `-0.78086880944` | `0.78086880944` | `-0.78180783561` | `0.78180783561` | `0.64` |
| `0.8` | `(1, 2, -3)` | `-0.98875060869` | `0.36296818861` | `-0.98881273255` | `0.36538337814` | `1.3382497209` |
| `0.8` | `(2, -1, 3)` | `-0.36296818861` | `0.98875060869` | `-0.36538337814` | `0.98881273255` | `1.3382497209` |

*Table 8. Algebraic 4-mode gyroscopic mixing stress-test of Theorem 3.1(1) ($`M_{\mathrm{kin}} = I`$, $`L_{\mathrm{hes}} = \mathrm{diag}(2r^2, 3r^2, 4r^2, 1 + r^2)`$, skew coupling $`g_{12} = g_{24} = g_{34} = 1`$, $`h_{\mathrm{row}} = (1, -1, 2, 1)`$, $`n = (1, 2, -3)/\sqrt{14}`$; `packet_283/raw/mix.json`, all `4` values of $`r`$). This matrix identity test introduces no new field variables into $`\mathcal{L}_\alpha`$: it verifies the exact Parseval total sum $`A_{\mathrm{stat}}(r) \to 11/6`$, the $`O(r)`$ high-band leakage bound above $`\sqrt{r}`$, and demonstrates explicitly that an ultraslow $`O(r^2)`$ pair retains finite weight $`\to 5/6`$ even when all finite-speed $`O(r)`$ poles are isolated.*

| $`r`$ | $`\omega_1`$ (Ultraslow) | $`\omega_2`$ (Acoustic) | Total Sum | Slow ($`\lvert\omega\rvert\le\sqrt{r}`$) | Ultraslow ($`\lvert\omega\rvert\le r^{3/2}`$) | Leakage ($`\lvert\omega\rvert>\sqrt{r}`$) |
|---|---|---|---|---|---|---|
| `0.1` | `0.023691505207` | `0.1410726318` | `1.8432343234` | `1.7691339558` | `0.76893843437` | `0.07410036759` |
| `0.01` | `0.00024486330057` | `0.014141782119` | `1.8334333233` | `1.8326339727` | `0.83263395267` | `0.00079935066823` |
| `0.001` | `2.4494811696e-06` | `0.0014142132088` | `1.8333343333` | `1.8333263334` | `0.8333263334` | `7.9999350007e-06` |
| `0.0001` | `2.4494896571e-08` | `0.00014142135588` | `1.8333333433` | `1.8333332633` | `0.83333326333` | `7.99999935e-08` |

---

<a id="p284"></a>
## 4. Momentum-Selected Vortex Rings, Translation Law, Coaxial Repulsion, and Barrier-Free Pair Exchange (Package 284)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Sharp $`R\log R`$ Momentum-Selected Vortex-Ring Infimum, Single-Circle Concentration, Distant Winding Readout, and Translation Law):**
*In open $`\mathbb{R}^3`$ with fixed $`0 < a_{\mathrm{rot}} < 1`$, fixed finite $`\alpha \ge 0`$, $`b_{\mathrm{rot}} = 1 - a_{\mathrm{rot}}^2`$, $`f_{\mathrm{rot}} = 2 F'_\alpha(b_{\mathrm{rot}})`$, and $`q_0 = a_{\mathrm{rot}} f_{\mathrm{rot}}`$, consider all smooth Cauchy data $`(N, \Pi)`$ with $`D > 0`$ coinciding identically outside an arbitrary compact set with the uniform equatorial rotor $`(e_1, q_0 e_2)`$, zero total vector excess $`\mathbf{Q} = \int (\mathbf{q} - q_0 e_3) = 0`$, any fixed integer Hopf index $`H`$, and large total momentum $`P = P_z \hat z`$ ($`P_z > 0`$). Set $`w = e - e_\infty - a_{\mathrm{rot}}(q_3 - q_0)`$ ($`W = \int w`$), $`\psi = N_1 + i N_2`$, $`u_{\mathrm{lat}} = N_3`$, $`p_{\mathrm{az}} = \mathrm{Im}(\bar\psi\, d\psi)`$, $`\mathcal{T} = \mathrm{curl}\, p_{\mathrm{az}}/(2\pi) = u_{\mathrm{lat}} B/\pi`$, $`v_{\mathrm{proj}}(x, y) = (2\pi)^{-1}\int_{\mathbb{R}} p_{\mathrm{az},z}\,dz`$, and $`R = \sqrt{\lvert P\rvert/(2\pi^2 q_0)}`$. Then:*

1. *(Pointwise momentum-circulation bound and sharp $`R\log R`$ infimum.) Testing $`Z = a_{\mathrm{rot}} Y`$ and $`Z = a_{\mathrm{rot}} Y \pm \lambda V_i`$ in the global Legendre dual proves pointwise*

```math
\lvert S + q_0 p_{\mathrm{az}}\rvert \le C_a w, \qquad w \ge c_a\bigl(u_{\mathrm{lat}}^2 + \lvert B\rvert + \min(\lvert V\rvert^2, \lvert V\rvert)\bigr), \qquad \left\lvert P + q_0 \int p_{\mathrm{az}}\right\rvert \le C_a W,
```

   *yielding $`\int v_{\mathrm{proj}} = -\pi R^2 + O(W)`$, $`\int \lvert\nabla v_{\mathrm{proj}}\rvert \le C W`$, and $`\int \mathrm{dist}(v_{\mathrm{proj}}, \mathbb{Z}) \le C W`$. On good planes ($`E_t \le (\log R)^{10}`$), covering $`\lvert\psi\rvert \le s`$ by coarea, growing nonzero-degree discs logarithmically up to total radius $`\delta = R/(\log R)^{10}`$, bounding bad planes via exact closure $`1_{\mathrm{bad}} \mathcal{T}\cdot n = \mathrm{div}(g(x\cdot n)\mathcal{T})`$, and maximizing over a finite sphere net proves $`\pi f_{\mathrm{rot}} (\log R)\,\|\mathcal{T}_\ell\|_{L^1(\mathbb{R}^3)} \le W + o(R\log R)`$ ($`\ell = R/(\log R)^4`$). Planar isoperimetry on $`-v_\ell(R x, R y)`$ then establishes the lower bound, matched to exact leading constant by the smooth compactly cut-off ring $`\theta = \arg\bigl((\rho^2 + z^2 - A_{\mathrm{ring}}^2)/(2 A_{\mathrm{ring}}) + i z\bigr)`$ with remote $`\mathbf{Q}`$-compensation and optional distant $`H`$-ball:*

```math
\inf W = \bigl(2\pi^2 f_{\mathrm{rot}} + o(1)\bigr) R\log R, \qquad R = \sqrt{\frac{\lvert P\rvert}{2\pi^2 q_0}} \qquad (\lvert P\rvert \to \infty).
```

   *The leading law holds identically at $`\alpha = 0`$ and for every fixed integer $`H`$ (e.g., $`H = 0`$ and $`H = 1`$; smooth attainment at finite $`P`$ is not claimed, and $`a_{\mathrm{rot}} = 0`$ is outside this regime since $`q_0 = 0`$).*
2. *(Single-circle 3D concentration and distant integer winding readout.) Along every almost-optimal sequence ($`W = (2\pi^2 f_{\mathrm{rot}} + o(1)) R\log R`$), saturation of planar isoperimetry forces $`-v_{\mathrm{proj}}(R x, R y) \to \mathbf{1}_{\{\rho < 1\}}`$ in $`L^1`$ after horizontal translation; applying Stokes' theorem to meridional rectangles and height distribution functions on the smoothed rescaled current $`J_s(X) = R^2 \mathcal{T}_\ell(R X)`$, and choosing a vertical median as the origin $`Z = 0`$, yields*

```math
J_s\, dX \rightharpoonup -e_\theta\, d\mathcal{H}^1\big|_{\rho = 1,\; Z = 0},
```

   *with the positive rescaled energy measure $`w\,dx/(\pi f_{\mathrm{rot}} R\log R)`$ concentrating uniformly on the same unit circle (zero $`o(W)`$ energy outside any fixed relative-width tube). On a fraction $`1 - o(1)`$ of distant meridional rectangular contours $`C`$ at $`\rho_{\mathrm{in}} \in [1/3, 1/2]`$, $`\rho_{\mathrm{out}} \in [3/2, 2]`$, $`Z_- \in [-2, -1]`$, $`Z_+ \in [1, 2]`$, the exact integer circulation $`n(C) = (2\pi)^{-1}\oint_C p_{\mathrm{az}}/(1 - u_{\mathrm{lat}}^2)`$ equals $`+1`$ (flipping to $`-1`$ under $`P \mapsto -P`$, while any contour outside a ball enclosing the compact support has $`n(C) = 0`$: no far-field scalar monopole is produced).*
3. *(Conditional translation law via volume-preserving canonical deformations.) Along any sequence of smooth PDE evolutions of almost-optimal initial data that retain smoothness, $`D > 0`$, and conserved $`(E, P, \mathbf{Q}, H)`$ over bounded rescaled times $`\tau = t v_R/R = O(1)`$ where*

```math
v_R = \frac{2\pi^2 f_{\mathrm{rot}} R\log R}{2\lvert P\rvert} = \frac{\log R}{2 a_{\mathrm{rot}} R},
```

   *pushing all canonical data $`(N, \Pi)`$ forward by a compact divergence-free flow $`R\xi(x/R)`$ preserves $`(\mathbf{Q}, H)`$ with exact first variations $`W'(0) = -\int T_{ij}\, (\partial_{X_j} \xi_i)(x/R)`$, $`P'_j(0) = -\int S_i\, (\partial_{X_j} \xi_i)(x/R)`$ (writing $`\partial_j \xi_i(x/R) \equiv (\partial_{X_j}\xi_i)(x/R)`$) and uniform energy-controlled second remainder $`\lvert W''(s)\rvert \le C_\xi W(0)`$ (valid also at $`\alpha = 0`$). Differentiating the sharp lower bound $`W(s)/W_0^{\mathrm{lead}} \ge \sqrt{\lvert P(s)\rvert/\lvert P\rvert} - o(1)`$ yields the almost-stationarity identity*

```math
\frac{1}{W_0^{\mathrm{lead}}} \int T_{ij}\partial_j \xi_i = \frac{1}{2\lvert P\rvert} \int S_i \partial_z \xi_i + o(1),
```

   *which by exact momentum conservation $`\partial_t S_i + \partial_j T_{ij} = 0`$ proves for $`M_\tau(\xi) = \lvert P\rvert^{-1} \int S(t, x) \cdot \xi(x/R)\,dx`$ that $`\frac{d}{d\tau} M_\tau(\xi) = M_\tau(\partial_z \xi) + o(1)`$ and weak translation of the rescaled circle and energy measure by $`\tau \hat z`$ (conditional on smooth existence up to $`t \sim R^2/\log R`$, which remains open).*

**Theorem 4.2 (Mesoscopic Coaxial Cross-Stress Repulsion vs. Barrier-Free Pair Momentum Exchange):**
*Consider two coaxial smooth rings of the explicit Theorem 4.1(1) family with equal trial radius $`A_{\mathrm{ring}}`$, axial centers $`\pm d_{\mathrm{pair}}/2`$ ($`1 \ll d_{\mathrm{pair}} \ll A_{\mathrm{ring}}`$), and phase windings $`n_1, n_2 \in \{\pm 1\}`$ combined as a single smooth $`S^2`$ map (with optional remote $`H`$-ball):*

1. *(Logarithmic cross work and exact Cauchy-slice cross-stress repulsion.) Under either common angular rate ($`U = a_{\mathrm{rot}} Y`$, $`\lambda_{\mathrm{prep}} = 1`$) or common canonical momentum density ($`\Pi = q_0 Y`$, $`\lambda_{\mathrm{prep}} = f_{\mathrm{rot}} / (f_{\mathrm{rot}} - 2 a_{\mathrm{rot}}^2 f'_{\mathrm{rot}})`$ where $`f'_{\mathrm{rot}} = 2 F''_\alpha(b_{\mathrm{rot}})`$), total excess work obeys*

```math
W_{\mathrm{pair}} = 2\pi^2 f_{\mathrm{rot}} A_{\mathrm{ring}}\Bigl[\bigl(n_1^2 + n_2^2\bigr)\log A_{\mathrm{ring}} + 2 n_1 n_2 \log\Bigl(\frac{A_{\mathrm{ring}}}{d_{\mathrm{pair}}}\Bigr)\Bigr] + O(A_{\mathrm{ring}}),
```

   *and the exact subtracted cross-stress axial momentum flux per unit length across a toroidal tube of cross-sectional radius $`s = \sqrt{d_{\mathrm{pair}}}`$ around the upper filament ($`\mathcal{P}_{\mathrm{cross}} = -(2\pi A_{\mathrm{ring}})^{-1}\int_{\partial\mathcal{V}} (T_{zj}^{12} - T_{zj}^1 - T_{zj}^2 + T_{zj}^\infty)\nu_j\,dS`$) evaluates on the Cauchy slice to*

```math
\mathcal{P}_{\mathrm{cross}} = \frac{\pi f_{\mathrm{rot}}\bigl(1 + \lambda_{\mathrm{prep}}\bigr)\, n_1 n_2}{d_{\mathrm{pair}}} + o\bigl(d_{\mathrm{pair}}^{-1}\bigr).
```

   *Like-sign rings ($`n_1 n_2 = +1`$) experience an **outward (repulsive)** initial axial momentum flux, whereas opposite-sign rings ($`n_1 n_2 = -1`$) experience an **inward (attractive)** flux. Notice that the second preparation changes the prefactor through scalar-pressure relaxation despite identical leading budgets, and this mesoscopic Cauchy-slice flux ($`1 \ll d_{\mathrm{pair}} \ll A_{\mathrm{ring}}`$) does **not** prove subsequent filament acceleration or a far-field $`d_{\mathrm{pair}} \gg A_{\mathrm{ring}}`$ static force law.*
2. *(Concavity of the single-ring branch and zero-positive-barrier pair exchange.) For the explicit compensated single-ring family $`w(A_{\mathrm{ring}}) = c A_{\mathrm{ring}}\log A_{\mathrm{ring}} + c_1 A_{\mathrm{ring}} + O(1)`$, $`p(A_{\mathrm{ring}}) = d A_{\mathrm{ring}}^2 + O(\log A_{\mathrm{ring}})`$ ($`c = 2\pi^2 f_{\mathrm{rot}}`$, $`d = 2\pi^2 q_0`$, two logarithmic derivatives preserved), the branch energy $`g_{\mathrm{ex}}(p) = w(A_{\mathrm{ring}}(p))`$ satisfies for sufficiently large $`p`$*

```math
g'_{\mathrm{ex}}(p) = \frac{\log A_{\mathrm{ring}} + O(1)}{2 a_{\mathrm{rot}} A_{\mathrm{ring}}} > 0, \qquad g''_{\mathrm{ex}}(p) = \frac{-2 c d \log A_{\mathrm{ring}} + O(1)}{(2 d A_{\mathrm{ring}} + o(A_{\mathrm{ring}}))^3} < 0.
```

   *Consequently, for two well-separated identical copies $`(p, p)`$ in open space, shifting momenta to $`(p + x, p - x)`$ strictly lowers $`g_{\mathrm{ex}}(p + x) + g_{\mathrm{ex}}(p - x)`$ (with negative exchange curvature $`2 g''_{\mathrm{ex}}(p) < 0`$, reaching $`W_{\mathrm{one}}/W_{\mathrm{two}} \to 1/\sqrt{2}`$) down to a fixed bounded threshold $`p_*`$, after which the smaller ring contracts smoothly via southern stereographic projection to vacuum while the saved work is absorbed either freely or into two remote opposite-charge $`\Pi`$-spots so that **all** global integrals $`(E, P, \mathbf{Q}, H)`$ remain exact along the entire path with **zero positive energy barrier** (and similarly an opposite pair $`(p, -p)`$ at $`P = 0`$ contracts both rings to vacuum). This is a continuous path in open-space data; causal real-time transfer speed and barriers on other possible extremal branches remain open.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 9–12)

*Table 9. Smooth compact vortex-ring benchmark integrals at fine panel order $`n = 24`$ (`packet_284/raw/ring.json`, `16` rows across $`a_{\mathrm{rot}} \in \{0.5, 0.8\}`$, $`\alpha \in \{0, 0.003095\}`$, $`A_{\mathrm{ring}} \in \{16, 64, 256, 1024\}`$; all `32` rows including $`n = 12`$ are independently recomputed in `verify_paper_lxxvi.py`). Normalized $`W`$, $`P_z`$, and signed area are divided by $`2\pi^2 f_{\mathrm{rot}} A_{\mathrm{ring}}\log A_{\mathrm{ring}}`$, $`2\pi^2 q_0 A_{\mathrm{ring}}^2`$, and $`2\pi^2 A_{\mathrm{ring}}^2`$ respectively; note the honest slow $`O(1/\log A_{\mathrm{ring}})`$ convergence of normalized $`W`$ due to the $`O(A_{\mathrm{ring}})`$ subleading core/cutoff term.*

| $`a_{\mathrm{rot}}`$ | $`\alpha`$ | $`A_{\mathrm{ring}}`$ | $`\min D`$ | Excess $`Q_3`$ | Norm. $`W`$ | Norm. $`P_z`$ | Norm. Area |
|---|---|---|---|---|---|---|---|
| `0.5` | `0` | `16` | `0.75` | `-984.85490119` | `2.1787210078` | `0.97378232652` | `0.99933221446` |
| `0.5` | `0` | `64` | `0.75` | `-5331.0168446` | `1.7897540628` | `0.99809395643` | `0.9999582634` |
| `0.5` | `0` | `256` | `0.75` | `-26728.087084` | `1.5925049174` | `0.99986659896` | `0.99999739146` |
| `0.5` | `0` | `1024` | `0.75` | `-128485.8473` | `1.4740134176` | `0.99999078038` | `0.99999983697` |
| `0.5` | `0.003095` | `16` | `0.75` | `-976.54520941` | `2.1849468741` | `0.9738631793` | `0.99933221446` |
| `0.5` | `0.003095` | `64` | `0.75` | `-5289.2170831` | `1.7938867527` | `0.99810043574` | `0.9999582634` |
| `0.5` | `0.003095` | `256` | `0.75` | `-26527.642944` | `1.5956035714` | `0.99986708002` | `0.99999739146` |
| `0.5` | `0.003095` | `1024` | `0.75` | `-127551.35231` | `1.4764922975` | `0.99999081515` | `0.99999983697` |
| `0.8` | `0` | `16` | `0.36` | `-4434.1047996` | `1.9446069507` | `0.95099229188` | `0.99933221446` |
| `0.8` | `0` | `64` | `0.36` | `-24637.490239` | `1.6373190286` | `0.99629450647` | `0.9999582634` |
| `0.8` | `0` | `256` | `0.36` | `-124608.96732` | `1.4783642188` | `0.99973828615` | `0.99999739146` |
| `0.8` | `0` | `1024` | `0.36` | `-602246.27165` | `1.3827101882` | `0.99998180376` | `0.99999983697` |
| `0.8` | `0.003095` | `16` | `0.36` | `-4403.2250335` | `1.949190719` | `0.95113272922` | `0.99933221446` |
| `0.8` | `0.003095` | `64` | `0.36` | `-24471.51634` | `1.6403489882` | `0.99630566126` | `0.9999582634` |
| `0.8` | `0.003095` | `256` | `0.36` | `-123784.75881` | `1.4806354026` | `0.99973909478` | `0.99999739146` |
| `0.8` | `0.003095` | `1024` | `0.36` | `-598310.80438` | `1.3845270707` | `0.9999818611` | `0.99999983697` |

*Table 10. Cross-grid convergence ($`n = 12`$ vs $`n = 24`$, maximum over all four $`(a_{\mathrm{rot}}, \alpha)`$ pairs) and fine-grid discrete logarithmic slope $`\bigl[W(A)/A - W(A/4)/(A/4)\bigr]/\bigl(2\pi^2 f_{\mathrm{rot}}\log 4\bigr)`$ (`packet_284/raw/ring.json`, all `4` radii). At $`A_{\mathrm{ring}} = 1024`$, cross-grid discrepancies stay $`\le 3.150 \times 10^{-7}`$ (`W`), $`\le 8.836 \times 10^{-11}`$ (`P`), and $`\le 9.674 \times 10^{-11}`$ (`Area`), while the discrete log-slope matches the exact Theorem 4.1(1) coefficient $`2\pi^2 f_{\mathrm{rot}}`$ to within $`\le 9.407 \times 10^{-5}`$.*

| $`A_{\mathrm{ring}}`$ | $`\max\lvert\Delta W_{\mathrm{norm}}\rvert`$ | $`\max\lvert\Delta P_{\mathrm{norm}}\rvert`$ | $`\max\lvert\Delta \mathrm{Area}_{\mathrm{norm}}\rvert`$ | Max Log-Slope Err. ($`n=24`$) |
|---|---|---|---|---|
| `16` | `8.1314034128e-07` | `4.3851272724e-08` | `9.7178820546e-11` | `—` |
| `64` | `5.2597341194e-07` | `2.6568872658e-09` | `9.6765151447e-11` | `0.022743184421` |
| `256` | `3.9372305638e-07` | `7.5391248799e-11` | `9.6738950184e-11` | `0.0014997894563` |
| `1024` | `3.1493984687e-07` | `8.8352658523e-11` | `9.6737617916e-11` | `9.4065757994e-05` |

*Table 11. Exact Cauchy-slice coaxial cross-stress momentum flux per unit length across the $`\sqrt{d_{\mathrm{pair}}}`$-torus at $`A_{\mathrm{ring}} = d_{\mathrm{pair}}^2`$ and fine angular resolution $`n = 64`$ (`packet_284/raw/force.json`, `32` combined rows summarizing all `128` stored rows across $`n \in \{32, 64\}`$ and $`n_2 \in \{+1, -1\}`$). Like-sign (`++`) fluxes are strictly positive (repulsive) and opposite-sign (`+-`) strictly negative (attractive) across every row; ratios to Theorem 4.2(1)'s $`\pi f_{\mathrm{rot}}(1 + \lambda_{\mathrm{prep}})/d_{\mathrm{pair}}`$ converge cleanly toward $`1`$ for both `rate` and `momentum` preparations, with 32-vs-64 grid discrepancy $`\max_{n_2 \in \{\pm 1\}} \lvert \mathcal{P}_{64} - \mathcal{P}_{32}\rvert / \mathcal{P}_{\mathrm{lead}}`$ computed directly from `force.json` staying $`\le 1.553 \times 10^{-12}`$ overall and $`\le 1.013 \times 10^{-13}`$ at $`d_{\mathrm{pair}} = 512`$ (strictly bounding both unrounded-difference and quotient-difference formulas).*

| $`a_{\mathrm{rot}}`$ | $`\alpha`$ | $`d_{\mathrm{pair}}`$ | Prep. | Cross Flux $`++`$ | Cross Flux $`+-`$ | Ratio $`++`$ | Ratio $`+-`$ | Max Grid $`\Delta`$ |
|---|---|---|---|---|---|---|---|---|
| `0.5` | `0` | `8` | `rate` | `0.83192923446` | `-0.82405853015` | `0.9173332518` | `0.90865455838` | `2.1276527656e-13` |
| `0.5` | `0` | `8` | `momentum` | `0.74083463055` | `-0.73788164442` | `0.93358523097` | `0.92986393593` | `1.4522463066e-13` |
| `0.5` | `0` | `32` | `rate` | `0.2220185347` | `-0.22187600272` | `0.97924186799` | `0.97861321198` | `9.7935685414e-16` |
| `0.5` | `0` | `32` | `momentum` | `0.19523899775` | `-0.19518537567` | `0.98414538032` | `0.98387508635` | `9.7935685414e-16` |
| `0.5` | `0` | `128` | `rate` | `0.056386299121` | `-0.056384011248` | `0.99479667237` | `0.99475630851` | `9.5487293279e-15` |
| `0.5` | `0` | `128` | `momentum` | `0.049401636983` | `-0.049400778225` | `0.99607954103` | `0.99606222599` | `9.6536604194e-15` |
| `0.5` | `0` | `512` | `rate` | `0.0141518611` | `-0.014151825133` | `0.99869823336` | `0.99869569523` | `1.7873262588e-14` |
| `0.5` | `0` | `512` | `momentum` | `0.012386899687` | `-0.012386886196` | `0.99902255134` | `0.99902146331` | `1.0129348034e-13` |
| `0.5` | `0.003095` | `8` | `rate` | `0.83162184687` | `-0.8237995625` | `0.9177507195` | `0.90911830185` | `2.1171557667e-13` |
| `0.5` | `0.003095` | `8` | `momentum` | `0.74091844` | `-0.73800674539` | `0.9339267671` | `0.93025657969` | `1.4484149499e-13` |
| `0.5` | `0.003095` | `32` | `rate` | `0.22186031707` | `-0.22171866193` | `0.97935121059` | `0.97872590664` | `7.3512353012e-16` |
| `0.5` | `0.003095` | `32` | `momentum` | `0.19520718072` | `-0.19515425699` | `0.98423362878` | `0.98396678758` | `2.7988694684e-15` |
| `0.5` | `0.003095` | `128` | `rate` | `0.056341392146` | `-0.056339118348` | `0.99482433511` | `0.99478418647` | `1.0046688245e-14` |
| `0.5` | `0.003095` | `128` | `momentum` | `0.049390261194` | `-0.049389413479` | `0.99610179957` | `0.99608470287` | `7.976777985e-15` |
| `0.5` | `0.003095` | `512` | `rate` | `0.014140295327` | `-0.014140259583` | `0.99870516944` | `0.99870264484` | `1.7642964723e-14` |
| `0.5` | `0.003095` | `512` | `momentum` | `0.012383839739` | `-0.012383826421` | `0.99902812831` | `0.99902705396` | `7.6129249541e-14` |
| `0.8` | `0` | `8` | `rate` | `1.1146512791` | `-1.0965359138` | `0.85153085232` | `0.83769173262` | `1.5522803141e-12` |
| `0.8` | `0` | `8` | `momentum` | `0.82808086877` | `-0.83144346088` | `0.93030468385` | `0.9340823767` | `2.0792096682e-13` |
| `0.8` | `0` | `32` | `rate` | `0.31364427858` | `-0.31324421676` | `0.95842631632` | `0.95720381745` | `5.0888874903e-16` |
| `0.8` | `0` | `32` | `momentum` | `0.21894967722` | `-0.21899622625` | `0.98391313178` | `0.98412231321` | `1.1225487111e-15` |
| `0.8` | `0` | `128` | `rate` | `0.080934232291` | `-0.080927468806` | `0.98926718473` | `0.98918451397` | `3.0533324942e-15` |
| `0.8` | `0` | `128` | `momentum` | `0.05541343745` | `-0.05541414328` | `0.99606465701` | `0.9960773444` | `1.0477121304e-14` |
| `0.8` | `0` | `512` | `rate` | `0.020397746382` | `-0.020397638688` | `0.99729474497` | `0.99728947957` | `1.5266662471e-14` |
| `0.8` | `0` | `512` | `momentum` | `0.013894485015` | `-0.013894495964` | `0.99902161553` | `0.99902240278` | `6.4234731802e-14` |
| `0.8` | `0.003095` | `8` | `rate` | `1.1126046083` | `-1.0946006872` | `0.85206404274` | `0.83827613134` | `1.5464168006e-12` |
| `0.8` | `0.003095` | `8` | `momentum` | `0.8267327187` | `-0.83011598554` | `0.9304966017` | `0.93430450507` | `2.0742828834e-13` |
| `0.8` | `0.003095` | `32` | `rate` | `0.31292238674` | `-0.31252478607` | `0.95857921827` | `0.95736124297` | `3.4009606348e-16` |
| `0.8` | `0.003095` | `32` | `momentum` | `0.21855917136` | `-0.21860608696` | `0.9839628292` | `0.98417404527` | `6.2478400103e-16` |
| `0.8` | `0.003095` | `128` | `rate` | `0.080738308404` | `-0.080731586527` | `0.989306842` | `0.98922447715` | `3.0608645713e-15` |
| `0.8` | `0.003095` | `128` | `momentum` | `0.05531250798` | `-0.055313219656` | `0.99607719966` | `0.99609001565` | `2.3741792039e-14` |
| `0.8` | `0.003095` | `512` | `rate` | `0.020347756426` | `-0.020347649395` | `0.99730475158` | `0.99729950566` | `1.564441892e-14` |
| `0.8` | `0.003095` | `512` | `momentum` | `0.013869046735` | `-0.013869057776` | `0.99902475864` | `0.99902555394` | `6.2353443303e-14` |

*Table 12. Pointwise shear-deformation Hamiltonian derivative identity $`W'(0) = -T_{12}`$ (Theorem 4.1(3)) at fixed canonical momentum $`\Pi`$ (`packet_284/raw/jets.json`, all `8` rows across two gradient matrices, two velocities, and $`\alpha \in \{0, 0.003095\}`$). Central finite-difference errors shrink by a factor of $`4`$ from $`\le 2.599 \times 10^{-8}`$ at step $`10^{-3}`$ to $`\le 6.498 \times 10^{-9}`$ at step $`5 \times 10^{-4}`$.*

| Jet $`i`$ | Vel. $`j`$ | $`\alpha`$ | $`D`$ | Shear $`T_{12}`$ | Norm. Err. ($`10^{-3}`$) | Norm. Err. ($`5\times 10^{-4}`$) |
|---|---|---|---|---|---|---|
| `0` | `0` | `0` | `19.57` | `1.1257291965` | `1.8536766214e-08` | `4.6349292504e-09` |
| `0` | `0` | `0.003095` | `19.57` | `1.1494403606` | `1.8037438675e-08` | `4.5098838042e-09` |
| `0` | `1` | `0` | `16.57` | `1.0317822117` | `2.5987081554e-08` | `6.4974786817e-09` |
| `0` | `1` | `0.003095` | `16.57` | `1.0512728328` | `2.5618538423e-08` | `6.4047311309e-09` |
| `1` | `0` | `0` | `1.0448` | `-0.022892819046` | `4.7325632302e-10` | `1.1824863311e-10` |
| `1` | `0` | `0.003095` | `1.0448` | `-0.022895939182` | `4.7093251521e-10` | `1.175068931e-10` |
| `1` | `1` | `0` | `0.5048` | `-0.0067558743588` | `6.5187988688e-11` | `1.6504709058e-11` |
| `1` | `1` | `0.003095` | `0.5048` | `-0.006743841977` | `6.1777573508e-11` | `1.5314739928e-11` |

---

<a id="p285"></a>
## 5. Exact Four-Ray Tetrahedral Branches, Travelling-Ray Spectral Instabilities, and Two-Component Area Visibility (Package 285)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Exact Four-Ray Tetrahedral Branches, Generic $`O(\varepsilon^2)`$ / Tilted $`O(\varepsilon^4)`$ Instability, General Non-Collinear $`\alpha > 0`$ Instability, and Two-Component Area Visibility):**
*In the upper-hemisphere chart $`N = (\mathrm{Re}\, z, \mathrm{Im}\, z, \sqrt{1 - \lvert z\rvert^2})`$ with $`r_z = \lvert z\rvert^2`$, $`X_z = dz \cdot d\bar z`$, $`Y_z = dz \cdot dz`$, $`U_z = (dr_z)^2/4`$, $`J_z = (X_z^2 - \lvert Y_z\rvert^2)/4`$ (Lorentzian inner products), the exact determinant is $`D = 1 + X_z + (U_z + J_z)/(1 - r_z)`$, giving homogeneous expansion*

```math
L_2 = -\frac{X_z}{2}, \qquad L_4 = -\frac{U_z}{2} + \frac{\lvert Y_z\rvert^2}{8} - \frac{1 - l_\alpha}{8} X_z^2, \qquad L_6 = -\frac{r_z(U_z + J_z)}{2} + \frac{l_\alpha X_z(U_z + J_z)}{4} - \frac{l_\alpha X_z^3}{16}.
```

*Then:*

1. *(Exact four-ray tetrahedral travelling-wave branch.) On a flat 3-torus of period $`2\pi/\kappa`$, take the four regular tetrahedral wavevectors $`k_i/\kappa \in \{(1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1)\}`$ ($`\lvert k_i\rvert = K > 0`$, $`h_{\mathrm{tet}} = K^2 - k_i \cdot k_j = 4 K^2/3`$). In the closed Fourier coset $`k_1 + \Lambda`$ (where $`\Lambda`$ is generated by vertex differences), only the four vertices lie on the sphere $`\lvert k\rvert = K`$, so the complement operator is invertible ($`H^s \to H^{s-2}`$, $`s = 6`$). By the implicit function theorem, for every fixed $`\alpha \ge 0`$, every fixed $`K > 0`$, arbitrary four phases, and all sufficiently small $`\varepsilon > 0`$, there is a unique smooth exact uniformly rotating solution $`z = e^{-i\omega t} Z(x)`$ ($`D = 1 + O(\varepsilon^2) > 0`$, $`Z = \varepsilon\sum_i e^{i k_i \cdot x} + O(\varepsilon^3)`$) with identically zero mean energy flux, isotropic mean spatial stress, non-zero axial charge $`\langle N \times \Pi\rangle = -4 K \varepsilon^2 e_3 + O(\varepsilon^4)`$, energy $`\langle e\rangle = 4 K^2 \varepsilon^2 + O(\varepsilon^4)`$, zero primary area fluxes and $`H = 0`$, and reduced quartic action*

```math
L_{\mathrm{red}} = \frac{1}{2}\bigl(\omega^2 - K^2\bigr) I_{\mathrm{tot}} + C_{\mathrm{tet}} \sum_{i < j} I_i I_j + O\bigl(\lvert\omega - K\rvert I_{\mathrm{tot}}^2 + I_{\mathrm{tot}}^3\bigr), \qquad I_{\mathrm{tot}} = \sum_{i=1}^4 I_i, \qquad C_{\mathrm{tet}} = -\frac{h_{\mathrm{tet}}}{2} + \frac{1 + l_\alpha}{4} h_{\mathrm{tet}}^2, \qquad \omega = K - \frac{3 C_{\mathrm{tet}} \varepsilon^2}{K} + O(\varepsilon^4).
```

2. *(Unconditional spectral instability on large coverings for every fixed $`\alpha \ge 0`$ and $`K > 0`$, including exact $`O(\varepsilon^4)`$ tilted instability at $`l_\alpha = h_{\mathrm{tet}} = 1`$.) Complexifying Bloch perturbations $`e^{i q \cdot x - i\Omega t}`$ in the corotating frame and Schur-eliminating the gapped complement yields the exact reduced 8-mode pencil; taking $`q = \varepsilon^m Q + \varepsilon^{2m} V_{\mathrm{tilt}}`$ ($`Q \parallel b \perp k_1, k_2`$, $`d_{\mathrm{bl}} = \lvert Q\rvert^2/2 > 0`$, $`\Omega = \varepsilon^{2m} s`$) detunes vertices $`3, 4`$ and gives for $`x_i = u_i + v_i`$ ($`i = 1, 2`$):*

```math
\bigl(K s - k_i \cdot V_{\mathrm{tilt}}\bigr)^2 x_i = d_{\mathrm{bl}}^2 x_i - 2 d_{\mathrm{bl}} \sum_{j=1,2} M_{ij} x_j.
```

   - *Generic case ($`C_{\mathrm{tet}} \neq 0`$, $`m = 1, V_{\mathrm{tilt}} = 0`$): $`M_{ii} = 0, M_{12} = M_{21} = C_{\mathrm{tet}}`$ gives $`(K s)^2 = d_{\mathrm{bl}}(d_{\mathrm{bl}} \mp 2 C_{\mathrm{tet}})`$, producing strict growth for $`0 < d_{\mathrm{bl}} < 2\lvert C_{\mathrm{tet}}\rvert`$ with peak rate $`\varepsilon^2 \lvert C_{\mathrm{tet}}\rvert/K + o(\varepsilon^2)`$.*
   - *Exceptional $`C_{\mathrm{tet}} = 0`$ at $`\alpha > 0`$: turning the pair on the resonance circle ($`k_3 = k_1 + q_*`$, $`k_4 = k_2 - q_*`$, $`t_{\mathrm{tr}} + u_{\mathrm{tr}} = h_{\mathrm{tet}}`$) yields the exact four-wave vertex*

```math
G_{\mathrm{vert}}(h_{\mathrm{tet}}; t_{\mathrm{tr}}, u_{\mathrm{tr}}) = -\frac{h_{\mathrm{tet}}}{2} + \frac{h_{\mathrm{tet}}^2}{2} - \frac{1 - l_\alpha}{4}\bigl(t_{\mathrm{tr}}^2 + u_{\mathrm{tr}}^2\bigr) = C_{\mathrm{tet}}(h_{\mathrm{tet}}) + \frac{1 - l_\alpha}{2} t_{\mathrm{tr}} u_{\mathrm{tr}} \neq 0,
```

*giving $`O(\varepsilon^2)`$ growth at every internal turning angle away from finitely many accidental lattice-resonance crossings (in particular for every sufficiently small fixed non-zero turning angle, followed by $`\varepsilon \downarrow 0`$; on a general lattice where $`Z`$ and $`\bar Z`$ share Fourier classes, the unequal-length ellipsoid reduction of part (3) below applies).*
   - *Exceptional pure-root point ($`\alpha = 0, l_\alpha = h_{\mathrm{tet}} = 1, K = \sqrt{3}/2, C_{\mathrm{tet}} = 0`$, $`m = 2`$): bare $`\langle L_6\rangle = -\tfrac{1}{4}\sum_{j \neq m} I_j^2 I_m`$ receives exact half-amplitude compensation from eliminating the 12 hard harmonics $`2 k_j - k_m`$ (while all 3-distinct-index harmonics cancel identically), yielding*

```math
L_{\mathrm{red},6} = -\frac{1}{8}\sum_{j \neq m} I_j^2 I_m, \qquad \omega = K + \frac{9\varepsilon^4}{8 K} + O(\varepsilon^6), \qquad M_{11} = M_{22} = -\frac{3}{4}, \qquad M_{12} = M_{21} = -\frac{1}{2}.
```

*At $`V_{\mathrm{tilt}} = 0`$ both roots $`s^2`$ are strictly positive, yet tilting $`q`$ by an $`O(\varepsilon^2)`$ angle with $`k_1 \cdot V_{\mathrm{tilt}} = -k_2 \cdot V_{\mathrm{tilt}} = B_{\mathrm{tilt}}`$ yields*

```math
\bigl[(K s - B_{\mathrm{tilt}})^2 - D_0\bigr]\bigl[(K s + B_{\mathrm{tilt}})^2 - D_0\bigr] = d_{\mathrm{bl}}^2, \qquad D_0 = d_{\mathrm{bl}}\bigl(d_{\mathrm{bl}} + \tfrac{3}{2}\bigr), \qquad (K s)^2 = B_{\mathrm{tilt}}^2 + D_0 \pm \sqrt{4 B_{\mathrm{tilt}}^2 D_0 + d_{\mathrm{bl}}^2},
```

*which has a strictly negative root ($`O(\varepsilon^4)`$ exponential growth in the full linearized PDE) throughout the open band $`\lvert B_{\mathrm{tilt}}^2 - D_0\rvert < d_{\mathrm{bl}}`$. In every case, the growing mode carries non-zero spatial area readout $`\delta\bar{\mathbf{B}}/(\varepsilon\|q\|)`$ and admits arbitrarily small Cauchy perturbations preserving exact $`(E, P, \mathbf{Q})`$ via the implicit function theorem on $`H_\omega = E + \omega Q_3`$ (since $`H_\omega''[v, v] = 0`$ and $`H_\omega'' v \neq 0`$ on the growing plane).*
3. *(General non-collinear rotating-branch theorem at $`\alpha > 0`$ and two-component area visibility in $`\varepsilon \ll \|q\| \ll 1`$.) For **any** smooth family of exact uniformly rotating solutions $`z = e^{-i\omega t}(\varepsilon\sum_{k \in \mathcal{S}} c_k e^{i k\cdot x} + o(\varepsilon))`$ with $`\omega = K + O(\varepsilon^2)`$ and $`o(\varepsilon)`$ remainder in a sufficiently strong Sobolev norm (e.g. $`H^6`$) on any fixed flat 3-torus with fixed $`\alpha > 0`$ and non-collinear active spectrum $`\mathcal{S}`$ on $`\lvert k\rvert = K > 0`$, the convex hull of $`\mathcal{S}`$ possesses a non-antipodal edge $`(k_1, k_2)`$ whose sum $`p = k_1 + k_2 \neq 0`$ is unique in $`\mathcal{S} + \mathcal{S}`$. Choosing a generic unequal-length output pair $`r = k_1 + q_*`$, $`s' = p - r`$ ($`K_3 + K_4 = 2 K`$, $`\Omega_* = K_3 - K \neq 0`$) on the prolate ellipsoid outside finitely many planar lattice-resonance sections and with $`G_{\mathrm{vert}} \neq 0`$ removes all spurious lattice degeneracies and yields, for all sufficiently small $`\varepsilon > 0`$ (fixing the generic ellipsoid point before taking $`\varepsilon \downarrow 0`$), full-PDE spectral instability on sufficiently large coverings with growth rate*

```math
\mathrm{Im}\,\Omega = \frac{\varepsilon^2 \lvert G_{\mathrm{vert}} c_1 c_2\rvert}{\sqrt{K_3 K_4}} + o(\varepsilon^2) > 0
```

   *(and at $`\alpha = 0`$ whenever any unique-sum non-antipodal edge has $`h \neq 1`$). Conversely, on the tetrahedral branch in the opposite limit $`q = \delta n`$ with $`\delta \downarrow 0`$, $`\varepsilon/\delta \to 0`$ at fixed direction $`n`$, the gapped linear dispersion splits the eight modes into real frequency bands whose spatial area gauge 1-form $`A_{\mathrm{area}} = \mathrm{Im}(\bar z\, dz)/(1 + \sqrt{1 - \lvert z\rvert^2})`$ obeys $`\delta\bar{\mathbf{B}} = i q \times \delta\bar{\mathbf{A}}`$ and realizes **both** transverse projections across all real branches:*

```math
\sum_{i=1}^4 (n \times k_i)(n \times k_i)^{\mathsf{T}} = \frac{4 K^2}{3}\bigl(I - n n^{\mathsf{T}}\bigr)
```

   *(non-zero singular values $`K/\sqrt{3}`$ after the factor $`1/2`$), while raw $`\lvert\delta\bar{\mathbf{B}}\rvert`$ per square-root perturbation energy scales as $`O(\varepsilon\|q\|)`$ and demanding non-zero limiting speed along $`n \perp k_1, k_2`$ leaves only one transverse projection.*

**Theorem 5.2 (First Resonant Approximation: Multi-Polarization, Multi-Frequency Transfer Matrix, and Krein-Pencil Instability Criterion):**
*In the first resonant approximation (explicitly distinct from full Floquet small-divisor control of multi-frequency backgrounds), let $`\mathcal{S}`$ be any finite spatially non-collinear set of distinct non-zero future null 4-wavevectors $`p = (\lvert k\rvert, k)`$, each carrying constant circular amplitudes $`(a_+, a_-)`$ solving the resonant background equations (allowing different constant slow phase shifts across carrier legs, provided any slow phase shift on a given leg is **shared by both circular polarizations on that leg**, with no slow polarization rotation), with continuous freedom of external output wavevectors:*

1. *(Unique-sum convex-hull edge and polarization transfer block.) The convex hull of $`\mathcal{S}`$ admits an edge $`(p_1, p_2)`$ with non-proportional, non-antiparallel spatial directions and unique timelike sum $`P = p_1 + p_2`$. On the rest-frame output sphere $`r, P - r`$ outside finitely many planar resonances, the linearized resonant system closes on the two output polarizations with off-diagonal transfer block*

```math
B_{++} = G_{\mathrm{vert}}(h; t, u) a_+ b_+, \qquad B_{--} = G_{\mathrm{vert}}(h; t, u) a_- b_-,
```

```math
B_{+-} = G_{\mathrm{vert}}(-u; h, t) a_+ b_- + G_{\mathrm{vert}}(-t; h, u) a_- b_+, \qquad B_{-+} = G_{\mathrm{vert}}(-t; h, u) a_+ b_- + G_{\mathrm{vert}}(-u; h, t) a_- b_+,
```

   *where $`h = -p_1 \cdot p_2 > 0`$ and $`t/h \in (0, 1)`$. For every fixed $`\alpha > 0`$ ($`l_\alpha < 1`$), $`B \not\equiv 0`$ on an open set of outputs for **every** non-zero choice of carrier polarizations; at $`\alpha = 0`$ ($`l_\alpha = 1`$), $`B \equiv 0`$ on an edge requires identical pure circular polarizations and $`h = 1`$ (hence every linearly polarized carrier set and every monochromatic zero-charge group is strictly covered at $`\alpha = 0`$ as well).*
2. *(Krein-signature instability theorem — no polarization rotation can cancel growth.) Normalizing output rows by $`K_j^{-1/2}`$ and varying the continuous detuning $`\delta \in \mathbb{R}`$ reduces the resonant eigenvalue problem to*

```math
M_{\mathrm{kr}}(\delta) = \begin{pmatrix} \delta I + A & B \\ -B^\dagger & -\delta I - D \end{pmatrix} \qquad (A = A^\dagger,\; D = D^\dagger).
```

   *For $`\mathrm{Im}\,\delta > 0`$, $`M_{\mathrm{kr}}(\delta)`$ has no real eigenvalues, and the contour sum $`Z(\delta)`$ of its upper-half-plane roots is analytic on $`\mathrm{Im}\,\delta > 0`$ with large $`\lvert\delta\rvert`$ asymptotics (where $`n`$ denotes the block size of $`A`$, here $`n = 2`$)*

```math
Z(\delta) = n\delta + \mathrm{tr}\, A - \frac{\mathrm{tr}(B B^\dagger)}{2\delta} + O\bigl(\lvert\delta\rvert^{-2}\bigr).
```

   *If the spectrum were purely real for all $`\delta \in \mathbb{R}`$, Schwarz reflection would extend $`Z(\delta) - n\delta - \mathrm{tr}\, A`$ to an entire function vanishing at infinity, hence identically zero — contradicting $`\mathrm{tr}(B B^\dagger) > 0`$. Therefore **whenever $`B \neq 0`$, there exists an open interval of real detunings $`\delta`$ with strictly complex-conjugate eigenvalues (exponential growth)** for arbitrary finite Hermitian shifts $`A, D`$ (without diagonalizing internal polarization rotations).*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 13–16)

*Table 13. Exact 3D trigonometric quadratures of $`\langle L_4\rangle`$, bare $`\langle L_6\rangle`$, and the 12-harmonic hard-mode elimination correction (`Hard-Mode Add` $`= -L_{\mathrm{bare},6}/2`$ at $`l_\alpha = h_{\mathrm{tet}} = 1`$) across all three field profiles $`j \in \{0, 1, 2\}`$ at fine grid $`n = 12`$ (`packet_285/raw/cell.json`, `12` rows summarizing all `24` rows across $`n \in \{8, 12\}`$). Across every row, 8-vs-12 grid discrepancy stays $`\le 3.553 \times 10^{-15}`$, confirming exact rational formulas $`L_4 = [h^2(1 + l_\alpha) - 2h] e_2 / 4`$ and $`L_{\mathrm{red},6} = -(I_{\mathrm{tot}} e_2 - 3 e_3^{(I)})/8`$ of Theorem 5.1.*

| $`l_\alpha`$ | $`h_{\mathrm{tet}}`$ | Field $`j`$ | $`\langle L_4\rangle`$ | Bare $`\langle L_6\rangle`$ | Hard-Mode Add | Max Grid $`\Delta`$ ($`8`$ vs $`12`$) |
|---|---|---|---|---|---|---|
| `1` | `1` | `0` | `-6.4146219201e-16` | `-3` | `1.5` | `8.881784197e-16` |
| `1` | `1` | `1` | `-6.3092535311e-17` | `-0.5` | `0.25` | `1.1102230246e-16` |
| `1` | `1` | `2` | `-2.8886358326e-16` | `-2.2265625` | `1.11328125` | `4.4408920985e-16` |
| `1` | `1.5` | `0` | `2.25` | `13.5` | `—` | `3.5527136788e-15` |
| `1` | `1.5` | `1` | `0.375` | `-0.375` | `—` | `5.5511151231e-17` |
| `1` | `1.5` | `2` | `1.3359375` | `3.005859375` | `—` | `2.2204460493e-16` |
| `0.5` | `1.3333333333` | `0` | `-1.6201032285e-15` | `1.7777777778` | `—` | `6.6613381478e-16` |
| `0.5` | `1.3333333333` | `1` | `-2.5924478613e-16` | `-0.44444444444` | `—` | `2.6984587404e-18` |
| `0.5` | `1.3333333333` | `2` | `-1.0105085493e-15` | `-0.65972222222` | `—` | `1.1102230246e-16` |
| `0.5` | `0.5` | `0` | `-0.9375` | `-6` | `—` | `8.881784197e-16` |
| `0.5` | `0.5` | `1` | `-0.15625` | `-0.375` | `—` | `5.5511151231e-17` |
| `0.5` | `0.5` | `2` | `-0.556640625` | `-2.783203125` | `—` | `0` |

*Table 14. Direct full-determinant $`O(\varepsilon^6)`$ extraction $`\langle 1 - \sqrt{D} + \varepsilon^2 X_z/2 - \varepsilon^4 L_4\rangle / \varepsilon^6`$ at the exceptional pure-root point $`l_\alpha = h_{\mathrm{tet}} = 1, j = 0`$ (`packet_285/raw/cell.json`, all `6` rows across $`n \in \{8, 12\}`$ and $`\varepsilon \in \{1/16, 1/32, 1/64\}`$). Every row maintains $`D_{\min} = 1 - 12\varepsilon^2 > 0`$, and the extracted coefficient converges monotonically at $`O(\varepsilon^2)`$ to exact bare $`-3`$ (relative error $`\le 2.662 \times 10^{-3}`$ at $`n = 12, \varepsilon = 1/64`$; exact $`O(\varepsilon^8)`$ truncation accounts for the $`O(\varepsilon^2)`$ remainder).*

| $`n`$ | $`\varepsilon`$ | $`\min D`$ | Extracted Bare $`L_6`$ Coeff. |
|---|---|---|---|
| `8` | `0.0625` | `0.953125` | `-3.0598900905` |
| `8` | `0.03125` | `0.98828125` | `-3.0147288254` |
| `8` | `0.015625` | `0.9970703125` | `-3.0036642531` |
| `12` | `0.0625` | `0.953125` | `-3.1334204925` |
| `12` | `0.03125` | `0.98828125` | `-3.0322219098` |
| `12` | `0.015625` | `0.9970703125` | `-3.0079857826` |

*Table 15. Direct, mixed, and exchange four-wave scattering vertices $`G_{\mathrm{vert}}(h; t, u)`$, $`G_{\mathrm{vert}}(-u; h, t)`$, and $`G_{\mathrm{vert}}(-t; h, u)`$ computed by 16-sign polarization of the full quartic Lagrangian (`packet_285/raw/vertex.json`, all `12` rows). At $`l_\alpha = h_{\mathrm{tet}} = 1`$, the direct vertex vanishes to $`\le 8.327 \times 10^{-17}`$ at all angles while the mixed and exchange vertices remain strictly non-zero; at $`l_\alpha = 0.5, h_{\mathrm{tet}} = 4/3`$ ($`C_{\mathrm{tet}} = 0`$), the direct vertex turns strictly positive ($`0.04`$ and $`1/9`$) by Theorem 5.1(2).*

| $`l_\alpha`$ | $`h_{\mathrm{tet}}`$ | $`t_{\mathrm{tr}}/h_{\mathrm{tet}}`$ | Direct $`G(h;t,u)`$ | Mixed $`G(-u;h,t)`$ | Exchange $`G(-t;h,u)`$ |
|---|---|---|---|---|---|
| `1` | `1` | `0.1` | `-5.5511151231e-17` | `0.855` | `0.055` |
| `1` | `1` | `0.5` | `-8.3266726847e-17` | `0.375` | `0.375` |
| `1` | `1` | `0.9` | `-5.5511151231e-17` | `0.055` | `0.855` |
| `1` | `1.5` | `0.1` | `0.375` | `1.58625` | `0.08625` |
| `1` | `1.5` | `0.5` | `0.375` | `0.65625` | `0.65625` |
| `1` | `1.5` | `0.9` | `0.375` | `0.08625` | `1.58625` |
| `0.5` | `1.3333333333` | `0.1` | `0.04` | `1.0955555556` | `-0.32666666667` |
| `0.5` | `1.3333333333` | `0.5` | `0.11111111111` | `0.27777777778` | `0.27777777778` |
| `0.5` | `1.3333333333` | `0.9` | `0.04` | `-0.32666666667` | `1.0955555556` |
| `0.5` | `0.5` | `0.1` | `-0.150625` | `0.2946875` | `-0.0303125` |
| `0.5` | `0.5` | `0.5` | `-0.140625` | `0.1171875` | `0.1171875` |
| `0.5` | `0.5` | `0.9` | `-0.150625` | `-0.0303125` | `0.2946875` |

*Table 16. Eigenvalue growth rates $`\max \mathrm{Im}(K s)`$ and normalized spatial area readout $`\lvert\delta\bar{\mathbf{B}}\rvert/(\varepsilon\|q\|)`$ on the exact scaled 4-component Bloch pencil of Theorem 5.1(2) (`packet_285/raw/bands.json`, all `8` rows; physical-time multiplier is $`\varepsilon^4/K`$ in the first `6` rows and $`\varepsilon^2/K`$ in the last `2`). At $`l_\alpha = h_{\mathrm{tet}} = 1`$, strictly transverse perturbations ($`B_{\mathrm{tilt}} = 0`$) yield zero growth, whereas tilting to $`B_{\mathrm{tilt}} = \sqrt{d_{\mathrm{bl}}(d_{\mathrm{bl}} + 3/2)}`$ opens strict $`O(\varepsilon^4)`$ growth with non-vanishing spatial area readout across all three $`d_{\mathrm{bl}}`$.*

| $`l_\alpha`$ | $`h_{\mathrm{tet}}`$ | $`d_{\mathrm{bl}}`$ | Tilt $`B_{\mathrm{tilt}}`$ | Max $`\mathrm{Im}(K s)`$ | Norm. Area $`\lvert\delta\bar{\mathbf{B}}\rvert/(\varepsilon\lVert q\rVert)`$ |
|---|---|---|---|---|---|
| `1` | `1` | `0.25` | `0` | `0` | `—` |
| `1` | `1` | `0.25` | `0.66143782777` | `0.18711957717` | `0.21413180245` |
| `1` | `1` | `1` | `0` | `0` | `—` |
| `1` | `1` | `1` | `1.5811388301` | `0.31467366206` | `0.32807645325` |
| `1` | `1` | `4` | `0` | `0` | `—` |
| `1` | `1` | `4` | `4.6904157598` | `0.42596252036` | `0.39940014201` |
| `1` | `1.5` | `0.375` | `0` | `0.375` | `0.43301270189` |
| `0.5` | `0.5` | `0.15625` | `0` | `0.15625` | `0.35355339059` |

---

## 6. Tier III — Exclusions, Negative Controls, Curated Provenance, and `OPEN` Ledger

### 6.1 Explicit Exclusions and Preserved Negative Controls

1. **Package 282 (`packet_282/REJECTED.md`):**
   - Non-zero Hopf index $`H`$ at zero primary fluxes does **not** enforce a positive limiting excess energy density above the uniform rotor; the $`\lvert H\rvert^{3/4}`$ law is proved for the smooth infimum, and existence of a smooth minimizer is not implied.
   - Global conservation of $`(H, P, \mathbf{Q})`$ imposes no local partition of currents; the bounded-barrier path of Theorem 2.1(2) is an initial-data landscape path and cannot be equated with autonomous constant-energy PDE release.
   - Simultaneous cancellation of primary fluxes, all mean internal currents, mean momentum, and even the entire mean stress tensor does **not** prove elastic stability (refuted explicitly by the 24-ball cubic-group counterexample with zero-cost relative ball shifts).
   - Visibility in $`K_{\mathrm{st}}`$ on a trial slice is purely geometric; spectral interpretation requires a genuine static PDE solution and positive relaxed stiffness. In FP64 verification on the finest $`32^3`$ grid (`Dmax` $`\approx 5.4 \times 10^4`$), naive $`3 \times 3`$ determinant subtraction exceeded $`10^{-9}`$ absolute tolerance, so absolute identities were verified via sum-of-squared minors and area form while checking the direct determinant relatively.
2. **Package 283 (continuum exclusions & archival hygiene):**
   - Lattice periods and independent loop-area variations are not interchangeable: pure phase shifts have rank at most $`2`$, and formal variation rank does not prove an acoustic branch.
   - Inspecting only finite-speed $`O(r)`$ poles misses ultraslow $`O(r^2)`$ spectral weight, as proved explicitly by the 4-mode algebraic stress-test (`mix.json`, Table 8), which checks matrix identities without introducing any new fields into $`\mathcal{L}_\alpha`$.
   - Linear response to a prescribed external source, energy cost of a prescribed divergence, Noether charge transport, and autonomous core self-support are strictly distinct tests: the linear $`1/R`$ pole on the traveling equator fails the free finite-budget and nonlinear tail controls of Theorem 3.2.
   - Exact zero closed-surface flux of $`B`$ does **not** imply vanishing far-field $`r\widehat{B}`$ in Theorem 3.1(3); conditional convergence of sources can make Fourier limits direction-dependent.
3. **Package 284 (`packet_284/REJECTED.md`):**
   - In open space, only total $`P`$ is conserved globally: local shares and contour windings are not protected once a pole crosses the measuring contour, and the total Noether excess $`\mathbf{Q} = 0`$ throughout the main constructions.
   - Phase angle is never introduced as an independent field; the compact cutoff of `UPPER.md` is part of the smooth $`S^2`$ map with its energy fully counted, and raw dipole-tail integrals without surface-term subtraction are invalid in Theorem 4.1(1).
   - Rescaled localization holds for the non-negative reduced density $`w`$ (not necessarily raw $`e - e_\infty`$) and does not resolve microscopic filament thickness.
   - Energy-branch comparison and negative exchange curvature $`g''_{\mathrm{ex}}(p) < 0`$ are **not** force measurements; Theorem 4.2(1)'s Cauchy-slice flux $`\mathcal{P}_{\mathrm{cross}}`$ depends on initial velocity vs. momentum preparation (`rate` vs. `momentum`) and does not establish filament acceleration or a $`d_{\mathrm{pair}} \gg A_{\mathrm{ring}}`$ static force law. Normalized $`W`$ converges slowly ($`O(1/\log A_{\mathrm{ring}})`$ even at $`A_{\mathrm{ring}} = 1024`$), and cross-grid quadrature convergence does not prove asymptotic attainment or dynamical stability.
4. **Package 285 (`packet_285/REJECTED.md`):**
   - Zero mean energy flux and isotropic mean stress do **not** guarantee stability even on an exact smooth PDE solution (all four tetrahedral phases are removable by isometries).
   - Setting the direct quartic coupling $`C_{\mathrm{tet}} = 0`$ misses pair-rotation scattering at $`\alpha > 0`$ and misses hard-mode-renormalized tilted $`O(\varepsilon^4)`$ instability at $`\alpha = 0, h_{\mathrm{tet}} = 1`$; checking only equal output lengths on a general lattice can miss extra degeneracies resolved only on the unequal-length ellipsoid.
   - Background Noether charge, zero mean energy flux, and growing spatial area readout on a zero-budget perturbation are distinct observables and do not yield an autonomous far-field scalar source.
   - Eigenvalue growth rates in Table 16 verify the exact analytical reduced Bloch pencil rather than finite-amplitude nonlinear time evolution.
5. **Curated Primary-Archive Provenance (`PAPER_LXXVI_PRIMARY_INPUTS.zip`):**
   - All `52` omitted source `SHA256SUMS` entries across Packages 282–285 (internal-comparison, external-hash, and nickname-referencing `.md` files, `compare.json`, auxiliary `.sha256` digests, `science/*.py` generators, and `source table` bundles) are itemized by exact SHA-256 digest in `manifest.json`; all `43` clean verbatim `.md` records and all `13` self-contained clean verbatim `raw/*.json` certificates (`61` ZIP members total with `4` package `SHA256SUMS` and `manifest.json`) are bundled verbatim and verified byte-for-byte.

### 6.2 `OPEN` Ledger (Table 17)

*Table 17. Consolidated `OPEN` ledger across Packages 282–285 (`15` open problems; every primary archive path is verified present inside `PAPER_LXXVI_PRIMARY_INPUTS.zip` with strict `open` polarity).*

| ID | Pkg | Status | Primary Archive Path | Open Problem Statement |
|---|---|---|---|---|
| `O282-1` | `282` | `open` | `packet_282/OPEN.md` | Existence of a local static minimum with positive excess density: find at least one uncut stationary periodic solution with $`H \neq 0`$, zero mean internal currents, and zero full Euler residual, then test positivity on the full Bloch torus, relaxed stiffness near zero, six-component lattice-metric variations, and transport on that same solution. |
| `O282-2` | `282` | `open` | `packet_282/OPEN.md` | Whether the minimal energy barrier in Theorem 2.1(2) vanishes as $`m \to \infty`$, real-time PDE lifetime with wave radiation of released work, optimal constant in $`\inf W \asymp \lvert H\rvert^{3/4}`$, growth rate of $`L'`$, and number of concentration regions. |
| `O282-3` | `282` | `open` | `packet_282/OPEN.md` | Coupling of sign to a metastable retained pattern, two area-visible acoustic branches on a metastable support, alternative far readouts, non-stationary solutions, spectrum at $`q_0 > 0`$, anisotropic period growth, joint $`\alpha \downarrow 0, V \to \infty`$ limit, and non-zero primary fluxes. |
| `O283-1` | `283` | `open` | `packet_283/OPEN.md` | Decisive test for a pulsating background: restore quadratic-form signs on both poles and eliminated fast components using true conjugate action inputs on a genuine periodic solution with controlled residual and growth, checking whether low-frequency longitudinal weight persists across all frequencies down to $`O(r^2)`$. |
| `O283-2` | `283` | `open` | `packet_283/OPEN.md` | Whether any pulsation exists whose temporal-loop strip area escapes finite-budget control and realizes the shell-wise lower bound of Theorem 3.1(2) on a free local core with genuine far field after radiation departs, nonzero signal in every direction, independent sign effect, and conserved integrals. |
| `O283-3` | `283` | `open` | `packet_283/OPEN.md` | Regimes on the traveling equator outside Theorem 3.2: unbounded integrals, long oscillatory tails, temporal phase drift, time-periodic solutions lacking exterior $`L^2`$ gradient control, and local opposite signs with zero net far sum. |
| `O283-4` | `283` | `open` | `packet_283/OPEN.md` | Realizability of the accompanying far spatial area of Theorem 3.1(3) or allowed channels through alternative field observables inside unmodified $`\mathcal{L}_\alpha`$; no 3D medium selection is proved for any candidate here. |
| `O284-1` | `284` | `open` | `packet_284/OPEN.md` | Smooth lifespan of momentum-selected vortex rings: existence of an exact smooth travelling ring branch with appropriate tail or Cauchy solutions persisting over $`t = \Omega(R^2/\log R)`$ (starting from the straight-filament transverse equation at fixed $`a_{\mathrm{rot}}`$ with free radial restructuring and massless exterior phase). |
| `O284-2` | `284` | `open` | `packet_284/OPEN.md` | Exact $`O(R)`$ subleading constant in $`W/R`$ after the logarithm, dependence on finite core thickness, tail geometry, and excess $`H`$, and whether $`H = 1`$ binds to the ring at next order compared to a remote Hopf ball. |
| `O284-3` | `284` | `open` | `packet_284/OPEN.md` | Real-time momentum exchange of neighboring vortex rings after velocity relaxation (distinguishing core motion, boundary flux, and radius change) and energy barriers on non-explicit extremal branches beyond the open-space family of Theorem 4.2(2). |
| `O284-4` | `284` | `open` | `packet_284/OPEN.md` | Finite $`P`$ regime, joint $`a_{\mathrm{rot}} \downarrow 0`$ limit, wider tail classes, and existence of a stable orientation-independent 3D far static sign between two free localized bodies. |
| `O285-1` | `285` | `open` | `packet_285/OPEN.md` | Continuous-spectrum bifurcation: when no unique convex-hull edge sum exists, formulate the integral transfer operator replacing $`B`$ in Theorem 5.2(2) for a smooth directional distribution on the sphere and test whether phase mixing removes growth in a consistent box-size / frequency-spacing / amplitude limit. |
| `O285-2` | `285` | `open` | `packet_285/OPEN.md` | Exact neutral-charge orbits with both circular components: either exclude small divisors in the full Floquet problem around the transfer block of Theorem 5.2(1) or prove a finite-time growth lower bound without small-divisor exclusion. |
| `O285-3` | `285` | `open` | `packet_285/OPEN.md` | Pure-root $`\alpha = 0`$ spectra outside the regular tetrahedron where all distinguished quartic vertices vanish: check multi-representation sums, full sixth-order reductions, and the joint small $`\alpha`$, small $`\varepsilon`$ crossover. |
| `O285-4` | `285` | `open` | `packet_285/OPEN.md` | Post-instability nonlinear dynamics (energy redistribution, decay, or pattern formation), absolute smoothness lifespans, and construction of any free background combining two stable equal-speed transverse signals with an autonomous static sign. |

---
