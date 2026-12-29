# Study LVII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, and Verification Architecture

All dynamical, variational, spectral, and topological results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$) evaluated either in the quiet uniform vacuum ($`a = 0, b = 1`$, Packages **206**, **208**, **209**) or on a uniformly rotating equatorial background ($`N_{\mathrm{bg}} = (\cos at, \sin at, 0)`$, $`0 < a < 1, b = 1 - a^2, s = \sqrt{b}`$, Package **207**):

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(b)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad N(t, x) \in S^2 \subset \mathbb{R}^3,
```

with parameter $`\alpha \ge 0`$ (benchmarked numerically across $`\alpha \in \{0, 10^{-5}, 10^{-4}, 10^{-3}, 0.003095, 0.04, 1\}`$). Denoting spatial derivative columns by $`B = d_x N = (N_1, N_2, N_3)`$, spatial Gram matrix $`H_0 = I + B B^{\mathsf{T}}`$ on $`T_N S^2`$ with determinant $`A = \det H_0 = 1 + \lvert B\rvert^2 + \lvert J_{\mathrm{area}}\rvert^2`$ ($`J_{\mathrm{area}} = (N \cdot (N_y \times N_z), N \cdot (N_z \times N_x), N \cdot (N_x \times N_y))`$), velocity $`u = \partial_t N`$, and spacetime determinant $`D = A(1 - u^{\mathsf{T}} H_0^{-1} u) = -\det(\eta + dN^{\mathsf{T}} dN) > 0`$, the canonical momentum, Noether $`SO(3)`$ charge density, spatial Noether currents, momentum density, energy excess, and pullback area two-form are

```math
m(D) = 2 F'_\alpha(D) = \frac{D^{-1/2} + 2\alpha}{1 + 2\alpha}, \qquad \Pi = \mathcal{L}_u = m(D)\,A H_0^{-1} u, \qquad q = N \times \Pi, \qquad J_i = N \times \mathcal{L}_{N_i},
```

```math
p_i = -\Pi \cdot N_i, \qquad \partial_t q + \partial_i J_i = 0, \qquad \mathcal{F}_{\mu\nu} = N \cdot (\partial_\mu N \times \partial_\nu N), \qquad K = e_3 \times N.
```

In the quiet sector ($`a = 0, b = 1`$), the energy density is $`e = \Pi \cdot u - \mathcal{L}_\alpha \ge 0`$. On the rotating background ($`0 < a < 1, b = 1 - a^2, s = \sqrt{b}, j = a m(b)`$), the laboratory energy excess and reduced (co-rotating) energy excess relative to the homogeneous rotor are

```math
e = \Pi \cdot u - a j + F_\alpha(D) - F_\alpha(b), \qquad w = e - a(q_3 - j) = R_{aK} + F_\alpha(D_a) - F_\alpha(b) \ge 0, \qquad D_a = \det\bigl(I - a^2 K K^{\mathsf{T}} + B B^{\mathsf{T}}\bigr),
```

where $`R_{aK} \ge 0`$ is the strictly convex Legendre remainder at trial velocity $`u = a K`$.

Throughout this monograph:
- **Tier I (Continuum Theorems):** Exact algebraic identities, variational compactness and minimax bounds, concentration-compactness existence theorems, exact rational sphere-integral bounds, and interval-arithmetic inertia/twist proofs derived strictly from the unmodified action with complete hypotheses.
- **Tier II (Verified Certificates, Tables 1–8):** Every numeric token in every row and column of Tables 1–8 is sign-sensitively bound by `verify_paper_lvii.py` directly against primary JSON certificates inside `PAPER_LVII_PRIMARY_INPUTS.zip`, with strict outward-only rounding (`floor` on lower bounds, `ceil` on upper bounds) for certified rational and interval brackets.
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 9):** Every rejected interpretation, debugged quadrature/formula error, and remaining open PDE/variational problem across Packages 206–209 is documented explicitly with verified `packet_206..209/` archive provenance.

---

<a id="p206"></a>
## 2. Local Noether-Charge Retention, Simultaneous-Limit Minimax Compensation, Dynamical Window Discharge, and Optical/Soft Readout (Package 206)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Periodic-Window Kinetic Retention, Genuine Dynamical Discharge on a Single Helical Turn, and Soft-Probe Decoupling).**
*Consider the unmodified quiet action ($`a = 0, b = 1`$) on the fixed degree-$`2`$ Eisenstein transverse 2-torus with longitudinal period $`S^1_L`$ (where the two other primary 2-cycle degrees vanish) at sufficiently small fixed $`\alpha > 0`$ (within the validity regime of Paper LVI Theorems 5.1–5.2, transverse minimum energy per unit length $`I_*`$, isotropic rotational inertia $`\iota`$, and secondary loop invariant $`\mathcal{K} \in \{0, 2\} \bmod 4`$, setting $`b_{\mathcal{K}} = 1`$ for $`\mathcal{K} = 2`$ and $`b_{\mathcal{K}} = 0`$ for $`\mathcal{K} = 0`$):*
1. *(Exact fixed-share window energy infimum and retention ball.) For any finite partition of the longitudinal period into windows $`D_i`$ of fixed shares $`f_i > 0`$ ($`\sum_i f_i = 1`$) carrying prescribed finite vectors $`Q_i`$ ($`\sum_i Q_i = Q`$, $`P = 0`$), the infimum over all smooth Cauchy data $`(N, \Pi)`$ in that topological class satisfies*

```math
\inf E = L I_* + \frac{1}{L}\left[2\pi^2 \iota b_{\mathcal{K}} + \sum_i \frac{\lvert Q_i\rvert^2}{2\iota f_i}\right] + o(L^{-1}) \qquad (L \to \infty),
```

   *where the leading cost of an empty window $`Q_i = 0`$ is identical whether emptiness means vanishing vector $`Q_i = 0`$ or pointwise $`\Pi = 0`$. For a single window of share $`f`$ carrying charge $`z`$ (with $`Q - z`$ outside), the excess above the uniform distribution is $`\lvert z - f Q\rvert^2 / [2\iota L f(1 - f)]`$; hence if the energy reserve $`L(E - L I_*) - 2\pi^2\iota b_{\mathcal{K}} - \lvert Q\rvert^2/(2\iota)`$ lies strictly below $`f\lvert Q\rvert^2/[2\iota(1 - f)]`$ by a fixed gap, complete window discharge is impossible for all smooth existence times at sufficiently large $`L`$ (with $`z`$ trapped in a ball around $`fQ`$). By contrast, at $`P = Q = 0`$, the ball contains $`0`$ and linear scaling $`\Pi \mapsto t\Pi`$ ($`t \downarrow 0`$) lowers energy strictly to zero kinetic excess on the fixed spatial map with zero barrier; and on quiet $`\mathbb{R}^3`$ ($`N \to e`$ at infinity), any finite vector $`Q`$ can be placed with $`P = 0`$ at $`O(R^{-1})`$ energy on two remote tilted plateaus plus a large ball of radius $`R`$ (no conservation-law barrier in open space).*
2. *(Dynamical window discharge on a stable single helical turn.) Let $`N_* = R(2\pi s) S_L(b)`$ ($`s = x/L, \tau = t/L, Z w = e_3 \times w`$) be the smooth stationary single helical turn in $`\mathcal{K} = 2 \bmod 4`$ (no negative linear modes on the fundamental period for fixed small $`\alpha > 0`$ and large $`L`$). Initialize smooth Cauchy data $`N(0) = N_*`$, $`\Pi(0) = \epsilon f(s) K_L Z N_* / L`$ with alternating 4-pulse profile $`f(s) = \sum_{j=0}^3 (-1)^j b_0(s - j/4)`$ ($`b_0 \ge 0`$ smooth of half-width $`1/64`$, $`\int b_0 = 1`$, zero harmonics $`0, \pm 1`$, so $`P = Q = 0`$ **exactly**). Taking first the small-amplitude limit $`\epsilon \to 0`$ at each fixed $`L`$ on the compact interval $`\lvert t\rvert \le L`$ (via standard hyperbolic $`H^8 \times H^7`$ energy estimates on $`D \ge 1`$, with no uniform lower bound on admissible $`\epsilon`$ in $`L`$) and then $`L \to \infty`$, the first variation in the co-moving frame converges in $`L^2(ds\,db)`$ uniformly on bounded $`\tau`$ to*

```math
R^{-1}\partial_\epsilon N\big|_0 = Z p\,U + o(1), \qquad R^{-1} L\,\partial_\epsilon N_t\big|_0 = Z p\,U_\tau + o(1), \qquad U(s, \tau) = \frac{1}{2}\int_{s - \tau}^{s + \tau} f(\sigma)\,d\sigma,
```

   *yielding laboratory charge density $`(L/\epsilon) q = f_{\mathrm{vel}}(s, \tau)\,N_* \times K_L Z N_* + o(1)`$ ($`f_{\mathrm{vel}} = \tfrac{1}{2}[f(s - \tau) + f(s + \tau)]`$) and limiting instantaneous axial excess current density $`J(s, \tau) = [f(s - \tau) - f(s + \tau)]/2`$ (converging in the time-integrated sense $`\int_0^\tau J\,d\sigma`$, whose time integral across each window boundary reaches $`\pm 1/2`$ by $`\tau = 1/12`$). Thus at $`\tau = 1/12`$, all four initial windows $`\lvert s - j/4\rvert < 1/32`$ discharge both their vector $`Q_j`$ and absolute norm $`\int\lvert q\rvert`$ to $`o(\epsilon)`$ via equal $`\pm 1/2`$ outward boundary fluxes across both edges (including windows tracking the pattern angle, which retains a local shift $`U(j/4, 1/12) = (-1)^j/2`$), while all discharged charge sits cleanly in eight disjoint receiver windows. Moreover, initializing a second genuine Cauchy solution at $`\tau = 1/8`$ with $`N = R(2\pi s + \epsilon U(s, 1/8)) S_L`$ and $`\Pi = 0`$ and running backwards produces exact $`P = Q = 0`$ evolutions achieving **exact** simultaneous vanishing $`\Pi \equiv 0`$ everywhere at $`\tau = 1/8`$ while displaying the same discharged receiver pulses at $`\tau = 1/12`$ (not a proof of exact nonlinear periodicity at finite $`\epsilon`$, and inapplicable after period doubling).*
3. *(Independent decoupling of charge, soft-probe rotation, and lift parity.) For exact unidirectional waves $`N = R(v) M_\alpha`$ ($`v = t - x`$, fixed small $`\alpha > 0`$) with full return $`R \to I`$, a counter-propagating low-frequency probe ($`\omega \to 0`$) obeys $`U' = \tfrac{1}{2}\widehat{\Omega}\,U`$ ($`dQ = \iota\Omega\,dv`$, $`d(E - E_{\mathrm{bg}}) = dP_x = \iota\lvert\Omega\rvert^2\,dv`$). Full $`2\pi`$ turns around axes $`n, m`$ act by $`D_n = 2 n n^{\mathsf{T}} - I`$: (i) $`(n, n, m, m)`$ gives $`U = I`$, even $`SU(2)`$ lift, and $`Q = 4\pi\iota(n + m)`$ filling the ball of radius $`8\pi\iota`$; (ii) $`(n, m, -n, -m)`$ at angle $`\beta`$ gives $`Q = 0`$, even lift, and rotation $`4\beta`$ covering all of $`SO(3)`$ (while $`(n, -n, m, -m)`$ gives $`U = I`$ at identical budget); (iii) three coplanar $`120^\circ`$ axes give $`Q = 0`$ and odd lift. Hence on any bounded charge ball, at equal total duration and **equal energy**, $`Q`$, $`U \in SO(3)`$, and lift parity can be prescribed independently; a single end-to-end soft-probe readout cannot determine even the sign of $`Q`$.*

**Theorem 2.2 (Open-Cylinder Wall Vector Retention, Exact Simultaneous-Limit Minimax Compensation, Strict Blank-Exit Non-Commutativity, and Short-Wave Optical Ray Asymmetry).**
*Consider the open $`x`$-cylinder with fixed $`y`$-period $`2\pi/k`$, $`z`$-period $`L_z`$, boundary poles $`\pm e_3`$ as $`x \to \pm\infty`$, $`xy`$-degree $`+1`$ on each $`z`$-slice, and $`yz`$-area-normalized conserved budgets $`P = (0, p, 0)`$ ($`p \neq 0`$), $`Q = -(p/k) e_3`$, setting $`E_0 = \sqrt{4k^2 + p^2}`$, $`v = p/E_0`$, $`h = \sqrt{1 - v^2}`$, $`\kappa = h k`$, and $`G_0 = 4\kappa^3/3`$:*
1. *(Fixed-$`L_z`$ vector retention and sharp $`\alpha \downarrow 0`$ compression cost.) For fixed $`k, L_z`$ and $`\alpha \downarrow 0`$, any sequence of smooth Cauchy data obeying $`E \le E_0 + \alpha(G_0 + C) + o(\alpha)`$ ($`C \ge 0`$ fixed) concentrates all degree around a translated center $`X`$ and (up to subsequence) converges locally to a degree-$`1`$ conformal wall $`T_t M`$ ($`Q_{\mathrm{loc}} = (v/h)(n_+ - n_-)`$, $`r = \lvert n_+ - n_-\rvert/2 = \mathrm{sech}\,t \in (0, 1]`$) obeying*

```math
\lvert Q_{\mathrm{loc}}\rvert \ge \lvert Q\rvert\left(1 + \frac{C}{2 G_0}\right)^{-1/2}, \qquad \inf\frac{E - E_0}{\alpha} \longrightarrow G_0\left(\frac{2}{r^2} - 1\right) \quad (0 < r \le 1),
```

   *attained both as the endpoint slice infimum and as the minimax peak along a smooth Cauchy-data path preserving exact global $`(P, Q)`$ and boundary poles $`\pm e_3`$ (via remote polar compensation plateaus of cost $`O(1/B)`$; pure vector rotation at $`r = 1`$ costs $`o(\alpha)`$). At $`\alpha = 0`$, by contrast, transverse Möbius stretching $`T_t`$ preserves $`E = E_0`$ and $`P_y = p`$ identically while driving $`\int\lvert q\rvert = \int\lvert\Pi\rvert = \frac{\lvert v\rvert k}{\kappa}\int_0^\pi (1 + \sinh^2 t\cos^2 f)^{-1/2}\,df = O((1 + t)e^{-t}) \to 0`$ via unbounded gradient concentration (loss of compactness with zero minimax excess, not a smooth $`\Pi = 0`$ wall).*
2. *(Growing-$`L_z`$ crossover and exact simultaneous-limit minimax compensation.) Letting $`L_z`$ vary at fixed $`k, p`$, the $`z`$-averaged local magnitude $`\langle\lvert Q_{\mathrm{loc}}(z)\rvert\rangle_z`$ preserves the retention lower bound for **all** $`L_z`$; a common degree-carrying strip $`I`$ retains the bound whenever $`\alpha L_z \to 0`$, whereas rotating the transition axis along $`z`$ cancels the common-strip vector at cost $`O(1/L_z)`$ when $`\alpha L_z \to \infty`$. In the exact simultaneous limit $`L = L_z \to \infty, \alpha L \to \lambda \in (0, \infty)`$ (with common strip $`I`$ whose edges lie on opposite sides at distances in $`[2W, 3W]`$ from the degree-carrying center $`X`$, $`W = L^{3/4}`$, capturing all degree inside $`W`$ and driving the $`z`$-averaged strip charge to $`0`$), the endpoint infimum and smooth Cauchy-data path minimax of $`L(E - E_{\mathrm{start}})`$ coincide and equal*

```math
\mathcal{B}(\lambda) = \min_{0 \le c < 1}\left[\frac{2\lambda G_0 c^2}{1 - c^2} + 4\pi(1 - c)\right] < 4\pi, \qquad \lambda G_0 c = \pi(1 - c^2)^2,
```

   *where the unique root $`c \in (0, 1)`$ is the mean boundary-arrow length and each $`z`$-slice retains magnitude fraction $`r = \sqrt{1 - c^2}`$ (upper bound realized without boundary zeros or extra barrier via the Blaschke narrow-notch homotopy $`w = b\gamma B_a \overline{B_{a_*}}`$ on the exterior half-strips, with asymptotics $`\mathcal{B} \sim 4\sqrt{\pi\lambda G_0}`$ as $`\lambda \downarrow 0`$ and $`\mathcal{B} = 4\pi - 2\pi^2/(\lambda G_0) + o(\lambda^{-1})`$ as $`\lambda \to \infty`$; Cauchy-evolution realization and transit time remain open).*
3. *(Strict blank-exit barrier and non-commuting double limits.) For any separated degree-carrying strip $`I`$ with $`A_I = \int_I\lvert q\rvert`$, $`p_I = \int_I p_y`$, and fixed $`\alpha > 0`$ ($`c_\alpha = \alpha/(1 + 2\alpha) > 0`$):*

```math
A_I \ge \frac{c_\alpha}{4 E}\bigl(2k + \lvert p_I\rvert + \lvert p - p_I\rvert - E\bigr)_+^2, \qquad \inf_{\text{separated, }\Pi|_I = 0} E = m_\alpha(k) + \lvert p\rvert, \qquad 2k \le m_\alpha(k) \le T_\alpha(k),
```

   *with $`m_\alpha(k) = 2k + \tfrac{4}{3}\alpha k^3 + o(\alpha)`$ as $`\alpha \downarrow 0`$ (matching the symmetric wall tension $`T_\alpha(k)`$ through first order in $`\alpha`$). Allowing free distribution of $`p`$, the small-$`\alpha`$ and small-$`A_I`$ limits strictly **fail to commute**:*

```math
\lim_{\alpha\downarrow 0}\lim_{\epsilon\downarrow 0}\inf_{A_I \le \epsilon} E = 2k + \lvert p\rvert > E_0 = \lim_{\epsilon\downarrow 0}\lim_{\alpha\downarrow 0}\inf_{A_I \le \epsilon} E.
```

4. *(Short-wave optical ray delay across the compressed $`\alpha = 0`$ wall.) At $`\alpha = 0`$, for each fixed stretching parameter $`t_0 \ge 0`$, the boosted conformal wall $`N = T_{t_0}(\mathrm{sech}\,\kappa x\cos\kappa Y, \mathrm{sech}\,\kappa x\sin\kappa Y, -\tanh\kappa x)`$ ($`Y = (y - vt)/h, T = (t - vy)/h`$) is an exact 3D solution whose induced optical metric is $`-dT^2 + dz^2 + (1 + j)(dx^2 + dY^2)`$ ($`\int j\,dx\,dY = 4\pi`$). In the short-wave limit taken at each fixed $`t_0`$, the two mirror-symmetric rays along $`Y = 0, \pi/\kappa`$ ($`q = e^{\mp t_0}`$) experience comoving time delays*

```math
\Delta_\pm = \int_{\mathbb{R}}\bigl(\sqrt{1 + j_\pm} - 1\bigr)\,dx = 4\int_0^{\arctan q}\frac{g}{\sqrt{1 + g^2} + 1}\,d\beta, \qquad g = \kappa\bigl(q\cos^2\beta - q^{-1}\sin^2\beta\bigr),
```

   *such that $`\Delta_+ \sim \frac{4}{3}\kappa e^{-2t_0} \to 0`$ (transparent arm) and $`\Delta_- \to 2\pi`$ (opaque arm narrowing to width $`O(e^{-t_0}/\kappa)`$) as $`t_0 \to \infty`$, while the sum of target-sphere arc lengths $`\int\sqrt{j_+}\,dx + \int\sqrt{j_-}\,dx = 2\pi`$ remains identically constant.*

### Tier II — Primary-Verified Data Tables (Package 206)

#### Table 1. Package 206: Open-Cylinder Wall Retention & Conformal Compression (`wall.json`), Simultaneous-Limit Minimax & Notch Unwinding (`cross.json`), and Short-Wave Ray Asymmetry (`ray.json`)

| Certificate (`packet_206/raw/`) | Setup / Parameters | Primary Charge / Minimax Observable | Secondary Cost / Delay Observable | Grid Convergence / Residual Check |
|---|---|---|---|---|
| `wall.json` (`layers`, $`n = 96`$, $`\alpha = 0`$) | $`k = 1, Q = 1.5`$, $`\omega = 0.6`$ | $`Q_{0.6} = 1.500000`$, $`E_{0.6} = 2.500000`$ | $`\omega = 0.600000`$, $`E = 2.500000`$, $`T_0 = 2.000000`$ | blank extra `1.000000`; $`\min D = 1.0000003`$ |
| `wall.json` (`layers`, $`n = 96`$, $`\alpha = 0.003095`$) | $`k = 1, Q = 1.5`$ | $`Q_{0.6} = 1.505892`$, $`E_{0.6} = 2.505633`$ | $`\omega = 0.598490`$, $`E = 2.502102`$, $`T_0 = 2.004092`$ | blank extra `1.001990`; $`\min D = 1.0000003`$ |
| `wall.json` (`layers`, $`n = 96`$, $`\alpha = 0.04`$) | $`k = 1, Q = 1.5`$ | $`Q_{0.6} = 1.569338`$, $`E_{0.6} = 2.566544`$ | $`\omega = 0.582081`$, $`E = 2.525558`$, $`T_0 = 2.048198`$ | blank extra `1.022641`; $`\min D = 1.0000003`$ |
| `wall.json` (`shots`, $`t = 0 / 0.5 / 1 / 2`$) | $`n = 96, P_y = 1.5`$, $`E_0 = 2.5`$ | $`Q`$: `1.500000` / `1.330228` / `0.972081` / `0.398703` | $`\int\lvert q\rvert`$: `2.356194` / `2.216854` / `1.874710` / `1.093508` | $`G`$: `0.682667` / `1.053410` / `2.568326` / `18.642420` (slope $`\alpha = 10^{-5}`$: `18.644907` at $`t = 2`$) |
| `wall.json` (`tails`, $`\alpha = 0, n = 96`$) | $`t = 3 / 4 / 6 / 8`$, $`E = 2.5`$ | $`\int\lvert q\rvert`$: `0.551614` / `0.257874` / `0.049772` / `0.008749` | confirms $`O((1 + t)e^{-t}) \to 0`$ decay | invariant across $`n = 24, 48, 96`$ |
| `cross.json` (`caps`, $`\lambda = 1 / 4 / 16`$) | $`n = 128`$, $`\mathcal{B}(\lambda)`$ vs. FD sum | $`c`$: `0.768920` / `0.553513` / `0.252197`; $`r`$: `0.639345` / `0.832840` / `0.967676` | $`\mathcal{B}`$: `4.878670` / `8.023017` / `10.880981` | FD sum: `4.878674` / `8.023030` / `10.881019` (all $`< 4\pi`$) |
| `cross.json` (`notch`, $`\lambda = 4, n = 128`$) | $`\delta = 2^{-4} / 2^{-8} / 2^{-16} / 2^{-24}`$ | pre-corr $`Q/Q_0`$: `1.255673e-02` / `1.745447e-03` / `5.932564e-05` / `1.830199e-06` | root $`a`$: `-1.502228e-02` / `-2.095746e-03` / `-7.123291e-05` / `-2.197538e-06` | post-corr $`\lvert q\rvert \le 1.054\mathrm{e}{-16}`$; extra cost: `1.728109e-01` down to `8.880141e-05`; $`\langle\lvert Q\rvert\rangle/Q_0 = 0.832838`$ |
| `ray.json` ($`\kappa = 0.8, n = 128`$) | $`t_0 = 0 / 1 / 4 / 8`$ ($`+1`$ vs. `−1` arm) | $`\Delta_+`$: `7.311116e-01` / `1.352036e-01` / `3.577656e-04` / `1.200375e-07` | $`\Delta_-`$: `0.731112` / `2.128539` / `5.261124` / `6.144403` (lim $`2\pi`$) | arc sum `6.283185` ($`2\pi`$) at all $`t_0`$; $`t_0 = 8`$ min speed `1.000000` vs. `0.000419` |

#### Table 2. Package 206: Periodic-Window Kinetic Costs (`windows.json`, `cell.json`), Dynamical Window Discharge, and Soft-Probe Decoupling (`flow.json`)

| Certificate (`packet_206/raw/`) | Setup / Parameters | Kinetic Cost or Window Charge | Secondary Flux / Inertia / Trace | Convergence / Residual Check |
|---|---|---|---|---|
| `windows.json` ($`\alpha = 0`$, $`n_b = 64, n_x = 32`$) | $`L = 128`$, $`L\Delta E_{\mathrm{kin}}`$ | $`Q = 1`$ equal / `3/4` / all out: `0.865996` / `1.082493` / `1.731980` | $`Q = 0`$ alternating / half: `0.865996` / `0.216499` | rest `0.000000`; exact factor `2` outside/equal |
| `windows.json` ($`\alpha = 0.003095`$, $`n_b = 64`$) | $`L = 128`$, $`L\Delta E_{\mathrm{kin}}`$ | $`Q = 1`$ equal / `3/4` / all out: `0.734808` / `0.918509` / `1.469610` | $`Q = 0`$ alternating / half: `0.734808` / `0.183702` | rest `0.000000`; matches $`1/(2\iota)`$ (`0.734833`) |
| `cell.json` ($`n = 64, L = 128, \theta = 0.37`$) | $`\alpha = 0`$, turns $`m = 0 / 1`$ | $`\iota`$: `0.577350` / `0.577350` | cost ($`c = 1`$): `0.866023` / `0.865996`; $`\min D = 1.157388`$ | $`\max\delta\Pi \le 5.448\mathrm{e}{-16}`$; $`\max\delta D \le 6.268\mathrm{e}{-15}`$ |
| `cell.json` ($`n = 64, L = 128, \theta = 0.37`$) | $`\alpha = 0.003095`$, turns $`m = 0 / 1`$ | $`\iota`$: `0.680427` / `0.680430` | cost ($`c = 1`$): `0.734832` / `0.734808`; $`\min D = 1.157608`$ | $`\max\delta\Pi \le 8.223\mathrm{e}{-16}`$; $`\max\delta D \le 6.463\mathrm{e}{-15}`$ |
| `flow.json` (`flow`, $`n = 2048`$, $`\tau = 0 / 1/32 / 1/12`$) | linear limit, window 1 (units $`\epsilon\iota`$) | $`Q_3`$: `1.000000` / `0.500000` / `0.000000` | outward each edge: `0.000000` / `0.250000` / `0.500000` | $`\tau = 1/12`$ angle shift `0.500000`; circle $`\int\lvert q\rvert = 3.999999`$; bal `-1.291e-07` |
| `flow.json` (`flow`, $`n = 2048`$, $`\tau = 1/8 / 1/4 / 1/2`$) | linear limit, window 1 (units $`\epsilon\iota`$) | $`Q_3`$: `0.000000` / `-1.000000` / `1.000000` | circle $`\int\lvert q\rvert`$: `0.000000` / `4.000000` / `4.000000` | $`2L\Delta E/(\iota\epsilon^2) = 172.829860`$; bal at $`\tau = 1/4`$: `-2.583e-07` |
| `flow.json` (`read`, `twist` vs. `erase`, $`n = 128`$) | equal $`E_{\mathrm{exc}}/\iota = 225.590958`$, $`Q = 0`$ | `twist`: $`\mathrm{tr}\,U = 0.000000`$, `erase`: $`\mathrm{tr}\,U = 3.000000`$ | $`\lvert Q_1\rvert/\iota \le 1.365\mathrm{e}{-15}`$ on both | return defect $`\lVert R - I\rVert_F = 8.225\mathrm{e}{-07}`$ |
| `flow.json` (`read`, `charge` / `opposite` / `odd`, $`n = 128`$) | $`E_{\mathrm{exc}}/\iota = 225.590958`$ / `169.193218` (`odd`) | `charge`/`opposite`: $`Q_1/\iota = \pm 23.449167`$, $`Q_2/\iota = \pm 6.283185`$ | `charge`/`opposite`: $`\mathrm{tr}\,U = 3.000000`$; `odd`: $`\mathrm{tr}\,U = -1.000000, Q = 0`$ | return defect `1.037e-05` (`charge`/`opposite`), `5.517e-07` (`odd`) |

---

<a id="p207"></a>
## 3. Rotating-Background Solitons, Singular Sonic Inertia Reversal, Volumetric Hopf-Sector Deficits, and Free-Lattice Shear Competition (Package 207)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Rotating Equatorial Spiral Stability, Subsonic 1D Deficit & Singular Sonic Inertia Reversal, Exact $`\alpha = 0`$ Interior Cone Sign Law, and Phase-Front Dichotomy).**
*Consider the unmodified action on the uniformly rotating equatorial background $`0 < a < 1, b = 1 - a^2, s = \sqrt{b}, j = a m(b)`$:*
1. *(Equatorial helical background stability vs. free-period stress.) On any compatible periodic torus, the exact spiral $`N = (\cos(at + \mathbf{k}\cdot x), \sin(at + \mathbf{k}\cdot x), 0)`$ is a strict global minimizer (up to an overall phase) of $`E_{\mathrm{abs}} - V\cdot P - \Omega Q_{3,\mathrm{abs}}`$ ($`V = -\mathbf{k}/a, \Omega = a(1 - \lvert V\rvert^2)`$) on every finite covering whenever $`\lvert\mathbf{k}\rvert < a`$, saturates $`E_{\mathrm{abs}} \ge V\cdot P`$ at $`\lvert\mathbf{k}\rvert = a`$, and is linearly unstable to uniform latitude tilting for $`\lvert\mathbf{k}\rvert > a`$ (negative curvature in $`f`$, with $`q_{\mathrm{abs}} = a m(D)`$ decreasing as $`\lvert\mathbf{k}\rvert`$ increases). Even for $`\lvert\mathbf{k}\rvert < a`$, releasing the periods leaves anisotropic stress $`m(D) k_i k_j`$ and no free-metric equilibrium.*
2. *(Unique 1D subsonic localized branch, strict charge sign $`a Q < 0`$, and singular $`v \uparrow s`$ inertia reversal.) Parameterizing a localized 1D profile away from the poles by latitude $`f`$ and longitude $`at + \psi`$ with $`0 < v < s, h = 1 - v^2, C = \cos^2 f, Z = 1 - C, g = h - a^2 C, d = g/h, K_0 = b - v^2 > 0, M = m(b)`$, and phase-augmented canonical momentum $`R = P + j\int\psi_x\,dx`$ (conserved mod $`2\pi j`$), the Legendre-convex support equation*

```math
F_\alpha(D) - m(D)(D - d) = F_\alpha(b) - \frac{v^2 a j}{h}, \qquad H(Z) = C m(D)^2(D - d) - \frac{v^2 j^2}{h}
```

   *has a unique simple interior root $`B \in (0, 1)`$ defining the unique (up to translation, phase shift, and $`f \mapsto -f`$) smooth subsonic localized traveling solution $`\lvert f_x\rvert = \sqrt{H/(Cg)}/m(D)`$, $`\psi_x = v(j/m(D) - aC)/(h C)`$, satisfying $`P = v E`$ and $`dW = v\,dR`$. Concavity of $`1/m`$ in $`Z`$ and integration by parts prove **strict negative charge excess $`a Q < 0`$** for all $`\alpha \ge 0`$ and all $`0 \le v < s`$, even though for every fixed $`\alpha > 0`$ sufficiently near $`v \uparrow s`$ the wings reverse sign:*

```math
\lim_{Z \to 0}\frac{q_3 - j}{Z} = \frac{a M b}{K_0}\left[\frac{\delta a^2}{K_0(1 - \delta) + h b\delta} - 1\right], \qquad \delta = \frac{2\alpha s}{1 + 2\alpha s}.
```

   *At $`\alpha = 0`$, explicit integration yields $`e = p_x = 0`$ pointwise, $`\Delta\psi = 2\arccos(v/s)`$, $`Q = -2\sqrt{1 - v^2/b}`$, $`W = 2a\sqrt{1 - v^2/b}`$, $`R = 2j\arccos(v/s)`$, $`dP/dv = 0`$, and $`R'(v) = -2a/(b\sqrt{1 - v^2/b}) < 0`$ for all $`v \in (0, s)`$. In stark contrast, for **every fixed $`\alpha > 0`$**, the limits $`\alpha \downarrow 0`$ and $`v \uparrow s`$ do not commute, and inertia **reverses sign** near the sonic edge:*

```math
\lim_{v \uparrow s}\sqrt{K_0}\,R'(v) = \lim_{v \uparrow s}\sqrt{K_0}\,P'(v) = \frac{2 b M}{a} > 0 \qquad (\text{fixed }\alpha > 0) \qquad \text{vs.} \qquad \lim_{v \uparrow s}\sqrt{K_0}\,R'(v) = -\frac{2a}{s} < 0 \quad (\alpha = 0).
```

3. *(1D barrier vs. transverse and $`R' > 0`$ instabilities.) At $`\alpha = 0`$ (and for fixed $`0 < v < s`$ with sufficiently small $`\alpha > 0`$), the subsonic branch minimizes $`W`$ globally over open-line Cauchy data at fixed $`R \bmod 2\pi j`$, enforcing a strictly positive energy gap against emptying any finite centered window around $`\max\lvert f\rvert`$ (while growing windows can be falsely neutralized at $`O(1/r)`$ cost by remote equatorial plateaus). However, (i) on a wide transverse period $`Y`$, modulating the Jacobi-broken negative variation by $`\cos(2\pi y/Y)`$ creates a negative second-variation mode preserving all global $`(P, Q)`$ for **every** $`\alpha \ge 0`$ and $`0 < v < s`$; and (ii) already on the **1D line** whenever $`R'(v) > 0`$, subtracting $`(\delta R/R')\partial_v X`$ yields a strictly negative second-variation mode preserving all global $`(P, Q)`$ and asymptotic phases (static energy descent, not a dynamical growth-rate formula).*
4. *(Exact $`\alpha = 0`$ 1D interior cone sign law and phase-front dichotomy.) At $`\alpha = 0`$ in 1D, the exact densities $`U = (1 + \lvert N_x\rvert^2)/\sqrt{D}`$, $`p = -u\cdot N_x/\sqrt{D}`$, $`T = (\lvert u\rvert^2 - 1)/\sqrt{D}`$ obey $`U T - p^2 = -1`$, so the global monotone material coordinate $`dy = U\,dx - p\,dt`$ satisfies the exact linear wave equation $`x_{tt} = x_{yy}`$. Hence for any smooth 1D solution with compactly supported initial deviations of $`(U - 1/s, p)`$, inside every interior cone $`\lvert x\rvert \le (s - \epsilon)t`$ after the fronts escape one has exact $`e = p = 0`$ and therefore exact $`q_3 - j = -w/a \le 0`$ pointwise, whereas for decaying initial deviations one obtains $`e, p \to 0`$ and $`\limsup(q_3 - j) \le 0`$ inside the interior cone (excluding any stationary positive interior excess behind escaped fronts at $`a > 0`$, an identity broken at $`\alpha > 0`$). Conversely, exact equatorial phase fronts $`\phi = at + g(x - \epsilon st)`$ ($`\epsilon = \pm 1, u_0 = g', \sqrt{D} = s + \epsilon a u_0 > 0`$) carry $`q_3 - j = -\epsilon u_0/[s(s + \epsilon a u_0)]`$, $`p = \epsilon s e`$, and $`\epsilon\Delta\psi = -Q + a E = -s^2 Q + a W`$, so every nontrivial zero-winding front carries strictly positive charge $`Q = a E = a W/s^2 > 0`$ (arbitrary smooth flat profiles exist **only** at $`\alpha = 0, c^2 = b`$; matching $`W`$ between opposite-sign packets at $`a^2 = 1/2`$ still leaves $`\Delta E = 2a\lvert Q\rvert`$, and both fronts have fixed speed $`s`$ with no $`dP/dv`$ inertia).*

**Theorem 3.2 (Volumetric Hopf-Sector Weak Minimizer on $`\mathbb{R}^3`$, Sharp $`j^{1/4}`$ Polar-Cap Deficit Protection, and Free-Lattice Tetrahedral Shear Re-Selection).**
1. *(Weak volumetric existence for $`\mathcal{H} \neq 0`$ on $`\mathbb{R}^3`$.) For $`0 < a < 1`$ and $`\alpha > 0`$, in the Sobolev class $`N - e_1 \in L^6(\mathbb{R}^3), dN \in L^2, z = N_3 \in L^2, J \in L^1 \cap L^2`$ ($`A = \mathrm{curl}(-\Delta)^{-1} J`$), constructing local $`W^{1,2}`$ unit-quaternion lifts $`U \in S^3`$ proves integer quantization of the Hopf invariant $`\mathcal{H} = (16\pi^2)^{-1}\int A \cdot J \in \mathbb{Z}`$ with $`16\pi^2\lvert\mathcal{H}\rvert \le C\|J\|_1^{2/3}\|J\|_2^{4/3}`$ and $`W \ge I_a \ge (1 + 2\alpha)^{-1}\int(\lvert J\rvert + \alpha\lvert J\rvert^2)`$. Concentration-compactness of $`A`$ yields a weak global minimizer of $`I_a`$ over all $`\mathcal{H} \neq 0`$ attaining $`M > 0`$ with strong $`L^2`$ convergence of $`(B, J, z)`$ after translation (a weak relative equilibrium under compactly supported smooth tangent rotations; classical regularity and attainment of $`\lvert\mathcal{H}\rvert = 1`$ remain open, while globally liftable constant-infinity phases and $`\alpha = 0`$ scale-stationary 3D solitons are excluded by exact scaling).*
2. *(Sharp $`j^{1/4}`$ polar-cap deficit protection as $`s \downarrow 0`$.) At fixed $`\alpha > 0`$, $`a`$ bounded away from $`0`$ (e.g., $`a \ge 1/2`$, uniformly as $`s \downarrow 0`$), and any latitude threshold $`0 < \eta < 1`$, let $`U = \{N_3 > \eta\}`$ (or $`\{N_3 < -\eta\}`$), $`V_U = \lvert U\rvert`$, and $`Q_U = \int_U (q_3 - j)`$. Weighted helicity invariance $`J_w = w(N) J`$ and Legendre testing at $`\pm\omega K`$ ($`1 < \omega < (1 - \eta^2)^{-1/2}`$) yield*

```math
V_U \ge c_{\eta,\alpha} \frac{\lvert H\rvert^3}{W^3}, \qquad \lvert Q_U + j V_U\rvert \le \int_U \lvert q_3\rvert \le C_\eta W, \qquad Q_U \ge 0 \implies W \ge c_{\eta,\alpha}\lvert H\rvert^{3/4} j^{1/4},
```

   *with both caps guaranteed to co-occur inside a single finite ball $`B_R(X)`$ at bounded $`W`$. Thus at bounded $`W`$ and $`H \neq 0`$, $`Q_U < 0`$ ($`Q_U/(j V_U) = -1 + O(1/j)`$) is unconditionally protected on every Cauchy slice as $`s \downarrow 0`$, and the $`j^{1/4}`$ exponent is **sharp**: shrinking a smooth compact $`H = 1`$ probe with an internal cap plateau to scale $`r = j^{-1/4}`$ raises $`Q_U`$ to $`0`$ along a continuous Cauchy-data path preserving exact global $`P = Q = 0`$ and zero orbital angular momentum at peak cost $`O(j^{1/4})`$ (whereas a fixed coordinate ball without latitude indicator can be neutralized at $`O(1)`$ cost via an equatorial plateau).*
3. *(Free-lattice shear re-selection on the degree-$`2`$ Eisenstein torus.) On the fixed-area degree-$`2`$ Eisenstein transverse 2-torus under rotating background with fixed small $`r = a^2/\alpha > 0`$ followed by $`\alpha \downarrow 0`$, eliminating normal deformations, the three Möbius boosts ($`H_b = 8 G/3`$, vertex coupling $`b_v = 2\langle xyz\rangle/\sqrt{3}`$), and the two area-preserving lattice shears ($`\Lambda > 0`$, edge-midpoint coupling $`d_e = \tfrac{1}{6}\langle(1 - \tfrac{5}{2}\sigma - \tfrac{9}{2}p)/F\rangle`$) reduces the transverse energy to*

```math
I_{\mathrm{rel}} = 8\pi + \alpha\Bigl[G + \frac{r S}{6} - r^2\bigl(C_v u(e) + C_e(1 - u(e))\bigr) + O(r^3)\Bigr] + O_r(\alpha^2), \qquad C_v = \frac{S^2 b_v^2}{2 H_b}, \quad C_e = \frac{S^2 d_e^2}{2\Lambda},
```

   *where $`u(e) = 3\sum_{i<j} e_i^2 e_j^2 \in [0, 1]`$ ($`u = 1`$ at vertices, $`u = 0`$ at edge midpoints). Holding the lattice fixed sets $`C_e = 0`$ and selects tetrahedral vertex axes; releasing the two shears strictly reverses the selection because **$`C_e > C_v`$**, proved independently of torus grids by exact rational sphere-monomial expansions in `cert.json` ($`I = \sqrt{3}\lvert K(e^{-i\pi/3})\rvert^2/\pi < 1.467`$, $`0 \le F \le 4/3`$: already at order $`n = 4`$, $`d_e > 0.074444, b_v < 0.085528, \Lambda/G < 0.946070 \implies C_e/C_v > 2.13549`$). The isolated nondegenerate minima switch to the edge-midpoint axes (where mean latitude vanishes identically by symmetry), and modulating the negative vertex shear direction by $`(\epsilon/q) u\sin(q n\cdot b)`$ creates a negative energy mode preserving exact global $`(P, Q)`$ even inside a large **fixed** covering lattice; releasing the area $`S`$ still gives $`\partial_S I_{\mathrm{rel}} < 0`$ with no equilibrium size.*

### Tier II — Primary-Verified Data Tables (Package 207)

#### Table 3. Package 207: Rotating-Background 1D Subsonic Branch (`slip.json`), Sonic-Edge Inertia Reversal (`edge.json`), and Spiral / Derivative Controls (`controls.json`)

| Certificate (`packet_207/raw/`) | Parameters ($`a, \alpha, v/s`$ or $`k/a`$) | Primary Charge / Curvature / Derivative | Energy / Momentum / Phase Observable | Sonic Wing / Asymptotic Audit |
|---|---|---|---|---|
| `slip.json` ($`a = 0.25 / 0.6, \alpha = 0`$) | $`\beta = 0.6, n = 96`$ | $`Z_{\max} = 0.640000`$, $`Q = -1.600000`$ (both) | $`W = 0.400000 / 0.960000`$, $`R = 0.478853 / 1.390943`$, $`\Delta\psi = 1.854590`$ | $`\lvert E\rvert, \lvert P\rvert \le 1.812\mathrm{e}{-15}`$; wing `-0.4034 / -1.1719` |
| `slip.json` ($`a = 0.6, \alpha = 0.003095`$) | $`\beta = 0.99 / 0.9999, n = 96`$ | $`Q = -0.288182 / -0.038156`$, $`Z_{\max} = 0.022593 / 0.002872`$ | $`W = 0.176863 / 0.065621`$, $`E = 0.003954 / 0.042728`$, $`P = 0.003131 / 0.034179`$ | wing flips `-32.8204` to `+1514.8823` while $`Q < 0`$ |
| `slip.json` ($`a = 0.6, \alpha = 0.04 / 1`$) | $`\beta = 0.9999, n = 96`$ | $`Q = -0.057950 / -0.053458`$, $`Z_{\max} = 0.031875 / 0.254719`$ | $`W = 0.257571 / 0.772802`$, $`R = 0.320938 / 0.939641`$ | wing `+2026.5232` / `+1824.5721`; $`\Delta\psi = 0.193148 / 0.534029`$ |
| `slip.json` ($`a = 0.9, \alpha = 0.003095 / 0.04 / 1`$) | $`\beta = 0.9 / 0.99 / 0.9999, n = 96`$ | $`Q = -0.931842 / -0.731787 / -0.436758`$ | $`E = -0.041064 / -0.079291 / +0.920328`$; $`W = 0.797593 / 0.579317 / 1.313410`$ | wing `-10.1815` / `+206.7252` / `+27428.2647` |
| `controls.json` (`mass`, $`a = 0.6, \beta = 0.99`$) | $`\alpha = 0 / 0.04 / 1`$, step `0.0005` | $`R'`$: `-13.295667` / `-7.658202` / `+5.583747` | $`W'`$: `-10.530212` / `-6.065294` / `+4.422383`; $`P'`$: `0.000000` / `+3.438195` / `+11.292026` | $`Q'`$: `17.550354` / `17.208895` / `15.394039` ($`R'`$ flips sign!) |
| `edge.json` ($`a = 0.6, n = 96`$, div `32`) | $`\alpha = 0 / 0.003095`$, $`1 - \beta^2 = 10^{-3}, 10^{-7}`$ | $`\sqrt{K_0} R'`$ ($`\alpha = 0`$): `-1.500183` / `-1.500183` (lim `-1.500000`) | $`\sqrt{K_0} R'`$ ($`\alpha = 0.003095`$): `-0.620079` ($`10^{-3}`$) to `+2.598015` ($`10^{-7}`$) | analytic limit $`2bM/a = +2.663386`$ |
| `edge.json` ($`a = 0.6, n = 96`$, div `32`) | $`\alpha = 0.04 / 1`$, $`1 - \beta^2 = 10^{-3}, 10^{-7}`$ | $`\sqrt{K_0} R'`$ ($`\alpha = 0.04`$): `+1.098249` / `+2.609046` (lim `+2.627160`) | $`\sqrt{K_0} R'`$ ($`\alpha = 1`$): `+1.869714` / `+2.306856` (lim `+2.311111`) | confirms non-commuting sonic sign flip |
| `controls.json` (`spiral`, $`a = 0.45`$) | $`\alpha = 0 / 0.003095 / 1`$, $`k/a = 0.25 / 0.75 / 1.1`$ | $`q_{\mathrm{abs}}`$ ($`\alpha = 0`$): `0.499952 / 0.471364 / 0.440727` | curv ($`\alpha = 0`$): `+0.210917` / `+0.092800` / `-0.041649` | curv ($`\alpha = 1`$): `+0.196868` / `+0.089996` / `-0.042233` (zero at $`k = a`$) |

#### Table 4. Package 207: Exact Phase Fronts (`front.json`), Hopf-Cap Probe (`controls.json`), Free-Lattice Shear Competition (`shear.json`), and Exact Rational Certificates (`cert.json`)

| Certificate (`packet_207/raw/`) | Setup / Order / Grid | Primary Charge / Ratio / Stiffness | Secondary Energy / Bound | Exact Analytical / Rational Audit |
|---|---|---|---|---|
| `front.json` ($`a = 0.6, n = 128`$, $`\alpha = 0`$) | deg `3` ($`\Delta\psi = 0`$) vs. deg `4` ($`\Delta\psi = -0.060000`$) | deg `3`: $`Q = +0.009474`$, $`E = +0.015789`$, $`W = 0.010105`$ | deg `4` ($`\epsilon = -1 / +1`$): $`Q = -0.086282 / +0.102860`$, $`E = -0.043804 / +0.071434`$ | deg `4` $`W = 0.007965 / 0.009718`$, $`\min D = 0.640000 / 0.495657`$ |
| `front.json` ($`a = 1/\sqrt{2}`$ & `0.9`, deg `4`) | $`n = 128, d = -1, \epsilon = -1 / +1`$ | $`a = 1/\sqrt{2}`$: $`Q = -0.096265 / +0.118460`$, $`W = 0.006930 / 0.008764`$ | $`a = 0.9`$: $`Q = -0.152380 / +0.198626`$, $`W = 0.004155 / 0.005608`$ | $`\Delta\psi = -0.053033 / -0.032692`$; $`P = \epsilon s E`$ exact |
| `controls.json` (`ball`, $`\eta = 0.5`$) | $`H = 1`$ Hopf cap, $`n = 12 / 24 / 48`$ | lift degree: `0.999999749` / `1.000000000` / `1.000000000` | cap vol `0.374741`, $`\int\lvert B\rvert^2 = 27.543828`$ (`n = 48`) | $`\int\lvert J\rvert^2 = 260.49371`$, $`\int\lvert J\rvert = 9.075087`$ (`n = 48`) |
| `shear.json` ($`n = 96, h = 0.0005`$) | degree-2 Eisenstein cell ($`G = 885.885036`$) | $`\lvert B_v\rvert = 0.046861813`$, $`\Lambda_{\mathrm{Re}\,\tau} = 1798.35079`$ | $`C_v = 4.647957\mathrm{e}{-07}`$, $`C_e = 1.168509\mathrm{e}{-05}`$ | edge/vertex ratio $`C_e/C_v = 25.140273`$ |
| `cert.json` (order $`n = 4`$, exact rational) | sphere-monomial bounds (outward rounded) | $`d_e \ge 0.074444`$, $`b_v \le 0.085528`$ | $`\Lambda/G \le 0.946070`$ | certified $`C_e/C_v \ge 2.135492 > 1`$ |
| `cert.json` (order $`n = 8 / 16`$, exact rational) | sphere-monomial bounds (outward rounded) | $`d_e \ge 0.085400 / 0.094651`$; $`b_v \le 0.079183 / 0.074890`$ | $`\Lambda/G \le 0.907738 / 0.883481`$ | certified $`C_e/C_v \ge 3.417198 / 4.821420`$ |
| `cert.json` (order $`n = 24 / 32`$, exact rational) | sphere-monomial bounds (outward rounded) | $`d_e \ge 0.099131 / 0.101901`$; $`b_v \le 0.073058 / 0.071986`$ | $`\Lambda/G \le 0.873518 / 0.867788`$ | certified $`C_e/C_v \ge 5.620665 / 6.157776`$ |

---

<a id="p208"></a>
## 4. Neutral Optical-Compensation Breakdown, Nonlinear Word Distinguishability, Equivariant Bloch Instability, and the Static Spatial-Current Tilt Law (Package 208)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Moving Geodesic-Frame Instability, Exact Meridional Roll Transfer, Linearly Indistinguishable Neutral Words Separated Nonlinearly, and Periodic-Ring Optical Compensation Breakdown).**
*Consider the unmodified quiet action ($`a = 0, b = 1, \alpha \ge 0`$):*
1. *(Transverse instability of moving geodesic frames and exact smooth meridional roll.) On the exact traveling-frame class $`N = R(u)(\cos ky, \sin ky, 0)`$ ($`u = t - x`$, $`R \in SO(3)`$ arbitrary smooth periodic, $`A = 1 + k^2`$, zero integrated 2D area flux across every closed spatial 2-cycle), spectral continuation of the truncated real Fourier-Bloch pencil proves existence of a smooth exponentially growing mode $`e^{\lambda t} w(u, y)\cos(lz)`$ ($`\lambda > 0`$) for **every** transverse wavenumber $`0 < \lvert l\rvert < \lvert k\rvert/\sqrt{A}`$ regardless of $`R(u)`$ or period repetition (with exact static rate $`\lambda = \sqrt{k^2/A - l^2}`$ at constant $`R`$). At $`\alpha = 0`$ and $`R = I`$, the exact rolling heteroclinic evolution $`N = (\cos f\cos ky, \cos f\sin ky, \sin f)`$, $`f = 2\arctan e^{\lambda t}`$ ($`\lambda = k/\sqrt{1 + k^2}`$, $`D = A^2/A_0 \ge 1/A_0 > 0`$, $`P = Q = 0`$, energy identically equal to equilibrium) passes smoothly through the north pole with decoupled linear $`e^{ipz}`$ equations in $`(h, g)`$ along $`(N_f, e_\phi)`$, where $`\delta\mathcal{F}`$ vanishes at first order for $`g`$ while $`\delta q_3 = (k/A)(c g' - c' g)`$ detects it smoothly through the pole.*
2. *(Neutral lightlike-word transmission, rank-2 current vs. rank-$`\le 1`$ area readout, and exact nonlinear distinguishability at $`\alpha = 0`$.) Any smooth unidirectional null wave $`N = n(u)`$ ($`u = t - x, D = 1`$) globally saturates $`e - p_x \ge 0`$ in 3D. Linear counter-propagating perturbations in a parallel frame obey $`4\xi_{uv} + 4 M(u)\xi_{vv} - \Delta_\perp\xi = 0`$ ($`M = \lvert y\rvert^2 I - \beta y y^{\mathsf{T}}, \beta = 2\alpha/(1 + 2\alpha)`$), giving unitary period transmission $`U(\omega, p) = R_{\mathcal{A}}\mathcal{P}\exp(i\omega\int_0^L M\,du)\exp(-i L\lvert p\rvert^2/(4\omega))`$ and, when $`\mathcal{A} = 0 \bmod 2\pi`$, two slow cones $`\Omega_+ = (\mu k + \sqrt{k^2 + (1 + \mu)\lvert p\rvert^2})/(1 + \mu)`$. The average current-variation readout $`B = \langle n \times E\rangle`$ achieves rank $`2`$, whereas the area-variation readout $`\langle\kappa_u\rangle = \det(\xi, d)/L`$ ($`d = \int_0^L y\,du`$) has rank at most $`1`$. Composing spherical quarter-circles ($`C`$ = triangle $`e_3 \to e_1 \to e_2 \to e_3`$, holonomy $`+\pi/2`$; $`P_i`$ = full great circle along $`e_i`$) into the three 28-quarter words*

```math
A = \bigl(C P_1 C^{-1} P_1^{-1}\bigr)^2, \qquad B_0 = \bigl(C C^{-1} P_1 P_1^{-1}\bigr)\bigl(C C^{-1} P_2 P_2^{-1}\bigr), \qquad A^{-1}
```

   *produces **identical** pointwise $`e, p_x`$, identical $`E, P, Q = 0`$, zero holonomy $`\mathcal{A} = 0`$, and **identical** full linear transmission $`U(\omega, p)`$ for all $`\omega \neq 0, p`$ and all $`\alpha \ge 0`$ ($`16`$ quarters on axis 1, $`12`$ on axis 2), yet distinct internal area vectors $`d_A = -4\pi(1, 1), d_{B_0} = 0, d_{A^{-1}} = +4\pi(1, 1)`$ and strictly positive $`yz`$-minor of $`B`$. At $`\alpha = 0`$, exact characteristic graph coordinates ($`N_{uv} = -(N_u\cdot N_v)N`$, $`J = 1 - a_1 b_1 > 0`$) reduce nonlinear counter-propagating collisions to the exact sine-Gordon integral equation $`\theta(r, s) = \chi(s) - \phi(r) + h(r, s)`$, $`h(r, s) = -\int_0^r\!\int_0^s\sin\theta\,dt\,dl`$: (i) $`B_0`$ is **identically nonlinearly transparent** on every admissible probe; (ii) $`A`$ produces signed quadratic transverse deflection $`N_{\mathrm{out}}\cdot T_\perp = \tfrac{1}{2} c_1 s^2 + \tfrac{1}{3} c_2 s^3 + O(s^4)`$ with $`c_1 = -\det(d_A, T)`$ ($`c_1/2 = -2\pi`$ at $`\chi = 0`$, $`+2\pi`$ at $`\chi = \pi/2`$, reversed on $`A^{-1}`$); and (iii) even along the blind diagonal $`\chi = \pi/4`$ where $`c_1 = 0`$, the oriented development area gives $`c_2 = -2\pi^2 \neq 0`$, separating $`A`$ from $`B_0`$ at cubic order. Finally, for non-planar curves with non-constant speed, implicit-function deformations at identical $`(E, P, Q)`$ generically shift $`\mathcal{A} \neq 0 \bmod 2\pi`$, destroying the two zero-Bloch-phase slow cones without loss of unitarity.*
3. *(Exact orbital instability of optical compensation on a closed spatial ring at $`\alpha = 0`$.) Colliding the four-meridian neutral train $`A_\delta`$ (longitudes $`0, \delta, \pi, \pi + \delta`$, exact $`Q = 0`$, holonomy $`\mathcal{A} = 4\delta`$, $`\delta`$-independent energy $`W_0`$) against a returning 1024-pair counter-propagating train $`B`$ (half-angle $`d = \pi/512`$, identical $`W_0`$, opposite $`P_x`$, exact $`Q = 0`$) on a spatial ring of period $`T - W_0`$ ($`T = 256`$, total $`E = 2 W_0, P = Q = 0`$) yields an exact $`2`$-encounter periodic solution at $`\delta = 0`$ confined to a single great circle. Yet for arbitrarily small $`\delta = \pm\pi/(8m)`$ at **identical** $`(E, P, Q)`$ and identical local energy density, exact Lipschitz iteration of the angle equation proves*

```math
\sup_{0 \le l \le d}\bigl\lvert \chi_m(l) \mp \pi/2\bigr\rvert \le \frac{3\pi}{8}\bigl(e^{4\pi d} - 1\bigr) < 0.1,
```

   *rotating the tip of $`B`$ by $`> 0.98 d`$ out of the initial great-circle plane (uniform distance $`\ge 0.98 d/3`$ from every great circle) after $`m`$ encounters — proving exact orbital instability of optical compensation with zero energy loss.*

**Theorem 4.2 (Equivariant Static Band Bloch Instability and the Universal Static Spatial-Current Tilt Law).**
1. *(Equivariant static band Bloch instability.) Let $`N = R_3(ky) n(x)`$ ($`k \neq 0`$, $`n_3`$ nonconstant, $`\alpha \ge 0`$, integer $`y`$-turns, zero primary area fluxes, arbitrary oblique $`x`$-step $`L`$) be any smooth static solution. For **every** nonzero Bloch phase $`e^{i\theta} \neq 1`$ along the $`x`$-step (including period doubling and tripling), completing the square in the longitudinal phase variation (invertible for $`e^{i\theta} \neq 1`$ without fixing $`j`$) and cutting the Sturm-Liouville Jacobi zero $`f'`$ (or $`\cos f`$ if poles are reached) between adjacent simple zeros produces a strictly negative second-variation mode and genuine exponential linear growth in full 3D dynamics (even though unidirectional $`z`$-waves $`R(t - z) n_0(x, y)`$ carry exact rank-2 current coupling at zero mean area flux and arbitrarily cheap relative phase shifts $`4\delta/k`$ at $`Q = 0`$).*
2. *(Universal static spatial-current tilt law.) Let $`N`$ be **any** smooth static periodic solution on a flat 3-torus with positive kinetic metric $`K > 0`$, and denote its three mean vector spatial Noether currents by $`j_i = \langle N \times \mathcal{L}_{N_i}\rangle`$ ($`i = 1, 2, 3`$). Perturbing by $`N_\epsilon = \exp(\epsilon [X(x)]_\times) N`$ with $`X(x) = A\cos(p\cdot x) + B\sin(p\cdot x)`$ yields the exact average second variation*

```math
\left.\frac{d^2}{d\epsilon^2}\langle W_{\mathrm{dens}}\rangle\right|_0 = \sum_{i=1}^3 p_i\,j_i \cdot (A \times B) + \left\langle \partial_{\nabla N}^2 W_{\mathrm{dens}}\bigl[(X_i \times N)_i, (X_i \times N)_i\bigr]\right\rangle = \sum_{i=1}^3 p_i\,j_i \cdot (A \times B) + O(\lvert p\rvert^2).
```

   *Because the $`O(\lvert p\rvert)`$ term is skew-symmetric in $`(A, B)`$ and reversible in sign, **complete vanishing of all three vector spatial currents $`j_1 = j_2 = j_3 = 0`$ is strictly necessary for long-wavelength stability** (whenever any $`j_i \neq 0`$, Schur reduction onto the $`p = 0`$ rotational kernel yields a negative branch $`\omega^2 \propto -\lvert p\rvert`$ with growth rate $`O(\sqrt{\lvert p\rvert})`$; inapplicable to moving backgrounds with gyroscopic terms). On the standing $`k = 1`$ band map, $`j_y = -k e_3\langle 2 F'(D)\cos^2 f(1 + f'^2)\rangle \neq 0`$ immediately triggers linear descent at both period doubling and tripling.*

### Tier II — Primary-Verified Data Tables (Package 208)

#### Table 5. Package 208: Linearly Indistinguishable Neutral Words & Cones (`light.json`), Exact Nonlinear Scattering (`probe.json`), and Open-Arc Laboratory Subtraction (`tilt.json`)

| Certificate (`packet_208/raw/`) | Word / Regime / Parameters | Primary Linear / Nonlinear Observable | Secondary Observable / Component | Convergence / Exact Audit |
|---|---|---|---|---|
| `light.json` (`rows`, $`n = 64`$) | `comm` ($`A`$) vs. `retrace` ($`B_0`$) vs. `reverse` ($`A^{-1}`$) | identical $`E = P_x = 28.182437`$, $`\lvert Q\rvert \le 1.948\mathrm{e}{-15}`$ | $`d_1 = d_2`$: `-12.566369` / `0.000000` / `+12.566369` ($`\mp 4\pi`$) | $`\sigma(B)`$: `(0.669564, 0.317722)` (`comm`/`rev`), `(0.574447, 0.468267)` (`retrace`) |
| `light.json` (`cones`, $`\alpha = 0 / 0.003095`$) | tilt $`0^\circ`$ vs. $`90^\circ`$, counts `16 / 12` | $`\mu_{1,2}`$ ($`\alpha = 0`$): `0.251629` / `0.251629`; ($`\alpha = 0.003095`$): `0.250744` / `0.250965` | $`\Omega_+`$ at $`0^\circ`$: `0.597918` (`0`), `0.599048 / 0.598765` (`0.003095`) | $`\Omega_+`$ at $`90^\circ`$: `0.893845` (`0`), `0.894161 / 0.894082` (`0.003095`) |
| `light.json` (`cones`, $`\alpha = 0.04 / 1`$) | tilt $`0^\circ`$ vs. $`90^\circ`$, counts `16 / 12` | $`\mu_{1,2}`$ (`0.04`): `0.240978 / 0.243641`; (`1`): `0.155770 / 0.179735` | $`\Omega_+`$ at $`0^\circ`$: `0.611632 / 0.608182` (`0.04`), `0.730448 / 0.695296` (`1`) | $`\Omega_+`$ at $`90^\circ`$: `0.897673 / 0.896711` (`0.04`), `0.930174 / 0.920678` (`1`) |
| `probe.json` (`comm`, $`n = 16, \epsilon = 2^{-8}`$) | $`\chi = 0 / \pi/4 / -\pi/4 / \pi/2`$ | even$`/\epsilon^2`$: `-6.281888` / `-0.000209` / `-8.881050` / `+6.281594` | odd$`/\epsilon^3`$: `-19.721977` / `-6.579968` / `-6.568137` / `+6.573882` | matches $`\mp 2\pi \approx \mp 6.2832`$ and $`-2\pi^2/3 \approx -6.5797`$ |
| `probe.json` (`retrace`, $`n = 16, \epsilon = 2^{-8}`$) | $`\chi = 0 / \pi/4 / -\pi/4 / \pi/2`$ | side$`(+)`$ at $`\chi = 0`$: `1.149e-20`; others $`\le 9.630\mathrm{e}{-35}`$ | even$`/\epsilon^2`$: `8.050e-16` (`0`), `0.000000` (others) | exact nonlinear transparency of $`B_0`$ |
| `probe.json` (`reverse`, $`n = 16, \epsilon = 2^{-8}`$) | $`\chi = 0 / \pi/4 / -\pi/4 / \pi/2`$ | even$`/\epsilon^2`$: `+6.281574` / `-0.000237` / `+8.881050` / `-6.281908` | odd$`/\epsilon^3`$: `-6.573882` / `+6.580017` / `+6.568088` / `+19.721977` | exact sign reversal relative to `comm` |
| `tilt.json` (`lab`, open arc 1, $`\chi = 0`$) | $`\epsilon = \pm 1/32`$ vs. $`\pm 1/256`$ | shift $`d`$: `3.983647e-04` / `6.224448e-06`; $`\Delta`$: `3.422069e-04` / `5.346983e-06` | lab ($`\pm 1/32`$): `+0.0309029` / `-0.0315870` (even shift!) | shifted ($`\pm 1/32`$): `+0.0312449` / `-0.0312449` (pure odd $`\sin\epsilon`$) |

#### Table 6. Package 208: Periodic-Ring Instability (`ring.json`), Exact Meridional Roll (`roll.json`), Meridional Phase Comparison (`meridian.json`), and Standing-Section Tilt Law (`tilt.json`)

| Certificate (`packet_208/raw/`) | Parameters / Grid | Primary Observable | Secondary Observable | Convergence / Exact Audit |
|---|---|---|---|---|
| `ring.json` ($`n = 14, m = 4 / 8`$) | $`\delta = +\pi/(8m)`$ vs. $`\delta = 0`$, $`E = 8.052125`$ | tip angle: `+1.571272` / `+1.571052` (vs. `0` at $`\delta = 0`$) | tip $`y`$: `+0.006136` / `+0.006136` ($`Q_x = -0.006136`$) | phase err `0.000969` / `0.000531`; $`\delta = 0`$ $`Q_y = +0.006136`$ |
| `ring.json` ($`n = 14, m = 16 / 32`$) | $`\delta = +\pi/(8m)`$ vs. $`\delta = 0`$, $`E = 8.052125`$ | tip angle: `+1.570938` / `+1.570879` (lim $`\pi/2 \approx 1.5708`$) | tip $`y`$: `+0.006136` / `+0.006136` ($`Q_y = -8.663\mathrm{e}{-07} / -5.099\mathrm{e}{-07}`$) | phase err `0.000304` / `0.000189`; $`\lvert\delta\rvert \to 0`$ with finite $`O(d)`$ twist |
| `roll.json` ($`k = 1, n = 2048`$) | $`\tau = -8 / -2 / 0 / +2 / +8`$ | $`D`$: `1.999999` / `1.861194` / `0.500000` / `1.861194` / `1.999999` | $`\mathcal{F}_{ty}`$: `-0.000474` / `-0.181190` / `0.000000` / `+0.181190` / `+0.000474` | $`\tau = +8`$ norms: $`0.5h = 20797.0279`$, $`0.5g = 1.415668`$, $`1h = 1.935263`$, $`1g = 1.451325`$ |
| `meridian.json` ($`a = 0.6, n = 128`$) | $`\alpha = 0 / 0.04`$, $`u_0 = 0.04 / 4`$ | $`I`$: `+2.295581 / -0.535263` (`0`), `+2.403299 / -0.468386` (`0.04`) | $`\sigma`$: `-0.665694 / +0.333617` (`0`), `-0.695244 / +0.311190` (`0.04`) | $`I_2`$ matches $`I`$ to `< 1.4e-05` |
| `tilt.json` (`maps`, $`\alpha = 0, n = 64`$) | $`k = 1, \psi = 0`$, $`L = 9.644231`$ | $`W = 0.396720`$, $`I_h = 0.755084`$, $`j_y = -0.502292`$, $`K = 0.509496`$ | $`q = \pm 1/2`$: `-0.123770` / `+0.378505` (exact `-0.123772` / `+0.378520`) | $`q = \pm 1/16`$: `-0.029402` / `+0.033383` (exact `-0.029403` / `+0.033383`) |
| `tilt.json` (`maps`, $`\alpha = 0.003095, n = 64`$) | $`k = 1, \psi = 0`$, $`L = 9.655959`$ | $`W = 0.397034`$, $`I_h = 0.756803`$, $`j_y = -0.503844`$, $`K = 0.510876`$ | $`q = \pm 1/2`$: `-0.124200` / `+0.379626` (exact `-0.124203` / `+0.379641`) | $`q = \pm 1/16`$: `-0.029494` / `+0.033485` (exact `-0.029495` / `+0.033486`) |
| `tilt.json` (`maps`, $`\alpha = 0.04, n = 64`$) | $`k = 1, \psi = 0`$, $`L = 9.776979`$ | $`W = 0.400649`$, $`I_h = 0.775665`$, $`j_y = -0.520696`$, $`K = 0.526085`$ | $`q = \pm 1/2`$: `-0.128824` / `+0.391855` (exact `-0.128827` / `+0.391869`) | $`q = \pm 1/16`$: `-0.030488` / `+0.034598` (exact `-0.030489` / `+0.034599`) |

---

<a id="p209"></a>
## 5. Static Flat-Torus Classification via Conformal Möbius-Boost Trace, Complete $`\alpha = 0`$ Transverse Relaxation, and Square vs. Triangular Double-Cover & Long-Wave Instability (Package 209)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Conformal Möbius-Boost Trace Identity, Complete $`\alpha = 0`$ Static Flat-Torus Classification, Global Holomorphic Energy Bound, and Complete $`\alpha = 0`$ Transverse Relaxation).**
*Consider smooth maps $`N : T^3 \to S^2`$ on an arbitrary flat 3-torus with spatial singular values $`s_1, s_2`$ ($`X = s_1^2 + s_2^2, B = s_1^2 s_2^2, D = 1 + X + B`$) under the unmodified quiet action ($`a = 0, b = 1, \alpha \ge 0`$):*
1. *(Exact conformal Möbius-boost trace identity and complete $`\alpha = 0`$ classification.) Applying the one-parameter conformal Möbius boost $`m \mapsto (m + t)/(1 + tm)`$ along each axis $`a`$ of an orthonormal triad generates tangent variations $`V_a = a - (a\cdot N)N`$ obeying the exact identity (holding for second curve derivatives even off-shell, and equal to the static Hessian sum on any critical map):*

```math
(1 + 2\alpha)\sum_{a=1}^3 \mathcal{H}[V_a, V_a] = \int_{T^3}\left(8\alpha B - \frac{(s_1^2 - s_2^2)^2}{D^{3/2}}\right).
```

   *Therefore:*
   - *At $`\alpha = 0`$, nonnegative static Hessian forces **$`s_1 = s_2`$ pointwise**, yielding $`D = (1 + j)^2`$ ($`j = s_1^2`$), $`\Delta N + X N = 0`$, and $`K = I`$. Constant maps have rank `0` and nonnegative Hessian; for any nonconstant map, real-analyticity (proved via the $`H^2`$ algebra factorial recursion $`a_{m+2} \le C\sum \binom{m}{b,c,d} a_b a_{c+1} a_{d+1}`$) and geodesic constancy of the kernel direction $`T`$ force $`v \cdot \nabla N \equiv 0`$ along a closed lattice vector $`v`$, reducing **every** nonconstant linearly stable static map on a flat 3-torus at $`\alpha = 0`$ to a **holomorphic (or antiholomorphic) map of a flat 2-torus to $`S^2`$** of degree $`d \ge 2`$ (hence strictly nonzero primary area flux). Every genuinely 3D static map and every nonconstant zero-primary-flux static map at $`\alpha = 0`$ possesses an exponentially growing linear mode.*
   - *At $`\alpha > 0`$, any linearly stable static map with $`\int B > 0`$ must satisfy the necessary threshold*

```math
\alpha \ge \alpha_{\mathrm{tr}}[N] := \frac{\int (X^2 - 4B) D^{-3/2}}{8\int B},
```

*nonconstant rank-$`\le 1`$ static maps are linearly unstable for every finite $`\alpha \ge 0`$ (constant maps have rank `0` and nonnegative Hessian), stationary maps lying in an open hemisphere are constant, and any family of nonconstant zero-primary-flux linearly stable static maps lacks $`C^1`$-compactness on a fixed nondegenerate 3-torus as $`\alpha \downarrow 0`$.*
2. *(Global holomorphic minimum, exact zero mean currents, and unidirectional wave family.) On a flat 3-torus of primitive layer length $`L`$ and primary degree $`d \ge 2`$, Legendre testing at $`\mp N_z`$ proves at $`\alpha = 0`$ the global lower bound*

```math
E \ge 4\pi d L + \lvert P_z\rvert,
```

   *certifying that every holomorphic exception is a **global energy minimizer** on every finite covering at $`P = 0`$ with all three mean vector spatial currents vanishing identically ($`J_x = -N_y, J_y = N_x, J_z = 0 \implies \langle J_i\rangle = 0`$), while on a direct-product (or period-compatible oblique) 3-torus any smooth periodic holomorphic path $`N = n(t - z, x, y)`$ is an exact 3D solution saturating $`E - P_z = 4\pi d L`$ (no free-metric equilibrium since $`4\pi d L`$ shrinks with $`L`$; at $`\alpha > 0`$, $`w \ge \mathcal{F}_{xy} + \alpha\mathcal{F}_{xy}^2/(1 + 2\alpha)`$ is strictly unattained on a torus).*
3. *(Complete $`\alpha = 0`$ transverse relaxation and readout ranks.) At $`\alpha = 0`$ around any smooth degree-$`d`$ holomorphic map ($`N_y = J N_x, \mathcal{D} V = (\nabla_x + J\nabla_y)V`$), the exact Hessian is $`\mathcal{H}[V] = \int \lvert\mathcal{D} V\rvert^2/(1 + j) + \lvert\partial_z V\rvert^2`$ with $`4d`$-dimensional real $`p = 0`$ kernel. At **every** transverse Bloch wavevector $`p_\perp = (p_x, p_y)`$, $`\mathcal{D}_p = \mathcal{D} + i(p_x + J p_y)`$ obeys*

```math
\mathcal{D}_p \mathcal{D}_p^\dagger = -(\nabla_x^p)^2 - (\nabla_y^p)^2 + j > 0, \qquad \omega^2 = p_z^2 \quad (\text{exact at all } p_\perp),
```

   *giving zero cokernel everywhere, smooth continuation of the $`4d`$-dimensional kernel across the full Brillouin zone (integrating via the implicit function theorem to genuine nonlinear families on commensurate coverings), and exact dispersion $`\omega^2 = p_z^2`$ with zero transverse group velocity and zero fourth-order correction — completely annulling the positive frozen-shift stiffness $`c_{\mathrm{frozen}}^2(V) = \int\lvert V\rvert^2/(1 + j)/\int\lvert V\rvert^2 > 0`$. At $`p = 0`$, the linear current and area readouts $`\mathcal{Q}(V) = \langle N \times V\rangle`$ and $`\mathcal{A}_i(V) = \langle N \cdot (V \times N_i)\rangle`$ have ranks `3`, `2`, and jointly `5`, leaving `4d - 5` silent shape directions.*

**Theorem 5.2 (Small-$`\alpha > 0`$ Lifting of the Square Elliptic Degree-2 Cover: Fundamental-Cell Stability vs. Certified Double-Cover and Long-Wave Twist Instabilities, Contrasted with the Triangular Cover).**
*On the unit square transverse 2-torus, define the degree-$`2`$ elliptic map $`w(z) = [S(z) - S((1 + i)/2)]/[S(1/2) - S((1 + i)/2)]`$ ($`S(z) = \sum_{m\in\mathbb{Z}}\csc^2\pi(z + im)`$, elliptic constant $`e = \pi^2[S(1/2) - S((1 + i)/2)] \approx 6.875186`$, distinct from energy density, giving $`j = 8e\sqrt{1 - N_1^2}\sqrt{1 - N_3^2}`$):*
1. *(Fundamental-cell lift and zero-current local minimum.) On the 8-dimensional real holomorphic manifold of the fundamental square cell (5 exact symmetries plus 3 conformal boosts), the functional $`\mathcal{U} = \langle j^2\rangle`$ is stationary with strictly positive definite boost Hessian $`2\langle j^2(10(a\cdot N)^2 - 2)\rangle > 0`$ along all three axes (proved analytically via $`\overline{B_s} \le 2/3, \overline{X^2 B_s} \ge 3\pi/64 > 2/15, \overline{N_2^4} = 1/5`$). Hence for sufficiently small $`\alpha > 0`$ (no explicit numerical upper bound on admissible $`\alpha`$ is certified), normal Lyapunov-Schmidt elimination produces a smooth even stationary local minimum $`n_\alpha`$ on the fundamental square cell with all three mean spatial Noether currents identically zero.*
2. *(Certified double-cover inertia split: square vs. triangular.) Releasing the three nontrivial odd double-cover characters $`(-, -)`$ ($`b = 0`$), $`(+, -)`$ ($`b = 1`$), and $`(-, +)`$ ($`b = -1`$) adds four complex rational variations $`w_t = (w + t V)/(1 + t U)`$ spanned by $`f = \sqrt{w - b}, g = w'/f`$, splitting by inversion and conjugation into four real $`2 \times 2`$ blocks per character. Computer-assisted 24-digit interval arithmetic with complex-strip Cauchy quadrature remainder ($`\lvert\Im\rvert \le 1/8`$) certifies the exact small-$`\alpha > 0`$ negative inertia indices on the fixed covering lattice (`index.json`, `cert.json`, `tricert.json`):*
   - *Square $`(-, -)`$ ($`b = 0`$): index **`0`** (all four $`2 \times 2`$ blocks strictly positive definite).*
   - *Square $`(+, -)`$ ($`b = 1`$) and by $`\pi/2`$ rotation $`(-, +)`$ ($`b = -1`$): index **`2`** each (total index **`4`** on simultaneous $`2 \times 2`$ doubling; single-direction descent on $`b = 1, h = f, v = -2/5, u = 1`$ certified in $`[-106.80, -106.76]`$, yielding genuine exponential linear growth and zero-$`P, Q`$ nonlinear energy descent).*
   - *Triangular (Eisenstein) double cover (`tricert.json`): index **`0`** across all four real odd blocks (all $`a > 0, \det > 0`$ certified; global positivity over the full continuous Brillouin torus remains open).*
3. *(Arbitrarily long-wave periodic descent at fixed small $`\alpha > 0`$.) Around the diagonal axis $`a = (1, 0, 1)/\sqrt{2}`$, the spinor theta-function family $`S_t(z) = \sum_{\sigma = \pm 1} e^{i d_\sigma z} P_\sigma S(z + i d_\sigma/(4\pi))`$ ($`d_\sigma = \sigma t/2`$) satisfies $`G_0(t, m(t)) = 8\pi`$ identically and lifts smoothly to $`m_\alpha(t)`$ ($`m_\alpha(0) = n_\alpha`$) with $`G_\alpha(t, m_\alpha(t)) = 8\pi + \alpha U(t) + O(\alpha^2)`$. Computer-assisted 55-digit interval arithmetic with complex-strip Cauchy remainder (`twistcert.json`) certifies*

```math
-19.617 < U''(0) < -19.604 \qquad \bigl(\text{raw enclosure } [-19.616995, -19.604962]\bigr).
```

   *Substituting the genuine periodic long wave $`\varphi(x) = \epsilon\cos(px)`$ ($`p = 2\pi/m, m > 2`$) into $`N_\epsilon = R_a(\varphi(x)) m_\alpha(\varphi'(x); x, y)`$ ($`P = Q = 0`$ from rest) yields exact average second variation*

```math
\left.\frac{d^2}{d\epsilon^2}\langle W_{\mathrm{dens}}\rangle\right|_0 = \frac{1}{2}\bigl(p^2 C_\alpha + p^4 Z_\alpha\bigr), \qquad C_\alpha = \alpha U''(0) + O(\alpha^2) < 0, \qquad Z_\alpha \ge 0,
```

   *proving genuine long-wavelength periodic instability for every sufficiently small fixed $`\alpha > 0`$ and all sufficiently small $`p`$ ($`p^2 = o(\alpha)`$), emerging from an observable Noether-current rotational mode even though all mean spatial currents vanish identically on $`n_\alpha`$ (whereas twisting around the opposite diagonal axis gives positive curvature `+179.983119`).*

### Tier II — Primary-Verified Data Tables (Package 209)

#### Table 7. Package 209: Square Base Map & Möbius-Boost Trace (`map.json`), Full $`\alpha = 0`$ Transverse Relaxation (`bloch.json`), and Double-Cover Eigenvalues & Interval Inertia Certificates (`double.json`, `index.json`, `cert.json`, `tri.json`, `tricert.json`)

| Certificate (`packet_209/raw/`) | Setup / Character / Grid | Primary Eigenvalue / Trace / Diagonal | Determinant / Interval Enclosure | Certified Index / Control Audit |
|---|---|---|---|---|
| `map.json` (`samples`, $`n = 64`$) | square degree `2` ($`e = 6.875186`$) | $`\mathcal{U} = 820.021261`$, frozen shift `0.036911` | $`H_{1,2,3}`$: `1344.517121` / `3871.135848` / `1344.517121` | $`\min\mathrm{dot} = 0.986617`$; currents `0.604400 / 0.791200 / 0.604400` |
| `map.json` (`tr`, $`n = 32`$) | off-shell hemisphere test, $`\alpha_{\mathrm{tr}} = 0.018132`$ | $`\alpha = 0 / 0.003095 / 0.04`$ formula: `-0.021927` / `-0.018072` / `+0.024486` | FD (`1/128`): `-0.021929` / `-0.018074` / `+0.024487` | sign flips across $`\alpha_{\mathrm{tr}}`$; half/double: `-0.010768 / +0.020444` |
| `bloch.json` ($`\alpha = 0`$, $`n = 16 / 32 / 64 / 96`$) | transverse relaxation across $`p_\perp`$ | min form at $`r = 2\pi/3, 90^\circ`$: `4.046e-04` / `2.337e-06` / `1.016e-08` / `4.045e-10` | frozen (`96`): `0.161912` (vs. relaxed `4.045e-10`!) | 3-cell single-cell unphased area `2.241489` (`n = 96`); area read `3.675813` |
| `double.json` (square, $`n = 64`$) | $`b = 0`$ ($`(-, -)`$) vs. $`b = \pm 1`$ ($`(+, -), (-, +)`$) | $`b = 0`$: min eig `+928.572745` (`fd 1/128`: `+928.583636`) | $`b = +1`$: min eig `-125.546979`, next `+1105.120900` (`fd`: `-125.481347`) | $`b = -1`$: min eig `-125.546979` (`fd`: `-125.504903`) |
| `index.json` (square $`b = 0`$, $`n = 32`$) | 24-digit interval blocks `(f, 0/1)`, `(g, 0/1)` | $`a_{\mathrm{lo}}`$: `812.804` / `812.804` / `52911.459` / `36657.122` | $`\det`$: `[6.381e+05, 6.443e+05]` (`f`), `[1.939e+09, 1.940e+09]` (`g`) | certified index **`0`** on all 4 blocks ($`\mathrm{err} \le 1.460`$) |
| `index.json` (square $`b = 1`$, $`n = 32`$) | 24-digit interval blocks `(f, 0/1)`, `(g, 0/1)` | $`a_{\mathrm{lo}}`$: `3400.215` / `1693.617` / `28361.929` / `13937.903` | $`\det`$: `[-3.828e+05, -3.587e+05]` (`f,0`), `[-2.808e+08, -2.800e+08]` (`g,1`) | certified index **`1 + 0 + 0 + 1 = 2`** (`f,1` & `g,0` positive) |
| `cert.json` & `tri.json` / `tricert.json` | square $`b = 1`$ single path & triangular cover | `cert` ($`n = 32`$): `[-106.7954, -106.7662]` ($`\mathrm{err} \le 0.014594`$) | `tri` ($`n = 64`$): min eig `+296.041767`, next `+1672.832224` (`fd`: `+296.097529`) | `tricert` ($`n = 32`$): $`a_{\mathrm{lo}} \ge 1784.584`$, all 4 $`\det \ge 4.352\mathrm{e}{+05}`$, index **`0`** |

#### Table 8. Package 209: Constant-Twist Virtual-Derivative Certificate (`twist.json`, `twistcert.json`) and Small-$`k`$ Bloch Comparisons on Square vs. Triangular Covers (`long.json`, `tri.json`)

| Certificate (`packet_209/raw/`) | Axis / Direction / Resolution | Lowest Modes ($`\lambda/\lvert k\rvert^2`$) or Curvature | Secondary Modes / Readouts / Ratio | Interval / Convergence Audit |
|---|---|---|---|---|
| `twist.json` (`axis = -1 / +1`, $`n = 64`$) | $`t = 1/16 / 1/32 / 1/64`$, $`W_1 = 820.021261`$ | `axis = -1`: `+180.007841` / `+179.989299` / `+179.984664` | `axis = +1`: `-19.604451` / `-19.609346` / `-19.610571` | opposite diagonal positive vs. target diagonal negative |
| `twistcert.json` ($`n = 64, \delta = 10^{-14}`$) | 55-digit interval arithmetic + Cauchy tail | $`U''(0) \in [-19.6170, -19.6049]`$ (mid `-19.610979`) | total error bound $`\le 0.006017`$ | certifies $`U''(0) < 0`$ (with $`> 3200\sigma`$ margin) |
| `long.json` (square, $`\lvert k\rvert = \pi/32, 0^\circ`$) | $`n = 64`$, modes 1–5 ($`/k^2`$) | `-32.419643` / `-30.369308` / `+137.200501` | `+162.921314` / `+297.732672` | mode 1 current `0.777358`, area `6.777e-07` |
| `long.json` (square, $`\lvert k\rvert = \pi/32, 53.13^\circ`$) | $`n = 64`$, modes 1–5 ($`/k^2`$) | `+25.774220` / `+86.396571` / `+106.791365` | `+137.161422` / `+178.839205` | mode 1 current `1.132e-09`, area `5.012874` |
| `long.json` (square, $`\lvert k\rvert = \pi/32, 45^\circ`$) | $`n = 64`$, modes 1–5 ($`/k^2`$) | `+34.883328` / `+97.683427` / `+132.614602` | `+132.614602` / `+137.158097` | mode 1 current `2.893e-10`, area `5.012874` |
| `tri.json` (`long`, $`l = 64, 0^\circ`$, $`n = 32`$) | triangular cover, modes 1–5 ($`/k^2`$) | `+53.624679` / `+57.427826` / `+124.175227` | `+189.129348` / `+189.129348` | longitudinal/transverse area indices `(1, 3)` |
| `tri.json` (`long`, $`l = 64, 15^\circ / 30^\circ`$, $`n = 32`$) | triangular cover, modes 1–5 ($`/k^2`$) | `15°`: `+53.658199 / +69.199244 / +124.141711`; `30°`: `+53.691751 / +101.351044` | `30°` modes 3–4: `+101.351044 / +124.108151` | `tri` $`J = 29.020790`$, $`G = 1022.931928`$, $`2G/J = 70.496491`$ |

---

## 6. Tier III — Exclusions, Rejected Controls, and Consolidated `OPEN` Ledger

In accordance with the strict preregistered negative-control discipline of Packages **206–209**, the following artifacts, bugs, and over-interpretations are explicitly excluded:
- **Package 206 (`packet_206/REJECTED.md`):** Preserving a spatial topological label does not preserve individual window Noether charges (in `FLOW`, all four windows discharge at fixed $`\mathcal{K} = 2 \bmod 4`$, whereas co-moving windows on unidirectional waves retain charge). Zeroing one projection or the $`z`$-averaged strip vector does not prove local discharge (`ESCAPE` / `CROSS` mutually cancel opposing strips at cost strictly below $`4\pi`$, while each $`z`$-slice keeps magnitude fraction $`r = \sqrt{1 - c^2}`$). Arbitrarily small $`\int\lvert q\rvert`$ is not equivalent to pointwise blankness $`\Pi = 0`$ (the limits $`\alpha \downarrow 0`$ and $`A_I \downarrow 0`$ do not commute). A single end-to-end soft-probe readout cannot reconstruct even the sign of $`Q`$, and in `RAY` the delay depends critically on which arm is probed. An early generator error using dynamic $`D`$ instead of the spatial determinant in velocity reconstruction from $`\Pi`$ failed the direct Lagrangian derivative check and was fixed before all archived runs.
- **Package 207 (`packet_207/REJECTED.md`):** Stability on every finite covering torus of an equatorial spiral does not select equilibrium metric periods (anisotropic stress $`m(D) k_i k_j`$ remains). Polarity flip, Hopf-index flip, or direction reversal is not axial charge conjugation on the same rotating background ($`a Q < 0`$ throughout the 1D subsonic branch, and positive wings at fixed $`\alpha > 0`$ coexist with $`Q < 0`$). Physical momentum $`P`$ and phase-augmented $`R = P + j\Delta\psi`$ differ whenever asymptotic phases shift; vanishing $`E = P = 0`$ on the $`\alpha = 0`$ branch does not mean vanishing transition ($`W = 2a\sqrt{1 - v^2/b} > 0`$). Lattice-shape freedom cannot be modeled by global target rotation alone (the two area-preserving shears act at the exact same $`O(r^2)`$ order as tetrahedral cubic boosts; the ratio $`\approx 25.14`$ compares the two $`O(r^2)`$ shifts, not total energies). Neutralizing a fixed coordinate ball via an equatorial plateau does not contradict the polar-cap $`j^{1/4}`$ bound, and a weak Sobolev minimizer with vanishing first variation is not yet a smooth global Cauchy evolution.
- **Package 208 (`packet_208/REJECTED.md`):** Vanishing primary 2D area fluxes does not imply vanishing mean spatial Noether currents (`BAND` has $`j_y \neq 0`$), nor does vanishing mean area variation kill all signals (rank-2 current readout survives on `LIGHT` and `BAND`). Linear readout rank, number of long-wave branches, and nonlinear/orbital stability are distinct (exact coincidence of $`U(\omega, p)`$ on $`A, B_0, A^{-1}`$ does not imply nonlinear equivalence; exact periodic return on `RING` at $`\delta = 0`$ is orbitally unstable under arbitrarily small $`\delta`$ at identical $`(E, P, Q)`$). Transfer matrix norms in `ROLL` are not absorption coefficients, and energy descent only implies linear growth when kinetic metric is positive and static (moving backgrounds require separate spectral proofs). Two debugging errors — quadrature weight placement in `probe` and an early $`\alpha = 0`$ check formula for $`W`$ in `tilt` — were caught and corrected before sealing.
- **Package 209 (`packet_209/REJECTED.md`):** Vanishing mean projection, vanishing mean vector currents, vanishing primary area flux, and localized Hopf index are four distinct notions. Positive frozen-shift cost at $`\alpha = 0`$ is not a nonzero transverse sound speed (exact transverse relaxation destroys it to $`\omega^2 = p_z^2`$). Comparing eigenvalues at unequal shortest doubling wavevectors is not a pure angular test; at $`n = 64`$ the `bloch` transverse residual still missed the preregistered threshold (passed at $`n = 96`$). Positive fundamental-cell curvature plus stability on one double cover $`(-, -)`$ is insufficient (`(+, -)` and `(-, +)` have certified index `2`), and positive finite-point tests on the triangular cover do not certify global minimality. Two debugging errors in interval verification — the mixed coefficient (fixed to `-16`) in the scalar fourth-power expansion and a factor-of-2 quarter-cell vs. half-cell weight on the triangular grid — were caught by element-wise Hessian comparison and fixed with full regeneration of all archived JSONs. A residual discrepancy of `6.92e-06` at $`l = 64, 0^\circ`$ (`124.175227`) against a five-decimal external benchmark lies within combined rounding and inter-grid error and is recorded honestly.

#### Table 9. Consolidated `OPEN` Ledger Across Packages 206–209

| ID | Topic / Package | Established Boundary (Tier I / II) | Remaining `OPEN` Problem | Primary Archive Path |
|---|---|---|---|---|
| `206-O1` | Finite charge density & multi-copy retention (206) | Fixed-share window retention proved for finite $`Q`$ on a single helical turn ($`L \to \infty`$) at fixed small $`\alpha > 0`$ (`windows.json`, `cell.json`). | Optimal redistribution at finite charge density on growing tori and retention when copies are multiplied remain open. | `packet_206/OPEN.md`, `packet_206/TABLES.md` |
| `206-O2` | Finite-amplitude discharge & open-space escape time (206) | Window discharge proved in sequential limit ($`\epsilon \to 0`$ at fixed $`L`$, then $`L \to \infty`$) on finite runs (`flow.json`). | Long-time nonlinear exchange at finite amplitude after repeated encounters and open-space escape-time bounds at fixed energy excess remain open. | `packet_206/OPEN.md`, `packet_206/FLOW.md` |
| `206-O3` | Dynamic realization of $`\mathcal{B}(\lambda)`$ & finite-$`\alpha`$ blank cost (206) | Simultaneous-limit Cauchy-data minimax $`\mathcal{B}(\lambda)`$ (`cross.json`) and $`\alpha \downarrow 0`$ blank-exit cost $`m_\alpha(k) + \lvert p\rvert`$ (`wall.json`) proved on slices. | Whether free Cauchy evolution traverses the mixed $`\mathcal{B}(\lambda)`$ channel, the exact blank-exit cost at arbitrary finite $`\alpha > 0`$, and the next-order threshold coefficient remain open. | `packet_206/OPEN.md`, `packet_206/CROSS.md`, `packet_206/EXIT.md` |
| `206-O4` | Finite-aperture ray scattering & wall spectral stability (206) | Soft-probe decoupling (`READ`) and short-wave $`\alpha = 0`$ ray asymmetry (`ray.json`) proved in opposite asymptotic limits. | Finite-beam transmission under wall compression, scattering on compensated walls at $`\alpha > 0`$, and spectral stability of such walls remain open. | `packet_206/OPEN.md`, `packet_206/READ.md`, `packet_206/RAY.md` |
| `207-O1` | Smoothness, index, & dynamics of volumetric $`H \neq 0`$ minimizer (207) | Weak global $`I_a`$-minimizer exists on $`\mathbb{R}^3`$ for $`0 < a < 1, \alpha > 0`$ across $`\mathcal{H} \neq 0`$ (`CLOSED.md`). | Ruling out singular minimizers, proving attainment of $`\lvert\mathcal{H}\rvert = 1`$, comparing weak vs. smooth infima, classical global evolution, and higher-norm orbital stability remain open. | `packet_207/OPEN.md`, `packet_207/CLOSED.md` |
| `207-O2` | Exact $`j^{1/4}`$ barrier constant & finite-volume cap dynamics (207) | Sharp $`W \ge c_{\eta,\alpha}\lvert H\rvert^{3/4} j^{1/4}`$ polar-cap protection and matching compact $`H = 1`$ path proved (`CAP.md`, `controls.json`). | Optimal barrier constant, finite-reservoir bounds, dynamical transit time, smooth escape above threshold, and $`H = 0`$ cap coexistence remain open. | `packet_207/OPEN.md`, `packet_207/CAP.md` |
| `207-O3` | Stability of edge-midpoint branch & free-size 3D equilibrium (207) | Free-lattice shear re-selects edge midpoints ($`C_e > C_v`$, `cert.json`, `shear.json`) and destabilizes the vertex axis on large fixed coverings; free area has no equilibrium. | Stability of the new edge-midpoint branch on all transverse coverings, dynamical growth rate of the vertex shear mode, and stationary/traveling 3D neutral or opposite-charge equilibria at fixed $`a`$ remain open. | `packet_207/OPEN.md`, `packet_207/REJECTED.md` |
| `207-O4` | Full $`R(v)`$ turning structure & 3D / $`\alpha > 0`$ interior sign law (207) | Singular $`v \uparrow s`$ sign flip $`\sqrt{K_0} R' \to 2b M/a > 0`$ (`edge.json`) and 1D $`\alpha = 0`$ interior cone law (`FRONTS.md`) proved. | Complete classification of $`R(v)`$ turns and exact global-minimum threshold at finite $`\alpha > 0`$, sonic continuation at $`v = s`$, and 3D or $`\alpha > 0`$ interior sign laws remain open. | `packet_207/OPEN.md`, `packet_207/EDGE.md`, `packet_207/FRONTS.md` |
| `208-O1` | Stable volumetric zero-flux zero-current carrier with two soft modes (208) | `TILT` forces $`j_i = 0`$ on stable statics, `BAND` rules out equivariant bands, and `LIGHT` requires $`P \neq 0`$ and loses $`\mathcal{A} = 0`$ under neutral deformations. | Existence or general prohibition of a stable 3D branch with $`P = Q = 0`$, zero primary area fluxes, all three mean vector currents $`j_i = 0`$, and two observable soft polarizations remains open. | `packet_208/OPEN.md`, `packet_208/TILT.md`, `packet_208/BAND.md` |
| `208-O2` | Nonlinear fate of Bloch/tilt instabilities & finite-$`\alpha`$ probe scattering (208) | Linear growth proved for `RANK`/`BAND`/`TILT`; nonlinear scattering proved at $`\alpha = 0`$ (`probe.json`); `ROLL` gives one special heteroclinic path. | Nonlinear endpoint after Bloch/tilt instability, collision of two `BAND` fronts at nonzero cross section, nonlinear tilted propagation, and finite-probe response at $`\alpha > 0`$ remain open. | `packet_208/OPEN.md`, `packet_208/ROLL.md`, `packet_208/PROBE.md` |
| `208-O3` | Many-encounter ring dynamics & localized 3D relative memory (208) | Exact orbital instability of $`\delta = 0`$ optical compensation proved on `RING` (`ring.json`) at $`\alpha = 0`$ without energy loss. | Long-time dynamics after many encounters at fixed $`\delta`$, transverse stability of closed null trains, and persistent relative phase memory in a localized 3D region remain open. | `packet_208/OPEN.md`, `packet_208/RING.md` |
| `208-O4` | Global sign boundary of meridional comparison across speeds (208) | Exact meridional phase-comparison integral verified at $`u_0 = 0.04, 4`$ (`meridian.json`). | Uniqueness of the sign-change boundary across the full velocity domain remains open. | `packet_208/OPEN.md`, `packet_208/TABLES.md` |
| `209-O1` | Full Brillouin-torus certification of the triangular degree-2 branch (209) | Triangular double cover has certified index `0` (`tricert.json`) and positive small-$`k`$ ratios at `0°, 15°, 30°` (`tri.json`). | Certifying positivity of the lowest eigenvalue over the entire continuous Brillouin torus (including small-$`p`$ Schur elimination and level crossings) remains open. | `packet_209/LIFT.md`, `packet_209/CERT.md`, `packet_209/REJECTED.md` |
| `209-O2` | Explicit admissible $`\alpha`$-range & full finite-$`\alpha`$ angular diagram (209) | Square lift, double-cover indices (`index.json`), and long-wave twist descent (`twistcert.json`) proved for sufficiently small $`\alpha > 0`$. | Explicit numerical upper bounds certifying $`\alpha = 0.003095`$ or `0.04` for equilibrium/sign continuation and the complete finite-$`\alpha`$ angular stability diagram remain open. | `packet_209/LIFT.md`, `packet_209/TWIST.md`, `packet_209/NUMERICS.md` |
| `209-O3` | Genuinely 3D $`\alpha > 0`$ static equilibria & free-length selection (209) | `TRACE` classifies all $`\alpha = 0`$ stable statics as 2D holomorphic layers and proves $`\alpha \ge \alpha_{\mathrm{tr}}[N]`$ and non-$`C^1`$-compactness as $`\alpha \downarrow 0`$. | Existence of genuinely 3D static equilibria at finite $`\alpha > 0`$ (including zero primary flux), free-length selection, and stable spacetime-periodic $`P = Q = 0`$ states remain open. | `packet_209/TRACE.md`, `packet_209/BOUND.md` |
| `209-O4` | Isotropic two-polarization transverse modes & nonlinear square decay (209) | At $`\alpha = 0`$, `SOFT` relaxes all transverse speeds to `0` ($`\omega^2 = p_z^2`$), while small-$`\alpha`$ square modes are unstable along $`0^\circ`$ (`long.json`). | Existence of two observable transversely propagating soft modes with equal positive speeds in all directions and the full nonlinear fate of the square negative modes remain open. | `packet_209/SOFT.md`, `packet_209/NUMERICS.md`, `packet_209/REJECTED.md` |

---

## 7. Primary Archive Provenance and Independent Verification

> [Line omitted in this extract.]

```sh
shasum -a 256 -c SHA256SUMS_PAPER_LVII.txt
PYTHONDONTWRITEBYTECODE=1 python3 -B verify_paper_lvii.py
PYTHONDONTWRITEBYTECODE=1 python3 -B -O verify_paper_lvii.py --self-test-tamper
```
