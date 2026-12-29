# Study XLI

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Exact Action, Co-Rotating Background, and Epistemic Separation

We work in $`(1+3)`$-dimensional flat spacetime $`\mathbb{R}^{1+3}`$ with signature $`(-, +, +, +)`$ and target sphere $`S^2 \subset \mathbb{R}^3`$. Two standard coordinate parametrizations are used:

- **Latitude–longitude coordinates (Sections 4–5):** $`N = (\cos l\cos\theta, \cos l\sin\theta, \sin l)`$ with latitude $`l \in [-\pi/2, \pi/2]`$, for which the determinantal invariant is
  ```math
  D = \frac{\det(\eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N)}{\det(\eta)} = (1 + l_\mu l^\mu)(1 + \cos^2 l\,\theta_\mu \theta^\mu) - \cos^2 l\,(l_\mu \theta^\mu)^2.
  ```
- **Meridional arc-angle coordinates (Section 2, matching `WALL.md`):** For planar $`\pi`$-sheets and spherical meridional shells, $`f \in [0, \pi]`$ denotes the **meridional arc angle measured from the equatorial vacuum** $`+R_3(at)e_1`$ ($`f = 0`$) through the north pole $`+e_3`$ ($`f = \pi/2`$) to the antipodal equatorial vacuum $`-R_3(at)e_1`$ ($`f = \pi`$):
  ```math
  N(t, x) = \bigl(\cos f\,\cos(at + \psi),\; \cos f\,\sin(at + \psi),\; \sin f\bigr), \qquad f \in (0, \pi),
  ```
  so on the co-rotating meridian ($`\psi = 0`$) one has $`D = V(f)(1 + \lvert\nabla f\rvert^2) - f_t^2`$ with $`V(f) = 1 - a^2\cos^2 f`$, giving $`V(\pi/2) = 1`$ at the north-pole mid-level $`f = \pi/2`$.

The potential-free action density relative to the homogeneous equatorial co-rotating background $`\theta_0(t) = at`$ ($`0 \le \lvert a\rvert < 1`$, $`b = 1 - a^2 > 0`$, $`s = \sqrt{b}`$) is
```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(b)\bigr], \qquad
F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad \alpha \ge 0.
```
With $`d = 2\alpha`$, the axial symmetry $`\theta \mapsto \theta + \mathrm{const}`$ yields the conserved current $`J^\mu = -2F'_\alpha(D)\cos^2 l\,[(1 + l_\lambda l^\lambda)\theta^\mu - (l_\lambda\theta^\lambda)l^\mu]`$, background charge density $`j(a) = a f_b`$, and linear background coefficients (writing $`f_b \equiv f`$ to distinguish the background susceptibility from the meridional arc angle $`f(z)`$ in Section 2):
```math
f_b \equiv f = 2F'_\alpha(b) = \frac{s^{-1} + d}{1 + d}, \qquad
m = j'(a) = \frac{s^{-3} + d}{1 + d}, \qquad
c_\psi^2 = \frac{f_b}{m} = s^2\frac{1 + d s}{1 + d s^3}.
```
Reduced work is $`W = E - aQ`$ (with background vacuum density subtracted) and variational momentum is $`P_i = -\int \pi\cdot\partial_i N\,\mathrm{d}^3x`$.

We maintain a strict three-tier epistemic separation:
- **Tier I (Theorems 2.1–5.1):** Exact continuum PDE, spectral, variational, and scattering theorems.
- **Tier II (Tables 1–5):** Primary-JSON verified numerical certificates bound directly to `PAPER_XLI_PRIMARY_INPUTS.zip`.
> [Line omitted in this extract.]

---

## 2. Two-Regime $`\pi`$-Sheet Green Operator & Curved-Shell Obstructions

### Theorem 2.1 (Friedrichs Spectral Kernel, Exact $`\Gamma`$-Function Impedance, Cold Scaling Limit, All-Amplitude Concavity, and Transverse Saddle Edge)

*Provenance: Archive 146, `WALL.md`; supporting calculation in `DERIVATION.md`.*

Let $`0 < a < 1`$ ($`b = 1 - a^2 \in (0, 1)`$, $`s = \sqrt{b} \in (0, 1)`$, $`\ell = s/a > 0`$), and let $`f(z) \in (0, \pi)`$ be the static planar $`\pi`$-sheet profile in the meridional arc-angle parametrization of Section 1 ($`N = (\cos f\cos(at), \cos f\sin(at), \sin f)`$, with $`f = \pi/2`$ at the north pole) along the normal coordinate $`z`$ with tangential coordinates $`X \in \mathbb{R}^2`$, $`R = \lvert X\rvert`$, $`V(f) = 1 - a^2\cos^2 f`$, $`y = (f')^2`$, $`h = \sqrt{V(1+y)}`$, $`Z = 1 + 2\alpha`$, and first integral $`s - V/h + \alpha(h^2 - 2V + s^2) = 0`$.

1. **Friedrichs spectral kernel and strict Bessel-$`K_1`$ monotonicity.** Writing a meridional angle variation as $`\delta f = f'(z)u(X, z)`$ and integrating the mixed term by parts using the positive translational zero mode $`f' > 0`$, the static second variation is
   ```math
   \delta^2 W_{\mathrm{mer}} = \int \bigl(P\lvert u_z\rvert^2 + T\lvert\nabla_X u\rvert^2\bigr)\,\mathrm{d}^2X\,\mathrm{d}z, \qquad
   P = \frac{y}{Z}\left(\frac{\sqrt{V}}{(1+y)^{3/2}} + 2\alpha V\right), \qquad
   T = \frac{y}{Z}\left(\frac{V}{h} + 2\alpha V\right),
   ```
   with sheet tension $`\sigma = \int_{-\infty}^\infty T\,\mathrm{d}z`$. Let $`K = -T^{-1}\partial_z(P\partial_z)`$ be the self-adjoint Friedrichs operator on $`L^2(T\,\mathrm{d}z)`$ (kernel spanned by constants of norm $`\sqrt{\sigma}`$). For $`k = \lvert k_\parallel\rvert > 0`$, the central point-load Green kernel admits the positive spectral representation
   ```math
   G_k(0,0) = \frac{1}{\sigma k^2} + \int_{0^+}^\infty \frac{\mathrm{d}\mu(\lambda)}{k^2 + \lambda}, \qquad \mathrm{d}\mu \ge 0.
   ```
   Consequently, for equal-sign central height loads $`f_1, f_2`$ at separation $`R > 0`$, the force magnitude satisfies
   ```math
   \frac{R\lvert F_R\rvert}{\lvert f_1 f_2\rvert} = \frac{1}{2\pi}\left(\frac{1}{\sigma} + \int_{0^+}^\infty R\sqrt{\lambda}\,K_1(R\sqrt{\lambda})\,\mathrm{d}\mu(\lambda)\right),
   ```
   whose derivative with respect to $`R`$ is $`-(2\pi)^{-1}\int_{0^+}^\infty R\lambda K_0(R\sqrt{\lambda})\,\mathrm{d}\mu(\lambda) < 0`$ (strictly decreasing for all $`R > 0`$). At short range, $`R\lvert F_R\rvert/\lvert f_1 f_2\rvert`$ diverges as $`C_{\mathrm{short}}/R + o(R^{-1})`$ as $`R \downarrow 0`$, so the short-range 3D parametrix limit and long-range 2D sheet limit are
   ```math
   \lim_{R \downarrow 0} \frac{R^2\lvert F_R\rvert}{\lvert f_1 f_2\rvert} = C_{\mathrm{short}} = \frac{1}{4\pi\sqrt{P_0 T_0}}, \qquad
   \lim_{R \to \infty} \frac{R\lvert F_R\rvert}{\lvert f_1 f_2\rvert} = C_{\mathrm{far}} = \frac{1}{2\pi\sigma},
   ```
   defining the crossover scale $`R_\times = C_{\mathrm{short}}/C_{\mathrm{far}} = \sigma/(2\sqrt{P_0 T_0})`$. At $`\alpha = 0`$ with $`0 < a < 1`$, $`P_0 = a^2 s`$, $`T_0 = a^2/s`$, and $`\sigma = 2a`$, giving $`R_\times = 1/a`$ identically.
2. **Exact Legendre/$`\Gamma`$-function central impedance ($`\alpha = 0`$).** Setting $`x = z/\ell`$ ($`\ell = s/a`$), $`\rho = k\ell`$, $`q = \rho/s`$, $`\mu = \sqrt{1 + \rho^2}`$, and $`\lambda(\lambda + 1) = -(aq)^2`$, the decaying half-line flux $`v = (P/P_0)u_x = \mathop{\mathrm{sech}}\nolimits(x)\,h_1(x)`$ satisfies $`h_1'' - [\mu^2 + (aq)^2\mathop{\mathrm{sech}}\nolimits^2 x]h_1 = 0`$, solved by $`P_\lambda^{-\mu}(\tanh x)`$. Thus the exact central impedance is
   ```math
   Z_{\mathrm{imp}} = -\frac{u_x(0)}{u(0)} = q^2\frac{\Gamma(z)\Gamma(w)}{2\Gamma(z + 1/2)\Gamma(w + 1/2)}, \qquad
   z = \frac{\mu - \lambda}{2}, \qquad w = \frac{1 + \mu + \lambda}{2}, \qquad G_k(0,0) = \frac{\ell}{2P_0 Z_{\mathrm{imp}}}.
   ```
3. **Cold scaling limit ($`a \downarrow 0`$ at fixed $`x = R/\ell`$).** For meridional angle-conjugate probes $`j_1, j_2`$ ($`\lvert f_n\rvert = f'(0)\lvert j\rvert`$), as $`a \downarrow 0`$ at fixed $`x = R/\ell > 0`$ ($`\ell = s/a`$, $`\alpha \ge 0`$), the two-regime force converges uniformly on compact $`x > 0`$ intervals to
   ```math
   F_R = -\frac{j_1 j_2}{4\pi\sqrt{1 - a^2}\,R^2}\bigl[e^{-R/\ell} + R/\ell + o(1)\bigr].
   ```
4. **All-amplitude concavity for free sheet imprints.** For free Cauchy data $`N = (\cos f(z - h(x,y)), 0, \sin f(z - h(x,y)))`$, $`\dot N = a e_3 \times N`$, the exact $`z`$-integrated excess stress is $`\Pi_{xx} = 2h_x^2 V'(S) - V(S)`$ with $`V(S) = \int [F_\alpha(D_0 + BS) - F_\alpha(D_0)]\,\mathrm{d}\zeta`$ ($`S = \lvert\nabla h\rvert^2`$). For two identical axisymmetric imprints with midplane gradients $`(u, v)`$ and $`(-u, v)`$, the subtracted interaction density
   ```math
   C_{++} = -V(4v^2) - 4u^2 V'(S) + 2V(S) < 0 \qquad (\forall\, S = u^2 + v^2 > 0)
   ```
   is strictly negative at all regular amplitudes, by concavity of $`t \mapsto V(4t) + 4(S - t)V'(S) - 2V(S)`$ on $`[0, S]`$ and the pointwise inequalities $`2SV'(S) \ge V(S)`$ and $`V(4S) \ge 2V(S)`$.
5. **Exact transverse saddle edge ($`\alpha = 0`$, $`0 < a < 1`$).** For transverse deviations $`g`$ out of the meridional plane, the stability edge $`k_*^2 = -\inf\mathop{\mathrm{spec}}\nolimits[t^{-1}(-\partial_z p\partial_z + U)]`$ ($`p = 2F'_\alpha`$, $`t = (1+y)p`$, $`U = (p u_0')'/u_0`$, $`u_0 = \cos f`$) at $`\alpha = 0`$ and $`0 < a < 1`$ is attained by the exact nodeless eigenfunction $`g(z) = \mathop{\mathrm{sech}}\nolimits^{1-a^2}(z/\ell)`$ with eigenvalue $`-b^2\ell^{-2}`$, giving
   ```math
   k_* = a\sqrt{1 - a^2}.
   ```

### Theorem 2.2 (Closed-Shell Nonexistence, Initial Spherical Acceleration, Causal-Collar Zero-Control, and Local Preimage Jet Obstruction)

*Provenance: Archive 146, `WALL.md`; supporting calculation in `DERIVATION.md`.*

1. **Nonexistence of smooth finite-work closed static meridional shells.** Under spatial dilation $`f(x/\lambda)`$ in $`\mathbb{R}^3`$, $`\partial_{\ln\lambda}W\rvert_{\lambda=1}`$ is proportional to $`\int \bigl\{\sqrt{V}(3 + 2y)/\sqrt{1+y} - 3s + \alpha[3(V - b) + Vy]\bigr\}\,\mathrm{d}^3x`$, whose integrand is strictly positive everywhere outside constant vacua. Hence no smooth closed static meridional shell of finite work exists.
2. **Exact initial spherical-shell acceleration.** In the meridional arc-angle parametrization of Section 1 ($`V(f) = 1 - a^2\cos^2 f`$, $`V(\pi/2) = 1`$), consider a globally smooth spherical Cauchy slice on $`\mathbb{R}^3`$ that coincides with the planar profile $`f(0, r) = f_{\mathrm{flat}}(r - L)`$ on a neighborhood of $`r = L`$ ($`L > 0`$) and is smoothly continued to a constant vacuum near the origin $`r = 0`$, initialized at rest in the co-rotating frame ($`\psi(0, r) = 0`$, $`\partial_t f(0, r) = \partial_t\psi(0, r) = 0`$). On that neighborhood of $`r = L`$, the planar second-order terms cancel and the radial divergence $`2/r`$ yields $`f_{tt}(0, r) = 2V(f)f'(r - L)/r`$, giving exact initial mid-level acceleration (since $`V(\pi/2) = 1`$)
   ```math
   \left.\ddot r\right|_{f = \pi/2, t = 0} = -\frac{2}{L},
   ```
   whereas rigid-profile projection gives $`\ddot L = -2\sigma/(M_s L) + O(\ell/L^2)`$ ($`M_s = 2\mathop{\mathrm{artanh}}\nolimits a`$ at $`\alpha = 0`$, $`0 < a < 1`$).
3. **Causal-collar zero-control.** If an inserted core differs from an empty curved shell only inside a ball of radius $`l`$, then for any window constant on that ball plus a collar of width $`d_0 > 0`$, finite propagation speed ($`\le 1`$) forces
   ```math
   \frac{\mathrm{d}}{\mathrm{d}t}\bigl(P_{\mathrm{window}} - P_{\mathrm{empty}}\bigr) \equiv 0 \qquad (0 \le t < d_0),
   ```
   even when shell curvature $`\kappa`$, core Hopf index $`H`$, and frozen normal inertia $`M_{nn}`$ are nonzero.
4. **Local preimage jet obstruction.** At a regular preimage point $`x_0`$ of a free Cauchy slice initialized at rest in the co-rotating frame ($`\partial_t\widetilde N(0, x) = 0`$ near $`x_0`$, with transverse label tracking at zero initial velocity and zero tangential slip), with spatial differential $`B`$ and unit tangent $`m \in \ker B`$, $`\partial_t^2\widetilde N(0, x_0)`$ is tangent to $`S^2`$ and modifying only the tangential second jet $`\partial_{mm}^2 N(x_0)`$ on a smooth ball of radius $`\eta \downarrow 0`$ alters the initial transverse preimage acceleration $`X_\perp''(0) = -B^T(BB^T)^{-1}\partial_t^2\widetilde N(0, x_0)`$ to any desired sign and magnitude while changing total work and frozen normal inertia by $`O(\eta)`$.

### Table 1 · $`\pi`$-Sheet Green Operator, Transverse Saddle Edge, and Milne-minus-Constant Pair Shift

*Provenance: `archive_146/green-data.json`, `archive_146/band-data.json`, and `archive_146/measurements.json` (`history_difference`, $`T = 4.2, R = 0.98`$, `kind="milne"`, `side=0`).*

| Subsystem / Quantity | Parameters | Exact / Theory | Numerical / Secondary | Grid / Method |
|---|---|---:|---:|---|
| Central impedance $`Z_{\mathrm{imp}}`$ ($`\alpha = 0`$) | $`a = 0.4, k\ell = 0.3`$ | `0.10199690` | `0.10199690` (Riccati) / `0.10199809` (FD) | $`\Gamma`$-formula vs Riccati / FD3 |
| Central impedance $`Z_{\mathrm{imp}}`$ ($`\alpha = 0`$) | $`a = 0.4, k\ell = 1.0`$ | `0.80939270` | `0.80939270` (Riccati) / `0.80939488` (FD) | $`\Gamma`$-formula vs Riccati / FD3 |
| Central impedance $`Z_{\mathrm{imp}}`$ ($`\alpha = 0`$) | $`a = 0.4, k\ell = 3.0`$ | `3.13912311` | `3.13912311` (Riccati) / `3.13913031` (FD) | $`\Gamma`$-formula vs Riccati / FD3 |
| Central impedance $`Z_{\mathrm{imp}}`$ ($`\alpha = 0`$) | $`a = 0.8, k\ell = 1.0`$ | `1.46587306` | `1.46587306` (Riccati) / `1.46589762` (FD) | $`\Gamma`$-formula vs Riccati / FD3 |
| Crossover scale $`R_\times`$ / tension $`\sigma`$ | $`a = 0.4, \alpha = 0.0`$ | `2.50000000` ($`1/a`$) | `0.80000000` ($`\sigma`$) | `green-data.json` |
| Crossover scale $`R_\times`$ / tension $`\sigma`$ | $`a = 0.4, \alpha = 0.01`$ | `2.49778606` | `0.79960252` ($`\sigma`$) | `green-data.json` |
| Crossover scale $`R_\times`$ / tension $`\sigma`$ | $`a = 0.8, \alpha = 0.0`$ | `1.25000000` ($`1/a`$) | `1.60000000` ($`\sigma`$) | `green-data.json` |
| Transverse saddle edge $`k_*`$ | $`a = 0.4, \alpha = 0.0`$ | `0.36660606` ($`a\sqrt{1-a^2}`$) | `0.36660162` | $`n = 128`$, span $`30\ell`$ |
| Transverse saddle edge $`k_*`$ | $`a = 0.68, \alpha = 0.0`$ | `0.49858424` ($`a\sqrt{1-a^2}`$) | `0.49858246` | $`n = 128`$, span $`30\ell`$ |
| Transverse saddle edge $`k_*`$ | $`a = 0.8, \alpha = 0.0`$ | `0.48000000` ($`a\sqrt{1-a^2}`$) | `0.47999944` | $`n = 128`$, span $`30\ell`$ |
| Milne-minus-constant pair shift $`\Delta P_x`$ | $`T = 4.2, R = 0.98`$, $`120^3`$ | — | `-0.001808` (mom.) / `-0.001758` (stress) | `measurements.json` |
| Milne-minus-constant pair shift $`\Delta P_x`$ | $`T = 4.2, R = 0.98`$, $`150^3`$ | — | `-0.001627` (mom.) / `-0.001553` (stress) | `measurements.json` |

---

## 3. Rank-$`\le 2`$ Stored Wave Momentum, Derrick Static Virial Ceiling, & Universal $`1/18`$ Limit

### Theorem 3.1 (Moving-Cone Stored Wave Momentum and Universal Rank-$`\le 2`$ Bounds)

*Provenance: supporting calculation in `STORED-MOMENTUM.md`.*

Let $`N(x - X)`$ be a smooth static localized $`S^2`$ core on the quiet background ($`a = 0`$) with inertial mass $`M = W`$ and optical branch metric $`h(x - X)`$ (eigenvalues $`1, X^2, Y^2`$ with $`X, Y \ge 1`$, where the unit eigenvalue lies along $`\ker(\mathrm{d}N_{\mathrm{sp}})`$ because $`\mathrm{rank}(\mathrm{d}N_{\mathrm{sp}}) \le 2`$).

1. **Moving-cone canonical momentum and force decomposition.** Boosting the core to small velocity $`V`$ gives the eikonal dispersion $`\omega = H(x - X, p) + V\cdot B + O(V^2)`$ with $`H = \sqrt{p^T h^{-1} p}`$ and stored momentum density $`B = p - Hv = (1 - h^{-1})p`$. The canonical momentum is $`P_X = MV - \int f B\,\mathrm{d}x\,\mathrm{d}p`$, yielding the leading mechanical equation of motion
   ```math
   M\dot V = -\int f\,\partial_X H\,\mathrm{d}x\,\mathrm{d}p + \frac{\mathrm{d}}{\mathrm{d}t}\int f B\,\mathrm{d}x\,\mathrm{d}p.
   ```
   For a locally isotropic populated ray state $`f = A(x)f_0(H)`$ with free wave energy density $`u \propto A`$ and constant ambient gradient $`\nabla u`$, spherical averaging gives
   ```math
   F_{\mathrm{stat}} = \nabla u\int \frac{\sqrt{\det h} - 1}{3}\,I\,\mathrm{d}^3x, \qquad
   F_{\mathrm{stored}} = -\nabla u\int \frac{\sqrt{\det h}\,(I - h^{-1})}{3}\,\mathrm{d}^3x, \qquad
   M\dot V = \left(\int \frac{\sqrt{\det h}\,h^{-1} - I}{3}\,\mathrm{d}^3x\right)\nabla u.
   ```
2. **Exact rank-$`\le 2`$ bounds.** Defining $`V_{\mathrm{ex}} = XY - 1 \ge 0`$ and anisotropy $`A_{\mathrm{an}} = (X - Y)^2/(XY) \ge 0`$, we have $`\sqrt{\det h} - 1 = V_{\mathrm{ex}}`$ and $`\mathop{\mathrm{tr}}\nolimits(\sqrt{\det h}\,h^{-1} - I) = V_{\mathrm{ex}} + A_{\mathrm{an}}`$, so $`3M C_{\mathrm{stat}} = \int V_{\mathrm{ex}}\,\mathrm{d}^3x`$ and $`9M \bar C_{\mathrm{mech}} = \int (V_{\mathrm{ex}} + A_{\mathrm{an}})\,\mathrm{d}^3x`$. Because $`XY(V_{\mathrm{ex}} - A_{\mathrm{an}}) = (X^2 - 1)(Y^2 - 1) + XY - 1 \ge 0`$, every smooth $`S^2`$ map satisfies the sharp orientation-averaged bounds
   ```math
   \frac{1}{3}C_{\mathrm{stat}} \le \bar C_{\mathrm{mech}} \le \frac{2}{3}C_{\mathrm{stat}},
   ```
   with the lower bound attained when $`X = Y`$ everywhere (where the mechanical tensor eigenvalues along $`e_0 \in \ker(\mathrm{d}N_{\mathrm{sp}})`$ and $`e_1, e_2 \perp e_0`$ are $`XY - 1`$, $`Y/X - 1 = 0`$, $`X/Y - 1 = 0`$).

### Theorem 3.2 (Derrick Static Virial Ceiling and Universal Single-Scale $`1/18`$ Limit)

*Provenance: supporting calculation in `VIRIAL.md` and `ONE-EIGHTEENTH.md`.*

Let $`u, v \ge 0`$ be the squared singular values of $`\mathrm{d}N_{\mathrm{sp}}`$, $`G_2 = \int (u + v)\,\mathrm{d}^3x`$, $`G_4 = \int uv\,\mathrm{d}^3x`$, $`z = \sqrt{(1+u)(1+v)}`$, $`V_{\mathrm{opt}} = \int (z - 1)\,\mathrm{d}^3x`$, and define $`C_s = \bar C_{\mathrm{mech}}^{\mathrm{slow}}`$, $`C_f = \bar C_{\mathrm{mech}}^{\mathrm{fast}}`$ as the orientation-averaged mechanical force coefficients **normalized by the rest work $`W`$** ($`9W C_s = \int (V_{\mathrm{ex}} + A_{\mathrm{an}})\,\mathrm{d}^3x`$, and analogously for $`h_f`$).

1. **Derrick static virial identity and ceiling.** Differentiating $`W(\lambda)`$ under spatial dilation $`N(x/\lambda)`$ at $`\lambda = 1`$ yields the exact identity
   ```math
   (1 + 2\alpha)\left.\frac{\partial W}{\partial\ln\lambda}\right|_{\lambda = 1} = 9W C_s - \alpha(G_4 - G_2).
   ```
   For any dilation-stationary finite-work profile ($`\partial_{\ln\lambda}W\rvert_{\lambda=1} = 0`$), we obtain $`9W C_s = \alpha(G_4 - G_2)`$ and $`(1 + 2\alpha)W = V_{\mathrm{opt}} + 2\alpha G_2 + 9W C_s`$. Since $`9W C_s \le 2V_{\mathrm{opt}}`$, $`W \ge V_{\mathrm{opt}}`$, $`G_2 \ge 0`$, and $`h_f^{-1} = (1 - g)h_s^{-1} + gI`$ ($`0 \le g < 1`$), every dilation-stationary static core obeys the map- and degree-independent ceiling
   ```math
   0 \le C_{\mathrm{fast}} \le C_s \le \min\left\{\frac{2}{9},\; \frac{2(1 + 2\alpha)}{27}\right\}.
   ```
   At $`\alpha = 0.01`$, this ceiling is $`2(1.02)/27 = 0.07555556`$.
2. **Universal single-scale $`\alpha \downarrow 0`$ limit $`C_s \to 1/18`$, $`C_f \to 0`$.** Fix any smooth compactly supported profile $`N_0(y)`$ with area integral $`A_0 = \int \sqrt{uv}\,\mathrm{d}^3y > 0`$ and $`B_0 = \int uv\,\mathrm{d}^3y > 0`$, and optimize $`W(\lambda, \alpha)`$ of $`N_\lambda(x) = N_0(x/\lambda)`$ over the single scale $`\lambda > 0`$:
   ```math
   (1 + 2\alpha)W(\lambda, \alpha) = \lambda\int\bigl[\sqrt{(\lambda^2 + u)(\lambda^2 + v)} - \lambda^2\bigr]\,\mathrm{d}^3y + \alpha\lambda G_2 + \frac{\alpha B_0}{\lambda}.
   ```
   As $`\alpha \downarrow 0`$, dominated convergence gives $`\lambda_* / \sqrt{\alpha B_0 / A_0} \to 1`$, $`W_* / (2\sqrt{\alpha A_0 B_0}) \to 1`$, $`V_{\mathrm{opt}} / W_* \to 1/2`$, and vanishing anisotropy on $`X = \sqrt{1 + u(y)/\lambda_*^2}`$, $`Y = \sqrt{1 + v(y)/\lambda_*^2}`$:
   ```math
   \frac{\lambda_*^3}{W_*}\int \left(\frac{X}{Y} + \frac{Y}{X} - 2\right)\mathrm{d}^3y
   = \frac{\lambda_*}{W_*}\int \lambda_*^2\left(\frac{X}{Y} + \frac{Y}{X} - 2\right)\mathrm{d}^3y \longrightarrow 0,
   ```
   since $`\lambda_*/W_* \to (2A_0)^{-1}`$ while $`0 \le \lambda_*^2(X/Y + Y/X - 2) \le \lambda_*^2(X + Y) \to 0`$ pointwise with integrable compact-support majorant (including on rank-$`1`$ subsets where $`u > 0, v = 0`$). Therefore, independently of map shape, Hopf degree $`H`$, and mass, the $`W_*`$-normalized response coefficients satisfy
   ```math
   \lim_{\alpha \downarrow 0} C_s = \frac{1}{18} \approx 0.05555556, \qquad \lim_{\alpha \downarrow 0} C_f = 0.
   ```
   For a genuine localized stationary solution, Lorentz boost invariance and stress–energy conservation identify $`M_{\mathrm{inert}} = W_* I_3`$; for a trial profile stationary only with respect to single-scale dilation $`\lambda`$, equality of the inertial mass tensor to $`W_* I_3`$ is not separately established.

### Table 2 · Rank-$`\le 2`$ Stored Wave Momentum Cancellation ($`51^3`$, $`\alpha = 0.01`$)

*Provenance: `archive_s2/result.json` (`stored_momentum.data`, `mesh == 51`).*

| Hopf Degree $`H`$ | Optical Branch | Static $`C_{\mathrm{stat}}`$ | Mechanical $`\bar C_{\mathrm{mech}}`$ | Fraction Cancelled | $`\int A_{\mathrm{an}} / \int V_{\mathrm{ex}}`$ | Principal Eigenvalues $`(\lambda_1, \lambda_2, \lambda_3)`$ |
|---:|---|---:|---:|---:|---:|---|
| 1 | fast | `0.012087` | `0.004380` | `63.8%` | `0.0870` | `(0.004007, 0.004007, 0.005125)` |
| 2 | fast | `0.010612` | `0.003664` | `65.5%` | `0.0358` | `(0.003198, 0.003198, 0.004596)` |
| 1 | slow | `0.167457` | `0.057278` | `65.8%` | `0.0261` | `(0.051840, 0.059997, 0.059997)` |
| 2 | slow | `0.169869` | `0.057101` | `66.4%` | `0.0084` | `(0.056604, 0.057349, 0.057349)` |

### Table 3 · Derrick Static Virial Optimum & Single-Scale $`\alpha \downarrow 0`$ Convergence to $`1/18`$ ($`192^3`$)

*Provenance: `archive_s2/result.json` (`static_virial`, `n == 192`). Derrick ceiling at $`\alpha = 0.01`$ is `0.07555556`; universal slow limit $`1/18 = 0.05555556`$.*

| $`\alpha`$ | $`C_s(H=1)`$ | $`C_s(H=2)`$ | $`C_f(H=1)`$ | $`C_f(H=2)`$ | $`\lambda_*(H=1)`$ | $`\lambda_*(H=2)`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `0.01` | `0.05601249` | `0.05567938` | `0.00424694` | `0.00340623` | `0.962437` | `0.959355` |
| `0.001` | `0.05568566` | `0.05558622` | `0.00214540` | `0.00149607` | `0.312697` | `0.307954` |
| `0.0001` | `0.05561156` | `0.05556478` | `0.00118592` | `0.00072317` | `0.099356` | `0.097575` |
| `0.00001` | `0.05557821` | `0.05556019` | `0.00063800` | `0.00036363` | `0.031469` | `0.030867` |
| `0.000001` | `0.05556091` | `0.05555691` | `0.00032638` | `0.00017616` | `0.009957` | `0.009762` |
| `0.0000001` | `0.05555648` | `0.05555582` | `0.00015743` | `0.00008233` | `0.003149` | `0.003087` |

---

## 4. retarded memory Tower & Barbashov–Chernikov Crossing Delay

### Theorem 4.1 (Primary $`\tau^{-4}`$ Tail, Compensated $`\tau^{-7}`$ Secondary Tail, Initial Quadratic Sign Threshold $`s_c`$, and Outgoing-Front Split)

*Provenance: Archive 145, `MEMORY-WAVE.md`; Archive 146, `MEMORY.md`.*

On the Milne hyperboloid background $`\tau^3 j(a(\tau)) = C \neq 0`$, introduce $`h = \tau(fm)^{1/4}`$, $`\mathrm{d}\eta = c_\psi\,\mathrm{d}\tau/\tau`$ ($`\eta(\tau_0) = 0`$), $`H_\infty = \lim_{\eta\to\infty}\tau e^{-\eta}`$, $`z = e^{-6\eta}`$, and $`c_1 = \lim(1 - s)/z > 0`$. The odd radial variable $`u = h\sinh\chi\,\psi`$ satisfies $`u_{\eta\eta} - u_{\chi\chi} = V(\eta)u`$ with $`V(\eta) = h''/h - 1 = v_1 z + v_2 z^2 + O(z^3)`$, $`v_1 = 20c_1/(1+d)`$, $`v_2 = 20(12d+1)c_1^2/(1+d)^2`$ ($`d = 2\alpha`$). Let $`Y_\kappa'' = (\kappa^2 + V)Y_\kappa`$ with $`Y_\kappa \sim e^{-\kappa\eta}`$, $`M_{\kappa,j} = \int_0^\infty \sinh(\kappa x)u_j(x)\,\mathrm{d}x`$, and $`K_\kappa = Y_\kappa(0)M_{\kappa,1} - Y_\kappa'(0)M_{\kappa,0}`$.

1. **Primary $`\tau^{-4}`$ and compensated $`\tau^{-7}`$ linear memory tower.** For smooth compactly supported spherical initial data, shifting the Jost contour to $`\mathop{\mathrm{Im}}\nolimits p = 7`$ extracts simple poles at $`p = 3in`$ ($`n = 1, 2`$):
   - Primary tail ($`K_3 \neq 0`$): $`\psi(\tau, \chi) \sim \frac{H_\infty^3 v_1}{18}\frac{\sinh(3\chi)}{\sinh\chi}K_3\,\tau^{-4}`$. At $`\alpha = 0`$, $`V = 10/\sinh^2(3X)`$ ($`X = \mathop{\mathrm{asinh}}\nolimits(\tau^3/\lvert C\rvert)/3`$, $`\zeta = e^{-6X}`$) has exact solution $`Y_\kappa = e^{-\kappa\eta}(1-\zeta)^{-2/3}{}_2F_1(-2/3, \kappa/3 - 2/3; 1 + \kappa/3; \zeta)`$, giving $`{}_2F_1(-2/3, 1/3; 2; e^{-6X})`$ for $`\kappa = 3`$.
   - Secondary compensated tail ($`K_3 = 0`$): the entire first residue vanishes identically, leaving
     ```math
     \psi(\tau, \chi) = \frac{H_\infty^6}{72}\left(v_2 - \frac{v_1^2}{36}\right)\frac{\sinh(6\chi)}{\sinh\chi}\,K_6\,\tau^{-7} + o(\tau^{-7}), \qquad
     v_2 - \frac{v_1^2}{36} = \frac{80(27d + 1)c_1^2}{9(1 + d)^2} > 0.
     ```
2. **Exact initial quadratic sign threshold $`p_d(s_c) = 0`$.** In the exact equatorial great-circle sector $`\partial_\tau[\tau^3 f(D)\partial_\tau\varphi] = \tau\sinh^{-2}\chi\,\partial_\chi[\sinh^2\chi\,f(D)\partial_\chi\varphi]`$ with $`K_3 = 0`$ initial velocity $`\varepsilon u_1(\chi)`$ and zero displacement, the second-variation Wronskian $`K_3^{(2)}(\eta) = \int_0^\infty\sinh(3\chi)(Y_3\partial_\eta u_2 - Y_3' u_2)\,\mathrm{d}\chi`$ obeys at $`\eta = 0`$:
   ```math
   \frac{(K_3^{(2)})'(0)}{Y_3(0)} = -\frac{3T''(a)}{2\tau_0 h_0}\int_0^\infty \frac{\sinh(3\chi)}{\sinh\chi}\,u_1(\chi)^2\,\mathrm{d}\chi, \qquad
   T(a) = \frac{j(a)}{j'(a)}, \qquad
   T''(a) = \frac{3a\,p_d(s)}{s(1 + ds^3)^3},
   ```
   where $`p_d(s) = d^2 s^3(3s^2 - 5) + d(4s^4 - 9s^2 + 1) - 2s`$. Since $`p_d'(s) < 0`$ on $`[0, 1]`$, $`p_d(0) = d`$, and $`p_d(1) = -2(d+1)^2`$, each $`\alpha > 0`$ has a unique critical speed $`s_c(\alpha) \in (0, 1)`$ reversing the initial quadratic memory sign ($`s_c \sim \alpha`$ as $`\alpha \downarrow 0`$; $`s_c = 0.009991015566`$ at $`\alpha = 0.01`$).
3. **Conditional outgoing-front split for the second variation $`u_2`$.** For the forced second-variation equation $`u_{2,\eta\eta} - u_{2,\chi\chi} - V(\eta)u_2 = G`$ with zero initial data ($`G`$ the quadratic source built from the first variation), suppose that along the outgoing front $`y = t + \xi`$ one has $`u_2(t, t+\xi) \to A_2(\xi)`$ and $`e^{6t}G(t, t+\xi) \to B(\xi)`$ with an integrable majorant $`\lvert e^{6t}S(t, t+\xi)\rvert \le g(\xi)`$ ($`\int e^{3\xi}g(\xi)\,\mathrm{d}\xi < \infty`$) for $`S \in \{Vu_2, G\}`$, uniform decay $`S(t, y) = o(e^{-3t})`$ on compact $`y`$-intervals, and front derivative convergence $`\partial_\eta u_2 \to -A_2'`$ (with integrable domination for integration by parts). Then the past-cone D'Alembert representation yields
   ```math
   \lim_{\eta \to \infty} e^{3\eta}u_2(\eta, \chi) = \frac{\sinh(3\chi)}{6}\int_{-\infty}^\infty e^{3\xi}\bigl[v_1 A_2(\xi) + B(\xi)\bigr]\,\mathrm{d}\xi.
   ```
   The first term reproduces the free-continuation Wronskian limit; the second is the ongoing quadratic source along the outgoing front, carrying the identical spatial profile and $`\tau^{-4}`$ scaling. This asymptotic identity applies to the second variation $`u_2`$ under the stated convergence hypotheses (global-in-time nonlinear remainder bounds remain `OPEN-41.3`); in finite-slice numerical runs at $`\eta = 6.5`$ (`Table 4`), the ongoing outgoing-front term accounts for `42.3%–42.5%` of the measured plateau.

### Theorem 4.2 (Exact Barbashov–Chernikov Crossing Delay at Zero Momentum Exchange)

*Provenance: supporting calculation in `MEMORY-WAVE.md`.*

On the quiet equatorial great circle ($`\alpha = 0, a = 0`$), counter-propagating smooth compact pulses $`\theta = f(u) + g(v)`$ in null coordinates $`\xi = t - x = u + \int_{-\infty}^v g'(w)^2\,\mathrm{d}w`$, $`\eta = t + x = v + \int_{-\infty}^u f'(w)^2\,\mathrm{d}w`$ with $`\sup\lvert f'g'\rvert < 1`$ (which ensures global invertibility of $`(u, v) \mapsto (\xi, \eta)`$ and $`D = (1 - f'g')^2/(1 + f'g')^2 > 0`$) emerge with identical shapes, energies, and momenta (zero net momentum exchange), shifted by the exact crossing delay $`\Delta t = \int g'^2\,\mathrm{d}v`$. Applying the ambient $`(T, X, Y) \mapsto (t, x, \theta)`$ Lorentz isometry $`t = (T + aY)/s`$, $`\theta = (Y + aT)/s`$, $`x = X`$ ($`0 \le \lvert a\rvert < 1`$, $`s = \sqrt{1 - a^2}`$) lifts a quiet solution $`Y(T, X)`$ to the co-rotating background $`\theta_0 = at`$ on the regime where the transformed graph $`\theta(t, x)`$ remains single-valued over $`(t, x)`$ and preserves forward time orientation $`\left.\partial t/\partial T\right|_X = (1 + a\partial_T Y)/s > 0`$ everywhere (in particular for sufficiently small pulse slopes $`\lvert f'\rvert, \lvert g'\rvert`$, e.g. $`1 + af' > 0`$ on a single wave; note that $`\sup\lvert f'g'\rvert < 1`$ alone does not ensure $`\partial t/\partial T > 0`$ when $`a \neq 0`$, as $`a = 0.75, f' = -2, g' = 0`$ gives $`\partial t/\partial T < 0`$). On this regular graph regime,
```math
\Delta t_{\mathrm{right}} = \frac{\mathcal{F}_{\mathrm{left}}}{1 - a^2}, \qquad \mathcal{F}_{\mathrm{left}} = \int \lvert T^{0x} - a j^x\rvert\,\mathrm{d}t,
```
where $`\mathcal{F}_{\mathrm{left}}`$ is the reduced-work fluence per unit transverse area. At $`\alpha > 0`$, the leading third-order retarded delay on the quiet background is $`\Delta t = (1 + 2\alpha)^{-1}\int g'^2\,\mathrm{d}v + O(u^4)`$.

### Table 4 · retarded memory Tower & Barbashov–Chernikov Crossing Delay

*Provenance: `archive_145/memory.json`, `archive_146/memory-data.json`, `archive_146/current-data.json`, `archive_146/measurements.json` (`memory.linear`, `memory_front.ray`), and `archive_s2/result.json` (`ray_delay`).*

| Regime / Diagnostic | Parameters | Exact / Theory | Numerical Certificate | Grid / Note |
|---|---|---:|---:|---|
| Primary $`\tau^{-4}`$ memory ($`\chi = 0.5`$) | $`\alpha = 0.01, \eta = 6.0`$ | `1.694092` | `1.694062` | $`n = 256`$ (`145/memory.json`) |
| Compensated $`\tau^{-7}`$ memory ($`K_3 = 0`$) | $`\alpha = 0.0, \eta = 4.5`$ | `-7.990909` | `-7.990999` | 113-bit, $`n = 256`$ (`146/measurements.json`) |
| Compensated $`\tau^{-7}`$ memory ($`K_3 = 0`$) | $`\alpha = 0.01, \eta = 4.5`$ | `-11.739670` | `-11.738865` | 113-bit, $`n = 256`$ (`146/measurements.json`) |
| Quadratic sign threshold $`p_d(s_c) = 0`$ | $`\alpha = 0.01`$ | `0.009991015566` | `0.009991015566` | Exact root (`146/current-data.json`) |
| Nonlinear $`\varepsilon^2\tau^{-4}`$ split ($`\eta = 6.5`$) | $`\alpha = 0.0, n = 256`$ | `0.760323 + 0.558137 = 1.318461` | `1.318881` (`42.3%` front) | `146/measurements.json` (`memory_front.ray`) |
| Nonlinear $`\varepsilon^2\tau^{-4}`$ split ($`\eta = 6.5`$) | $`\alpha = 0.01, n = 256`$ | `0.739733 + 0.546645 = 1.286378` | `1.286789` (`42.5%` front) | `146/measurements.json` (`memory_front.ray`) |
| Barbashov–Chernikov delay ($`\alpha = 0`$) | $`a = 0.0, A = 0.25, h = 0.02`$ | `0.14100531` | `0.14100533` ($`P_{\mathrm{out}}/P_{\mathrm{in}} = 1.00000000`$) | `s2/result.json` (`ray_delay.quiet`) |
| Barbashov–Chernikov delay ($`\alpha = 0`$) | $`a = 0.35, A = 0.25, h = 0.03`$ | `0.15052614` | `0.15052643` ($`P_{\mathrm{out}}/P_{\mathrm{in}} = 0.99999997`$) | `s2/result.json` (`ray_delay.rotating`) |
| Barbashov–Chernikov delay ($`\alpha = 0`$) | $`a = 0.75, A = 0.25, h = 0.03`$ | `0.21318000` | `0.21318223` ($`P_{\mathrm{out}}/P_{\mathrm{in}} = 0.99999987`$) | `s2/result.json` (`ray_delay.rotating`) |

---

## 5. Helical Orbit First-Moment Obstruction, $`Q_1(a)`$ Turnover, & Anisotropic $`H = 0`$ Ring Inertia

### Theorem 5.1 (Helical Cylinder, First-Moment Self-Orbit Obstruction, Dipole Identity, and $`H = 0`$ Ring Inertia Tensor)

*Provenance: Archive 145, `MONOPOLE.md`, `RESPONSE.md`, `RINGS.md`; Archive 146, `ORBIT.md`, `RING.md`.*

1. **Helical cylinder and first-moment obstruction.** For a helical ansatz with asymptotic limit $`R_3((a + m\Omega)t)e_1`$, matching the fixed background requires $`m = 0`$ whenever $`\Omega \neq 0`$. The far-field azimuthal operator changes type across the critical cylinder $`r_{\mathrm{cyl}} = c_\psi/\lvert\Omega\rvert`$, and finite excess work requires vanishing outgoing radiation trace on $`\lvert k\rvert = \lvert n\Omega\rvert/c_\psi`$ for all $`n \neq 0`$. Independently of operator type, if the relative laboratory energy $`\varepsilon = T^{00} - T^{00}_{\mathrm{bg}}`$ possesses a finite first moment with vanishing boundary flux, then $`\frac{\mathrm{d}}{\mathrm{d}t}\int x\,\varepsilon\,\mathrm{d}^3x = P`$, $`\dot P = 0`$ forces the exact transverse obstruction
   ```math
   \left(\int x\bigl(w + a\,\delta j^0\bigr)\,\mathrm{d}^3x\right)_\perp = 0.
   ```
   Because the laboratory density $`h = [A/\sqrt{D} - 1 + \alpha(2A - D - 1)]/(1 + 2\alpha) \ge 0`$ bounds the negative part pointwise by $`\varepsilon^- \le h_b = [s^{-1} - 1 + \alpha(1 - b)]/(1 + 2\alpha)`$, any helical state with $`\Delta E = \int\varepsilon > 0`$ orbiting at radius $`R > l`$ ($`V = 4\pi l^3/3`$) obeys
   ```math
   (R - l)\Delta E \le 2l h_b V + \int_{\lvert x - X\rvert > l}\bigl(l + \lvert x - X\rvert\bigr)\lvert\varepsilon(x)\rvert\,\mathrm{d}^3x.
   ```
   In particular, no sign-definite compact energy lump of radius $`l < R`$ can self-orbit in empty space; and for any family of helical states with **fixed ball radius $`l > 0`$**, a **uniform lower bound $`\Delta E \ge E_{\min} > 0`$**, and compact support in $`\lvert x - X\rvert \le l`$ (or exterior moment $`\int_{\lvert x - X\rvert > l}(l + \lvert x - X\rvert)\lvert\varepsilon\rvert\,\mathrm{d}^3x \to 0`$ as $`a \downarrow 0`$), $`h_b = O(a^2) \to 0`$ forces $`\limsup_{a\downarrow 0} R/l \le 1`$ (hence $`R/l \to 1`$ for $`R > l`$).
2. **Exact dipole identity and $`Q_1(a)`$ turnover.** On a smooth stationary branch with differentiable dipole tail $`d_i`$, the response gradient to a constant background phase gradient $`q_i`$ obeys the exact identity
   ```math
   U_{q_i} = -4\pi f_b d_i.
   ```
   On a single $`C^1`$ stationary $`H = 1`$ branch continued from $`a = 0`$ where differentiation under the stationary variation is valid ($`Q_1(a) = -\mathrm{d}U/\mathrm{d}a`$), if **$`Q_1(0) = 0`$**, $`Q_1(a_1) > 0`$, and $`Q_1(a_2) < 0`$ for some $`0 < a_1 < a_2 < 1`$, then $`Q_1`$ attains its positive maximum on $`[0, a_2]`$ at an interior point $`a_* \in (0, a_2)`$ where $`Q_1'(a_*) = 0`$, and by the mean value theorem the branch contains regions of both signs of $`Q_1'(a)`$ ($`Q_1' > 0`$ on a nonempty subinterval of $`(0, a_*)`$ and $`Q_1' < 0`$ on a nonempty subinterval of $`(a_*, a_2)`$), on which the adiabatic monopole coefficient $`C_m = -\dot Q_1/(4\pi f_b) = -\dot a\,Q_1'(a)/(4\pi f_b)`$ takes opposite signs along any history for which $`\dot a`$ has the **same nonzero sign** on both subintervals (e.g., $`\dot a < 0`$ everywhere or $`\dot a > 0`$ everywhere). Uniqueness, nondegeneracy, or strict sign reversal immediately across a particular chosen maximizer $`a_*`$ does not follow from these hypotheses alone.
3. **Anisotropic $`H = 0`$ vortex-ring inertia tensor.** On an isotropic homogeneous background, a regular stationary $`H = 0`$ translating branch $`P = P(v, a)\hat v`$ has incremental inertia tensor
   ```math
   M = \frac{\partial\mathbf{P}}{\partial\mathbf{v}} = P_v\,\hat v\otimes\hat v + \frac{P}{v}\bigl(I - \hat v\otimes\hat v\bigr),
   ```
   exhibiting opposite signs along ($`\partial_v P < 0`$) and transverse to ($`P/v > 0`$) the propagation direction.

### Table 5 · $`Q_1(a)`$ Turnover Brackets and Anisotropic $`H = 0`$ Vortex-Ring Inertia

*Provenance: `archive_145/measurements.json` (`charge_brackets`), `archive_145/source table` (`paired_kicks`), and `archive_145/tangents.json`.*

| Observable / Regime | Parameters | Left / Order 4 | Peak / Order 5 / Paired Kick | Right / Transverse | Source |
|---|---|---:|---:|---:|---|
| $`Q_1(a)`$ fine bracket | $`\alpha = 0.01`$, level 1 | $`a = 0.5585,\ Q = 0.110333`$ | $`a_* = 0.5908,\ Q = 0.111141`$ | $`a = 0.6500,\ Q = 0.107801`$ | `145/measurements.json` |
| $`Q_1(a)`$ fine bracket | $`\alpha = 0.003095`$, level 1 | $`a = 0.6950,\ Q = 0.050475`$ | $`a_* = 0.7305,\ Q = 0.050948`$ | $`a = 0.7586,\ Q = 0.050656`$ | `145/measurements.json` |
| $`H = 0`$ ring stationary $`P_v`$ | $`v = 0.99996916`$, $`n = 12`$ | `-1.177467e+07` (FE4) | `-1.177466e+07` (FE5) | $`P/v = +5.858546`$ | `145/tangents.json` |
| $`H = 0`$ ring paired kick $`M_\parallel`$ | $`n = 12, \varepsilon = 0.0125, S = 9`$ | $`\Delta v = -2.2096\times 10^{-9}`$ | `-1.156702e+07` | $`\Delta P = 0.025558`$ | `145/source table` |
| $`H = 0`$ ring paired kick $`M_\parallel`$ | $`n = 16, \varepsilon = 0.0125, S = 9`$ | $`\Delta v = -2.1813\times 10^{-9}`$ | `-1.152724e+07` | $`\Delta P = 0.025144`$ | `145/source table` |
| $`H = 0`$ ring paired kick $`M_\parallel`$ | $`n = 16, \varepsilon = 0.025, S = 9`$ | $`\Delta v = -4.3615\times 10^{-9}`$ | `-1.152471e+07` | $`\Delta P = 0.050264`$ | `145/source table` |

---
