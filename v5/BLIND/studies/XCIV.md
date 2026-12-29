# Study XCIV

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action and Exact Conserved Currents

We study smooth classical maps $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta)`$ with $`\eta = \mathrm{diag}(-1, 1, 1, 1)`$, governed by the unmodified, potential-free determinantal root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

All four packages operate over the uniform equatorial rotating background (rotor)

```math
N_b(t) = R_3(at) e_1 = (\cos(at), \sin(at), 0), \qquad 0 < a < 1, \qquad s = \sqrt{1 - a^2} \in (0, 1),
```

with background determinant $`D_b = s^2`$ ($`d_b = \sqrt{D_b} = s`$), background energy $`h_0 = 1/s`$, background axial rotation charge density $`q_b = a/s`$, and zero relative work density $`w_b = 0`$. Throughout the monograph, $`R_3(\theta)`$ denotes rotation by angle $`\theta`$ about the target $`e_3`$ axis, and spatial coordinates $`x = (x_1, x_2, x_3) \in \mathbb{R}^3`$ are strictly distinguished from target indices on $`S^2 \subset \mathbb{R}^3`$.

In any local orthonormal basis of $`T_{N(t,x)} S^2`$, write $`U = \partial_t N \in \mathbb{R}^2`$, $`B = (\partial_1 N, \partial_2 N, \partial_3 N) \in \mathbb{R}^{2\times 3}`$, $`K = e_3 \times N \in \mathbb{R}^2`$, and $`C = I_2 + B B^\top`$. By the matrix determinant lemma, $`d = \sqrt{D} = \sqrt{\det(C - U U^\top)} > 0`$, and the unimodular positive-definite matrix $`\Lambda = d(C - U U^\top)^{-1}`$ ($`\det\Lambda = 1`$) defines the canonical momentum $`\Pi = \Lambda U`$ and spatial variational derivative $`\mathcal{L}_B = -\Lambda B`$. By Noether's theorem, every smooth Euler–Lagrange solution obeys four exact 4-divergence-free conservation laws (time component written first):

```math
\begin{aligned}
H &= (h, S), & h &= \frac{\det C}{d} = d + \Pi\cdot U, & S &= -B^\top\Pi, \\
Q_{\mathrm{cur}} &= (q, j), & q &= K\cdot\Pi, & j &= -B^\top\Lambda K, \\
P_i &= (S_i, T_{\cdot i}), & T &= G + (s - d)I_3, & G &= B^\top\Lambda B, \\
W_{\mathrm{cur}} &= (w, F) = H - a Q_{\mathrm{cur}} - (s, 0), & w &= \left(h - \frac{1}{s}\right) - a\left(q - \frac{a}{s}\right), & F &= S - a j.
\end{aligned}
```

Here $`h`$ includes the additive constant $`1`$ relative to $`1 - d`$, and the constant rotor pressure $`-s I_3`$ is subtracted from $`T`$. Whereas the energy excess $`h - 1/s`$ over the rotor can take either sign, the relative work density satisfies

```math
2 w = (U - a K)^\top \Lambda (U - a K) + \mathrm{tr}(G) + H_{\mathrm{rot}} \ge 0, \qquad H_{\mathrm{rot}} = \mathrm{tr}\,\Lambda - a^2 K^\top\Lambda K - 2 s \ge 0,
```

where nonnegativity of $`H_{\mathrm{rot}}`$ follows from $`\det\Lambda = 1`$ (see Theorem 3.2(1)), and the relative work current obeys the pointwise causal cone bound $`\lvert F\rvert \le w`$.

### 1.2 Sealed Provenance, Curated Archive, and Two-Tier Verification Scope

This monograph consolidates four consecutive sealed preregistered primary packages (`original local review`):

- **Package 354** (`packet_354/`, sealed commit `5c8fa28e1`, preregistration `1bbc79ce9`, stages `b5ccad6de`, `f416925e6`, `61cde8f3b`, scientific parent `a9e2987b7`),
- **Package 355** (`packet_355/`, sealed commit `214d976a4`, preregistration `15f24f5b2`, stages `80da895db`, `c9e9c1da1`, `076eae801`, scientific parent `5c8fa28e1`),
- **Package 356** (`packet_356/`, sealed commit `e37b06e9b`, preregistration `e5740a544`, stages `9c494eded`, `8d161c121`, scientific parent `214d976a4`),
- **Package 357** (`packet_357/`, sealed commit `c056f24bf`, preregistration `90db9f6d7`, stages `24ecf2e4b`, `91f9b0ef5`, `5a38d9b7a`, scientific parent `e37b06e9b`).

The accompanying archive `PAPER_XCIV_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **28 of 78** source `SHA256SUMS` entries (`24` clean verbatim top-level `.md` derivations, open ledgers, and exclusion records — including all four `OPEN.md` and all four `REJECTED.md` files — together with all `4` clean verbatim primary numerical certificates `packet_354..357/raw/data.json`), plus all `4` clean verbatim package `SHA256SUMS` manifests and root `manifest.json` (`33` ZIP members total, fixed UTC timestamp `2026-12-15 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders). All `50` omitted entries (external-archive comparison notes, plans/readmes containing internal workflow links, `INPUTS.sha256`, `source table`, `science/*`, and three post-comparison/glossary-linked addenda whose results and derivations are summarized inside Sections 3–5) are itemized by exact SHA-256 and concise neutral reason in `manifest.json`.

**Honest scope of independent recomputation vs. primary-archive audit (`verify_paper_xciv.py`):**

- **Recomputed independently from scratch in pure Python stdlib:** (i) in Package 354, all `12` oblique full-sphere jets (`48` `4×4` evaluations), all `6` periodic free-train quadratures (`n = 32, 64`), both departed-pulse outer-moment quadratures (`n = 64, 112`), and all coarse `n = 32` 3D spectral packet and standing-wave quadratures; (ii) **100%** of Package 355 (`10` local jets, `48` synthetic sheet states, and `6` separating planar pulses at `n = 128, 256`); (iii) in Package 356, all `6` rank-`B` jets, all `9` stress-trace second-derivative rows, both `n = 160, 256` two-shell initial budgets, and all `10` coarse `n = 160` angularly-integrated $`J_0`$ boundary-value checks; and (iv) **100%** of Package 357 (`18` moving-surface geometries, `2` monopole checks, `6` exterior dipole mode/radial-identity sets at `n = 64, 96`, and `4` shift-discrimination rows at `n = 32, 64`).
- **Audited directly against archived `raw/data.json`:** the fine `n = 56` 3D spectral grids of Package 354 (second-difference, standing-width, residence-clock, and `32 -> 56` two-grid convergence checks) and the 2D $`(r, \mu)`$ Bessel-kernel sphere integrals $`(W_R, F, z, z_t, z_r)`$ at `n = 160, 256` of Package 356 (boundary-flux, time-derivative balance, angular-identity, asymptotic-ratio, and two-grid convergence checks).

> [Line omitted in this extract.]

---

<a id="p354"></a>
## 2. Package 354: Moving-Tube Return Obstructions, Full $`S^2`$ Latitude Defect, Exact Free-Train Replacement, and Linear Residence Clock

### 2.1 Tier I — Exact Continuum Theorems (Packages 354 `FRAME.md`, `SPREAD.md`, `FULL.md`, `TRAIN.md`, `CLOCK.md`)

Let $`D \subset \mathbb{R}^3`$ be a bounded domain with piecewise smooth boundary, moving at sub-acoustic velocity $`v e_3`$ ($`\lvert v\rvert < s`$, $`\beta = v/s \in (-1, 1)`$, $`\gamma = (1 - \beta^2)^{-1/2}`$) in the spatial rest frame of the rotor: $`D_t = D + v t e_3`$, comoving coordinates $`y = x - v t e_3`$ (throughout Section 2, the moving spatial domain $`D \subset \mathbb{R}^3`$ and the measurable good subset $`G \subset \bigcup_{t \in [t_0, t_1]} \{t\} \times D_t`$ are distinguished by context from the scalar determinant $`D = -\det g > 0`$ and stress matrix $`G = B^\top\Lambda B`$ of Section 1.1). For any smooth 4-current $`\mathcal{A} = (\mathcal{A}^0, \vec{\mathcal{A}})`$ on the spacetime tube $`\bigcup_{t \in [t_0, t_1]} \{t\} \times D_t`$, define the boundary-plus-endcap functional

```math
[\mathcal{A}]_\partial = \int_{D_{t_1}} \mathcal{A}^0\,dx - \int_{D_{t_0}} \mathcal{A}^0\,dx + \int_{t_0}^{t_1}\!\int_{\partial D_t} (\vec{\mathcal{A}} - v e_3 \mathcal{A}^0)\cdot\nu\,dA\,dt = \int_{t_0}^{t_1}\!\int_{D_t} \mathrm{div}_4 \mathcal{A}\,dx\,dt,
```

where $`\nu`$ is the outward spatial unit normal on $`\partial D_t`$. Applying this to $`y_i W_{\mathrm{cur}}`$ gives the exact first-moment transport balance $`\int_{t_0}^{t_1}\!\int_{D_t}(F_i - v\delta_{i3} w)\,dx\,dt = [y_i W_{\mathrm{cur}}]_\partial`$. For any chosen smooth scalar function $`f(t, x)`$ on the tube history (representing lifted relative longitude $`\Phi = a t + f`$ away from poles, or any smooth surrogate near poles), define the modified conserved currents and transformed coordinates (without altering laboratory time slices):

```math
\psi = \frac{f}{s}, \qquad T_0 = s t - a\psi, \qquad C_0 = -\frac{W_{\mathrm{cur}}}{s}, \qquad C_i = P_i + \frac{a}{s}(\partial_i f, -f_t e_i), \qquad L_{\mathrm{cur}} = \frac{Q_{\mathrm{cur}} - a H}{s},
```

```math
X_1 = x_1, \quad X_2 = x_2, \quad X_3 = \gamma(x_3 - \beta T_0) = \gamma(y_3 + a\beta\psi), \qquad C'_1 = C_1, \quad C'_2 = C_2, \quad C'_3 = \gamma(C_3 + \beta C_0),
```

and the two weighted observer currents $`A_{\mathrm{cur}} = \sum_{i=1}^3 X_i C'_i`$ and $`B_* = \psi L_{\mathrm{cur}}`$, which satisfy $`[A_{\mathrm{cur}}]_\partial = \int \sum_{i=1}^3 C'_i\cdot\partial X_i`$ and $`[B_*]_\partial = \int L_{\mathrm{cur}}\cdot\partial\psi`$ (where the dot denotes spacetime contraction without flipping the time sign).

**Theorem 2.1 (Equatorial Spread Threshold $`r_{\max}/r_{\min} \ge 4`$, Coercive Moving-Tube Bound, and Full $`S^2`$ Latitude Defect).**
*Let $`N : \bigcup_{t \in [t_0, t_1]} \{t\} \times D_t \to S^2`$ be a smooth Euler–Lagrange solution with $`D > 0`$ over the uniform rotor $`0 < a < 1`$, $`\lvert v\rvert < s`$.*

1. *(Exact equatorial sector and spread threshold.)* Suppose $`N = (\cos\Phi, \sin\Phi, 0)`$ with smooth $`\Phi = a t + f`$, and set $`b = \nabla f`$, $`u = f_t/s`$, $`J = \partial_t T_0 = s - a u`$, $`b' = (b_1, b_2, \gamma(b_3 + \beta u))`$, and $`u' = \gamma(u + \beta b_3)`$. Then $`d^2 = 1 + \lvert b\rvert^2 - \Phi_t^2 = J^2 + \lvert b'\rvert^2 - (u')^2`$, and pointwise
   ```math
   \mathrm{div}_4 A_{\mathrm{cur}} = 3(J - d) + \frac{\lvert b'\rvert^2}{d}, \qquad \mathrm{div}_4 B_* = \frac{(u')^2 - \lvert b'\rvert^2}{d}.
   ```
   Setting $`G_{\mathrm{int}} = \int \lvert b'\rvert^2/d`$, $`H_* = \int (u')^2/d`$, and $`Z_{\mathrm{int}} = \int (d - J)^2/d`$ over the tube history,
   ```math
   [B_*]_\partial = H_* - G_{\mathrm{int}}, \qquad [A_{\mathrm{cur}}]_\partial = \frac{3}{2} H_* - \frac{1}{2} G_{\mathrm{int}} - \frac{3}{2} Z_{\mathrm{int}}.
   ```
   Assume $`J > 0`$ throughout the tube, set $`r = d/J`$, and define $`\theta_+ = \sup (r - 1)_+/(r + 1)`$ and $`\theta_- = \sup (1 - r)_+/(r + 1)`$. Then $`(d - J)^2 \le \theta_+ \lvert b'\rvert^2 + \theta_- (u')^2`$ pointwise. Consequently, any nontrivial equatorial history ($`w \not\equiv 0`$) with $`[A_{\mathrm{cur}}]_\partial = [B_*]_\partial = 0`$ and $`0 < r_{\min} \le r_{\max} < \infty`$ must satisfy $`\theta_+ + \theta_- \ge 2/3`$ and therefore
   ```math
   \frac{r_{\max}}{r_{\min}} \ge 4.
   ```
   On any connected open domain, equality $`r_{\max}/r_{\min} = 4`$ is impossible by continuity of $`r`$ (it would require $`r_{\max} = 2, r_{\min} = 1/2`$ with no intermediate values away from $`1`$, where the pointwise inequality is strict).
2. *(Coercive finite-window bound and endcap estimate.)* In the equatorial sector with $`J>0`$ and $`\theta_+ + \theta_- < 2/3`$, define $`c = \frac{1}{2} - \frac{3}{4}(\theta_+ + \theta_-) > 0`$, $`\lambda = \frac{1}{2} + \frac{3}{2}\theta_+ + c`$, $`V_{\mathrm{cur}} = A_{\mathrm{cur}} - \lambda B_*`$, and $`\mu = \frac{c}{1 + a}\frac{1 - \lvert\beta\rvert}{1 + \lvert\beta\rvert} > 0`$. Using the exact equatorial formula $`w = (\lvert b\rvert^2 + u^2 + (d - J)^2 - 2 a u(d - J))/(2 d)`$ and $`(d - J)^2 \le \lvert b\rvert^2 + u^2`$ for $`J > 0`$, one has $`\mathrm{div}_4 V_{\mathrm{cur}} \ge c(\lvert b'\rvert^2 + (u')^2)/d \ge \mu w`$, hence with $`W_D(t) = \int_{D_t} w\,dx`$, $`\mathcal{M}(t) = \int_{D_t} V_{\mathrm{cur}}^0\,dx`$, and $`\mathcal{B} = \int_{t_0}^{t_1}\!\int_{\partial D_t}(\vec V_{\mathrm{cur}} - v e_3 V_{\mathrm{cur}}^0)\cdot\nu\,dA\,dt`$,
   ```math
   \mu \int_{t_0}^{t_1} W_D(t)\,dt \le \mathcal{M}(t_1) - \mathcal{M}(t_0) + \mathcal{B}.
   ```
> [Line omitted in this extract.]
   ```math
   \lvert\mathcal{M}\rvert \le \gamma^2\left(R + \frac{a\lvert\beta\rvert f_*}{s}\right)(1 + \lvert\beta\rvert)\frac{W_*}{s} + \lambda f_*\frac{2 a W_* + \sqrt{W_*^2 + 2 s\lvert D\rvert W_*}}{s^2}.
   ```
3. *(Full $`S^2`$ measurable defect and open-space global cycles.)* For an arbitrary smooth $`S^2`$ solution with smooth chosen $`f`$, let $`G`$ be any measurable subset of the tube on which the virtual equatorial jet $`N_0 = (\cos(at + f), \sin(at + f), 0)`$ obeys $`J > 0`$, $`d_0^2 = 1 + \lvert\nabla f\rvert^2 - (a + f_t)^2 > 0`$, and $`d_0/J`$ lies in the prescribed sub-threshold band. Defining $`D_V = \sum_i C'_i\cdot\partial X_i - \lambda L_{\mathrm{cur}}\cdot\partial\psi`$, its algebraic virtual counterpart $`D_{V,0}`$, and the measurable latitude-defect functional
   ```math
   \mathcal{R} = \int_G \bigl(\mu\lvert w - w_0\rvert + \lvert D_V - D_{V,0}\rvert\bigr) + \int_{G^c} (\mu w - D_V)_+,
   ```
   one obtains the unconditional full-sphere inequality
   ```math
   \mu \int_{t_0}^{t_1} W_D(t)\,dt \le \Delta\mathcal{M} + \mathcal{B} + \mathcal{R},
   ```
   with no artificial boundary terms across $`\partial G`$. If the entire tube is good and $`f`$ is the true lifted longitude with $`\lvert Z\rvert \le z_* < 1`$ ($`Z = N_3`$), bounded first derivatives, uniform lower bounds on $`d, d_0`$, and $`d_0/J`$ inside the band, then the graph-metric difference $`\partial Z \otimes \partial Z/(1 - Z^2) - Z^2 \partial\Phi \otimes \partial\Phi`$ has zero linear term in $`Z`$, yielding $`\mathcal{R} \le C\int(Z^2 + Z_t^2 + \lvert\nabla Z\rvert^2)`$. Finally, for any smooth global relative cycle on $`\mathbb{R}^3`$ with finite period-integrated work $`\int w\,d^3x\,dt < \infty`$ and uniform convergence of $`(R_3(-at)N, \partial(R_3(-at)N))`$ to the background at infinity, take $`f`$ to be the small exterior longitude with a smooth interior extension periodic in comoving coordinates. Cutoff weights $`\chi(y/R)`$ and the 3D Sobolev inequality $`\|f\|_{L^6} \le C\|\nabla f\|_{L^2}`$ drive the exterior boundary term to zero as $`R \to \infty`$ without assuming $`L^1`$ integrability of charge or momentum excess.

*Proof outline.* Direct algebra from the exact equatorial currents $`q = \Phi_t/d`$, $`j = -b/d`$, $`S = -q b`$, $`T = b b^\top/d + (s - d)I_3`$ yields $`L_{\mathrm{cur}} = ((u - a\lvert b\rvert^2/s)/d, -J b/d)`$, $`C_0\cdot\partial T_0 = J - d - u^2/d`$, and $`C_i\cdot\partial T_0 = -u b_i/d = -C_0\cdot\partial x_i`$, establishing the exact divergence formulas of Part (1). With both boundary functionals zero, $`H_*=G_{\mathrm{int}}>0`$ for a nontrivial history. Thus $`\int(d^2-J^2)/d=0`$, while $`Z_{\mathrm{int}}=2G_{\mathrm{int}}/3>0`$, forcing values of $`r`$ on both sides of one. Concavity of $`\tanh`$ on $`x = \log r_{\max}, y = -\log r_{\min}`$ gives $`\theta_+ + \theta_- = \tanh(x/2) + \tanh(y/2) \le 2\tanh((x + y)/4)`$, so $`\theta_+ + \theta_- \ge 2/3`$ forces $`e^{x + y} = r_{\max}/r_{\min} \ge 4`$. Part (2) follows from the smallest eigenvalue $`(1 - \lvert\beta\rvert)/(1 + \lvert\beta\rvert)`$ of the quadratic form $`(b_3, u) \mapsto (b'_3)^2 + (u')^2`$. Part (3) combines pointwise algebraic coercivity $`D_{V,0} \ge \mu w_0`$ on $`G`$ with exact $`\mathrm{div}_4 V_{\mathrm{cur}} = D_V`$ of the full $`S^2`$ solution; on the 3D exterior, $`\lvert Z\rvert^2 + \lvert\partial Z\rvert^2 + \lvert\partial f\rvert^2 \le C_a w`$, $`\lvert C_i\rvert + \lvert C_0\rvert = O_a(w)`$, and $`\lvert L_{\mathrm{cur}}\rvert = O_a(\sqrt{w})`$ control the annulus term $`R^{-1}\int_{R < \lvert y\rvert < 2R} \lvert f\rvert\sqrt{w} \le C\|f\|_{L^6(\mathrm{annulus})}\|\sqrt{w}\|_{L^2(\mathrm{annulus})} \to 0`$. Full derivations are archived in `packet_354/FRAME.md`, `SPREAD.md`, and `FULL.md`. $`\square`$

**Theorem 2.2 (Exact Periodic Free-Train Replacement, Outer-Moment Tail Control, and Spectrum-Free Linear Normal-Branch Residence Clock).**

1. *(Complete work replacement at zero net flux.)* In the equatorial sector, any smooth traveling profile $`f = g(\xi)`$ with $`\xi = x_3 - s t`$ and $`s + a g' > 0`$ is an exact nonlinear solution of $`\mathcal{L}_0`$ satisfying
   ```math
   d = J = s + a g', \qquad w = \frac{(g')^2}{d}, \qquad F_3 = s w, \qquad h - \frac{1}{s} = w - \frac{a g'}{s d}, \qquad D_V = \frac{1 - \beta}{1 + \beta}\,w
   ```
   for every $`\lambda \in \mathbb{R}`$ and $`\beta = v/s \in (-1, 1)`$. When $`g`$ is periodic of period $`\ell`$ in a prism $`D`$ of length $`\ell`$ and unit cross-section, after period $`T = \ell/(s - v)`$ the full state $`(R_3(-at)N, R_3(-at)\Pi)`$ and all spatial moments return identically, relative inflow and outflow across the two end faces are equal at every instant, and yet the entire stored work $`W_D`$ crosses each end face over one period, registered by $`\mathcal{B} = \frac{1 - \beta}{1 + \beta} T W_D`$. For any prescribed finite observation interval and sufficiently small amplitude (chosen after fixing the observation interval and window size), smooth finite-work 3D perturbations of the rotor cut off outside the union of backward light cones (speed $`\le 1`$) match this periodic local record identically while diverging afterward.
2. *(Exact outer second-moment tail bound.)* For any smooth solution with $`\lvert F\rvert \le w`$ and finite second moment, setting $`c = 1 + \lvert v\rvert`$ (full nonlinear system) or $`c = s + \lvert v\rvert`$ (linearized normal branch), the exterior second moment beyond radius $`R`$ obeys
   ```math
   \int_{\lvert y\rvert > R} \lvert y\rvert^2 w(t)\,dy \le \int_{\lvert y\rvert > R} (\lvert y\rvert + c t)^2 w(0)\,dy + \int_0^t \bigl(R + c(t - u)\bigr)^2 \int_{\lvert y\rvert = R} \bigl[(F - v e_3 w)\cdot\nu\bigr]_+\,dA\,du.
   ```
3. *(Spectrum-free linear residence clock, including counter-propagating superpositions.)* Consider the free linearized normal-branch equation $`Z_{1,tt} - s^2\Delta Z_1 + a^2 Z_1 = 0`$ with real rapidly decaying data and quadratic work $`W_2 = \int w_2\,dx > 0`$, $`w_2 = (Z_{1,t}^2 + s^2\lvert\nabla Z_1\rvert^2 + a^2 Z_1^2)/(2s)`$, $`F_2 = -s Z_{1,t}\nabla Z_1`$. Set $`\omega(k) = \sqrt{a^2 + s^2\lvert k\rvert^2}`$, $`b(k) = \nabla_k\omega = s^2 k/\omega`$, and normalized spectral amplitude $`A(k, t) = (\omega\widehat{Z}_1 + i\widehat{\partial_t Z_1})/\sqrt{2 s W_2}`$ ($`\|A\|_{L^2} = 1`$). For any spatial center $`c \in \mathbb{R}^3`$, the physical squared work radius decomposes identically as
   ```math
   R_w^2(t, c) := \frac{\int \lvert x - c\rvert^2 w_2\,dx}{W_2} = \|(i\nabla_k - c)A\|_2^2 + \Delta(t), \qquad \Delta(t) = \frac{\int (3 s^2 - \lvert b\rvert^2)\lvert\widehat{Z}_1\rvert^2\,dk}{2 s W_2} \in \left[0, \frac{3 s^2}{a^2}\right].
   ```
   Because $`\Delta(t)`$ is independent of $`c`$, the work center moves uniformly as $`X(t) = X(0) + \bar b t`$ ($`\bar b = \int b\lvert A\rvert^2 = \int F_2/W_2`$), and $`R_A^2(t) = \|(i\nabla_k - X(t))A\|_2^2`$ obeys the exact quadratic law $`R_A^2(t + h) + R_A^2(t - h) = 2 R_A^2(t) + 2 h^2\sigma^2`$ with $`\sigma^2 = \int\lvert b - \bar b\rvert^2\lvert A\rvert^2`$ (whereas $`\Delta(t)`$ can oscillate when counter-propagating modes overlap, allowing $`R_w^2(t)`$ to shrink momentarily while $`R_A^2(t)`$ grows). Integrating $`\mathrm{div}_k[(b - \bar b)\lvert A\rvert^2]`$ and applying $`2\sqrt{u} + u^{3/2} \ge 3 u`$ on $`u = 1 - \lvert b\rvert^2/s^2 \in [0, 1]`$ yields $`\sigma^2 + \frac{2 a R}{3}\sigma \ge s^2 - \lvert\bar b\rvert^2`$ whenever $`R_w \le R`$. Hence, if $`R_w(t_0) \le R`$ and $`R_w(t_1) \le R`$ (even relative to arbitrary chosen centers) at center speed $`\lvert\bar b\rvert < s`$, then
   ```math
   \sigma \ge \sigma_{\min}(R) = \frac{s^2 - \lvert\bar b\rvert^2}{\sqrt{(a R/3)^2 + s^2 - \lvert\bar b\rvert^2} + a R/3} > 0, \qquad t_1 - t_0 \le \frac{2 R}{\sigma_{\min}(R)} = \frac{2 R}{\sqrt{(a R/3)^2 + s^2 - \lvert\bar b\rvert^2} - a R/3}.
   ```
   *(Scope caveat: Part (3) applies strictly to the linearized normal-branch equation and global second moment; it does not establish a nonlinear lifetime ceiling and does not exclude a localized remnant accompanying a distant escaping wave.)*

*Proof outline.* Part (1) is direct substitution into the equatorial Euler–Lagrange equation $`\partial_t q + \partial_3 j_3 = 0`$ and $`V_{\mathrm{cur}}`$, with 3D finite-time localization following from local hyperbolicity near the rotor. Part (2) holds the final time $`t`$ fixed and integrates in $`u`$ the inequality $`\partial_u[(\lvert y\rvert + c(t - u))^2 w] + \mathrm{div}_y[(\lvert y\rvert + c(t - u))^2(F - v e_3 w)] \le 0`$ on $`\lvert y\rvert > R`$. In Part (3), Parseval's identity and integration by parts on $`\partial_i(\omega\widehat{Z}_1)`$ isolate $`\Delta(t)`$, Cauchy–Schwarz gives $`R_w\sigma \ge R_A\sigma \ge \frac{1}{2}\int\mathrm{div}_k b\,\lvert A\rvert^2 = \frac{s^2}{2a}\int(2\sqrt{u} + u^{3/2})\lvert A\rvert^2 \ge \frac{3 s^2}{2a}(1 - (\lvert\bar b\rvert^2 + \sigma^2)/s^2)`$, and evaluating the midpoint of $`R_A^2`$ between $`t_0`$ and $`t_1`$ gives $`\frac{1}{4}(t_1 - t_0)^2\sigma^2 \le R^2`$. Full proofs appear in `packet_354/TRAIN.md` and `CLOCK.md`. $`\square`$

### 2.2 Tier II — Verified Numerical Certificates (Package 354, Tables 1–6)

All Package 354 benchmarks operate at $`a = 0.6, s = 0.8`$. Tables 1–3 and the `n = 32` rows of Tables 4–6 are independently recomputed from scratch in pure Python stdlib by `verify_paper_xciv.py`, while the fine `n = 56` rows of Tables 4–6 and all two-grid convergence, second-difference, standing-width, and residence-clock invariants are audited directly against `packet_354/raw/data.json`.

**Table 1.** Exact periodic equatorial free-train moving-window throughput at $`a = 0.6, s = 0.8, \ell = 2\pi`$, $`g(\xi) = 0.13\sin\xi + 0.025\sin 2\xi`$, $`n \in \{32, 64\}`$, $`v \in \{-0.32, 0.32, 0.72\}`$ (`packet_354/raw/data.json`, recomputed from scratch). Period identity residual $`0`$, state return $`\le 1.045 \times 10^{-14}`$, energy-work split $`\le 2.915 \times 10^{-16}`$, wave budgets $`\le 3.345 \times 10^{-15}`$, complete replacement $`\le 3.109 \times 10^{-15}`$, weighted edge $`\le 4.758 \times 10^{-14}`$, and `32 -> 64` grid refinement $`\le 2.443 \times 10^{-14}`$.

| $`n`$ | $`v`$ | Period $`T`$ | Energy excess $`\Delta E`$ | Work $`W_D`$ | Left face flux | Right face flux | Weighted edge $`\mathcal{B}`$ | Volume $`T\int D_V`$ |
|---|---|---|---|---|---|---|---|---|
| `32` | `-0.32` | `5.609986881` | `0.1142984647` | `0.07315101744` | `-0.07315101744` | `0.07315101744` | `0.9575445791` | `0.9575445791` |
| `32` | `0.32` | `13.08996939` | `0.1142984647` | `0.07315101744` | `-0.07315101744` | `0.07315101744` | `0.4103762482` | `0.4103762482` |
| `32` | `0.72` | `78.53981634` | `0.1142984647` | `0.07315101744` | `-0.07315101744` | `0.07315101744` | `0.3023824987` | `0.3023824987` |
| `64` | `-0.32` | `5.609986881` | `0.1142984647` | `0.07315101744` | `-0.07315101744` | `0.07315101744` | `0.9575445791` | `0.9575445791` |
| `64` | `0.32` | `13.08996939` | `0.1142984647` | `0.07315101744` | `-0.07315101744` | `0.07315101744` | `0.4103762482` | `0.4103762482` |
| `64` | `0.72` | `78.53981634` | `0.1142984647` | `0.07315101744` | `-0.07315101744` | `0.07315101744` | `0.3023824987` | `0.3023824987` |

**Table 2.** Departed compact equatorial pulse outer second-moment tail bounds at $`v = 0.32, R = 1.5, T = 3/(s - v)`$, $`n \in \{64, 112\}`$ (`packet_354/raw/data.json`, recomputed from scratch). Transmitted work matches $`W`$ within $`\le 9.021 \times 10^{-17}`$, sharp speed $`c = s - v`$ matches the exact exterior moment within $`\le 6.662 \times 10^{-16}`$, acoustic ($`c = s + v`$) and general ($`c = 1 + v`$) bounds strictly dominate, and `64 -> 112` grid discrepancy is $`\le 6.856 \times 10^{-11}`$.

| $`n`$ | Pulse work $`W`$ | Exact outer moment | Transmitted work | Sharp bound $`s - v`$ | Acoustic bound $`s + v`$ | General bound $`1 + v`$ |
|---|---|---|---|---|---|---|
| `64` | `0.03852493292` | `0.3852014405` | `0.03852493292` | `0.3852014405` | `1.140340764` | `1.460019975` |
| `112` | `0.03852493292` | `0.3852014405` | `0.03852493292` | `0.3852014405` | `1.140340764` | `1.460019974` |

**Table 3.** Twelve oblique full $`S^2`$ jets spanning both sides of $`r = d_0/J = 1`$ inside the sub-threshold band $`(2/3, 3/2)`$, auditing quadratic scaling of the measurable latitude defect $`\mathcal{R}/\varepsilon^2`$ at $`\varepsilon \in \{0.04, 0.02, 0.01\}`$ (`packet_354/raw/data.json`, all 48 states recomputed from scratch). Algebraic residuals: boost $`\le 2.221 \times 10^{-16}`$, area identity $`\le 4.719 \times 10^{-16}`$, detuning $`\le 6.274 \times 10^{-16}`$, scalar work $`\le 5.274 \times 10^{-16}`$, $`D`$ $`\le 4.441 \times 10^{-16}`$, signed $`H`$ $`\le 7.053 \times 10^{-16}`$, signed $`Q`$ $`\le 6.874 \times 10^{-16}`$, and signed work $`0`$.

| $`v`$ | $`r = d_0/J`$ | $`\mu`$ | Projected work $`w_0`$ | Projected $`D_{V,0}`$ | $`\mathcal{R}/\varepsilon^2`$ ($`\varepsilon = 0.04`$) | $`\mathcal{R}/\varepsilon^2`$ ($`\varepsilon = 0.02`$) | $`\mathcal{R}/\varepsilon^2`$ ($`\varepsilon = 0.01`$) |
|---|---|---|---|---|---|---|---|
| `-0.32` | `1.019598285` | `0.05357142857` | `0.0156786277` | `0.01543950914` | `2.327590608` | `2.326214245` | `2.325870296` |
| `0.32` | `1.001025151` | `0.05357142857` | `0.03738280238` | `0.02103476294` | `0.439561409` | `0.4394860107` | `0.4394671299` |
| `0.72` | `1.016888921` | `0.006578947368` | `0.01519797951` | `0.02823782278` | `0.2152327937` | `0.2147356879` | `0.2146114875` |
| `-0.32` | `1.004747644` | `0.05357142857` | `0.02923732467` | `0.05743268679` | `1.312565991` | `1.312420908` | `1.31238456` |
| `0.32` | `1.00879911` | `0.05357142857` | `0.01670775383` | `0.01487925729` | `0.5171003239` | `0.5166170421` | `0.5164962981` |
| `0.72` | `1.014568574` | `0.006578947368` | `0.03034499846` | `0.01207670452` | `0.8281273091` | `0.8277140619` | `0.8276108168` |
| `-0.32` | `1.004816097` | `0.05357142857` | `0.02336531298` | `0.03920570441` | `0.7509177983` | `0.7500674252` | `0.7498547172` |
| `0.32` | `1.015224372` | `0.05357142857` | `0.02310194193` | `0.01593878575` | `1.064740609` | `1.063782048` | `1.063542284` |
| `0.72` | `0.9059244431` | `0.006578947368` | `0.1206007593` | `1.321254175` | `2.099813403` | `2.099005799` | `2.098803931` |
| `-0.32` | `0.8883959822` | `0.05357142857` | `0.1534953823` | `0.1944557245` | `1.1169028` | `1.116413333` | `1.116290998` |
| `0.32` | `0.8461033011` | `0.05357142857` | `0.1927897542` | `0.09607903576` | `0.544593333` | `0.5444660556` | `0.5444345321` |
| `0.72` | `0.8074788689` | `0.006578947368` | `0.2458204803` | `1.769674472` | `2.734949616` | `2.737970794` | `2.738724082` |

**Table 4.** Free linearized normal-branch 3D wave packets centered at $`k_3 = 1.2`$ with spectral half-widths $`\delta \in \{0.36, 0.18, 0.09\}`$, $`n \in \{32, 56\}`$ (`packet_354/raw/data.json`; `n = 32` recomputed from scratch to $`\le 3.345 \times 10^{-15}`$). Second-difference moment identity $`\le 4.997 \times 10^{-16}`$, center-subtraction identity $`\le 1.082 \times 10^{-15}`$, and `32 -> 56` two-grid discrepancy $`\le 4.016 \times 10^{-6}`$.

| $`n`$ | $`\delta`$ | Work $`W_2`$ | Center speed $`\bar b`$ | Comoving $`R_w^2(0)`$ | Comoving $`R_w^2(40)`$ | Lab coeff. $`m_2`$ | Comoving $`\sigma^2`$ |
|---|---|---|---|---|---|---|---|
| `32` | `0.36` | `0.03633201658` | `0.6741065868` | `72.23774768` | `87.80409845` | `0.4641486596` | `0.009728969233` |
| `32` | `0.18` | `0.004467156824` | `0.6773172078` | `285.9779388` | `289.9194276` | `0.4612220304` | `0.002463430476` |
| `32` | `0.09` | `0.000556071314` | `0.6781277469` | `1140.876851` | `1141.865407` | `0.4604750886` | `0.0006178475538` |
| `56` | `0.36` | `0.03633201648` | `0.6741065868` | `72.23745758` | `87.8038083` | `0.4641486596` | `0.009728969203` |
| `56` | `0.18` | `0.004467156811` | `0.6773172078` | `285.9768308` | `289.9183196` | `0.4612220304` | `0.002463430468` |
| `56` | `0.09` | `0.0005560713124` | `0.6781277469` | `1140.872473` | `1141.861029` | `0.4604750886` | `0.0006178475519` |

**Table 5.** Spectrum-free linear residence clock bounds from Theorem 2.2(3) evaluated on the Table 4 packets over $`[0, 40]`$ (`packet_354/raw/data.json`): in every case $`\sigma > \sigma_{\min}(R) > 0`$ and elapsed time $`40 < T_{\max} = 2 R / \sigma_{\min}(R)`$.

| $`n`$ | $`\delta`$ | Endpoint radius $`R`$ | Center speed $`\bar b`$ | True spread $`\sigma`$ | Lower bound $`\sigma_{\min}(R)`$ | Ceiling $`T_{\max} = 2 R / \sigma_{\min}(R)`$ |
|---|---|---|---|---|---|---|
| `32` | `0.36` | `9.370384114` | `0.6741065868` | `0.09863553737` | `0.04887513899` | `383.4417377` |
| `32` | `0.18` | `17.02702051` | `0.6773172078` | `0.04963295755` | `0.0265076827` | `1284.685705` |
| `32` | `0.09` | `33.79149904` | `0.6781277469` | `0.02485653946` | `0.0133144053` | `5075.930659` |
| `56` | `0.36` | `9.370368632` | `0.6741065868` | `0.09863553722` | `0.04887521769` | `383.4404868` |
| `56` | `0.18` | `17.02698798` | `0.6773172078` | `0.04963295748` | `0.02650773296` | `1284.680814` |
| `56` | `0.09` | `33.79143425` | `0.6781277469` | `0.02485653942` | `0.01331443078` | `5075.911215` |

**Table 6.** Standing counter-propagating normal-branch control (equal copies at $`k_3 = \pm 1.2`$, $`\delta = 0.36`$, zero center speed) at $`t \in \{0, 1, 2\}`$, $`n \in \{32, 56\}`$ (`packet_354/raw/data.json`; `n = 32` recomputed from scratch to $`\le 4.164 \times 10^{-15}`$). The raw physical squared radius $`R_w^2`$ shrinks from $`t = 0`$ to $`t = 1`$ while the corrected width $`R_A^2`$ grows strictly quadratically. Standing-input check $`\le 1.666 \times 10^{-16}`$, physical decomposition $`\le 3.905 \times 10^{-16}`$, quadratic corrected width $`\le 1.933 \times 10^{-16}`$, and `32 -> 56` two-grid discrepancy $`\le 4.048 \times 10^{-6}`$.

| $`n`$ | $`t`$ | Physical $`R_w^2(t)`$ | Corrected $`R_A^2(t)`$ | Oscillatory $`\Delta(t)`$ |
|---|---|---|---|---|
| `32` | `0` | `72.79474703` | `71.68074832` | `1.113998707` |
| `32` | `1` | `72.34389309` | `72.14489698` | `0.1989961082` |
| `32` | `2` | `74.01451949` | `73.53734296` | `0.4771765336` |
| `56` | `0` | `72.79445693` | `71.68045822` | `1.113998707` |
| `56` | `1` | `72.34360299` | `72.14460688` | `0.1989961082` |
| `56` | `2` | `74.0142294` | `73.53705286` | `0.4771765336` |

---

<a id="p355"></a>
## 3. Package 355: Fixed-Rotor Relative-Cycle Transport Families, Dual Dispersion Laws, Volume Cutoffs, and Free-Pulse Mimicry

### 3.1 Tier I — Exact Continuum Theorems (Packages 355 `FAMILY.md`, `SHEET.md`, `VOLUME.md`, `MIMIC.md`, and post-comparison acoustic-law derivation)

Consider a smooth family of exact global relative cycles on the fixed rotor $`0 < a < 1`$ ($`s = \sqrt{1 - a^2}`$) moving along a fixed unit direction $`n \in S^2`$ at sub-acoustic speed $`0 < u < s`$:

```math
N(t, x) = R_3(at)\,m(\theta, y), \qquad y = x - u n t, \qquad \theta = \omega t \in S^1, \qquad \omega > 0,
```

where $`2\pi`$ is the fundamental period of $`(m, \Pi_{\mathrm{rot}})`$ with $`\Pi_{\mathrm{rot}} = R_3(-at)\Pi`$, $`D > 0`$ everywhere, $`m \to e_1`$ and first jets decay uniformly as $`\lvert y\rvert \to \infty`$, work is finite and uniform, and parameter variations lie in $`H^1(S^1 \times \mathbb{R}^3)`$. In taking variations assume a locally uniform positive lower bound for $`D`$ and uniform smallness of the first-jet deviations in the tail throughout a parameter neighborhood. Let $`f = f(m)`$ be a smooth interior extension (as a function of $`m`$) of the small exterior relative longitude ($`f_t = \omega f_\theta - u n\cdot\nabla f`$), and denote by $`[\cdot]`$ integration over $`y \in \mathbb{R}^3`$ averaged over $`\theta \in S^1`$. The tail-subtracted integrable densities

```math
p = S + q_b\nabla f, \qquad T_c = T - q_b f_t I_3, \qquad r = q - q_b - s^{-3} f_t, \qquad j_c = j + s^{-1}\nabla f
```

> [Line omitted in this extract.]

```math
P = u W + a J = u E + a D_c, \qquad D_c = J - u Q.
```

On tilted acoustic planes $`t = \tau + e\cdot x/s`$ ($`\lvert e\rvert = 1`$), for each fixed direction and almost every shift $`\tau`$, integrate $`q-q_b-e\cdot j/s`$ over the spatial projection, first along complete lines parallel to $`e`$ and then transversely. The exceptional set can depend on the direction. The resulting readout equals $`Q_e = Q - \frac{(e\cdot n)D_c}{s - u(e\cdot n)}`$, so agreement across tilted windows at $`u > 0`$ is equivalent to $`D_c = 0`$. Define the fundamental-cycle action $`I = [\Pi_{\mathrm{rot}}\cdot m_\theta - q_b f_\theta]`$ and transverse stress $`X = [l^\top G l] > 0`$ ($`\lvert l\rvert = 1, l\perp n`$, strictly positive for any nontrivial localized profile).

**Theorem 3.1 (Unified Dual-Law Equivalence for $`\lambda \in \{1, s\}`$, Two-Parameter Sheet Reciprocity, and Background Continuation Test).**

1. *(First variation and unified dual-law identity.)* The average reduced action satisfies $`\mathcal{A} = [s - d - q_b f_t] = \omega I + u P - W = -X < 0`$, and along any smooth variation of cycles,
   ```math
   \epsilon = dW - u\,dP - \omega\,dI = 0
   ```
   (with an explicit boundary defect $`\epsilon_{\mathrm{box}} = \langle\int_{\partial\mathcal{V}}((\Lambda B)_{\mathrm{rot}}\nu + u(n\cdot\nu)(\Pi_{\mathrm{rot}} - q_b\nabla_{S^2} f))\cdot\delta m\,dA\rangle_\theta`$ on a fixed truncated box $`\mathcal{V}`$). For either reference speed $`\lambda \in \{1, s\}`$ with $`l = \sqrt{\lambda^2 - u^2}`$, define without pre-selecting charge
   ```math
   m_\lambda = \frac{l P}{u}, \qquad r_\lambda = \frac{\lambda^2 P/u - W}{a}, \qquad W - u P = l m_\lambda - a r_\lambda.
   ```
   At fixed $`a`$, differentiation yields the exact identity
   ```math
   l\,dm_\lambda = a\,dr_\lambda + \omega\,dI + \epsilon.
   ```
   Along any connected fixed $`I`$ branch ($`\epsilon = 0`$), constancy of $`m_\lambda`$ is equivalent to constancy of $`r_\lambda`$ even when $`D_c \neq 0`$:
> [Line omitted in this extract.]
   - For $`\lambda = s`$ ($`l_s = \sqrt{s^2 - u^2}`$): $`r_s = Q - a E + s^2 D_c/u`$ and $`m_s^2 = (s^2 - u^2)(E + a D_c/u)^2`$.
   A nonzero $`P(u)`$ cannot satisfy both $`\lambda = 1`$ and $`\lambda = s`$ with constant coefficients on any open velocity interval because $`l_s/L`$ varies strictly with $`u`$. For any two fixed $`I`$ branches sharing the same $`P(u)`$, $`\Delta W`$ and $`\Delta r_\lambda = -\Delta W/a`$ are constant along $`u`$, without determining $`\Delta W`$ or the sign of $`r_\lambda`$ from $`P(u)`$ alone.
2. *(Two-parameter sheet Maxwell reciprocity and clocks.)* On an open smooth sheet of exact cycles over a rectangle in $`(b, I)`$ at fixed $`a`$, $`Y_I = \Omega`$ and $`Y_b = -c`$ imply
   ```math
   \partial_b\Omega = -\partial_I c, \qquad \int_{I_1}^{I_2}\bigl(\Omega(b_2, I) - \Omega(b_1, I)\bigr)\,dI = -\int_{b_1}^{b_2}\bigl(c(b, I_2) - c(b, I_1)\bigr)\,db.
   ```
   When $`M = \mu(I)`$ on each level of $`I`$, $`c = c(I)`$ and the fundamental clock frequency satisfies the exact affine law
   ```math
   \omega = L\mu'(I) - a c'(I), \qquad 0 < \frac{X}{L} = \mu - I\mu' - b(c - I c'), \qquad \partial_I\left(\frac{X}{L}\right) = -I\,\partial_I\Omega.
   ```
   In particular, keeping any fixed nonzero latitudinal harmonic $`h`$ strictly below its radiation threshold $`a^2 - (h\omega)^2/(1 - u^2/s^2) > 0`$ (Paper LXXXV, Package 319 `FREQUENCY.md`) as $`u \uparrow s`$ requires $`\omega \to 0`$, hence $`\mu' = c'`$ and $`\omega = (L - a)\mu'`$ with $`\mu' > 0`$.
3. *(Optional background-continuation test.)* If a fixed-action branch with $`m_\lambda(a),r_\lambda(a)`$ independent of $`u`$ extends smoothly in $`a`$ on an open domain, then using $`\partial_a(W - u P) = -Q`$ (Paper LXXXV, Package 319 `FREQUENCY.md`),
   ```math
   \frac{D_c}{u} = l\,\partial_a m_\lambda - a\,\partial_a r_\lambda,
   ```
   so window agreement ($`D_c = 0`$) on an open $`(a, u)`$ domain forces both $`m_\lambda`$ and $`r_\lambda`$ to be independent of $`a`$, and non-affinity of $`D_c/u`$ in $`l`$ across three speeds at one $`a`$ already refutes such continuation.

*Proof outline.* The variational law $`\epsilon = 0`$ follows from differentiating $`\mathcal{A} = [s - d - q_b f_t]`$ and integrating by parts against the Euler–Lagrange equations using $`H^1`$ decay. The remaining identities are exact algebraic rearrangements of $`P = u W + a J`$ and $`W - u P = l m_\lambda - a r_\lambda`$. Full proofs appear in `packet_355/FAMILY.md`, `SHEET.md`, and the sealed acoustic-law addendum (`BRIDGE.md`, omitted from the curated ZIP due to an external-archive link and summarized here). $`\square`$

**Theorem 3.2 (Slowing-Cycle Charge Band, Acoustic Positive $`r_s`$ Speed Cutoff, Mandatory Latitudinal Height, and Exact Separating-Pulse Mimicry).**

> [Line omitted in this extract.]
   ```math
   \frac{L\mu - (3 - u^2)A + u^2 A^2/(W - A)}{1 + u^2} \le a c < L\mu - A.
   ```
   Hence, if nontrivial cycles at fixed finite $`I`$ approach $`u \uparrow s`$ with $`\omega I \to 0`$ along a sequence, then on the entire branch
   ```math
   \mu > 0, \qquad \frac{\mu}{1 + s^2} \le c \le \mu.
   ```
   Under window agreement ($`D_c = 0`$), opposite-sign $`Q`$ branches with this dispersion and slowing are excluded. At the upper endpoint $`c = \mu`$, $`X \to 0`$ while $`W \to s^2\mu/a > 0`$, ruling out a uniformly smooth, uniformly localized precompact regular limit.
2. *(Strict sub-acoustic speed cutoff for $`\lambda = s`$, $`r_s > 0`$.)* For any nontrivial regular fundamental cycle at rest ($`u = 0`$, $`[T_c] = 0`$), the stress-work identity gives $`3\omega I = W + B_* + [H_{\mathrm{rot}}] > 0`$, so $`I > 0`$ persists along any fixed $`I`$ continuation with $`\omega > 0`$. Since $`0 < X = m_s l_s - a r_s - \omega I`$, any acoustic-law branch with $`r_s > 0`$ and $`I \ge 0`$ has $`m_s > 0`$ and obeys
   ```math
   u^2 < s^2 - \left(\frac{a r_s + \omega I}{m_s}\right)^2 \le s^2 - \left(\frac{a r_s}{m_s}\right)^2
   ```
   (strict second inequality whenever $`\omega I > 0`$). Thus a positive $`r_s`$ branch connected to a nontrivial rest cycle must change regime strictly below $`s`$ even if $`\omega \to 0`$, whereas a negative $`r_s`$ branch faces no upper cutoff from $`X > 0`$ alone (existence of neither sign is claimed).
> [Line omitted in this extract.]
   ```math
   \frac{\kappa_1 W_1}{u_1} + \frac{\kappa_2 W_2}{u_2} \ge a^2 \lvert\mu\rvert\,\left\lvert\frac{1}{L_2} - \frac{1}{L_1}\right\rvert,
   ```
   forcing nonzero latitudinal height on at least one speed whenever $`\mu \neq 0`$.
4. *(Exact separating planar-pulse mimicry.)* Denote the 1D projected coordinate along $`n`$ by $`x_n = n\cdot x`$ ($`x \in \mathbb{R}^3`$). For two initially disjoint outward-moving compact equatorial pulses $`\Phi = a t + g_\sigma(x_n - \sigma s t)`$ with propagation signs $`\sigma \in \{+1, -1\}`$ obeying the regularity condition $`d = s + \sigma a g'_\sigma > 0`$ and scaled to $`W_\sigma = \frac{1}{2}(1 + \sigma u/s) s^2 \mu / L`$ ($`0 < u < s, \mu > 0`$), exact nonlinear superposition holds for all $`t \ge 0`$ and yields per unit transverse area
   ```math
   P = \frac{\mu u}{L}, \qquad E = \frac{\mu}{L}, \qquad W = \frac{s^2\mu}{L}, \qquad Q = \frac{a\mu}{L}, \qquad J = u Q,
   ```
   reproducing both longitudinal and transverse momentum slopes of constant $`M = \mu`$ and exact $`D_c = 0`$, yet failing the fixed $`I`$ variational law ($`dW/du - u\,dP/du = -a^2\mu u/L^3 \neq 0`$) and dispersing with exact central squared work radius along $`n`$
   ```math
   R^2(t) = R^2(0) + 2 t\,\mathrm{Cov}_{w(0)}(x_n, \sigma s) + (s^2 - u^2) t^2,
   ```
   which empties every fixed comoving mask and is detected on three equidistant slices.

*Proof outline.* Parts (1)–(3) follow from the nonnegative decomposition of $`2 w`$, Cauchy–Schwarz on $`[(B n)^\top\Lambda V_*]`$, and integration of the global-longitude drift identity over a periodic cycle. Part (4) evaluates the exact 1D currents $`q - q_b = -\sigma g'/(s d)`$, $`j_n = \sigma s(q - q_b)`$, $`w = (g')^2/d`$, $`F_n = \sigma s w`$, $`S_n = \sigma w/s - q_b g'`$ on each non-overlapping pulse. Full proofs appear in `packet_355/VOLUME.md` and `MIMIC.md`. $`\square`$

### 3.2 Tier II — Verified Numerical Certificates (Package 355, Tables 7–9)

Every row of `packet_355/raw/data.json` (`10` local jets, `48` synthetic sheet states + finite-difference pairs, `6` separating planar pulses at `n = 128, 256`) is independently recomputed from scratch in pure Python stdlib by `verify_paper_xciv.py`. On the `10` local jets, all algebraic identities hold to machine precision: metric $`\le 2.221 \times 10^{-16}`$, energy $`\le 4.441 \times 10^{-16}`$, work $`\le 4.997 \times 10^{-16}`$, height $`\le 1.666 \times 10^{-16}`$, and stress $`\le 4.441 \times 10^{-16}`$.

**Table 7.** Exact separating planar equatorial pulses mimicking constant $`M = 1`$ at $`a = 0.6, s = 0.8`$, $`n \in \{128, 256\}`$, $`u \in \{0.2, 0.5, 0.72\}`$ (`packet_355/raw/data.json`, 100% recomputed from scratch). Single-pulse identities $`\le 1.555 \times 10^{-15}`$, composite imitation identities $`\le 4.330 \times 10^{-14}`$, and `128 -> 256` quadrature discrepancy $`\le 2.473 \times 10^{-12}`$.

| Order | $`u`$ | Node $`\min D`$ | $`Q`$ | $`P`$ | $`W`$ | $`M = L P/u`$ | $`R^2`$ growth coeff. $`s^2 - u^2`$ | Variational residual $`dW/du - u\,dP/du`$ |
|---|---|---|---|---|---|---|---|---|
| `128` | `0.2` | `0.3656690997` | `0.6123724357` | `0.2041241452` | `0.6531972647` | `1` | `0.6` | `-0.07654655446` |
| `128` | `0.5` | `0.3656690997` | `0.692820323` | `0.5773502692` | `0.7390083446` | `1` | `0.39` | `-0.2771281292` |
| `128` | `0.72` | `0.3656690997` | `0.8645856266` | `1.037502752` | `0.9222246683` | `1` | `0.1216` | `-0.7755419242` |
| `256` | `0.2` | `0.3656235593` | `0.6123724357` | `0.2041241452` | `0.6531972647` | `1` | `0.6` | `-0.07654655446` |
| `256` | `0.5` | `0.3656235593` | `0.692820323` | `0.5773502692` | `0.7390083446` | `1` | `0.39` | `-0.2771281292` |
| `256` | `0.72` | `0.3656235593` | `0.8645856266` | `1.037502752` | `0.9222246683` | `1` | `0.1216` | `-0.7755419242` |

**Table 8.** Synthetic fixed-rotor $`\lambda = 1`$ two-parameter sheet (`h = 5e-5` slice, $`a = 0.6`$) verifying tail-corrected constancy of $`J/u`$ across $`u \in \{0.2, 0.5, 0.72\}`$ while $`Q`$ and $`D_c`$ vary (`packet_355/raw/data.json`, 100% recomputed from scratch). Tail identity $`\le 8.188 \times 10^{-16}`$, law identity $`\le 4.719 \times 10^{-16}`$, rectangle Maxwell reciprocity $`\le 1.215 \times 10^{-16}`$, background-derivative identity $`\le 8.310 \times 10^{-12}`$, and finite-difference variation/branch residuals refine cleanly by $`4\times`$ from `h = 1e-4` ($`\le 1.097 \times 10^{-6}`$, $`\le 1.963 \times 10^{-6}`$) to `h = 5e-5` ($`\le 2.741 \times 10^{-7}`$, $`\le 4.908 \times 10^{-7}`$).

| Branch | $`u`$ | $`I`$ | $`c = J/u`$ | $`Q`$ | $`D_c = J - u Q`$ | Clock $`\omega`$ |
|---|---|---|---|---|---|---|
| `-1` | `0.2` | `0.1` | `-0.1703` | `-0.2312897949` | `0.01219795897` | `0.8180428408` |
| `-1` | `0.2` | `0.3` | `-0.1927` | `-0.2536897949` | `0.01219795897` | `0.766455087` |
| `-1` | `0.5` | `0.1` | `-0.1703` | `-0.2256012702` | `0.02765063509` | `0.7304395609` |
| `-1` | `0.5` | `0.3` | `-0.1927` | `-0.2480012702` | `0.02765063509` | `0.6856780367` |
| `-1` | `0.72` | `0.1` | `-0.1703` | `-0.2169987031` | `0.03362306626` | `0.5979600284` |
| `-1` | `0.72` | `0.3` | `-0.1927` | `-0.2393987031` | `0.03362306626` | `0.5635215847` |
| `1` | `0.2` | `0.1` | `0.1703` | `0.1093102051` | `0.01219795897` | `0.6908428408` |
| `1` | `0.2` | `0.3` | `0.1927` | `0.1317102051` | `0.01219795897` | `0.624855087` |
| `1` | `0.5` | `0.1` | `0.1703` | `0.1149987298` | `0.02765063509` | `0.6032395609` |
| `1` | `0.5` | `0.3` | `0.1927` | `0.1373987298` | `0.02765063509` | `0.5440780367` |
| `1` | `0.72` | `0.1` | `0.1703` | `0.1236012969` | `0.03362306626` | `0.4707600284` |
| `1` | `0.72` | `0.3` | `0.1927` | `0.1460012969` | `0.03362306626` | `0.4219215847` |

**Table 9.** Acoustic-law ($`\lambda = s`$) transverse-stress margin $`m_s l_s \mp a \lvert r_s\rvert`$ before $`\omega I`$ deduction at $`a = 0.6, s = 0.8, m_s = 1, \lvert r_s\rvert = 0.2`$ (exact cutoff $`u_* = \sqrt{s^2 - (a r_s/m_s)^2} = \sqrt{0.6256} \approx 0.790949`$, speed-cutoff algebraic identity $`\le 1.111 \times 10^{-16}`$): the positive $`r_s`$ branch turns negative strictly below $`s = 0.8`$.

| $`u`$ | $`l_s = \sqrt{s^2 - u^2}`$ | Positive branch $`m_s l_s - a\lvert r_s\rvert`$ | Negative branch $`m_s l_s + a\lvert r_s\rvert`$ |
|---|---|---|---|
| `0.2` | `0.7745966692` | `0.6545966692` | `0.8945966692` |
| `0.72` | `0.3487119155` | `0.2287119155` | `0.4687119155` |
| `0.79` | `0.1260952021` | `0.006095202129` | `0.2460952021` |
| `0.799` | `0.03998749805` | `-0.08001250195` | `0.159987498` |

---

<a id="p356"></a>
## 4. Package 356: Hidden-Orientation Momentum Ambiguity, Delayed $`t^{-5}`$ vs. $`t^{-7}`$ Spherical Tails, and Linear Refocusing

### 4.1 Tier I — Exact Continuum Theorems (Packages 356 `DATA.md`, `TAIL.md`, `TIME.md`, `RETURN.md`, and formal-series/stress-trace derivation)

**Theorem 4.1 (Rank-Classified Momentum Reconstruction, Stress-Trace Acceleration, All-Order Formal Coincidence, and Equal-Tensor/Equal-Current Two-Shell Data).**

1. *(Algebraic reconstruction by spatial rank.)* At any regular point ($`D > 0`$), rank-one inversion of $`C - U U^\top`$ yields
   ```math
   h^2 = \det C + \Pi^\top C\Pi, \qquad U = \frac{C\Pi}{h}, \qquad d = \frac{\det C}{h}, \qquad S = -B^\top\Pi, \qquad h\Lambda = \mathrm{adj}\,C + \Pi\Pi^\top, \qquad T = B^\top\Lambda B + (s - d)I_3.
   ```
   Hence $`(N, h, S)`$ algebraically determines $`T`$, fixes the orthogonal projection $`\Pi_{\mathrm{im}}`$ of $`\Pi`$ onto $`\mathrm{im}(B)`$ uniquely via $`S = -B^\top\Pi`$, and fixes only the squared norm of the kernel component $`\Pi_{\mathrm{ker}} \in \mathrm{im}(B)^\perp`$:
   ```math
   \lvert\Pi_{\mathrm{ker}}\rvert^2 = h^2 - \det C - \lvert S\rvert^2 - \lvert\Pi_{\mathrm{im}}\rvert^2.
   ```
   Thus $`(N, h, S)`$ fixes $`\Pi`$ uniquely where $`\mathrm{rank}\,B = 2`$, up to a binary sign where $`\mathrm{rank}\,B = 1`$ and $`\Pi_{\mathrm{ker}} \neq 0`$, and up to a circle where $`\mathrm{rank}\,B = 0`$ and $`\Pi\ne0`$ (a zero residual always gives uniqueness) (adding $`q = K\cdot\Pi`$ upgrades $`\mathrm{im}(B)`$ to $`\mathrm{span}(B, K)`$). Density of the full-rank (or zero-residual) locus suffices for uniqueness of smooth Cauchy data and classical evolution.
2. *(Exact stress-trace acceleration and all-order formal coincidence.)* On any initial slice with spatially constant equatorial $`N = e_1`$ ($`B = 0, S = 0, \dot B = A = \nabla U, \dot h = 0, \Lambda = (I_2 + \Pi\Pi^\top)/h`$), writing $`\Pi = p(\cos\beta, \sin\beta)`$ with $`p = \lvert\Pi\rvert > 0`$ yields
   ```math
   (\mathrm{tr}\,T)_{tt} = 2\,\mathrm{tr}(A^\top\Lambda A) - \frac{6\lvert A\rvert^2}{h} + \frac{3 h_{tt}}{h^2} = \left(2 - \frac{4}{p^2}\right)\frac{\lvert\nabla h\rvert^2}{h^5} - \frac{4 p^2}{h^3}\lvert\nabla\beta\rvert^2 + \frac{3 h_{tt}}{h^2}.
   ```
   Moreover, if two smooth slices with $`N = e_1`$ share identical $`h`$ and $`q`$ everywhere (so the height components $`b, \tilde b`$ of $`\Pi`$ satisfy $`b^2 = \tilde b^2`$), then at every point $`x \in \mathbb{R}^3`$ the zero-divisor-free formal spatial power series ring forces the full spatial Taylor jets to obey $`\tilde b = \pm b`$; by $`N_3 \mapsto -N_3`$ invariance of the PDE, **all formal initial time derivatives of $`(h, S, T, q, j, w, F)`$ coincide identically**.
3. *(Equal-tensor/equal-current radial two-shell pair.)* Let $`f_1, f_2 \in C_c^\infty(\mathbb{R}^3)`$ be smooth radial zero-mean profiles supported in two disjoint compact shells separated by gap $`g > 0`$, and define initial Cauchy data at $`t = 0`$ by
   ```math
   N(0) = e_1, \qquad \Pi_\pm(0) = \frac{a}{s}\,e_2 + \varepsilon f_\pm e_3, \qquad f_\pm = f_1 \pm f_2.
   ```
   Pointwise at $`t = 0`$, both preparations have identical $`h = \sqrt{s^{-2} + \varepsilon^2(f_1^2 + f_2^2)}`$, $`D = 1/h^2`$, $`S = 0`$, $`T = (s - 1/h)I_3`$, $`q = a/s`$, $`j = 0`$, $`w = h - 1/s \ge 0`$ (strict precisely where $`\varepsilon f_\pm\ne0`$), $`F = 0`$, zero Hopf index, and identical excess Noether charges for all spacetime and $`SO(3)`$ target isometries (the transverse internal charge excess $`-\varepsilon e_2\int f_\pm = 0`$ vanishes identically). Because the principal symbol $`g^{\mu\nu}`$ has characteristic speed $`\le 1`$ ($`\eta(X, X) = -\lvert dN(X)\rvert^2 \le 0`$ for every null vector $`X`$ of $`g`$) and the PDE is invariant under $`N_3 \mapsto -N_3`$, all of $`(h, S, T, q, j, w, F)`$ and all their smooth derivatives remain pointwise identical throughout $`\mathbb{R}^3`$ for $`0 \le t \le g/2`$ within the common smooth lifespan.

*Proof outline.* Part (1) is direct block algebra from $`h^2 = \det C + \Pi^\top C\Pi`$. In Part (2), differentiating $`T = B^\top\Lambda B + (s - d)I_3`$ twice at $`B = 0`$ gives $`(\mathrm{tr}\,T)_{tt} = 2\,\mathrm{tr}(A^\top\Lambda A) - 3 d_{tt}`$ with $`d_{tt} = 2\lvert A\rvert^2/h - h_{tt}/h^2`$, and decomposing $`A = \nabla(\Pi/h)`$ along and orthogonal to $`\Pi`$ gives $`\lvert\nabla h\rvert^2/(p^2 h^4)`$ and $`p^2\lvert\nabla\beta\rvert^2/h^2`$. Part (3) uses domain of dependence inside the Minkowski light cone before any backward cone intersects both shells. Full proofs appear in `packet_356/DATA.md` (and the sealed stress-trace/formal-series derivation of Package 356). $`\square`$

**Theorem 4.2 (Delayed $`t^{-5}`$ vs. $`t^{-7}`$ Spherical-Tail Splitting, Nonlinear Validity Window $`\varepsilon^2 t^9 \to 0`$, and Finite-Window Linear Refocusing vs. Norm Blow-Up).**

1. *(Linear $`t^{-5}`$ vs. $`t^{-7}`$ spherical-tail splitting.)* In Theorem 4.1(3), take $`f_i = \Delta b_i`$ where $`b_i \ge 0`$ are smooth radial bump functions in the two disjoint shells ($`\mathrm{supp}\,f_\pm \subset B_B`$) with $`\int b_i = 1`$, so $`M_0(f_i) = 0`$, $`M_2(f_i) = 6`$, $`M_4(f_i) = 20\int\lvert y\rvert^2 b_i`$, whence $`M_2(f_+) = 12`$ while $`M_2(f_-) = 0`$ and $`M_4(f_-) \neq 0`$. Expanding $`Z = \varepsilon z + O(\varepsilon^3)`$ around the rotor, $`z_{tt} - s^2\Delta z + a^2 z = 0`$ with $`z(0) = 0, z_t(0) = s f_\pm`$ has post-front representation ($`t > (B + R)/s`$, $`\lvert x\rvert \le R`$)
   ```math
   z(t, x) = -\frac{a}{4\pi s^2}\int f(y)\frac{J_1(a\tau)}{\tau}\,dy, \qquad \tau = \sqrt{t^2 - \lvert x - y\rvert^2/s^2}.
   ```
   Expanding $`J_1(a\tau)/\tau`$ in powers of $`\lvert x - y\rvert^2/(s^2 t)`$ cancels all oscillatory zeros in $`w_2(z)`$ and gives, uniformly on any fixed ball $`B_R`$,
   ```math
   \frac{W_{2,R}^\pm(t)}{W_2} = \frac{\lvert B_R\rvert\,a^2 C_k^2 M_k(f_\pm)^2}{s^2 \|f_\pm\|_2^2}\,t^{-(3 + k)}\bigl(1 + O(t^{-1})\bigr), \qquad k = 2\ (+),\quad k = 4\ (-),
   ```
   with $`\lvert B_R\rvert = 4\pi R^3/3`$, $`C_2 = \frac{a^2}{8\pi s^4}\sqrt{\frac{2}{\pi a}}`$, and $`C_4 = \frac{a}{4 s^2} C_2`$. Both linear work fractions decay to zero ($`W_R(t) - W_R(0) = -\int_0^t\oint_{\lvert x\rvert = R} F\cdot\nu\,dA\,du`$, with the flux evaluated at time $`u`$).
2. *(Full nonlinear validity window and small-amplitude period exclusion.)* For fixed $`0 < a < 1`$, $`R > 0`$, and the smooth compact profiles $`f_1, f_2`$ above with positive quadratic work, symmetric-hyperbolic $`H^j`$ ($`j \ge 8`$) energy estimates yield constants $`c_0, C > 0`$ such that for sufficiently small nonzero $`\lvert\varepsilon\rvert`$ and all $`0 \le t \le c_0/\lvert\varepsilon\rvert`$,
   ```math
   D \ge \frac{s^2}{2}, \qquad \left\lvert\frac{W_R(t)}{W} - \frac{W_{2,R}(t)}{W_2}\right\rvert \le C\varepsilon^2(1 + t)^2
   ```
   uniformly over any measurable (fixed or moving) region. Consequently: (i) in the joint limit $`t \to \infty, \lvert\varepsilon\rvert \to 0, \varepsilon^2 t^9 \to 0`$ (e.g. $`t = \lvert\varepsilon\rvert^{-p}, 0 < p < 2/9`$; $`p < 2/7`$ suffices for $`o(t^{-5})`$ separation), both $`t^{-5}`$ and $`t^{-7}`$ laws hold for the true nonlinear fraction $`W_R/W`$ with $`o(1)`$ relative error; and (ii) choosing $`R`$ enclosing the initial support excludes any full relative period on $`(0, c_0/\lvert\varepsilon\rvert]`$ (upgraded unconditionally to all amplitudes and periods by Theorem 5.2(1)).
3. *(Linear post-front density, finite-window refocusing schedules, and norm blow-up.)* On any finite post-front interval $`[T_1, T_2]`$ ($`T_1 > B/s`$), center signals $`z(t, 0)`$ from smooth radial zero-mean $`f`$ supported in a single fixed radial shell inside $`(0, B)`$ are dense in $`C^k[T_1, T_2]`$ for every finite $`k`$ (by Hahn–Banach and the entire power series of $`H_0(q) = J_1(a\sqrt{q})/\sqrt{q}`$), while exact vanishing or exact nonzero-period repetition on any open post-front interval forces $`f \equiv 0`$. Evolving the 1D radial equation $`v_{rr} - s^{-2} v_{tt} = a^2 v/s^2`$ ($`v = r z`$) outward from $`r = 0`$ controls $`z, z_t, z_r`$ on $`B_R`$ whenever $`R < r_{\mathrm{in}}`$ (where $`r_{\mathrm{in}} > 0`$ is the inner radius of both shells) and $`T_1 > (B + R)/s`$ (so the extended interval $`[T_1 - R/s, T_2 + R/s]`$ stays strictly post-front $`> B/s`$) by the $`C^2`$ center error on $`[T_1 - R/s, T_2 + R/s]`$, so two disjoint shells independently approximate arbitrary smooth refill/pause schedules $`g_+(t), g_-(t)`$ (and by the implicit function theorem, match $`(Z/\varepsilon, Z_t/\varepsilon)`$ at $`x = 0`$ at finitely many times exactly for small $`\varepsilon`$). However, compactness of the kernel operator from bounded $`L^2(r^2 dr)`$ balls into $`C^k`$ forces at least one input $`L^2`$ norm to diverge whenever a nonzero refill separated by an **exact empty pause** is approximated with vanishing error, driving the linear ball-work fraction to zero.

*Proof outline.* Part (1) uses Hankel asymptotics of $`J_1(a\tau)`$ and integration by parts on $`\Delta b_i`$. Part (2) derives $`\frac{d}{dt} E_j^2 \le C E_j^3`$ for a symmetrized energy norm $`E_j \asymp \|(\partial\phi, Z, \partial Z)\|_{H^j_x}`$ with $`\phi`$ the relative longitude ($`j \ge 8`$), giving $`\|\partial\phi\|_{H^{j-1}} \le C\varepsilon^2(1 + t)`$ and $`\|(Z - \varepsilon z, \partial(Z - \varepsilon z))\|_{H^{j-2}} \le C\lvert\varepsilon\rvert^3(1 + t)^2`$. Part (3) reduces $`L_x H_0(x - y) \equiv \mathrm{const}`$ to $`\sum_{j \ge 0} \frac{(-a^2/4)^j L(x^j)}{j!(n+2)\cdots(n+j+1)} = 0`$ for all $`n \ge 1`$, forcing $`L(x^j) = 0`$ inductively. Full proofs appear in `packet_356/TAIL.md`, `TIME.md`, and `RETURN.md`. $`\square`$

### 4.2 Tier II — Verified Numerical Certificates (Package 356, Tables 10–12)

Tables 10–11, all `9` stress-trace rows (residual $`\le 5.343 \times 10^{-16}`$), and all `10` coarse `n = 160` angularly-integrated $`J_0`$ boundary-value checks (scaled residual $`\le 6.876 \times 10^{-8}`$, corresponding to raw $`O(10^{-17})`$ roundoff) are independently recomputed from scratch in pure Python stdlib by `verify_paper_xciv.py`, while the 2D $`(r, \mu)`$ Bessel-kernel sphere integrals of Table 12 (`n = 160, 256`) are audited directly against `packet_356/raw/data.json`.

**Table 10.** Pointwise rank $`B`$ momentum reconstruction test at $`\Pi = (a/s, \pm 0.43)`$, $`a = 0.6, s = 0.8`$ (`packet_356/raw/data.json`, recomputed from scratch). Velocity residual $`\le 1.111 \times 10^{-16}`$, signed impulse $`\le 2.221 \times 10^{-16}`$, energy $`\le 4.441 \times 10^{-16}`$, pressure $`\le 8.327 \times 10^{-17}`$, projection $`\le 1.111 \times 10^{-15}`$, and equal-tensor check $`0`$ at ranks $`0`$ and $`1`$; at rank $`2`$, the exact orthogonal residual vanishes identically ($`\lvert\Pi_{\mathrm{ker}}\rvert^2 = 0`$), giving `1.110e-16` / `4.441e-16` in pure-stdlib IEEE-754 arithmetic (`4.441e-16` / `1.110e-15` under NumPy `pinv` in the sealed audit, dominated by $`1.111 \times 10^{-15}`$) while $`S_3`$ separates the two signs cleanly.

| $`\mathrm{rank}\,B`$ | Height $`\Pi_3`$ | Energy $`h`$ | Momentum $`S_3`$ | Residual $`\lvert h^2 - \det C - \lvert S\rvert^2 - \lvert\Pi_{\mathrm{im}}\rvert^2\rvert`$ |
|---|---|---|---|---|
| `0` | `-0.43` | `1.321892583` | `0` | `0.7474` |
| `0` | `0.43` | `1.321892583` | `0` | `0.7474` |
| `1` | `-0.43` | `1.467531942` | `-0.075` | `0.1849` |
| `1` | `0.43` | `1.467531942` | `-0.075` | `0.1849` |
| `2` | `-0.43` | `1.506221859` | `-0.1094` | `1.110e-16` |
| `2` | `0.43` | `1.48812778` | `-0.0406` | `4.441e-16` |

**Table 11.** Equal-tensor radial two-shell initial slice budgets at $`\varepsilon = 0.01`$ (shell centers $`1.5, 3.0`$, half-width $`0.5`$, `n ∈ {160, 256}`, `packet_356/raw/data.json`, recomputed from scratch to $`\le 4.369 \times 10^{-13}`$). Moment identities ($`b_0 = 1, M_0 = 0, M_2 = 6, M_4 = 20 b_2`$) hold to $`\le 2.678 \times 10^{-11}`$, and `160 -> 256` source convergence holds to $`\le 1.691 \times 10^{-10}`$.

| Order | Linear $`W_2`$ | Nonlinear $`W`$ | Node $`\min D`$ | $`M_2(f_-)`$ | $`M_4(f_-)`$ |
|---|---|---|---|---|---|
| `160` | `32.37427045` | `0.003236845224` | `0.6389641189` | `6.404e-13` | `-135.0293604` |
| `256` | `32.37427045` | `0.003236845224` | `0.6389653554` | `1.683e-12` | `-135.0293604` |

**Table 12.** Fine-grid (`n = 256, m = 14`) delayed linear spherical-tail work fractions inside $`B_{0.5}`$ ($`a = 0.6, s = 0.8, R = 0.5`$) for signs $`\pm 1`$ across $`t \in \{12, 24, 48, 96, 192\}`$ (`packet_356/raw/data.json`). At $`t = 192`$, the contrast ratio is $`W_{2,R}^+/W_{2,R}^- = 5426.493107`$ while both fractions decay toward zero. Across both grids (`160` and `256`), boundary-flux identity is $`0`$, time-derivative balance is $`\le 2.101 \times 10^{-6}`$, angular $`J_0`$ identity is $`\le 6.729 \times 10^{-9}`$, work-grid discrepancy is $`\le 7.282 \times 10^{-11}`$, and field-grid discrepancy is $`\le 6.228 \times 10^{-9}`$.

| $`t`$ | Sign | Fraction $`W_{2,R}/W_2`$ | Normalized flux $`F/W_{2,R}`$ | Scaled $`W_{2,R} t^{3 + k}`$ | Leading coeff. | Ratio to leading |
|---|---|---|---|---|---|---|
| `12` | `1` | `4.291431291e-09` | `0.07132677826` | `0.03457071678` | `0.02201293197` | `1.570473067` |
| `12` | `-1` | `1.200692697e-10` | `0.9952733545` | `0.139283792` | `0.1531067685` | `0.9097167509` |
| `24` | `1` | `1.085786719e-10` | `0.3026040426` | `0.02798985988` | `0.02201293197` | `1.271518938` |
| `24` | `-1` | `1.00459213e-12` | `0.01806762449` | `0.1491655226` | `0.1531067685` | `0.9742581861` |
| `48` | `1` | `2.604850229e-12` | `0.01090529465` | `0.02148765067` | `0.02201293197` | `0.9761376044` |
| `48` | `-1` | `8.611482636e-15` | `0.2819660801` | `0.1636690578` | `0.1531067685` | `1.068986429` |
| `96` | `1` | `8.565850352e-14` | `0.007973575068` | `0.0226113576` | `0.02201293197` | `1.027185185` |
| `96` | `-1` | `6.112016097e-17` | `0.1334156655` | `0.1486904621` | `0.1531067685` | `0.9711553806` |
| `192` | `1` | `2.637625028e-15` | `0.04853045593` | `0.02228020534` | `0.02201293197` | `1.012141653` |
| `192` | `-1` | `4.860643837e-19` | `0.003196559424` | `0.151356958` | `0.1531067685` | `0.9885713055` |

---

<a id="p357"></a>
## 5. Package 357: Exterior Spectral Arrest, Unconditional Compact-Data Free-Return Impossibility, and Convex Phase-Collar No-Go

### 5.1 Tier I — Exact Continuum Theorems (Packages 357 `RADIAL.md`, `EDGE.md`, `TEST.md`, and coordinate/convex-collar derivations)

Consider an exact smooth subsonic relative cycle on $`\mathbb{R}^3`$ over the uniform rotor $`0 < a < 1`$ ($`s = \sqrt{1 - a^2}`$) with arbitrary interior amplitude and angular structure, $`D > 0`$ everywhere, finite period-bounded work, and uniform limit $`m \to e_1`$ at infinity:

```math
N(t, x) = R_3(at)\,m(t, x - v t), \qquad m(t + T, y) = m(t, y), \qquad \Omega = \frac{2\pi}{T}, \qquad u = \lvert v\rvert < s.
```

Aligning $`z`$ along $`v`$ (no physical boost of the rotor), introduce transformed exterior coordinates

```math
\gamma = \left(1 - \frac{u^2}{s^2}\right)^{-1/2}, \qquad \tau = \gamma\left(t - \frac{u z}{s^2}\right), \qquad X = \bigl(x_\perp, \gamma(z - u t)\bigr), \qquad r = \lvert X\rvert, \qquad \nu = \gamma\Omega,
```

so $`M(\tau, X) = R_3(-at)N(t, x)`$ is periodic in $`\tau`$ with period $`T/\gamma`$ at fixed $`X`$, and the background induced metric takes the diagonal form $`g_b = -s^2 d\tau^2 + dX^2`$. On the far exterior where $`M`$ stays near $`e_1`$, write $`Y = (\phi, Z)`$ with $`Z = M_3`$, $`\phi = \arg(M_1 + i M_2)`$, and consider the explicit exterior decay hypothesis

```math
\lvert Z\rvert + \lvert\partial Y\rvert + \lvert\partial^2 Y\rvert = o(r^{-1}) \qquad \text{uniformly in } (\tau, \vartheta).
```

For any fixed shift $`h_0`$, the difference $`U(\tau, X) = Y(\tau + h_0, X) - Y(\tau, X)`$ has zero mean in $`\tau`$ and satisfies the coupled homogeneous system

```math
G^{ij}\partial_{ij} U - \mathcal{M} U = F_0, \qquad \mathcal{M} = \mathrm{diag}\left(0, \frac{a^2}{s^2}\right), \qquad G = \mathrm{diag}(-s^{-2}, 1, 1, 1) + o(r^{-1}), \qquad \partial G = o(r^{-1}),
```

with $`\lvert F_0\rvert \le o(r^{-1})(\lvert U\rvert + \lvert\partial U\rvert)`$.

**Theorem 5.1 (Exterior Spectral Arrest, Sub-Threshold Latitudinal Floor, and Period-Fraction Shift Discrimination).**
*Assume the smooth subsonic relative cycle above obeys the $`o(r^{-1})`$ exterior decay hypothesis. On each sphere of radius $`r`$, let $`b = r U`$, $`M_0 = \|b\|^2`$, $`A = s^{-2}\|b_\tau\|^2`$, and $`H = a^2 s^{-2}\|b_Z\|^2`$ denote squared $`L^2`$ norms with the indicated factors over angles and one period in $`\tau`$ (for a single shift $`h_0`$ or averaged over all shifts).*

1. *(Exact exterior arrest under weighted spectral gap.)* Suppose there exist $`\lambda_0 \ge 0`$ and $`\delta > 0`$ such that for all sufficiently large $`r`$,
   ```math
   \int_{r > R_0} e^{2\lambda_0 r}\bigl(\lvert U\rvert^2 + \lvert\partial U\rvert^2\bigr)\,d^3X\,d\tau < \infty, \qquad A - H + \lambda_0^2 M_0 \ge \delta(A + M_0).
   ```
   Then $`U \equiv 0`$ identically outside some finite radius $`R_*`$. In particular, whenever $`\nu > a`$, finite period-integrated work controls $`\partial Y`$ in exterior $`L^2`$, and the zero temporal mean of $`U`$ gives its square integrability by Poincaré. Averaging over all shifts, Poincaré's inequality supplies the strict gap at $`\lambda_0 = 0`$, forcing the entire exterior $`r > R_*`$ to be strictly comoving-stationary ($`M_\tau \equiv 0`$).
2. *(Sub-threshold height floor, sharp exponential threshold, and period-fraction shifts.)* Conversely, if $`U`$ does not vanish on any full exterior while the $`e^{2\lambda_0 r}`$ weighted integral is finite, then
   ```math
   \liminf_{\substack{r \to \infty \\ A + M_0 > 0}} \frac{A - H + \lambda_0^2 M_0}{A + M_0} \le 0.
   ```
   Averaging over all shifts at $`\lambda_0 = 0`$ forces on a sequence of outer spheres a latitudinal share $`\ge \nu^2/a^2 - o(1)`$ of the total nonstationary squared norm of $`(\phi, Z)`$. For $`\nu < a`$, persistent exterior motion cannot be weighted-integrable with factor $`e^{2\lambda_0 r}`$ for any $`\lambda_0 > \sqrt{a^2 - \nu^2}/s`$ (sharp for the linear exterior mode $`Z = \cos(\nu\tau)e^{-\kappa r}/r`$ and its dipole $`\partial_{X_1} Z`$, $`\kappa = \sqrt{a^2 - \nu^2}/s`$; at threshold $`\nu = a`$, the dipole $`\cos(a\tau)X_1/r^3`$ has finite exterior work whereas the monopole $`1/r`$ diverges). For a single shift $`h_0 = T/(\gamma k)`$ ($`k \in \mathbb{N}, k > 1`$), if all nonzero exterior height modes with $`\lvert n\rvert\nu \le a`$ have indices divisible by $`k`$, the shifted difference satisfies the gap condition and forces the entire exterior (including phase and rotor-frame momentum) to admit period $`T/(\gamma k)`$ in $`\tau`$, equivalently $`T/k`$ in comoving laboratory time.

> [Line omitted in this extract.]
```math
(r E_f)' \ge c f^2 N_b - C_0 m(m + 1) f^2 M_0 / r^2, \qquad N_b = \|L b\|^2 + A_b + B_b + M_0,
```
with positive constants $`c, C_0`$ independent of $`m`$ and $`\lambda`$ (here $`H`$ is evaluated on $`b`$, so the weighted height term is $`f^2 H`$). At fixed $`\lambda`$ ($`m = 0`$), writing $`I(R') = \int_{R'}^\infty e^{2\lambda r} N_b\,dr`$, integrating $`C_1' - \lambda M_f'`$ ($`C_1 = \int v_f\cdot L v_f`$) yields $`I(4 R') \le C_\lambda I(R')/R'`$, bootstrapping all polynomial moments $`I_m = \int_R^\infty e^{2\lambda r} r^{2m} N_b\,dr`$; induction on $`I_m \le C_0 m(m+1) I_{m-1} + C_R e^{2\lambda R} R^{2m}`$ yields $`\sqrt{I_m} \le K_\lambda D_0^m m!`$ with uniform $`D_0`$, advancing $`\lambda`$ by uniform increments $`\epsilon = 1/(2 D_0)`$ to all finite $`\lambda`$. Dividing $`E_f(r) \le 0`$ by $`e^{2\lambda r}`$ and sending $`\lambda \to \infty`$ forces $`M_0 = 0`$. Full proofs appear in `packet_357/RADIAL.md` and `TEST.md`. $`\square`$

**Theorem 5.2 (Unconditional Compact-Data Free-Return Impossibility, Exponential-Collar Harmonic Obstruction, and Convex Phase-Collar No-Go).**

1. *(Unconditional impossibility of exact free return from compact perturbations.)* Let $`N`$ be a smooth Euler–Lagrange solution with $`D > 0`$ (arbitrary interior amplitude, angular spectrum, and period, with **no** $`o(r^{-1})`$ hypothesis required). If $`M = e_1`$ identically on $`r > R`$ throughout a period, then $`M \equiv e_1`$ everywhere. **Corollary:** If at a single time $`t_0`$ the full Cauchy data $`(N, \Pi)`$ coincide identically with the uniform rotor outside a bounded set, then **no nontrivial smooth evolution** can return $`(N, \Pi)`$ to its translated/rotor-compensated state after any finite time $`T > 0`$ with $`\lvert v\rvert < s`$.
> [Line omitted in this extract.]
3. *(Convex phase-collar no-go without analyticity or harmonic-decay hypotheses.)* Suppose in comoving coordinates $`(t, y = x - v t)`$ ($`\lvert v\rvert < s`$) the outer boundary $`\Sigma`$ of $`\mathrm{supp}(m_t)`$ is smooth, connected, closed, and strictly convex (positive Euclidean second fundamental form $`\mathrm{II} > 0`$ with outward normal $`n`$), and the adjacent exterior collar carries a **purely stationary equatorial phase** ($`Z \equiv 0, \Phi = a t + f(y)`$). Then no nontrivial smooth cycle is possible — regardless of harmonic spectrum. Specifically, period conservation of the **full** axial current yields
   ```math
   \int_\Sigma (j - v q)\cdot n\,dA = 0,
   ```
   forcing a point $`y_0 \in \Sigma`$ where the time-independent normal flux $`(j - v q)\cdot n = 0`$ (replacing full $`q`$ by excess $`q - a/s`$ shifts the zero point whenever $`v\cdot n \neq 0`$). At $`y_0`$, the induced-metric Hessian of the signed Euclidean distance $`b`$ from $`\Sigma`$ satisfies
   ```math
   \mathrm{Hess}_g b(\xi, \xi) = \mathrm{Hess}_{\mathrm{flat}} b(\xi, \xi) + d^{-1} n\cdot(j - v q)\,\partial^2\Phi(\xi, \xi) = \mathrm{II}(\xi_y, \xi_y) > 0
   ```
   on every nonzero tangent vector $`\xi`$ that is null for $`g`$. Transforming the exterior metric to $`-\sigma^2(dt')^2 + H_{ij} dy_i dy_j`$ ($`\sigma^2 = s^2 - \lvert v\rvert^2, t' = t - (v\cdot y + a f)/\sigma^2`$) and parabolically indenting $`b \mapsto b - \epsilon\lvert y - y_0\rvert^2`$ yields a strictly convex touching cap; in normal coordinates of the indented surface with unit normal derivative $`L = \partial_b`$ (with respect to $`H`$) and tangential inverse-metric block $`C = \mathrm{diag}(-\sigma^{-2}, H_{\mathrm{tan}}^{-1})`$, the form $`-\mathcal{L}_L C - k C \succ 0`$ ($`k > 0`$) is strictly positive across all tangent coordinates, and the weighted energy with $`\psi = P e^b`$ ($`P \to \infty`$) forces $`m_t \equiv 0`$ inside the cap — contradiction. In particular, if Theorem 5.1(1) arrests exterior motion and the cycle has half-period height antisymmetry (or zero exterior mean height), no smooth connected strictly convex core boundary can exist.

> [Line omitted in this extract.]

### 5.2 Tier II — Verified Numerical Certificates (Package 357, Tables 13–15)

**100%** of `packet_357/raw/data.json` (`18` moving-surface geometries, `2` threshold monopole checks, `6` dipole mode and radial-identity sets at `n = 64, 96`, and `4` shift-discrimination rows at `n = 32, 64`) is independently recomputed from scratch in pure Python stdlib by `verify_paper_xciv.py`.

**Table 13.** Oblique moving-surface comoving axial flux, induced-metric Hessian $`\mathrm{Hess}_g b(\xi, \xi)`$, and laboratory normal characteristic speeds $`c_\pm`$ across $`v_n \in \{0, 0.28, -0.41\}`$, two tangential phase gradients, and three cases: `0` = zero **full** comoving flux $`(j - v q)\cdot n = 0`$, `1` = zero **excess** flux $`(j - v(q - a/s))\cdot n = 0`$, `2` = shifted phase (`packet_357/raw/data.json`, 100% recomputed from scratch to $`\le 6.662 \times 10^{-16}`$). At $`v_n = 0.28`$, case `0` preserves exact Euclidean convexity (`0.59245`) while excess flux is `0.21`; using case `1` shifts the evaluation point and drops the Hessian to `0.3845675507` / `0.3807831233`. Residuals: boost $`\le 5.552 \times 10^{-16}`$, determinant $`\le 1.685 \times 10^{-16}`$, signed current $`\le 3.327 \times 10^{-16}`$, full zero $`\le 2.776 \times 10^{-17}`$, excess zero $`\le 8.327 \times 10^{-17}`$, cone $`\le 3.841 \times 10^{-16}`$, null $`\le 1.684 \times 10^{-16}`$, and connection $`\le 6.972 \times 10^{-17}`$.

| Case | $`v_n`$ | Normal $`\partial_n f`$ | Full flux $`(j - v q)\cdot n`$ | Excess flux | $`\mathrm{Hess}_g b(\xi, \xi)`$ | $`c_-`$ | $`c_+`$ |
|---|---|---|---|---|---|---|---|
| `0` | `0` | `0` | `0` | `0` | `0.59245` | `-0.8150678894` | `0.8150678894` |
| `1` | `0` | `0` | `0` | `0` | `0.59245` | `-0.8150678894` | `0.8150678894` |
| `2` | `0` | `-0.18` | `0.2085563982` | `0.2085563982` | `0.8060722312` | `-0.7112091571` | `0.9067019618` |
| `0` | `0` | `0` | `0` | `0` | `0.59245` | `-0.8509629434` | `0.8509629434` |
| `1` | `0` | `0` | `0` | `0` | `0.59245` | `-0.8509629434` | `0.8509629434` |
| `2` | `0` | `-0.18` | `0.1820691387` | `0.1820691387` | `0.7552566298` | `-0.7637082848` | `0.9252156872` |
| `0` | `0.28` | `-0.1632118056` | `0` | `0.21` | `0.59245` | `-0.73449959` | `0.9076098638` |
| `1` | `0.28` | `0.04028154105` | `-0.21` | `8.327e-17` | `0.3845675507` | `-0.8807527913` | `0.8413068005` |
| `2` | `0.28` | `-0.3432118056` | `0.1867300388` | `0.3967300388` | `0.7782669468` | `-0.5903319574` | `0.9555454852` |
| `0` | `0.28` | `-0.2206944444` | `0` | `0.21` | `0.59245` | `-0.5937241611` | `0.8507225495` |
| `1` | `0.28` | `-0.02083938929` | `-0.21` | `5.551e-17` | `0.3807831233` | `-0.7558288855` | `0.7792070533` |
| `2` | `0.28` | `-0.4006944444` | `0.1899973859` | `0.3999973859` | `0.7848265785` | `-0.4512876225` | `0.909844138` |
| `0` | `-0.41` | `0.2984192812` | `2.776e-17` | `-0.3075` | `0.59245` | `-0.8956653014` | `0.5216748889` |
| `1` | `-0.41` | `-0.01365605163` | `0.3075` | `-5.551e-17` | `0.9144319969` | `-0.8074635782` | `0.8227379` |
| `2` | `-0.41` | `0.1184192812` | `0.1844959619` | `-0.1230040381` | `0.7934064808` | `-0.8448845538` | `0.7023153721` |
| `0` | `-0.41` | `0.2778182474` | `0` | `-0.3075` | `0.59245` | `-0.9302496577` | `0.6578527751` |
| `1` | `-0.41` | `-0.09939189041` | `0.3075` | `0` | `0.8588337176` | `-0.8470725942` | `0.9261322369` |
| `2` | `-0.41` | `0.09781824739` | `0.1536330733` | `-0.1538669267` | `0.731797032` | `-0.891924974` | `0.8020655288` |

**Table 14.** Exterior radial dipole $`L^2`$ norms $`\int_2^{R_{\mathrm{end}}} b(r)^2\,dr`$ across supercritical ($`\nu = 0.9 > a`$, diverging linearly), threshold ($`\nu = 0.6 = a`$, converging as $`\frac{1}{2} - 1/R_{\mathrm{end}}`$), and subcritical ($`\nu = 0.36 < a`$, exponentially convergent) regimes at $`a = 0.6, s = 0.8`$, $`n \in \{64, 96\}`$ (`packet_357/raw/data.json`, 100% recomputed from scratch). Simultaneously, the threshold monopole $`1/r`$ grows linearly (`6`, `14`, `30`, residual `0`), radial ODE $`\le 9.722 \times 10^{-17}`$, energy form $`\le 2.010 \times 10^{-16}`$, derivative $`\le 8.849 \times 10^{-15}`$, weighted identity $`\le 6.396 \times 10^{-16}`$, cross term $`\le 1.603 \times 10^{-15}`$, integrated boundary identity $`\le 1.432 \times 10^{-13}`$, threshold formula $`\le 3.024 \times 10^{-15}`$, and `64 -> 96` grid discrepancy $`\le 2.571 \times 10^{-15}`$.

| Order | $`\nu`$ | Norm on $`[2, 8]`$ | Norm on $`[2, 16]`$ | Norm on $`[2, 32]`$ |
|---|---|---|---|---|
| `64` | `0.9` | `3.959764695` | `8.011475344` | `15.64605867` |
| `64` | `0.6` | `0.375` | `0.4375` | `0.46875` |
| `64` | `0.36` | `0.07254557792` | `0.07257436097` | `0.07257436263` |
| `96` | `0.9` | `3.959764695` | `8.011475344` | `15.64605867` |
| `96` | `0.6` | `0.375` | `0.4375` | `0.46875` |
| `96` | `0.36` | `0.07254557792` | `0.07257436097` | `0.07257436263` |

**Table 15.** Period-fraction shift discrimination in a mixed-frequency exterior tail ($`\nu = 0.24`$, $`\phi = 0.7\sin y`$, $`Z = \cos(2y) + 0.12\cos(3y)`$) at $`n \in \{32, 64\}`$ (`packet_357/raw/data.json`, 100% recomputed from scratch; analytical shift identity $`\le 2.947 \times 10^{-16}`$). The half-period shift $`\pi`$ eliminates the subcritical second height harmonic ($`2\nu = 0.48 < a`$) and produces a strictly positive spectral gap (`0.095328`), whereas the quarter-period shift $`\pi/2`$ retains it and yields a negative gap (`-0.357336`).

| Nodes | Shift $`\Delta y`$ | $`\overline{\lvert\Delta\phi\rvert^2}`$ | $`\overline{\lvert\Delta Z\rvert^2}`$ | $`\overline{\lvert\Delta\phi_\tau\rvert^2}`$ | $`\overline{\lvert\Delta Z_\tau\rvert^2}`$ | Spectral gap $`A - H`$ |
|---|---|---|---|---|---|---|
| `32` | `3.141592654` | `0.98` | `0.0288` | `0.056448` | `0.01492992` | `0.095328` |
| `32` | `1.570796327` | `0.49` | `2.0144` | `0.028224` | `0.46826496` | `-0.357336` |
| `64` | `3.141592654` | `0.98` | `0.0288` | `0.056448` | `0.01492992` | `0.095328` |
| `64` | `1.570796327` | `0.49` | `2.0144` | `0.028224` | `0.46826496` | `-0.357336` |

---

## 6. Tier III — Honest Exclusions, Scope Boundaries, and `OPEN` Ledger

### 6.1 Excluded Overclaims and Boundary Clarifications (`packet_354..357/REJECTED.md`)

No mid-run corrections (`CORRECTION.md`) occurred in Packages `354–357`. In Package 356, prior reading of constant $`N`$ momentum-flip ideas during Package 355 comparison is disclosed transparently in `FREEZE.md` (omitted from the curated ZIP and itemized in `manifest.json`); all Package 356 derivations (`DATA.md`, `TAIL.md`, `TIME.md`, `RETURN.md`) were independently sealed before further review. Every excluded overclaim from `packet_354..357/REJECTED.md` is summarized below:

- **Package 354 (`packet_354/REJECTED.md`):** (1) Identical endcap field states and stored work do not imply current-level return — balanced inflow and outflow allow complete replacement of $`W_D`$ along the total work current $`w`$ in one period without invoking extraneous material labels. (2) Relative work $`w`$ and laboratory energy excess $`h - 1/s`$ differ by $`a(q - a/s)`$ (and their fluxes differ by $`a j`$), remaining distinct even on an exact free train. (3) The threshold $`r_{\max}/r_{\min} \ge 4`$ applies solely to the regular equatorial sector with $`J > 0, \lvert v\rvert < s`$ and vanishing functionals $`[A_{\mathrm{cur}}]_\partial = [B_*]_\partial = 0`$; it is neither a frequency ceiling nor a sufficient existence condition, and $`\mathcal{R}`$ depends on the chosen phase representation rather than defining a new conserved charge. (4) Finite per-period/per-area observables on an infinite planar train extend to arbitrary fixed finite local observation intervals at finite 3D work by adjusting support size and amplitude — no single compact eternal train is claimed. (5) The residence ceiling $`2R/\sigma_{\min}(R)`$ applies strictly to the linearized normal branch and global second moment; it does not exclude a localized remnant next to a distant escaping wave, nor does it apply without bounding the exterior budget, and finite-time coincidence of two histories does not certify future recurrence. (6) Package 354 performs analytical proofs and small quadratures only; no long-time 3D nonlinear PDE integration was executed.
- **Package 355 (`packet_355/REJECTED.md`):** (1) Matching both longitudinal and transverse momentum slopes fixes only the mechanical curve $`P(u)`$, which separating planar pulses mimic without a bound carrier; continuation at fixed $`I`$ is a comparison hypothesis, not proved under dynamical acceleration. (2) $`J/u`$ is not the Noether charge $`Q`$ when $`D_c \neq 0`$ (differing by $`D_c/u`$) and is undefined at $`u = 0`$. (3) Matching momentum slopes and clock rates does not force opposite signs of two branches because the additive offset in $`W`$ is undetermined by $`P(u)`$ alone, and existence of two branches is not established. (4) Not every plateau has acoustic speed $`s`$: $`\lambda = 1`$ and $`\lambda = s`$ test distinct invariants on one rotor, and changing $`I`$ or open boundaries enter with explicit corrections. (5) The sub-acoustic speed cutoff excludes continuation of the full hypothesis set (fixed $`I`$, acoustic law, localization, smoothness), not necessarily by decay; regime change, action drift, or delocalization are not computed. (6) Three-slice agreement separates the exact planar-pulse control via width growth, but a finite record cannot exclude late inflow/outflow or a small distant tail paying for global width change.
- **Package 356 (`packet_356/REJECTED.md`):** (1) The pair $`(N, T^{\mu\nu})`$ is not always incomplete: density of the rank-2 locus of $`B`$ suffices for exact reconstruction; the counterexample relies on initial rank $`0`$. (2) The two Cauchy data are genuinely distinct in the unmeasured transverse component of $`\Pi`$ (measuring the full local $`SO(3)`$ internal charge vector $`N \times \Pi`$ immediately distinguishes them, whereas all global spacetime and $`SO(3)`$ Noether integrals do not). (3) Vanishing difference of all initial time derivatives of $`(T^{\mu\nu}, q, j)`$ does not imply identical smooth evolutions, and pointwise agreement of $`(T^{\mu\nu}, q, j)`$ on $`[0, g/2]`$ is not agreement of $`(N, \Pi)`$. (4) Repeated re-entry of work into a previously quiet ball is realized by programmed free-wave initial data without self-selection of frequency, profile, or charge. (5) The $`t^{-5}`$ vs. $`t^{-7}`$ split is not retention, the numerical table tests the linearized first variation and quadratic work, and the Package 356 period exclusion holds only on the small-amplitude controlled horizon (extended unconditionally to compact data in Package 357).
- **Package 357 (`packet_357/REJECTED.md`):** (1) Zero net work flux over a period does not exclude counter-propagating waves, and an open characteristic does not fix outgoing amplitude. (2) Comparing core frequency directly with $`a`$ without measuring $`v`$ in the rotor frame is ambiguous; the threshold is governed by $`\nu = \gamma\Omega`$, and time-differencing removes stationary components including constant latitude. (3) One cannot zero out individual open harmonics via homogeneous Helmholtz equations when nonlinearly coupled low-frequency modes exist, and the threshold $`\nu = a`$ differs from strictly open frequencies $`\nu > a`$. (4) Arrest of exterior time dependence ($`M_\tau \equiv 0`$) does not force $`M \equiv e_1`$; propagating zero motion inward requires separate boundary conditions, and $`\nu > a`$ plus smoothness alone is not claimed as a total no-go. (5) Compactness means exact identity of **both** $`N`$ and $`\Pi`$ with the rotor outside a bounded set, not mere small exterior density or masked integral repetition. (6) No claims are made regarding creation, inertia, stability, or nonlinear lifetime from exterior examples, and $`u \ge s`$, non-uniformly aging patterns, or singular continuations remain uninvestigated.

### 6.2 Open Problems (`OPEN` Ledger, Table 16)

**Table 16.** Complete ledger of all `15` open problems consolidated verbatim in scope from `packet_354..357/OPEN.md` (all four `OPEN.md` files bundled verbatim in `PAPER_XCIV_PRIMARY_INPUTS.zip`).

| ID | Pkg | Archive Source | Concise Pure-PDE Open Problem Statement | Status |
|---|---|---|---|---|
| `OPEN-354.1` | 354 | `packet_354/OPEN.md` | Determine whether a full $`S^2`$ solution can pay the measurable defect $`\mathcal{R}`$ after subtracting the free normal-branch wave, evaluating work, both boundary fluxes, and latitude defect on two or more separated slices (applying the residence clock at small amplitude only after bounding nonlinear and exterior-moment errors). | `OPEN` |
| `OPEN-354.2` | 354 | `packet_354/OPEN.md` | Determine whether the equatorial threshold $`r_{\max}/r_{\min} \ge 4`$ is attainable by a genuine closed scalar solution without inflow from infinity, whether single-phase gradient compatibility imposes stronger bounds, and analyze the $`J \le 0`$ branch separately from $`D = 0`$. | `OPEN` |
| `OPEN-354.3` | 354 | `packet_354/OPEN.md` | Remove dependence on a local longitude lift $`f`$ in regions containing polar threads while preserving a strictly positive coercive right-hand side, accounting for both banks and motion of any free branch cut. | `OPEN` |
| `OPEN-355.1` | 355 | `packet_355/OPEN.md` | Establish whether any smooth sheet of exact 3D relative cycles with free exterior and access to rest ($`u = 0`$) exists; on any candidate, measure $`X`$ and $`\omega I`$ independently of $`P(u)`$, recognizing the positive $`r_s`$ cutoff and distinct mechanism needed for $`r_s < 0`$. | `OPEN` |
| `OPEN-355.2` | 355 | `packet_355/OPEN.md` | For the $`\lambda = 1`$ endpoint $`c = \mu`$, $`u \uparrow s`$, $`\omega I \to 0`$ (where $`X \to 0`$ at positive $`W`$), determine whether work escape to large radius, loss of regularity, and angular concentration can be excluded by a unified estimate (existence of even a non-compact sequence is open). | `OPEN` |
| `OPEN-355.3` | 355 | `packet_355/OPEN.md` | Determine what quantitative remnants of the finite-arc and sheet reciprocity bounds survive under slowly drifting parameters in a finite-time evolution, with explicit action-drift bounds from endcap and lateral-boundary data. | `OPEN` |
| `OPEN-355.4` | 355 | `packet_355/OPEN.md` | For two disconnected branches sharing identical clocks and momentum slopes, determine the admissible range of constant work offsets beyond the slowing, height, and acoustic-cutoff bounds, and test the three-speed affinity of $`D_c/u`$ in $`l`$ at fixed $`a`$. | `OPEN` |
| `OPEN-356.1` | 356 | `packet_356/OPEN.md` | Identify the leading nonlinear correction at fixed amplitude and late time that survives $`M_2`$ cancellation, determining via local energy estimates stronger than the global $`\varepsilon^2(1 + t)^2`$ bound whether induced phase or cubic height terms alter the $`t^{-7}`$ decay exponent (noting that substituting $`\varepsilon = 0.01`$ at $`t = 192`$ lies outside the justified $`\varepsilon^2 t^9 \ll 1`$ window). | `OPEN` |
| `OPEN-356.2` | 356 | `packet_356/OPEN.md` | In the linearized spherical-tail problem at fixed $`R, B`$ and total budget, derive a sharp upper bound on the number of repeated ball refills of prescribed work fraction and duration over all two-shell profile pairs (improving qualitative compactness). | `OPEN` |
| `OPEN-356.3` | 356 | `packet_356/OPEN.md` | Test relative height-sign reversal at matched local work on strong-amplitude initial data through the first flux reversal while maintaining $`D > 0`$ and layer resolution, auditing exterior transport, subsequent refilling, $`\Pi`$, and non-radial response. | `OPEN` |
| `OPEN-356.4` | 356 | `packet_356/OPEN.md` | Extend the equal-tensor ambiguity to non-radial zero-mean profiles with nonzero first spatial moment (producing spatial dependence at first correction order) and determine which sign combinations yield robustly distinguishable angular observables. | `OPEN` |
| `OPEN-357.1` | 357 | `packet_357/OPEN.md` | Close the main gap of a stationary exterior pattern carrying nonzero latitude ($`Z \neq 0`$): determine whether a strict convex-Hessian touching point always exists or unbounded temporal-frequency growth at the core boundary can be excluded, especially for non-convex boundaries. | `OPEN` |
| `OPEN-357.2` | 357 | `packet_357/OPEN.md` | At the exact frequency threshold $`\nu = a`$, determine whether a finite-work linear dipole tail $`X_i/r^3`$ is compatible with the nonlinear phase current and vanishing exact higher-harmonic sources on the full $`S^2`$ map. | `OPEN` |
| `OPEN-357.3` | 357 | `packet_357/OPEN.md` | Relax the pointwise $`o(r^{-1})`$ decay hypothesis up to second derivatives to verifiable annular norms controlled solely by finite work or work plus angular regularity. | `OPEN` |
| `OPEN-357.4` | 357 | `packet_357/OPEN.md` | Determine whether a localized remnant with the required non-compact exterior tail can emerge after shedding free waves from compact initial data, simultaneously controlling full state differences, counter-propagating fluxes, and expanding-radius limits. | `OPEN` |

---
