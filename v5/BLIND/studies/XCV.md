# Study XCV

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action on the Quiet Background and Exact Conservation Laws

We study smooth classical maps $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta)`$ with $`\eta = \mathrm{diag}(-1, 1, 1, 1)`$, governed by the unmodified, potential-free determinantal root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

In contrast to Paper XCIV (which studied perturbations of the uniform rotating equatorial background), all four packages of Paper XCV operate on the **quiet constant background** $`N_\infty = \mathrm{const}`$ in three open spatial dimensions ($`x = (x_1, x_2, x_3) \in \mathbb{R}^3`$) over smooth finite-energy data ($`D > 0`$). In any local orthonormal basis of $`T_{N(t,x)} S^2`$, write $`U = \partial_t N`$, $`B = (\partial_1 N, \partial_2 N, \partial_3 N)`$, $`C = I_2 + B B^\top`$, $`d = \sqrt{D} = \sqrt{\det(C - U U^\top)} > 0`$, and the unimodular positive-definite matrix $`\Lambda = d(C - U U^\top)^{-1}`$ ($`\det\Lambda = 1`$). Define the canonical momentum, energy density, excess energy, momentum density, stress tensor, kinetic pairing, unimodular trace excess, and spatial area-form dual vector:

```math
\begin{aligned}
\Pi &= \Lambda U, & h &= \frac{\det C}{d}, & e &= h - 1, & S &= -B^\top \Pi, \\
G &= B^\top \Lambda B, & T &= G + (1 - d) I_3, & K &= \Pi\cdot U = h - d, & b &= \mathrm{tr}\,\Lambda - 2 \ge 0, \\
F_{\mu\nu} &= N\cdot(\partial_\mu N \times \partial_\nu N), & \mathbf{b} &= (F_{23}, F_{31}, F_{12}), & L &= \lvert\mathbf{b}\rvert = \sqrt{\det(B B^\top)}.
\end{aligned}
```

The Euler–Lagrange equations imply exact local energy-momentum conservation $`\partial_t e + \mathrm{div}\,S = 0`$ and $`\partial_t S + \mathrm{div}\,T = 0`$, yielding conserved total energy $`E = \int e\,dx`$ and spatial momentum $`P = \int S\,dx`$ (together with angular momentum $`J = \int x \times S\,dx`$ and internal $`SO(3)`$ Noether charge $`Q = \int N \times \Pi\,dx`$). Using $`\det\Lambda = 1`$, $`\mathrm{tr}\,\Lambda = (\mathrm{tr}\,C + \lvert\Pi\rvert^2)/h`$, and $`\det C = 1 + \lvert B\rvert^2 + L^2`$, every regular jet ($`D > 0`$) obeys the exact algebraic identities

```math
h^2 = \det C + \lvert\Pi\rvert^2 + \lvert S\rvert^2, \qquad U = \frac{C\Pi}{h}, \qquad 2 e = K + \mathrm{tr}\,G + b, \qquad e^2 = L^2 + \lvert S\rvert^2 + h b.
```

In particular, $`b \ge 0`$ and $`e \ge \sqrt{L^2 + \lvert S\rvert^2}`$. Whenever the Hopf invariant $`H \neq 0`$, the spatial map attains rank 2 on an open set, so $`L > 0`$ there and hence $`E > \lvert P\rvert`$, guaranteeing a unique rest frame $`P = 0`$ for total energy-momentum.

**Local section-symbol disambiguation:** Each section preserves the compact notation of its underlying sealed package while explicitly disambiguating overloaded letters: $`b = \mathrm{tr}\,\Lambda - 2`$ (Section 2, unimodular trace excess), $`b = 1/\lambda^2`$ (Section 4, static ring curvature square), and $`b(s) = 1/W(\Theta(s))`$ (Section 5, static-graph tangent component); $`a = N_3`$ (Sections 3–4, target height) versus $`a(s) = \kappa/\sqrt{W}`$ (Section 5, cubic coupling); $`s = \sqrt{1 - u^2/c}`$ (Section 3, local speed factor) versus $`s = (1 - a)/(1 + a)`$ (Section 4, polar-cap colour coordinate) versus arc length $`s`$ (Section 5); $`H`$ (Hopf invariant) versus $`H^{ij}`$ (Section 4, inverse spatial metric block) and $`H = (\log m)_\xi`$ (Section 5, inverse-coordinate drift coefficient); and bold $`\mathbf{f} = (F_{01}, F_{02}, F_{03})`$ versus scalar amplitude $`f(r, z)`$ in Section 3.

### 1.2 Sealed Provenance, Curated Archive, and Honest Verification Scope

This monograph consolidates four consecutive sealed preregistered primary packages (`original local review`):

- **Package 358** (`packet_358/`, sealed commit `2fe7de6c4f396a55be4a6083f35d7cf9fbda74b1`, preregistration `640eeb0dc493aa3805696fc418b21c0e0e1e52e8`, stages `105026c567b7041287c6281137cc97c43a6d9efe`, `a5b4deb405ff452a2855343f1790baaa924f9fa4`, `70f374cc2e24d8c83b48057922656366cd373740`, scientific parent `c056f24bf0a19307e64c09995caa6bce4e9e46cc`),
- **Package 359** (`packet_359/`, sealed commit `9af9758ab89dbc6da543eaf164d51db6510bd721`, preregistration `3b05e19874c9aa4806c25b8b368a5c0adbe65f18`, stages `1b6ee3f0c6f3ca74d1f3435a172bff1408628384`, `6046710c2c8c4f4dab0d337cf330d54cf429f934`, scientific parent `2fe7de6c4f396a55be4a6083f35d7cf9fbda74b1`),
- **Package 360** (`packet_360/`, sealed commit `8abf140a37263cc85be8774225591a64bc7ecbd4`, preregistration `f053dae8c64157297fffbd199c47878816050b4b`, stages `92b0fc1a640a137927d3c35d5543aa1a15f8fc3e`, `218d63da4d428df4fe0f5fef11e0aab3d416c6f2`, `22863d118c8ed5472b6c117fc4ed925beef0cc1e`, scientific parent `9af9758ab89dbc6da543eaf164d51db6510bd721`),
- **Package 361** (`packet_361/`, sealed commit `a60cecbc868973f284ab7e67be8be7e319f264e1`, preregistration `1035800ceddcf25cbc41410dd46fabb697df2005`, stages `5f996712c8bb45dcffdaf55fea8c5f090d0aa826`, `7d558948344a75f486f6ccfcce905288aa362764`, `863eb8d1a8fce2cdeb1e977dd799b30c61f4104a`, scientific parent `8abf140a37263cc85be8774225591a64bc7ecbd4`).

The accompanying archive `PAPER_XCV_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **31 of 80** source `SHA256SUMS` entries (`27` clean verbatim top-level `.md` derivations, open ledgers, and exclusion records — including `OPEN.md` and `REJECTED.md` for Packages `359–361` — together with all `4` verbatim primary numerical certificates `packet_358..361/raw/data.json`), plus all `4` verbatim package `SHA256SUMS` manifests and root `manifest.json` (`36` ZIP members total, fixed UTC timestamp `2026-12-16 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders). All `49` omitted entries (external-archive comparison notes, plans/readmes/freeze/repro/tables files with workflow links, `INPUTS.sha256`, `source table`, `science/*`, and four post-comparison or external-archive-referencing files in Package 358 — `EXTRA.md`, `SHARP.md`, `OPEN.md`, `REJECTED.md` — whose complete pure-PDE proofs, exclusions, and open items are faithfully presented in Sections 2 and 6) are itemized by exact SHA-256 and concise neutral reason in `manifest.json`. In `packet_358/raw/data.json`, the auxiliary `"archive"` comparison array is retained verbatim solely for exact SHA-256 fidelity with `packet_358/SHA256SUMS` and is **strictly excluded** from every theorem, table, prose claim, and verification target in Paper XCV.

**Honest scope of independent recomputation vs. primary-archive audit (`verify_paper_xcv.py`):**

- **Recomputed independently from scratch in pure Python stdlib:** (i) **100%** of the pure-PDE payload of Package 358 (all `15` pointwise jets, both `(32, 8)` and `(64, 12)` unclipped Hopf Gauss–Legendre quadratures, and all `4` rotating-ball preparations across `9` phases each); (ii) in Package 359, all `30` local azimuthal rings (`720` evaluations across `n ∈ {16, 32}`) and all static cap quadratures (`n ∈ {20, 40, 64}`) plus active cap quadratures at `n ∈ {20, 40}`; (iii) in Package 360, all `12` anisotropic normal-differential local jets (via exact pure-Python complex-step differentiation), all `8` central-ring rows, all `6` torus-support budget quadratures (`n ∈ {32, 64, 96}`), and all `32` coarse `n = 12` finite-cap quadratures; and (iv) in Package 361, all `18` inverse-coordinate jets (`90` evaluations across `h ∈ {-0.002, -0.001, 0.001, 0.002, 0.25}`) and the exact analytical Beta-function pulse integrals $`(I_F, g_0)`$.
- **Audited directly against archived `raw/data.json`:** the fine `n = 64` active cap quadrature of Package 359, the fine `n = 24` finite-cap quadratures (`32` rows) of Package 360, and all `36` moving-colour DOP853 variational PDE runs (`4` cases $`\times`$ `3` widths $`\times`$ `3` grids `n ∈ {24, 48, 72}`) of Package 361 (including exact clock spacing, inverse-coordinate density reconstruction, zero initial/pre-overlap flux, three-cut flux-vs-energy balance, grid refinement `48 -> 72`, net energy conservation, and asymptotic convergence).

> [Line omitted in this extract.]

---

<a id="p358"></a>
## 2. Package 358: Colour-Measure Exchange Bounds, Hopf Load Floors, Sharp Contraction Envelope, and Zero-Interaction $`H = +1`$ Counterexamples

### 2.1 Tier I — Exact Continuum Theorems (Package 358 `COLOUR.md`, `FLOOR.md`, `SIZE.md`, `BUILD.md`, `CUT.md`, and sharp envelope derivation)

Work on the quiet background $`N_\infty = \mathrm{const}`$ in the total rest frame $`P = 0`$ (with compact deviations of $`(N, \Pi)`$ on each finite slice, or sufficient decay for all stated integrals to converge and boundary terms to vanish). Define the normalized colour-energy probability measure $`\mu_t = N_*(e\,dx)/E`$ on $`S^2`$, the total spatial area mass $`M(t) = \int L\,dx`$, the area-mass fraction $`\rho(t) = M(t)/E \in [0, 1]`$, the stationary centre of energy $`X = E^{-1}\int x e\,dx`$, and the central squared energy radius $`I(t) = E^{-1}\int \lvert x - X\rvert^2 e\,dx`$. To eliminate rigid target rotations and reflections, define the $`O(3)`$-quotiented Wasserstein-1 distance and partition path length

```math
d_*(\mu, \eta) = \min_{O \in O(3)} \sup_{\mathrm{Lip}\,\chi \le 1} \bigl\lvert \mu(\chi) - \eta(\chi\circ O)\bigr\rvert, \qquad \mathcal{D} = \sum_i d_*(\mu_{t_i}, \mu_{t_{i+1}}),
```

where Lipschitz constants are taken with respect to geodesic distance on $`S^2`$.

**Theorem 2.1 (Colour-Slip Budget Bound, Simultaneous Hopf Load Floor, Work-Transport Retention, and Virial Decomposition).**
> [Line omitted in this extract.]

> [Line omitted in this extract.]
   ```math
   E\,\partial_t \mu_t(\chi) = \int d\chi_N(R)\,dx.
   ```
   Pointwise at every regular jet,
   ```math
   L + \lvert\Pi - U\rvert \le e,
   ```
   with equality if and only if the two eigenvalues $`x \ge y \ge 0`$ of $`B B^\top`$ satisfy $`x = y = e`$ and $`\Pi = 0`$ (including the vacuum jet $`x = y = 0, \Pi = 0`$). Consequently, for any finite partition $`0 = t_0 < t_1 < \dots < t_k = T`$,
   ```math
   \mathcal{D} \le \frac{1}{E}\int_0^T\!\int_{\mathbb{R}^3} \lvert R\rvert\,dx\,dt \le \int_0^T (1 - \rho(t))\,dt, \qquad d_*(\mu, \eta) \ge \bigl\lvert\, \lvert\mu(N)\rvert - \lvert\eta(N)\rvert \,\bigr\rvert.
   ```
2. *(Simultaneous topological load floor and work-transport retention.)* For every smooth weight $`\chi \in C^\infty(S^2)`$ with sphere average $`\bar\chi = (4\pi)^{-1}\int_{S^2}\chi\,\omega`$,
   ```math
   \int_{\mathbb{R}^3} \chi(N)\,A\cdot\mathbf{b}\,dx = 16\pi^2 H\,\bar\chi,
   ```
   independent of gauge $`A \mapsto A + \nabla\psi`$. Combining this with $`L \le e`$ yields the simultaneous measure domination across all measurable colour subsets:
   ```math
   \mu_t \ge \alpha_H(t)\,\frac{\omega}{4\pi}, \qquad \alpha_H(t) = \frac{16\pi^2\lvert H\rvert}{E\|A\|_\infty} \le \rho(t).
   ```
   Using the Biot–Savart representative $`A(x) = (4\pi)^{-1}\int \mathbf{b}(y)\times(x - y)\lvert x - y\rvert^{-3}\,dy`$ and splitting the convolution at radius $`r`$ gives $`\|A\|_\infty \le L_* r + M/(4\pi r^2)`$ ($`L_* = \|L\|_\infty`$). Optimizing $`r`$ for $`H \neq 0`$ yields the potential-free bounds
   ```math
   \mu_t \ge \frac{\lvert H\rvert}{C_H L_*^{2/3} E M^{1/3}}\,\frac{\omega}{4\pi}, \qquad C_H = \frac{3}{32\pi^2 (2\pi)^{1/3}}, \qquad \rho(t) \ge \frac{(\lvert H\rvert/C_H)^{3/4}}{E\sqrt{L_*}}.
   ```
> [Line omitted in this extract.]
   ```math
   \left[\mu_0(C_0) - \delta^{-1}\int_0^T (1 - \rho(t))\,dt\right]_+.
   ```
3. *(Exact virial decomposition, pre-evolution single-slice control, and partitioned transfer laws.)* In the rest frame $`P = 0`$, $`I' = 2 E^{-1}\int (x - X)\cdot S\,dx`$ ($`\lvert I'\rvert \le 2\sqrt{I}`$) and $`\eta = \frac{1}{2}I'' = E^{-1}\int \mathrm{tr}\,T\,dx`$ satisfy the exact identity
   ```math
   \eta = 2 k - 1 - d_1 = 3 - 4\rho - d_1 - d_2,
   ```
   where $`k = E^{-1}\int K`$, $`d_1 = E^{-1}\int b`$, and $`d_2 = 2 E^{-1}\int h^{-1}[(e - L)^2 + (\sqrt{x} - \sqrt{y})^2]`$ (Paper LXXX, Package 299 for the first equality). For any fixed smooth spatial field $`l(x)`$ with $`\lvert l\rvert \le 1`$ and $`\|\mathrm{curl}\,l\|_\infty = C_l`$, setting $`m(t) = E^{-1}\int l\cdot\mathbf{b}\,dx \le \rho(t)`$ and $`\delta_0 = \sqrt{1 - m(0)}`$ yields $`\lvert m'\rvert \le 2 C_l\sqrt{1 - m}`$ via $`\partial_t\mathbf{b} = \mathrm{curl}\,\mathbf{f}`$ and $`\lvert\mathbf{f}\rvert^2 \le K\,\mathrm{tr}\,G`$, hence
   ```math
   1 - \rho(t) \le (\delta_0 + C_l t)^2, \qquad \mathcal{D} \le \delta_0^2 T + \delta_0 C_l T^2 + \frac{1}{3} C_l^2 T^3,
   ```
   guaranteeing $`I''(t) < 0`$ for $`\delta_0 + C_l t < 1/2`$. Finally, for any smooth partition of unity $`\{\psi_i(t, x)\}`$ with $`Y = x - X`$, $`E_i = \int \psi_i e`$, and $`V_i = \int \psi_i Y\cdot S`$,
   ```math
   \dot E_i = \int (\partial_t\psi_i\,e + \nabla\psi_i\cdot S), \qquad \dot V_i = \int \psi_i\,\mathrm{tr}\,T + \int Y\cdot(\partial_t\psi_i\,S + T\nabla\psi_i);
   ```
   for fixed colour weights $`\psi_i = \chi_i(N)`$, the exchange integrand in $`\dot V_i`$ simplifies pointwise to $`Y_j\,d\chi_{i,N}((1 - \Lambda) N_j)`$, vanishing whenever $`\Lambda = I_2`$ or $`B = 0`$.

*Proof outline.* Differentiating $`\int e\chi(N)`$ using $`e_t + \mathrm{div}\,S = 0`$ and $`(\Lambda - I_2)^2 = b\Lambda`$ gives $`R = \Pi - U`$ and $`\lvert R\rvert^2 = b K`$. Maximizing $`b = (2 + x + y + \lvert\Pi\rvert^2)/h - 2`$ subject to $`\Pi^\top C\Pi = h^2 - (1 + x)(1 + y)`$ along the smaller eigenvalue $`y`$ sets $`p^2 = h^2/(1 + y) - 1 - x \ge 0`$ and $`\lvert R\rvert \le p(e - y)/h`$; Cauchy–Schwarz then yields $`(L + p(e - y)/h)^2 \le e^2 - (e - y)^2/h^2 \le e^2`$, proving $`L + \lvert\Pi - U\rvert \le e`$. For Part (2), $`(\chi - \bar\chi)\omega = d\beta`$ on $`S^2`$ integrates by parts to $`\int N^*(\omega \wedge \beta) = 0`$, establishing $`\int \chi(N) A\cdot\mathbf{b} = 16\pi^2 H\,\bar\chi`$. For Part (3), $`K = h - \det C/h`$ and $`\det C = (1 + L)^2 + (\sqrt{x} - \sqrt{y})^2`$ give $`k = 2(1 - \rho) - d_2/2`$; invariance of area under $`\Lambda^{1/2}`$ gives $`\lvert\mathbf{f}\rvert^2 \le K\,\mathrm{tr}\,G`$, and $`(I_2 + B B^\top - U U^\top)\Lambda = d I_2`$ reduces $`S_j U + B T_{\cdot j}`$ to $`(I_2 - \Lambda) N_j`$. Full derivations are archived in `packet_358/COLOUR.md`, `FLOOR.md`, `SIZE.md`, and `CUT.md`. $`\square`$

**Theorem 2.2 (Sharp Contraction-vs-Exchange Envelope and Zero-Interaction $`H = +1`$ Counterexample with Three Limiting Accelerations and Asymptotic Saturation).**
*Under the hypotheses of Theorem 2.1, let bars denote time averages over $`[0, T]`$, $`c = \bar\rho \in [0, 1]`$, and $`j = \mathcal{D}/T`$ (or the stronger fixed-axis average $`(TE)^{-1}\int_0^T\!\int\lvert R\rvert\,dx\,dt`$, with $`0 \le j \le 1 - c`$). Note that the derivation of Parts (1) and (3) below reproduces the complete pure-PDE proof of omitted `packet_358/SHARP.md` verbatim in mathematical content.*

1. *(Sharp contraction-vs-exchange envelope.)* Because the two nonzero singular values of $`\Lambda^{1/2} B`$ multiply to $`L`$ (by $`\det\Lambda = 1`$), pointwise $`\mathrm{tr}\,G \ge 2 L`$, giving $`s_{\mathrm{avg}} = \bar k + \bar d_1 \le 2(1 - c)`$ and $`j^2 \le \bar k \bar d_1`$ by spacetime Cauchy–Schwarz. Consequently,
   ```math
   \bar\eta = \frac{I'(T) - I'(0)}{2 T} = -1 + \frac{s_{\mathrm{avg}}}{2} + \frac{3}{2}(\bar k - \bar d_1) \le -c + 3\sqrt{(1 - c)^2 - j^2}.
   ```
   For $`c < 1`$, the square-root bound implies $`\bar\eta \le 3 - 4c - 3j^2/[2(1-c)]`$ by concavity. For $`j>0`$ this improves the two-observable estimate obtained by dropping $`\bar d_2`$ from $`\bar\eta \le 3 - 4c - \bar d_2 - j^2/[2(1-c)]`$. With $`\bar d_2`$ retained, that estimate can be stronger. At $`c=1`$, $`j=0`$ and $`\bar\eta=-1`$. By the square-root bound, whenever $`I'(T) = I'(0)`$, we have
   ```math
   j^2 + \frac{c^2}{9} \le (1 - c)^2;
   ```
   if only end bounds $`\sqrt{I(0)}, \sqrt{I(T)} \le R_0`$ hold, replace $`c`$ in the numerator of $`c^2/9`$ (only) by $`(c - 2 R_0/T)_+`$. Taking all time averages with respect to the unit-mass triangular weight $`w_{\triangle}(t) = (T/2 - \lvert t - T/2\rvert)/(T/2)^2`$ on $`[0, T]`$ (replacing $`c`$ by $`\int_0^T w_\triangle(t)\rho(t)\,dt`$ and $`j`$ by the weighted partition sum $`\sum_i (\min_{[t_i, t_{i+1}]} w_\triangle)\,d_*(\mu_{t_i}, \mu_{t_{i+1}})`$ without dividing by $`T`$) replaces the left-hand side of the envelope by the three-slice second difference $`(I(0) - 2 I(T/2) + I(T))/(2(T/2)^2)`$ without measuring $`I'`$ at the endpoints.
2. *(Zero-interaction $`H = +1`$ counterexample with all three scale outcomes.)* Fix any $`h_0 > 1`$, $`\beta \in (0, 1)`$, and finite horizon $`T > 0`$. Start from the standard $`H = +1`$ Hopf map at scale $`\lambda`$ ($`y = x/\lambda`$, $`D_0 = 1 + \lvert y\rvert^2`$, $`l = (2(y_1 y_3 - y_2), 2(y_2 y_3 + y_1), 1 + y_3^2 - y_1^2 - y_2^2)/D_0`$, $`\mathbf{b} = 16 l/D_0^2`$, $`A = 4 l/D_0`$, $`\int L = \int A\cdot\mathbf{b} = 16\pi^2`$), smoothly flattened to constant $`n_0 = -e_3`$ inside the rescaled ball $`\lvert y\rvert \le d_\lambda = \lambda^{-1/3}`$ (transitioning smoothly on $`[d_\lambda, 2 d_\lambda]`$) and outside $`\lvert y\rvert \ge 2 K_\lambda = 2\lambda^{1/3}`$ (transitioning smoothly on $`[K_\lambda, 2 K_\lambda]`$) so that $`H = +1`$ and $`E_H = 16\pi^2\lambda + o(\lambda)`$. Inside the physical flat core $`\lvert x\rvert \le \lambda d_\lambda = \lambda^{2/3}`$, place two disjoint smooth balls of physical radius $`R \asymp \lambda^{1/3}`$ centred at $`\pm 3 R e_1`$ carrying opposite uniform target momenta $`\Pi = \pm p e_1`$ ($`p = \sqrt{h_0^2 - 1}`$, $`\omega = p/h_0`$) damped smoothly over a boundary shell of width $`\sqrt{R}`$, tuned so $`E_C / (E_H + E_C) \to \beta`$. Then $`S = 0`$ pointwise at $`t = 0`$ ($`P = J = Q = I'(0) = 0`$), local higher-norm hyperbolic estimates near geodesic solutions (Paper XCIV, Package 356 `TIME.md`) yield a smooth solution on $`[0, T]`$ for all sufficiently large $`\lambda`$, the light cones of the balls and the Hopf exterior remain disjoint over $`[0, T]`$ (exact zero spatial work and traction exchange across cuts in the quiet gap), and uniformly on $`[0, T]`$:
   ```math
   \frac{1}{2} I''(t) = -(1 - \beta) + \frac{3\beta}{h_0} + o(1), \qquad I(t) - I(0) = \left[-1 + \beta\left(1 + \frac{3}{h_0}\right)\right] t^2 + o(1),
   ```
   giving the following leading-order outcomes as $`\lambda\to\infty`$ — expansion ($`h_0 = 5/4, \beta = 1/3 \implies \eta \to +2/15`$), zero leading acceleration ($`h_0 = 3/2, \beta = 1/3 \implies \eta \to 0`$; or $`h_0 = 9, \beta = 3/4 \implies \eta \to 0`$), and contraction ($`h_0 = 2, \beta = 1/3 \implies \eta \to -1/6`$). Moreover, the $`O(3)`$-invariant colour-mean shift between a zero of the cosine and at least one adjacent extremum in each complete period is bounded below by
   ```math
   \sqrt{(1 - \beta)^2 + \beta^2} - (1 - \beta) - o(1) > 0.
   ```
3. *(Asymptotic sharpness of the envelope in the $`H = +1`$ sector.)* For every $`0 < c < 1`$ and $`0 < j < 1 - c`$, choosing $`\beta = 1 - c`$, $`\omega = j/\beta`$, and $`h_0 = (1 - \omega^2)^{-1/2}`$ in Part (2) yields $`\bar\rho = c + o(1)`$, $`\lvert R\rvert/e = \omega`$ in the ball interiors, and $`\bar\eta = -c + 3\sqrt{(1 - c)^2 - j^2} + o(1)`$. On the unclipped Hopf map, the normalized $`L`$-weighted colour measure is exactly
   ```math
   d\nu(p) = \frac{1}{\sqrt{2(1 + p_3)}}\,\frac{d\omega(p)}{4\pi}
   ```
   (with exact moments $`\int N_3\,d\nu = -1/3`$ and $`\int N_3^2\,d\nu = 7/15`$), whose spherical dispersion functional $`F(\mu) = \min_{u \in S^2}\int \mathrm{dist}(p, u)\,d\mu(p)`$ is minimized at $`n_0 = -e_3`$, the same minimizer as the symmetric ball pair $`N_\pm = n_0\cos\theta \pm e_1\sin\theta`$ for $`0 < \theta = \omega T \le \pi/2`$. Hence $`d_*(\mu_T, \mu_0) = \beta\theta + o(1) = j T + o(1)`$, proving that the upper envelope in Part (1) cannot be lowered for limiting triples $`(c, j, \bar\eta)`$ even at $`H = +1`$ and after quotienting by $`O(3)`$.

*Proof outline.* Part (1) minimizes $`\bar d_1`$ at fixed $`s_{\mathrm{avg}}`$ and $`\bar k \bar d_1 \ge j^2`$ to bound $`\bar k - \bar d_1 \le \sqrt{s_{\mathrm{avg}}^2 - 4 j^2}`$, then uses monotonicity in $`s_{\mathrm{avg}} \le 2(1 - c)`$. Part (2) combines exact geodesic evolution $`N_\pm = n_0\cos\omega t \pm e_1\sin\omega t`$ ($`\mathrm{tr}\,T = 3(1 - 1/h_0)`$) inside $`R - T`$ with $`\rho_H = 1 - o(1), \eta_H = -1 + o(1)`$ on the Hopf exterior via Part (3) of Theorem 2.1 and finite propagation speed $`\le 1`$. Part (3) writes the Hopf coordinates $`z_1 = 2(y_1 + i y_2)/D_0`$, $`z_2 = (2 y_3 + i(\lvert y\rvert^2 - 1))/D_0`$, obtains $`d\nu`$ by averaging the ratio $`D_0/4 = 1/[2(1 - \Im z_2)]`$ between $`L\,dy`$ and the $`S^3`$ volume element over the Hopf fibre phase, and applies the triangle inequality to $`F(\mu_T) - F(\mu_0)`$. $`\square`$

### 2.2 Tier II — Verified Numerical Certificates (Package 358, Tables 1–3)

All `15` pointwise jets, both unclipped Hopf quadratures (`(32, 8)` and `(64, 12)`), and all `4` two-ball preparations (`9` phases each) in `packet_358/raw/data.json` are independently recomputed from scratch in pure Python stdlib by `verify_paper_xcv.py` (excluding the auxiliary `"archive"` array).

**Table 1.** Pointwise jet verification of $`D > 0`$, excess energy $`e`$, area density $`L`$, colour-slip norm $`\lvert R\rvert = \lvert\Pi - U\rvert`$, budget margin $`e - L - \lvert R\rvert \ge 0`$, and stress trace $`\mathrm{tr}\,T`$ across `15` test jets (`packet_358/raw/data.json`; pure-stdlib recomputation max residuals: determinant $`\le 5.083 \times 10^{-15}`$, energy $`\le 6.396 \times 10^{-16}`$, momentum $`\le 2.142 \times 10^{-15}`$, Poynting $`\le 1.999 \times 10^{-15}`$, stress $`\le 4.245 \times 10^{-15}`$, identities $`\le 4.713 \times 10^{-15}`$, slip $`\le 3.192 \times 10^{-15}`$, slip-square $`\le 2.786 \times 10^{-15}`$, colour-cut stress $`\le 2.080 \times 10^{-15}`$, virial $`\le 7.824 \times 10^{-15}`$, equality at jets `0, 6` $`\le 5.552 \times 10^{-17}`$, sharp bound $`\le 3.331 \times 10^{-16}`$; zero violation on area, mixed, mixed-bound, budget, trace-excess, and Cauchy inequalities).

| Jet $`i`$ | $`D`$ | $`e`$ | $`L`$ | $`\lvert R\rvert`$ | Margin $`e - L - \lvert R\rvert`$ | $`\mathrm{tr}\,T`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `1` | `0` | `0` | `0` | `0` | `0` |
| `1` | `0.5984798612` | `0.2926329719` | `0` | `0.1854286875` | `0.1072042844` | `0.6791555954` |
| `2` | `0.2272727273` | `1.097617696` | `0` | `0.9648598185` | `0.1327578779` | `1.569806116` |
| `3` | `1.26` | `0.122497216` | `0` | `0` | `0.122497216` | `-0.1358652384` |
| `4` | `0.815345505` | `0.3954031675` | `0` | `0.222349071` | `0.1730540965` | `0.4890769338` |
| `5` | `0.288528642` | `1.345719506` | `0` | `0.864158118` | `0.4815613878` | `1.858516548` |
| `6` | `2.2201` | `0.49` | `0.49` | `0` | `5.551e-17` | `-0.49` |
| `7` | `1.530820029` | `0.7943636755` | `0.49` | `0.1389348662` | `0.1654288094` | `0.2851885788` |
| `8` | `0.6764721881` | `1.699277681` | `0.49` | `0.8260720578` | `0.3832056234` | `1.690723809` |
| `9` | `20.750094` | `3.555227107` | `1.768472222` | `0` | `1.786754885` | `-5.643409664` |
| `10` | `18.38800302` | `3.838968391` | `1.768472222` | `1.046226317` | `1.024269852` | `-4.724388731` |
| `11` | `5.815160453` | `7.604769027` | `1.768472222` | `1.861239834` | `3.97505697` | `4.222492082` |
| `12` | `5.756373` | `1.399244256` | `1.246704857` | `0` | `0.1525393992` | `-1.567468682` |
| `13` | `4.343527884` | `1.762025098` | `1.246704857` | `0.2926538848` | `0.222666356` | `-0.5325397182` |
| `14` | `2.273378463` | `2.817798973` | `1.246704857` | `0.7647215405` | `0.8063725759` | `1.549096734` |

**Table 2.** Unclipped $`H = +1`$ Hopf map Gauss–Legendre quadratures verifying exact area mass $`16\pi^2`$, Hopf invariant $`16\pi^2 H`$, weighted Hopf identity ($`\chi = 1 + 0.4 N_3 + 0.2 N_3^2`$, exact $`\frac{16}{15}\cdot 16\pi^2`$), Hopf-weighted moments ($`0, \frac{1}{3}\cdot 16\pi^2`$), and $`L`$-weighted colour-measure moments ($`-\frac{1}{3}\cdot 16\pi^2, \frac{7}{15}\cdot 16\pi^2`$) (`packet_358/raw/data.json`; pure-stdlib recomputation max integral residual $`\le 5.418 \times 10^{-14}`$, pointwise Hopf identity residual $`\le 2.487 \times 10^{-14}`$).

| $`n`$ | $`m`$ | $`\int L`$ | $`\int l\cdot\mathbf{b}`$ | $`16\pi^2 H`$ | Weighted Hopf | $`\int N_3 A\cdot\mathbf{b}`$ | $`\int N_3^2 A\cdot\mathbf{b}`$ | $`\int N_3 L`$ | $`\int N_3^2 L`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `32` | `8` | `157.9136704` | `157.9136704` | `157.9136704` | `168.4412484` | `-5.418e-14` | `52.63789014` | `-52.63789014` | `73.69304619` |
| `64` | `12` | `157.9136704` | `157.9136704` | `157.9136704` | `168.4412484` | `4.270e-14` | `52.63789014` | `-52.63789014` | `73.69304619` |

**Table 3.** Two-rotating-ball $`H = +1`$ preparations with leading-order expansion ($`\eta = +2/15`$), zero leading acceleration ($`\eta = 0`$), contraction ($`\eta = -1/6`$), and high-exchange balance at leading order ($`\beta = 3/4, \eta = 0`$) with exact zero spatial interaction (`packet_358/raw/data.json`; pure-stdlib recomputation across all `9` phases per row: rate residual $`\le 1.387 \times 10^{-14}`$, leading $`\eta`$ residual $`\le 6.218 \times 10^{-15}`$, sharp-envelope saturation residual $`\le 1.515 \times 10^{-13}`$, equal-slope boundary residual $`\le 5.401 \times 10^{-15}`$, colour-mean shift lower bound residual $`\le 1.030 \times 10^{-16}`$).

| $`h_0`$ | $`\beta`$ | Rate $`\omega`$ | Leading $`\eta`$ | $`O(3)`$ shift bound |
|---:|---:|---:|---:|---:|
| `1.25` | `0.3333333333` | `0.6` | `0.1333333333` | `0.07868932583` |
| `1.5` | `0.3333333333` | `0.7453559925` | `-1.110e-16` | `0.07868932583` |
| `2` | `0.3333333333` | `0.8660254038` | `-0.1666666667` | `0.07868932583` |
| `9` | `0.75` | `0.99380799` | `-1.665e-15` | `0.540569415` |

---

<a id="p359"></a>
## 3. Package 359: Opposite Initial Accelerations of Linked Hopf Fibres, Meridian-Root Control, Concentration Growth, and Static Curvature Coincidence

### 3.1 Tier I — Exact Continuum Theorems (Package 359 `CORE.md`, `LINK.md`, `SIGN.md`, `ROOTS.md`, `STATIC.md`)

Take the single connected outer-truncated $`H = +1`$ Hopf map at scale $`\lambda > 0`$ ($`y = x/\lambda = (r\cos\phi, r\sin\phi, z)`$, $`d_0 = 1 + r^2 + z^2`$, $`Z_1 = 2 r e^{i\phi}/d_0`$, $`Z_2 = (2 z + i(r^2 + z^2 - 1))/d_0`$, $`N_1 + i N_2 = 2\bar Z_1 Z_2`$, $`a = N_3 = 8 r^2/d_0^2 - 1`$), flattened smoothly only outside $`\lvert y\rvert \ge K`$ (no interior cutout), so that on the core region $`B B^\top = L I_2`$, $`L = 16/(\lambda^2 d_0^2)`$, and $`l = \mathbf{b}/L = (2 r z, 2 r, 1 + z^2 - r^2)/d_0`$ in cylindrical orthonormal axes. Fix a compact polar cap near $`a = 1`$ (around the central ring $`r = 1, z = 0`$, where $`l_\phi > 0`$) and a smooth nonnegative amplitude $`u(r, z)\not\equiv 0`$ compactly supported in a small meridional disk at $`r > 0, z > 0, -1 < a < 1`$. Assign Cauchy velocity

```math
U = u(t_1\cos\theta + t_2\sin\theta), \qquad t_1 = \frac{e_3 \times N}{\lvert e_3 \times N\rvert}, \qquad t_2 = N \times t_1, \qquad \theta = m\phi + q a,
```

with integer $`m \ge 3`$ and colour-phase twist parameter $`q \in \mathbb{R}`$ (zero outside the rotated disk; no isolated spatial ballast). For a smooth nonnegative cap weight $`\chi(a)`$ equal to `1` on the colour image of $`\mathrm{supp}(u)`$ ($`C_\chi = \int_{S^2}\chi\,d\omega > 0`$), define the cap-averaged fibre radius, fibre length (in units of $`2\pi`$), and concentration functional

```math
R_\chi = \frac{1}{2\pi C_\chi}\int \chi(N)\,e_\phi\cdot\mathbf{b}\,dx, \qquad M_\chi = \frac{1}{2\pi C_\chi}\int \chi(N)\,L\,dx, \qquad Z_\chi = \int \chi(N)\,L^2\,dx,
```

along with the global fibre-length average $`M_1 = (8\pi^2)^{-1}\int L\,dx`$.

**Theorem 3.1 (Pointwise/Global Budget Degeneracy, Exact Affine Linked-Fibre Accelerations, and Concentration-vs-Expansion Separation).**
*For the connected $`H = +1`$ Cauchy family above ($`m \ge 3`$, $`u < \sqrt{1 + L}`$, $`c = 1 + L`$, $`s = \sqrt{1 - u^2/c} > 0`$):*

1. *(Pointwise degeneracy, zero global budgets, and optional zero virial acceleration.)* Pointwise on $`\mathbb{R}^3`$,
   ```math
   \sqrt{D} = c s, \qquad h = \frac{c}{s}, \qquad e = h - 1, \qquad \Pi = \frac{U}{s}, \qquad \mathrm{tr}\,T = \frac{L}{s} + 3 - (3 + 2 L) s
   ```
   are identically independent of $`q`$. Because $`m \ge 3`$, azimuthal harmonics $`\pm m`$ enforce exact vanishing of global momentum, angular momentum, $`SO(3)`$ charge, and initial virial slope,
   ```math
   P = 0, \qquad J = 0, \qquad Q = 0, \qquad I'(0) = 0,
   ```
   while the azimuthally averaged Cartesian stress tensor $`\langle T\rangle_\phi`$ — and hence the entire second-derivative matrix $`2 E^{-1}\int T\,dx`$ of central energy moments — is identically independent of $`q`$. Moreover, taking $`u = A f(r, z)/\lambda`$ at large finite $`K`$ and $`\lambda`$ gives $`\int (\mathrm{tr}\,T_u - \mathrm{tr}\,T_0)\,dx = \frac{3}{2} A^2\lambda\int f^2\,dy + O_A(\lambda^{-1})`$, yielding a unique amplitude $`A_* > 0`$ for which $`I''(0) = 0`$ simultaneously for all $`q`$. By the discrete symmetry $`\phi \mapsto \phi + \pi/m`$ paired with compensating target rotation, $`N`$ is preserved and $`U \mapsto -U`$, so every invariant size functional is time-even (giving $`I(t) = I(0) + O_q(t^4)`$ at $`A_*`$) and the beam axis is preserved.
2. *(Exact quasilinear affine fibre acceleration laws.)* Writing $`\mathbf{f} = (F_{01}, F_{02}, F_{03})`$ and $`p = \nabla_x a = B^\top\nabla_{S^2} a \perp l`$, the full Euler–Lagrange equation $`g^{\mu\nu}\nabla_\mu\partial_\nu N = 0`$ yields $`\mathbf{f}_t = q[u^2 p - (2/c)(B^\top U)((B^\top U)\cdot p)] + \mathbf{f}_{t,0}`$. Azimuthal averaging at fixed $`(r, z)`$ removes the phase shift $`q a`$ and gives the exact increment (valid for all finite $`q`$, without asymptotic limits)
   ```math
   \langle \mathbf{f}_t(q) - \mathbf{f}_t(0)\rangle_\phi = q\,\frac{u^2}{1 + L}\,p.
   ```
   Because the $`q`$-linear part of $`\mathrm{curl}\,\mathbf{f}`$ equals $`-q\,p \times B^\top U`$, which is strictly parallel to $`l`$, it drops out identically from the transverse tangent-turning term $`L^{-1}\lvert (I_3 - l l^\top)\mathrm{curl}\,\mathbf{f}\rvert^2`$ in $`M_\chi''`$. Using the exact Hopf projections $`\mathrm{curl}\,e_\phi\cdot p = -32 r z/(\lambda^2 d_0^3) < 0`$ and $`\mathrm{curl}\,l\cdot p = -64 r^2 z/(\lambda^2 d_0^4) < 0`$ on $`z > 0`$, the initial second time derivatives obey the exact affine laws
   ```math
   R_\chi''(q) = R_\chi''(0) - q A_{e_\phi}, \qquad M_\chi''(q) = M_\chi''(0) - q A_l, \qquad A_w = -\frac{1}{2\pi C_\chi}\int \chi\,\frac{u^2}{1 + L}\,\mathrm{curl}\,w\cdot p\,dx > 0
   ```
   for $`w \in \{e_\phi, l\}`$ (and likewise for the $`t^2`$ coefficient of $`M_1`$). Consequently, choosing $`q_* > \max_Y \lvert Y''(0)\rvert/A_Y`$ yields opposite initial accelerations of both fibre radius and length at $`q = \pm q_*`$ on a common short smooth interval; whenever the two roots $`q_R = R_\chi''(0)/A_{e_\phi}`$ and $`q_M = M_\chi''(0)/A_l`$ are distinct, any $`q`$ strictly between them splits the signs of $`R_\chi''`$ and $`M_\chi''`$ (giving $`R_\chi'' < 0 < M_\chi''`$ whenever $`q_R < q_M`$, as realized in the benchmark cap of Tables 5–6).
3. *(Concentration growth even under expansion.)* For $`Z(t) = \int L^2\,dx`$ (or $`Z_\chi`$), the parallel component of $`\mathrm{curl}\,\mathbf{f}`$ does contribute, yielding the exact quadratic identity
   ```math
   \frac{Z''(q) + Z''(-q)}{2} - Z''(0) = q^2\int u^2 L \lvert p\rvert^2\,dx > 0 \qquad (q \neq 0).
   ```
   Hence for sufficiently large finite $`\lvert q\rvert`$, both $`Z_\chi''(q) > 0`$ and the dimensionless product acceleration $`(Z_\chi M_\chi)''(q) > 0`$ become strictly positive even on the expanding ($`R_\chi'' > 0, M_\chi'' > 0`$) branch.

*Proof outline.* Direct computation from $`B B^\top = L I_2`$ gives eigenvalues $`s, 1/s`$ of $`\Lambda`$, proving Part (1). In the full PDE, $`g^{00} = -1/s^2`$, $`g^{0i} = (B^\top U)_i/(c s^2)`$, and $`\omega(J U, B_i) = -U\cdot B_i`$ reverse the sign of the quasilinear term; averaging $`\langle(B^\top U)(B^\top U)^\top\rangle_\phi = \frac{1}{2} u^2 L(I_3 - l l^\top)`$ reduces $`1 - L/c`$ to $`1/(1 + L)`$, proving Part (2). Squaring the parallel component $`-q\,p\times B^\top U`$ with $`p \perp l`$ yields $`2\langle\lvert p\times B^\top U\rvert^2\rangle_\phi = u^2 L\lvert p\rvert^2`$, proving Part (3). Full derivations are archived in `packet_359/CORE.md`, `LINK.md`, and `SIGN.md`. $`\square`$

**Theorem 3.2 (Direct Meridian-Intersection Control and Exact Static Curvature Coincidence).**

1. *(Direct meridian-root acceleration control.)* Tracking the intersection $`X(t, \phi) = (\lambda r, \lambda z)`$ of a fixed-colour fibre with the fixed azimuthal half-plane $`\phi = \mathrm{const}`$ via $`B_m V = -U`$ ($`B_m = (B_r, B_z)`$, $`\det B_m = -L l_\phi`$) without integration by parts gives
   ```math
   \Delta_q \langle X''\rangle_\phi = \frac{q u^2}{1 + L}\,B_m^{-1} J \nabla_{S^2} a = \frac{q u^2}{(1 + L) L l_\phi}(p_z, -p_r).
   ```
   Multiplying the radial component by the meridional colour Jacobian $`L l_\phi`$ reproduces $`q u^2 p_z/(1 + L)`$, matching Theorem 3.1(2) pointwise (and vanishing identically at $`z = 0`$).
2. *(Exact static curvature coincidence on every cap fibre.)* For the static Hopf start ($`U = 0`$ on the cap), writing $`d_0 = 2 r\cosh h`$ ($`\mathrm{sech}\,h = \sqrt{(1 + a)/2}`$ constant on each fibre), the fibre curvature vector is $`\kappa = (l\cdot\nabla_x) l = -2(y - z l)/(\lambda d_0)`$ with $`\lvert\kappa\rvert = 1/(\lambda\cosh h)`$. Conformal isotropy $`B_i\cdot B_j = L(\delta_{ij} - l_i l_j)`$ annihilates the transverse Hessian trace, so $`\nabla_t U = -B\kappa`$ and the normal fibre acceleration equals $`\kappa`$. Both the per-fibre length acceleration (in units of $`2\pi`$) and the fixed-azimuth radial acceleration $`\kappa_r - \kappa_\phi l_r/l_\phi = -2 r/(\lambda d_0)`$ equal $`-1/(\lambda\cosh h)`$ identically on every colour in the cap. Integrating over $`h \le h_c`$ ($`C_\chi = 4\pi\tanh^2 h_c`$) gives the exact common unnormalized static integral
   ```math
   \int_{h \le h_c} (\mathrm{static\ radius\ or\ length\ integrand})\,dx = -\frac{16\pi^2}{3\lambda}\bigl(1 - \mathrm{sech}^3 h_c\bigr).
   ```

*Proof outline.* Twice differentiating $`N(t,X(t),\phi)=\mathrm{const}`$ gives $`X''=-B_m^{-1}(\nabla_t U+2 V_i\nabla_i U+V_i V_j\nabla_i B_j)`$. In the parentheses the explicit twist term is $`-2q(1+L)^{-1}JU(U\cdot\nabla_{S^2}a)`$. In the co-rotating frame, $`\langle U U^\top\rangle_\phi=(u^2/2)I_2`$, so the average of this term is $`-\frac{q u^2}{1+L}J\nabla_{S^2}a`$. The remaining terms lose their phase shift on averaging. Applying $`-B_m^{-1}`$ gives the positive prefactor in Part (1). Part (2) evaluates $`\sum_{i=1,2}(\nabla_i B_i)\cdot B_k = 0`$ in an orthonormal transverse frame, uses $`g^{ij}`$ eigenvalues $`1, 1/c, 1/c`$, and integrates $`-\mathrm{sech}\,h`$ over the uniform variable $`(1 + a)/2 \in [\mathrm{sech}^2 h_c, 1]`$. Full derivations are archived in `packet_359/ROOTS.md` and `STATIC.md`. $`\square`$

### 3.2 Tier II — Verified Numerical Certificates (Package 359, Tables 4–6)

All `30` local azimuthal rings (`n ∈ {16, 32}`, `720` evaluations), all `3` static cap quadratures (`n ∈ {20, 40, 64}`), and the `n ∈ {20, 40}` active cap quadratures of `packet_359/raw/data.json` are independently recomputed from scratch in pure Python stdlib by `verify_paper_xcv.py` (with `n = 64` active cap audited directly against `raw/data.json`; baseline scale $`\lambda = 4`$, $`m = 3`$, $`h_c = 0.5`$, smooth bump $`u = 0.4 g_h g_b`$ supported on $`h \in [0.15, 0.4], b \in [0.4, 2.6]`$).

**Table 4.** Local azimuthal-ring verification (`n = 32`, $`\lambda = 4, m = 3`$) comparing direct meridian-root radial increment $`\Delta_q\langle X_r''\rangle_\phi L l_\phi`$ against flux-law radial increment $`\lambda r\,\Delta_q\langle a_R\rangle_\phi`$, length increment $`\Delta_q\langle a_L\rangle_\phi`$, and quadratic concentration increment $`\frac{1}{2}(Z''(q) + Z''(-q)) - Z''(0)`$ (`packet_359/raw/data.json`; pure-stdlib recomputation max residuals: local field/budget/metric identities $`\le 1.222 \times 10^{-15}`$, azimuthal flux law $`\le 1.639 \times 10^{-15}`$, meridian-root law $`\le 1.377 \times 10^{-15}`$, radius/length affine laws $`\le 5.065 \times 10^{-16}`$, zero quadratic tilt $`\le 1.805 \times 10^{-16}`$, quadratic concentration law $`\le 4.276 \times 10^{-15}`$, angular refinement `16 -> 32` $`\le 5.800 \times 10^{-16}`$).

| $`r`$ | $`z`$ | $`q`$ | Direct roots $`\times L l_\phi`$ | Flux law $`\times \lambda r`$ | Length increment | Quadratic concentration |
|---:|---:|---:|---:|---:|---:|---:|
| `1` | `0.22` | `-3` | `0.07937336577` | `0.07937336577` | `0.01937447905` | `0.01456441735` |
| `1` | `0.22` | `-21` | `0.5556135604` | `0.5556135604` | `0.1356213533` | `0.71365645` |
| `0.84` | `-0.14` | `-3` | `-0.02709528209` | `-0.02709528209` | `-0.007852794485` | `0.01562437272` |
| `0.84` | `-0.14` | `-21` | `-0.1896669746` | `-0.1896669746` | `-0.0549695614` | `0.7655942635` |
| `1.2` | `0` | `-3` | `-2.776e-17` | `0` | `1.735e-18` | `0.00154652551` |
| `1.2` | `0` | `-21` | `2.776e-17` | `0` | `0` | `0.07577974999` |

**Table 5.** Polar-cap ($`h \le 0.5`$, exact normalization $`2\pi C_\chi = 8\pi^2\tanh^2(0.5)`$) acceleration baselines $`R_\chi''(0), M_\chi''(0)`$, positive slopes $`A_{e_\phi}, A_l`$, and zero-crossing roots $`q_R, q_M`$ across Gauss–Legendre resolutions `n ∈ {20, 40, 64}` (`packet_359/raw/data.json`; max cap-area residual $`\le 4.645 \times 10^{-9}`$, static coincidence residual $`\le 3.751 \times 10^{-9}`$, `40 -> 64` integral refinement $`\le 5.939 \times 10^{-8}`$, relative root refinement $`\le 1.273 \times 10^{-7}`$).

| Nodes $`n`$ | $`R_\chi''(0)`$ | $`M_\chi''(0)`$ | $`A_{e_\phi}`$ | $`A_l`$ | Root $`q_R`$ | Root $`q_M`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `20` | `-0.2376167634` | `-0.09393354018` | `0.006854906776` | `0.006577276708` | `-34.66374835` | `-14.28152476` |
| `40` | `-0.2376167174` | `-0.09393475791` | `0.00685491379` | `0.006577283352` | `-34.66370616` | `-14.28169548` |
| `64` | `-0.2376167174` | `-0.09393476988` | `0.006854913791` | `0.006577283353` | `-34.66370616` | `-14.2816973` |

**Table 6.** Cap-averaged initial radius and length accelerations across four $`q`$ regimes — simultaneous expansion ($`-q_*`$, signs `+, +`), intermediate sign splitting ($`q_{\mathrm{mid}}`$, signs `-, +`), zero twist (`0`, signs `-, -`), and accelerated contraction ($`+q_*`$, signs `-, -`) — at identical $`H = +1`$, pointwise $`e, \mathrm{tr}\,T`$, and zero global budgets (`packet_359/raw/data.json`).

| Nodes $`n`$ | $`q`$ | Radius $`R_\chi''(q)`$ | Length $`M_\chi''(q)`$ |
|---:|---:|---:|---:|
| `20` | `-69.32741232` | `0.237616185` | `0.3620520341` |
| `20` | `-24.47270173` | `-0.06985867454` | `0.06703019088` |
| `20` | `0` | `-0.2376167634` | `-0.09393354018` |
| `20` | `69.32741232` | `-0.7128497119` | `-0.5499191144` |
| `40` | `-69.32741232` | `0.2376167173` | `0.362051277` |
| `40` | `-24.47270173` | `-0.06985845683` | `0.06702913574` |
| `40` | `0` | `-0.2376167174` | `-0.09393475791` |
| `40` | `69.32741232` | `-0.7128501521` | `-0.5499207928` |
| `64` | `-69.32741232` | `0.2376167174` | `0.3620512651` |
| `64` | `-24.47270173` | `-0.06985845682` | `0.0670291238` |
| `64` | `0` | `-0.2376167174` | `-0.09393476988` |
| `64` | `69.32741232` | `-0.7128501522` | `-0.5499208048` |

---

<a id="p360"></a>
## 4. Package 360: Transverse Fibre-Density Threshold $`L = 1`$, Equal-Budget Torus Pairs, Independent Four-Sign Combinations, and Nested-Cap Non-Commuting Limits

### 4.1 Tier I — Exact Continuum Theorems (Package 360 `DENSITY.md`, `PAIR.md`, `BUNDLE.md`, `FAMILY.md`, `WIDTH.md`)

On any regular fibre ($`\mathrm{rank}\,B = 2`$, unit tangent $`l`$, transverse Jacobian $`L = \sqrt{\det(B B^\top)}`$), track the colour preimage normally via $`V = -B^\top(B B^\top)^{-1} U`$ and $`\mathcal{D} = \partial_t + V\cdot\nabla_x`$, so $`\mathcal{D} N = 0`$, $`\mathcal{D}\log L = l l^\top : \nabla V - \mathrm{div}\,V`$, and $`\mathcal{D}\log ds = l l^\top : \nabla V`$. For a nonnegative axisymmetric colour weight $`\chi(a)`$ around the central colour $`+e_3`$ ($`C_\chi = \int_{S^2}\chi\,d\omega > 0`$), define the three coarea bundle moments and harmonic/arithmetic mean transverse densities

```math
V_\chi = \int \chi(N)\,dx, \qquad B_\chi = \int \chi(N) L\,dx, \qquad Z_\chi = \int \chi(N) L^2\,dx, \qquad d_- = \frac{B_\chi}{V_\chi}, \qquad d_+ = \frac{Z_\chi}{B_\chi} \ge d_-.
```

**Theorem 4.1 (Universal $`L = 1`$ Transverse Compression Threshold and Equal-Budget Torus-Support Ring Laws).**

1. *(Universal $`L = 1`$ threshold on an initially stationary regular fibre.)* Suppose $`U = 0`$ identically along a regular fibre at $`t = 0`$, so $`\nabla_x U = A B`$ for a unique endomorphism $`A`$ of $`T_N S^2`$. Let $`\Delta`$ subtract the static start with the same $`N`$ and $`U \equiv 0`$ in a neighbourhood. Then both starts share the same normal fibre acceleration $`\partial_t V`$ and satisfy
   ```math
   \mathcal{D}\log L = \mathrm{tr}\,A, \qquad \Delta \mathcal{D}^2\log L = \mathrm{tr}\!\left[\bigl(2 B B^\top C^{-1} - I_2\bigr) A^2\right].
   ```
   Whenever initial transverse expansion vanishes ($`\mathrm{tr}\,A = 0`$), then $`A^2 = -(\det A) I_2`$, and for **arbitrary** anisotropic normal differential $`B`$ (eigenvalues $`x, y > 0`$ of $`B B^\top`$, $`L = \sqrt{xy}`$, $`\det C = (1 + x)(1 + y)`$),
   ```math
   \Delta \mathcal{D}^2\log L = -\frac{2(L^2 - 1)}{\det C}\,\det A.
   ```
   In an orthonormal target frame $`A = \bigl(\begin{smallmatrix} d_s & b_s - w_s \\ b_s + w_s & -d_s\end{smallmatrix}\bigr)`$, $`\det A = w_s^2 - b_s^2 - d_s^2`$ distinguishes rotational dominance ($`\det A > 0`$) from transverse shear ($`\det A < 0`$) and is invariant under $`A \mapsto -A`$. For fixed $`\det A\ne 0`$, the relative acceleration $`\Delta\mathcal D^2\log L`$ changes sign at $`L=1`$ independently of anisotropy. It vanishes for all $`L`$ if $`\det A=0`$.
2. *(Equal-budget torus-support pairs and central-ring limits.)* On the outer-truncated $`H = +1`$ Hopf map at scale $`\lambda > 0`$ (central ring $`r = 1, z = 0`$, $`L_0 = 4/\lambda^2`$, $`b = 1/\lambda^2`$, $`\sigma = (L_0 - 1)/(L_0 + 1)`$, $`W = \frac{4 r}{d_0^2}(2 z, r^2 + z^2 - 1)`$, $`N = (R_{-\phi} W, a)`$, $`s = (1 - a)/(1 + a)`$), define the isometric tangent lift $`T_W v = (v - W(W\cdot v)/(1 + a), -W\cdot v)`$ and the pair of canonical data ($`M \in \{J, F\}`$, $`J = \bigl(\begin{smallmatrix} 0 & -1 \\ 1 & 0\end{smallmatrix}\bigr)`$, $`F = \bigl(\begin{smallmatrix} 0 & 1 \\ 1 & 0\end{smallmatrix}\bigr)`$, $`\det J = +1`$, $`\det F = -1`$)
   ```math
   \Pi_M = R_{-\phi} T_W f(s) M W, \qquad U_M = \frac{\Pi_M}{\sqrt{1 + \lvert\Pi_M\rvert^2/(1 + L)}},
   ```
   with smooth compact profile $`G(s) = \gamma s^3 \psi(s)/6`$, $`f(s) = (1 + s)^{5/2} G''(s)/s`$ supported on $`s < s_0`$ ($`\psi(0) = 1`$, $`\psi \equiv 0`$ for $`s \ge s_0`$, $`f(0) = \gamma`$). Then:
   - both preparations share identically the same pointwise $`D, e, \mathrm{tr}\,T, \lvert S\rvert, \lvert N\times\Pi\rvert`$;
   - the two moment conditions $`\int_1^\infty f(s) s v^{-4} (1, s)\,dv = (0, 0)`$ ($`v = \sqrt{1 + s}`$) hold identically, enforcing $`P = J = Q = 0`$ and $`I'(0) = 0`$;
   - discrete symmetry $`(r, \phi, z) \mapsto (r, -\phi, -z)`$ paired with target reflection $`W \mapsto (-W_1, W_2)`$ reverses $`\Pi_M`$, making $`I(t)`$ and all axisymmetric colour-bundle moments time-even;
   - on the central ring ($`U = 0`$, $`A = \gamma R_{-\phi} M R_\phi`$), setting $`c_M = -2\sigma\gamma^2\det M`$, the exact central-ring and narrow-cap-limit relative accelerations are
   ```math
   \frac{\ell''}{\ell} = -b, \qquad \frac{L''}{L} = \lim \frac{d_\pm''}{d_\pm} = b + c_M, \qquad \lim \frac{Z_\chi''}{Z_\chi} = c_M, \qquad \lim \frac{V_\chi''}{V_\chi} = -2 b - c_M.
   ```
   Consequently, for $`2\lvert\sigma\rvert\gamma^2 > b`$, the two equal-budget starts produce opposite density-acceleration signs ($`J`$ compresses and $`F`$ rarefies for $`\lambda > 2`$; roles reverse for $`\lambda < 2`$, and $`V_\chi''`$ also switches sign once $`2\lvert\sigma\rvert\gamma^2 > 2 b`$), while for $`0 < 2\lvert\sigma\rvert\gamma^2 < b`$ both $`d_\pm`$ grow even while one $`Z_\chi`$ shrinks, and at $`\lambda = 2`$ ($`L_0 = 1`$) $`c_M = 0`$ leaves pure static growth $`+1/4`$ for both.

*Proof outline.* From the Euler–Lagrange equation $`\nabla_t U = 2\sum_i (B^\top C^{-1} U)_i \nabla_i U + H^{ij}\nabla_i B_j`$ ($`H^{ij} = (1 - U^\top C^{-1} U)(I_3 + B^\top B)^{-1}_{ij} - (B^\top C^{-1} U)_i (B^\top C^{-1} U)_j`$), differentiating spatially at $`U = 0`$ yields $`\Delta\nabla_t^2 B = 2 A B B^\top C^{-1} A B`$, giving Part (1) since $`(x - 1)/(x + 1) + (y - 1)/(y + 1) = 2(xy - 1)/\det C`$. In Part (2), introducing the meridional torus angle $`\beta_m`$ via $`r = \cosh h_c + \sinh h_c\cos\beta_m`$, $`z = \sinh h_c\sin\beta_m`$, averaging over $`\beta_m`$ gives $`\lambda r^2 S_z / (f s v^{-4}) \to (2, -6)`$ and $`r^2(N\times\Pi)_3/(f s v^{-4}) \to (4 + 6 s, -6 s)`$ for $`(J, F)`$, which integrate to zero by integrating $`(1, s) G''(s)`$ by parts. On the central ring, the static curvature field $`\kappa`$ from Theorem 3.2(2) gives $`l l^\top:\nabla\kappa = -b`$, $`\mathrm{div}\,\kappa = -2 b`$, hence static $`\mathcal{D}^2\log L = +b`$ ($`b = 1/\lambda^2`$), completing Part (2). Full derivations are archived in `packet_360/DENSITY.md`, `PAIR.md`, and `BUNDLE.md`. $`\square`$

**Theorem 4.2 (Independent Four-Sign Realization of Core Density vs. Bundle Length, and Nested-Cap Non-Commuting Limits).**

1. *(Independent four-sign combinations at identical budgets and $`I''(0) = 0`$.)* Take large finite $`\lambda`$, an inner torus $`M \in \{J, F\}`$ from Theorem 4.1(2) with $`2\lvert\sigma\rvert\gamma^2 > 2/\lambda^2`$ and small $`s_0`$, and add a disjoint outer meridional disk $`U_{\mathrm{out}} = A_0 f_0(r, z)\lambda^{-1}[t_1\cos(m\phi + q a) + t_2\sin(m\phi + q a)]`$ ($`m \ge 3, z > 0`$) from Theorem 3.1. Choosing $`A_0`$ by continuity sets $`I''(0) = 0`$ simultaneously across all four choices of $`(M, \pm q_*)`$, while keeping $`P = J = Q = I'(0) = 0`$ and identical pointwise $`(e, \mathrm{tr}\,T)`$. By locality at $`t = 0`$, the narrow core density acceleration is controlled solely by $`M`$ ($`b + c_M`$), whereas the broad-cap or global length acceleration obeys $`M_\Lambda''(M, q) = B_{\Lambda, M} - q D_\Lambda`$ ($`D_\Lambda > 0`$), realizing **all four sign combinations** of core density acceleration versus bundle length acceleration on a common short smooth interval.
2. *(Opposite density signs in nested caps on a single solution and non-commuting limits.)* Fix $`\lambda > 0`$ ($`L_0 \neq 1`$), $`\gamma \neq 0`$, and $`M \in \{J, F\}`$ with $`c_M < -b`$. First choose a fixed narrow smooth cap weight $`\chi`$ around $`+e_3`$ where the static start gives $`d_\pm''/d_\pm > 0`$. Next insert the torus profile of Theorem 4.1(2) with a rescaled smooth cutoff $`\psi(s) = \tilde\psi(s/s_0)`$ (e.g., $`\exp[-s/(s_0 - s)]`$ on $`s < s_0`$) and support width $`s_0 \downarrow 0`$ inside that cap. Because $`\partial_s^j f = O_j(s_0^{-j})`$ ($`j = 0, 1, 2`$), $`\lvert U\rvert = O(\sqrt{s_0})`$, $`\lvert\nabla U\rvert = O(1)`$, $`\lvert\nabla^2 U\rvert = O(s_0^{-1/2})`$, and the support volume is $`O(s_0)`$, the perturbation to $`(V_\chi'', B_\chi'', Z_\chi'')`$ on the fixed broad cap is $`O(s_0)`$, so both broad density accelerations remain strictly positive for small $`s_0 > 0`$. Yet shrinking a second nested cap inside the same fixed $`s_0`$ solution yields negative accelerations converging to $`b + c_M < 0`$. Thus for relative density acceleration $`G(\epsilon, s_0)`$ (cap width $`\epsilon`$, excitation width $`s_0`$), the two limits fail to commute:
   ```math
   \lim_{s_0 \downarrow 0}\lim_{\epsilon \downarrow 0} G(\epsilon, s_0) = b + c_M \neq b = \lim_{\epsilon \downarrow 0}\lim_{s_0 \downarrow 0} G(\epsilon, s_0).
   ```

*Proof outline.* Part (1) combines finite propagation speed with the affine length law of Theorem 3.1(2) on the disjoint disk. Part (2) notes that in $`\nabla_t U`$ and its spatial gradient, the most singular product is $`U\nabla^2 U = O(1)`$ integrated over volume $`O(s_0)`$, proving $`O(s_0)`$ deviation on the fixed cap while Theorem 4.1(2) governs the inner limit $`\epsilon \downarrow 0`$ at fixed $`s_0 > 0`$. Full derivations are archived in `packet_360/FAMILY.md` and `WIDTH.md`. $`\square`$

### 4.2 Tier II — Verified Numerical Certificates (Package 360, Tables 7–10)

All `12` anisotropic local jets (via pure-stdlib complex-step differentiation), all `6` torus-support budget quadratures (`n ∈ {32, 64, 96}`), all `8` central-ring rows, and all `32` coarse `n = 12` finite-cap quadratures of `packet_360/raw/data.json` are independently recomputed from scratch in pure Python stdlib by `verify_paper_xcv.py` (with the `32` fine `n = 24` cap quadratures audited directly against `raw/data.json`; $`s_0 = 0.1`$, cap weights $`\chi(s) = (1 - s/(s_0/k))^6`$).

**Table 7.** Anisotropic normal-differential local jet verification of $`\Delta\mathcal{D}^2\log L = -2(L^2 - 1)\det A / \det C`$ across four singular-value pairs $`(a, b) \in \{(2, 0.2), (2, 0.5), (2, 0.85), (0.3, 0.4)\}`$ rotated by `0.38 rad` and three traceless endomorphisms $`A`$ (`packet_360/raw/data.json`; pure-stdlib recomputation max residuals: $`\mathrm{tr}\,A`$ `0`, initial rate $`\le 1.111 \times 10^{-16}`$, anisotropic threshold law $`\le 4.456 \times 10^{-16}`$).

| $`L`$ | $`\det A`$ | $`\Delta\mathcal{D}^2\log L`$ |
|---:|---:|---:|
| `0.4` | `0.56` | `0.1809230769` |
| `0.4` | `-0.34` | `-0.1098461538` |
| `0.4` | `0` | `3.118e-17` |
| `1` | `0.56` | `0` |
| `1` | `-0.34` | `1.110e-16` |
| `1` | `0` | `4.261e-17` |
| `1.7` | `0.56` | `-0.2457822932` |
| `1.7` | `-0.34` | `0.1492249637` |
| `1.7` | `0` | `3.528e-17` |
| `0.12` | `0.56` | `0.8730401772` |
| `0.12` | `-0.34` | `-0.5300601076` |
| `0.12` | `0` | `-1.095e-17` |

**Table 8.** Equal-budget torus-support (`s_0 = 0.1`, $`\lambda = 4, \gamma = 1`$) cut integrals across radial resolutions `n ∈ {32, 64, 96}` ($`m = 16`$ azimuthal nodes) verifying identical $`(\Delta E, \Delta\int\mathrm{tr}\,T)`$ and vanishing $`(P_z, J_z, Q_3, \int x\cdot S)`$ (`packet_360/raw/data.json`; pure-stdlib recomputation max residuals: meridional moment identities $`\le 5.529 \times 10^{-15}`$, local metric/Legendre/angular identities $`\le 1.777 \times 10^{-15}`$, $`J = F`$ energy/stress equality $`\le 5.613 \times 10^{-16}`$, `64 -> 96` refinement $`\le 4.085 \times 10^{-12}`$, vanishing global moments on coarsest `n = 32` $`\le 2.231 \times 10^{-6}`$ dropping to $`\le 1.252 \times 10^{-14}`$ at `n = 96`).

| Nodes $`n`$ | $`M`$ | $`\min D`$ | $`\Delta E`$ | $`\Delta\int\mathrm{tr}\,T`$ | $`P_z`$ | $`J_z`$ | $`Q_3`$ | Radial moment |
|---:|:---:|---:|---:|---:|---:|---:|---:|---:|
| `32` | `J` | `1.177701044` | `1.769551162` | `5.203696797` | `-2.436e-07` | `-2.231e-06` | `-2.231e-06` | `6.244e-15` |
| `32` | `F` | `1.177701044` | `1.769551162` | `5.203696797` | `7.308e-07` | `2.821e-07` | `2.821e-07` | `6.124e-15` |
| `64` | `J` | `1.178479437` | `1.769551697` | `5.203690472` | `-4.517e-13` | `-4.086e-12` | `-4.086e-12` | `6.966e-15` |
| `64` | `F` | `1.178479437` | `1.769551697` | `5.203690472` | `1.346e-12` | `5.092e-13` | `5.092e-13` | `6.754e-15` |
| `96` | `J` | `1.176974307` | `1.769551697` | `5.203690472` | `-1.251e-14` | `-2.411e-15` | `-1.444e-15` | `-3.065e-15` |
| `96` | `F` | `1.176974307` | `1.769551697` | `5.203690472` | `1.001e-14` | `1.077e-14` | `1.068e-14` | `-3.193e-15` |

**Table 9.** Exact central-ring ($`r = 1, z = 0`$) relative accelerations across four $`(\lambda, \gamma)`$ parameter regimes spanning $`L_0 < 1`$ ($`\lambda = 4`$), the universal threshold $`L_0 = 1`$ ($`\lambda = 2`$), $`L_0 > 1`$ ($`\lambda = 1`$), and the sub-critical regime $`2\lvert\sigma\rvert\gamma^2 < b`$ ($`\lambda = 4, \gamma = 0.15`$) (`packet_360/raw/data.json`; pure-stdlib recomputation max residuals: ring $`L`$, rate, and normal acceleration `0`, central-ring density law $`\le 5.552 \times 10^{-16}`$).

| $`\lambda`$ | $`\gamma`$ | $`M`$ | $`L_0`$ | $`\ell''/\ell`$ | $`L''/L`$ | Limit $`Z_\chi''/Z_\chi`$ | Limit $`V_\chi''/V_\chi`$ |
|---:|---:|:---:|---:|---:|---:|---:|---:|
| `4` | `1` | `J` | `0.25` | `-0.0625` | `1.2625` | `1.2` | `-1.325` |
| `4` | `1` | `F` | `0.25` | `-0.0625` | `-1.1375` | `-1.2` | `1.075` |
| `2` | `1` | `J` | `1` | `-0.25` | `0.25` | `0` | `-0.5` |
| `2` | `1` | `F` | `1` | `-0.25` | `0.25` | `0` | `-0.5` |
| `1` | `1` | `J` | `4` | `-1` | `-0.2` | `-1.2` | `-0.8` |
| `1` | `1` | `F` | `4` | `-1` | `2.2` | `1.2` | `-3.2` |
| `4` | `0.15` | `J` | `0.25` | `-0.0625` | `0.0895` | `0.027` | `-0.152` |
| `4` | `0.15` | `F` | `0.25` | `-0.0625` | `0.0355` | `-0.027` | `-0.098` |

**Table 10.** Finite-cap relative accelerations (`n = 24 × 24` quadrature, widths $`s_0/k`$ for $`k \in \{4, 32, 256, 2048\}`$) demonstrating convergence to Table 9 and the nested-cap sign reversal on a single solution at $`(\lambda, \gamma, M) = (1, 1, J)`$ ($`d_\pm''/d_\pm > 0`$ at $`k = 4`$ vs. $`d_\pm''/d_\pm < 0`$ at $`k \ge 32`$) (`packet_360/raw/data.json`; audited against coarse `n = 12` pure-stdlib recomputations: zero first derivatives $`\le 9.342 \times 10^{-13}`$, `12 -> 24` cap refinement $`\le 1.844 \times 10^{-7}`$, narrow-cap $`k = 2048`$ match to exact ring limit $`\le 6.301 \times 10^{-4}`$, identical $`J = F`$ initial bundle moments `0`).

| $`\lambda`$ | $`\gamma`$ | $`M`$ | $`k`$ | $`V_\chi''/V_\chi`$ | $`B_\chi''/B_\chi`$ | $`Z_\chi''/Z_\chi`$ | $`d_-''/d_-`$ | $`d_+''/d_+`$ |
|---:|---:|:---:|---:|---:|---:|---:|---:|---:|
| `4` | `1` | `J` | `4` | `-1.043438531` | `-0.06405584311` | `0.9067423984` | `0.9793826877` | `0.9707982415` |
| `4` | `1` | `J` | `32` | `-1.288853042` | `-0.06274863777` | `1.161564748` | `1.226104405` | `1.224313385` |
| `4` | `1` | `J` | `256` | `-1.320468555` | `-0.06253197559` | `1.195168565` | `1.257936579` | `1.257700541` |
| `4` | `1` | `J` | `2048` | `-1.324433366` | `-0.06250401101` | `1.199395648` | `1.261929355` | `1.261899659` |
| `4` | `1` | `F` | `4` | `0.4597960714` | `-0.05529273649` | `-0.5129356093` | `-0.5150888078` | `-0.4576428728` |
| `4` | `1` | `F` | `32` | `0.9961773882` | `-0.0613019028` | `-1.1127761` | `-1.057479291` | `-1.051474198` |
| `4` | `1` | `F` | `256` | `1.065129493` | `-0.0623453131` | `-1.189073215` | `-1.127474806` | `-1.126727902` |
| `4` | `1` | `F` | `2048` | `1.073765919` | `-0.06248058661` | `-1.198633765` | `-1.136246506` | `-1.136153179` |
| `2` | `1` | `J` | `4` | `-0.5032963353` | `-0.2492257958` | `0.003649854545` | `0.2540705394` | `0.2528756504` |
| `2` | `1` | `J` | `32` | `-0.5007332457` | `-0.2499024276` | `0.0005687036353` | `0.2508308181` | `0.2504711312` |
| `2` | `1` | `J` | `256` | `-0.5000969032` | `-0.2499877942` | `7.297094896e-05` | `0.2501091091` | `0.2500607651` |
| `2` | `1` | `J` | `2048` | `-0.5000121951` | `-0.249998474` | `9.151179978e-06` | `0.2500137211` | `0.2500076252` |
| `2` | `1` | `F` | `4` | `-0.6857358205` | `-0.2423338836` | `0.263852586` | `0.4434019369` | `0.5061864696` |
| `2` | `1` | `F` | `32` | `-0.5218038227` | `-0.2487708437` | `0.0309298199` | `0.273032979` | `0.2797006636` |
| `2` | `1` | `F` | `256` | `-0.5026906747` | `-0.2498419419` | `0.003837099686` | `0.2528487327` | `0.2536790416` |
| `2` | `1` | `F` | `2048` | `-0.5003357736` | `-0.2499801733` | `0.000479189932` | `0.2503556003` | `0.2504593633` |
| `1` | `1` | `J` | `4` | `-1.055302745` | `-0.9942396637` | `-0.9078946978` | `0.06106308123` | `0.08634496598` |
| `1` | `1` | `J` | `32` | `-0.8316917258` | `-0.9991992417` | `-1.162597612` | `-0.1675075159` | `-0.1633983704` |
| `1` | `1` | `J` | `256` | `-0.8039521912` | `-0.9998986211` | `-1.195316007` | `-0.1959464299` | `-0.1954173863` |
| `1` | `1` | `J` | `2048` | `-0.8004938692` | `-0.999987307` | `-1.199414373` | `-0.1994934377` | `-0.199427066` |
| `1` | `1` | `F` | `4` | `-2.965818712` | `-0.9908950834` | `1.052625724` | `1.974923628` | `2.043520807` |
| `1` | `1` | `F` | `32` | `-3.168499059` | `-0.9986550748` | `1.177825542` | `2.169843985` | `2.176480617` |
| `1` | `1` | `F` | `256` | `-3.196026257` | `-0.9998285952` | `1.197183512` | `2.196197662` | `2.197012107` |
| `1` | `1` | `F` | `2048` | `-3.199502717` | `-0.9999785224` | `1.199647265` | `2.199524194` | `2.199625787` |
| `4` | `0.15` | `J` | `4` | `-0.1451702002` | `-0.06234638942` | `0.02103669323` | `0.08282381076` | `0.08338308264` |
| `4` | `0.15` | `J` | `32` | `-0.151152285` | `-0.06248177259` | `0.0262435998` | `0.08867051238` | `0.08872537239` |
| `4` | `0.15` | `J` | `256` | `-0.151894279` | `-0.06249773704` | `0.02690542141` | `0.08939654198` | `0.08940315846` |
| `4` | `0.15` | `J` | `2048` | `-0.1519867889` | `-0.06249971734` | `0.0269881775` | `0.08948707155` | `0.08948789484` |
| `4` | `0.15` | `F` | `4` | `-0.1107245297` | `-0.06214609527` | `-0.0115329574` | `0.0485784344` | `0.05061313787` |
| `4` | `0.15` | `F` | `32` | `-0.09954195445` | `-0.06244912328` | `-0.02512637831` | `0.03709283117` | `0.03732274497` |
| `4` | `0.15` | `F` | `256` | `-0.0981911963` | `-0.06249353549` | `-0.02676714754` | `0.03569766082` | `0.03572638795` |
| `4` | `0.15` | `F` | `2048` | `-0.09802387416` | `-0.06249919026` | `-0.02697091511` | `0.0355246839` | `0.03552827515` |

---

<a id="p361"></a>
## 5. Package 361: Causal Finite-Time Energy Transfer Across Moving Colour Cuts, Density Sign Reversal at $`k^2 = 2`$, and Exact Single-Readout Cancellation

### 5.1 Tier I — Exact Continuum Theorems (Package 361 `PATCH.md`, `WAVES.md`, `TRANSFER.md`, `READ.md`, `ZERO.md`, `INVERSE.md`)

Consider the exact rank-2 reduction $`N = (\cos\theta\cos ky, \cos\theta\sin ky, \sin\theta)`$ with $`\theta = \theta(t, x)`$, $`k > 0`$, $`\lvert\theta\rvert < \pi/2`$, $`\theta_x > 0`$, $`W(\theta) = \sqrt{1 + k^2\cos^2\theta}`$, and $`d = \sqrt{1 + \theta_x^2 - \theta_t^2} > 0`$. The pure-root Lagrangian is $`\mathcal{L}_0 = 1 - W d`$, yielding the exact field equation, energy density, flux, and transverse fibre density

```math
\partial_t\!\left(\frac{W\theta_t}{d}\right) - \partial_x\!\left(\frac{W\theta_x}{d}\right) + W_\theta d = 0, \qquad e = \frac{W(1 + \theta_x^2)}{d} - 1, \qquad S = -\frac{W\theta_t\theta_x}{d}, \qquad L = k\cos\theta\,\theta_x.
```

This reduction admits the exact static support $`\sin\theta_0(x) = \tanh(k x)`$ ($`\theta_0' = k\cos\theta_0`$, $`d_0 = W`$, $`e_0 = L_0`$), which embeds smoothly by a rank-2 homotopy inside a small ball of radius $`\rho`$ around the central ring of the $`H = +1`$ Hopf map at scale $`\lambda = 2/k`$ without altering $`H = +1`$ or the closedness of surrounding fibres. Tracking fixed colours $`\theta(t, X(t, \vartheta)) = \vartheta`$ ($`v = X_t = -\theta_t/\theta_x`$) gives $`\int_{X_1}^{X_2} L\,dx = k(\sin\vartheta_2 - \sin\vartheta_1) = \mathrm{const}`$ and the exact moving-colour energy balance

```math
\mathcal{E}_{12} = \int_{X_1}^{X_2} (e - L)\,dx, \qquad \dot{\mathcal{E}}_{12} = \mathcal{F}_1 - \mathcal{F}_2, \qquad \mathcal{F} = S - v e = v\!\left(1 - \frac{W}{d}\right).
```

Parametrize the static graph $`(X_0(s), \Theta(s))`$ by arc length $`s`$ ($`s = 0`$ at $`\theta = 0`$, $`T_0 = (b, c) = (1/W, k\cos\Theta/W)`$, $`n = (c, -b)`$, $`\kappa = -b W_\theta/W`$, $`\nu = W'/(2W)`$), introduce normal-graph coordinates $`(x, \theta) = (X_0, \Theta) + u(t, s) n(s)`$, $`\psi = \sqrt{W} u`$, and rescale $`s = \epsilon\xi, t = \epsilon\tau, \psi = \epsilon w`$ ($`r = \xi - \tau, l = \xi + \tau`$). At the symmetry centre $`s = 0`$, $`W_0 = \sqrt{1 + k^2}`$, $`a(0) = 0`$, $`K = a'(0) = k^3/W_0^{9/2} > 0`$, and $`V_0 = V(0) = -k^2(1 + k^2/2)/W_0^4`$. Launch two disjoint smooth compact pulses at $`\tau = -T`$ ($`T > 3 R`$): $`w_{\mathrm{in}} = \alpha_1 F(r) + \alpha_2 G(l)`$ ($`F, G \in C_c^\infty((-R, R))`$), with moments $`f_j = \int r^j F(r)\,dr`$, $`g_j = \int l^j G(l)\,dl`$, $`I_F = \int (F')^2\,dr`$, and $`J_F = \int r (F')^2\,dr`$. For any observable $`\mathcal{O}(\alpha_1, \alpha_2)`$, write $`\Delta\mathcal{O} = \mathcal{O}(\alpha_1, \alpha_2) - \mathcal{O}(\alpha_1, 0) - \mathcal{O}(0, \alpha_2) + \mathcal{O}(0, 0)`$ and denote Taylor coefficients by $`[i j]\mathcal{O}`$.

**Theorem 5.1 (Causal Moving-Colour Energy Transfer and Dual-Channel Density-Readout Sign Reversal at $`k^2 = 2`$ ).**
*Fix $`k > 0`$, $`T > 3 R`$, and compact smooth profiles $`F, G \in C_c^\infty((-R, R))`$. On the scaled horizon $`[-T, T]`$ (which embeds inside the static patch of an open $`H = +1`$ Hopf map for all sufficiently small $`\epsilon > 0`$ with zero outer boundary influence by finite propagation speed $`\le 1`$):*

1. *(Second-order mixed scattering, zero gap remnant, and self-reflected counterwaves.)* At $`\tau = T`$, the leading mixed scattering waves on the right exit ($`\lvert r\rvert \le R`$) and left exit ($`\lvert l\rvert \le R`$) are
   ```math
   w_{11}^{\mathrm{right}} = -\frac{\epsilon^2 K}{4}(r g_0 + g_1) F'(r) + O(\epsilon^4), \qquad w_{11}^{\mathrm{left}} = +\frac{\epsilon^2 K}{4}(l f_0 + f_1) G'(l) + O(\epsilon^4),
   ```
   with **zero** $`O(\epsilon^2)`$ mixed remnant in the gap between exits. Simultaneously, single pulse $`F`$ radiates a counter-propagating self-reflected wave across the left exit:
   ```math
   \partial_l w_{20} = -\frac{\epsilon^2 K}{8}(l I_F + J_F) + O(\epsilon^4), \qquad \partial_r w_{20} = O(\epsilon^4),
   ```
   and symmetrically $`\partial_r w_{02} = +\frac{\epsilon^2 K}{8}(r I_G + J_G) + O(\epsilon^4)`$ on the right exit.
2. *(Exact causal energy transfer across the central colour cut.)* Letting $`E_\pm = \mathcal{E}_\pm/\epsilon`$ denote the normalized excess energies on the right ($`\vartheta > 0`$) and left ($`\vartheta < 0`$) colour halves, exact balance $`\Delta E_+(T) = -\Delta E_-(T) = \epsilon^{-1}\int_{-\epsilon T}^{\epsilon T}\Delta\mathcal{F}(t, 0)\,dt`$ yields
   ```math
   [21] E_+ = -[21] E_- = -\frac{\epsilon^2 K I_F g_0}{4} + O(\epsilon^4), \qquad [12] E_+ = -[12] E_- = -\frac{\epsilon^2 K I_G f_0}{4} + O(\epsilon^4),
   ```
   invariant to $`O(\epsilon^4)`$ under shifting the separating cut inside the empty inter-pulse gap. Flipping the sign of $`G`$ reverses the leading $`[21]`$ transfer when $`I_F g_0\ne 0`$ at identical leading energy of $`G`$; setting $`g_0 = 0`$ (e.g., odd $`G`$) annihilates the leading $`[21]`$ transfer even when $`g_1 \neq 0`$ produces a pure shift in $`w_{11}^{\mathrm{right}}`$.
3. *(Colour-locked logarithmic density readout and sign reversal at $`k^2 = 2`$.)* Measuring the invariant normal-section density change $`Y(t, s_0) = \log(L(t, X(t, \Theta(s_0)))/L_0(\Theta(s_0)))`$ on the right exit $`s_0 = \epsilon(T + r)`$ at an inflection point $`F''(r) = 0, F'(r) \neq 0`$ (eliminating pure-shift contamination) yields the exact two-channel sum of dynamical scattering $`w_{11}`$ and nonlinear coordinate readout $`w_{10} w_{01}`$:
   ```math
   [11] Y = \frac{\epsilon^2 g_0 F'(r)}{4}\left[\frac{K}{b_0 c_0\sqrt{W_0}} + \frac{(b_0^{-2} - 2) V_0}{c_0^2 W_0}\right] + O(\epsilon^4) = \frac{\epsilon^2 g_0 F'(r)}{4}\,\frac{2 - k^2}{2 W_0} + O(\epsilon^4),
   ```
   where $`b_0 = 1/W_0, c_0 = k/W_0`$. At $`k = 1`$, the nonlinear cross-readout term vanishes identically ($`b_0^{-2} - 2 = 0`$), leaving purely dynamical scattering. At $`k^2 = 2`$, the two channels cancel identically in leading order ($`[11] Y = O(\epsilon^4)`$). For $`g_0\ne 0`$, the leading density coefficient changes sign across $`k=\sqrt{2}`$. Since $`I_F>0`$, the transfer coefficient $`[21] E_+`$ is nonzero near that threshold for sufficiently small $`\epsilon>0`$. If $`g_0=0`$, both displayed leading terms vanish.

*Proof outline.* Expanding $`-W(\Theta - b u)\sqrt{(1 - \kappa u)^2(1 - u_t^2) + u_s^2}`$ gives $`\mathcal{L}_2 = \frac{1}{2}(\psi_t^2 - \psi_s^2 - V\psi^2)`$ and $`\mathcal{L}_3 = -a\psi\psi_s^2 - d_3\psi^3`$ with no $`\psi\psi_t^2`$ term by stationarity. Integrating $`-4\partial_r\partial_l w_{11} = \epsilon^2 K\{(r + l)(F' G' + F G'' + F'' G) + 2(F G' + F' G)\} + O(\epsilon^4)`$ yields Part (1). Because the cubic part of $`(e - L) x_s`$ has $`O(\epsilon^2)`$ coefficients, the $`[21]`$ channel pairs $`F'`$ with $`\partial_r w_{11}`$ on the right and $`G'`$ with $`\partial_l w_{20}`$ on the left, giving Part (2). Inverting $`\Theta(s) - b(s) u(s) = \Theta(s_0)`$ to second order and inserting the linear tail $`\partial_\xi w_{01} = \epsilon^2 V_0 g_0/4 + O(\epsilon^4)`$ yields Part (3). Full derivations are archived in `packet_361/PATCH.md`, `WAVES.md`, `TRANSFER.md`, and `READ.md`. $`\square`$

**Theorem 5.2 (Exact Finite-Amplitude Cancellation of Single-Point Density Readout at Nonzero Moving-Cut Energy Transfer, and Exact Inverse-Coordinate Formulation).**

1. *(Exact finite-amplitude cancellation theorem.)* Take odd $`F(r) = r\zeta(r)`$ and even $`G(l) = \zeta(l)`$ with smooth compactly supported even bump $`\zeta \ge 0`$, $`\zeta(0) > 0`$, and evaluate $`Y`$ at $`r = 0`$ on the right exit. At $`\epsilon = 0`$, the scaled normal-graph Lagrangian reduces to $`-W_0\sqrt{1 + (w_\xi^2 - w_\tau^2)/W_0}`$, which has zero quadratic source and cubic right-hand side $`(2 W_0)^{-1}[\partial_\tau(Q_{\mathrm{bi}} w_\tau) - \partial_\xi(Q_{\mathrm{bi}} w_\xi)]`$ ($`Q_{\mathrm{bi}} = w_\xi^2 - w_\tau^2`$). Because $`\int_{-\infty}^\infty G''(l)\,dl = 0`$, the entire $`[21]`$ correction $`w_{21}`$ vanishes on the right exit at $`\epsilon = 0`$, enforcing both $`[21] Y\rvert_{\epsilon = 0} = 0`$ and $`[31] E_+\rvert_{\epsilon = 0} = 0`$. Setting finite input amplitudes $`\alpha_1 = \epsilon^{3/2}`$ and $`\alpha_2 = \pm\epsilon^3`$ yields uniformly near $`k = \sqrt{2}`$:
   ```math
   \frac{\Delta Y}{\epsilon^2 \alpha_1 \alpha_2} = \frac{g_0 F'(0)(2 - k^2)}{8 W_0} + O(\epsilon), \qquad \frac{\Delta E_+}{\epsilon^{7/2} \alpha_1 \alpha_2} = -\frac{K I_F g_0}{4} + O(\sqrt{\epsilon}).
   ```
   By the intermediate value theorem at the simple zero $`k = \sqrt{2}`$, for every sufficiently small $`\epsilon > 0`$ there exists $`k_\epsilon = \sqrt{2} + O(\epsilon)`$ at which the **exact full finite-amplitude mixed density difference** vanishes identically ($`\Delta Y = 0`$), while the **exact full finite-amplitude moving-cut energy transfer** (per unit transverse area, unscaled) is strictly nonzero:
   ```math
   \Delta \mathcal{E}_+ = \pm\epsilon^9\left[-\frac{K(\sqrt{2}) I_F g_0}{4} + O(\sqrt{\epsilon})\right] \neq 0.
   ```
2. *(Independent inverse moving-colour PDE formulation.)* Writing the colour position directly as $`X(t, \Theta(s)) = X_0(s) + \epsilon y(\tau, \xi)`$ ($`p = y_\xi, v = y_\tau, m = W c^2, H = (\log m)_\xi, J = (m b)_\xi/m`$, $`D_i = \sqrt{(b + p)^2 + c^2(1 - v^2)}`$) yields an independent variational PDE system through quadratic order without normal-graph sources,
   ```math
   p_\tau = v_\xi, \qquad v_\tau = p_\xi + H p + b(2 v v_\xi - 2 p p_\xi + H p^2) - \frac{J}{2}(3 p^2 - v^2) + O_3,
   ```
   with exact physical-data transfer $`y = C w + D w w_\xi + E w^2 + O_3`$ (where $`C = (c\sqrt{W})^{-1}`$, $`D = b C^2`$, $`E = \epsilon(-\nu D + \kappa b^2/(2 c^3 W))`$ denote local inverse-coordinate conversion coefficients, distinct from $`C = I_2 + B B^\top`$, $`D = -\det g`$, and total energy $`E`$), exact inverse energy/flux densities $`(e - L) X_s = \frac{m}{2}(p^2 + v^2) - \frac{m b}{2}(p^3 + p v^2) + O_4`$, $`\mathcal{F} = -m p v + \frac{m b}{2}(3 p^2 v - v^3) + O_4`$, and direct density readout $`[11] Y = -p_{11}/b + p_{10} p_{01}/b^2`$.

*Proof outline.* Smooth evenness in $`\epsilon`$ of the rescaled normal-graph coefficients follows from oddness of $`\Theta, \kappa`$ and evenness of $`W`$; differentiating the strictly hyperbolic system on a fixed finite domain of dependence gives uniform finite-order remainders without requiring analyticity, establishing Part (1). Part (2) follows by Legendrian/hodograph inversion of $`\mathcal{L}_0 = 1 - W d`$ with respect to $`x`$ and $`\theta`$. Full derivations are archived in `packet_361/ZERO.md` and `INVERSE.md`. $`\square`$

### 5.2 Tier II — Verified Numerical Certificates (Package 361, Tables 11–13)

All `18` inverse-coordinate jets (`90` evaluations across `h ∈ {-0.002, -0.001, 0.001, 0.002, 0.25}`) and the exact analytical Beta-function integrals $`(I_F, g_0)`$ for the compact profiles $`G(l) = (1 - l^2)_+^{12}`$ and $`F(r) = r(1 - r^2)_+^{12}`$ are independently recomputed from scratch in pure Python stdlib by `verify_paper_xcv.py`, while all `36` moving-colour DOP853 variational PDE runs (`T = 3.25`, cuts $`\xi \in \{-0.5, 0, +0.5\}`$, `n ∈ {24, 48, 72}`) are audited directly against `packet_361/raw/data.json`.

**Table 11.** Exact analytical compact pulse integrals $`I_F = B(\tfrac{1}{2}, 23) - 50 B(\tfrac{3}{2}, 23) + 625 B(\tfrac{5}{2}, 23)`$ and $`g_0 = B(\tfrac{1}{2}, 13)`$ for $`F(r) = r(1 - r^2)_+^{12}`$, $`G(l) = (1 - l^2)_+^{12}`$ (recomputed in pure Python stdlib via `math.gamma`; inverse-coordinate `18`-jet max residuals: exact inverse energy $`\le 8.688 \times 10^{-16}`$, exact inverse power $`\le 9.281 \times 10^{-17}`$, cubic energy expansion $`\le 7.811 \times 10^{-14}`$, cubic power expansion $`\le 1.543 \times 10^{-14}`$).

| $`I_F`$ | Even $`g_0`$ |
|---:|---:|
| `0.2788180778` | `0.4963387024` |

**Table 12.** Fine-grid (`n = 72`) inverse moving-colour PDE summary divided by $`\epsilon^2`$ across $`k \in \{1, \sqrt{2}, 2\}`$ and the odd $`G`$ null control (`packet_361/raw/data.json`; audited max residuals on `n = 72`: clock/density/initial `0`, `48 -> 72` grid refinement $`\le 8.580 \times 10^{-7}`$, three-cut flux-vs-energy balance $`\le 7.028 \times 10^{-9}`$, net energy conservation $`\le 9.880 \times 10^{-13}`$, unscaled outer edge $`\le 1.015 \times 10^{-14}`$, pre-overlap causality $`\le 1.605 \times 10^{-28}`$, leading energy match at $`\epsilon = 0.03`$ $`\le 1.745 \times 10^{-5}`$, leading density match at $`\epsilon = 0.03`$ $`\le 1.108 \times 10^{-3}`$). Note the $`O(\epsilon^2)`$ decay (`0.009187 -> 0.002395 -> 0.000604`) of $`[11] Y/\epsilon^2`$ at $`k = \sqrt{2}`$ while $`[21] E_+/\epsilon^2 \approx -0.008244`$ stays strictly nonzero.

| Case $`k`$ | $`\epsilon`$ | $`[21] E_+/\epsilon^2`$ | Limit $`E`$ | $`[11] Y/\epsilon^2`$ | Limit $`Y`$ | Three-cut span | Peak $`\lvert\mathcal{F}\rvert/\epsilon^2`$ | Edge max |
|:---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `0.12` | `-0.007055793233` | `-0.007273133985` | `0.04745907146` | `0.04387055777` | `2.384e-07` | `54.6537653` | `4.021e-15` |
| `1` | `0.06` | `-0.007220472495` | `-0.007273133985` | `0.04487821033` | `0.04387055777` | `1.143e-08` | `217.1789101` | `6.424e-15` |
| `1` | `0.03` | `-0.007260073652` | `-0.007273133985` | `0.04412904842` | `0.04387055777` | `1.829e-09` | `867.263093` | `1.015e-14` |
| `1.414213562` | `0.12` | `-0.007963909951` | `-0.008261544544` | `0.009186737712` | `0` | `4.518e-07` | `34.99249042` | `3.647e-15` |
| `1.414213562` | `0.06` | `-0.008190862533` | `-0.008261544544` | `0.002395481596` | `0` | `1.902e-08` | `138.8351788` | `4.661e-15` |
| `1.414213562` | `0.03` | `-0.008244101362` | `-0.008261544544` | `0.0006040269632` | `0` | `1.599e-09` | `554.2015611` | `2.572e-15` |
| `2` | `0.12` | `-0.007110037078` | `-0.007403661523` | `-0.03761121416` | `-0.05549235392` | `5.440e-07` | `21.80582701` | `2.985e-15` |
| `2` | `0.06` | `-0.007335314225` | `-0.007403661523` | `-0.05105387707` | `-0.05549235392` | `2.072e-08` | `86.42922965` | `1.998e-15` |
| `2` | `0.03` | `-0.007386875105` | `-0.007403661523` | `-0.05438531604` | `-0.05549235392` | `1.449e-09` | `344.9251047` | `5.431e-15` |
| `odd` | `0.12` | `2.298e-06` | `0` | `-1.972e-05` | `0` | `1.488e-08` | `58.37459648` | `3.424e-15` |
| `odd` | `0.06` | `5.871e-07` | `0` | `-3.907e-06` | `0` | `2.437e-09` | `233.56183` | `2.159e-15` |
| `odd` | `0.03` | `1.475e-07` | `0` | `-9.124e-07` | `0` | `8.046e-09` | `934.308964` | `1.015e-14` |

**Table 13.** Full `36`-run moving-colour inverse-coordinate grid convergence (`n ∈ {24, 48, 72}`, all responses divided by $`\epsilon^2`$) exposing the coarse-grid (`n = 24`) false-positive flux trap in the odd $`G`$ null control (`0.002640` at `n = 24, ε = 0.03` vs. `1.545e-07` at `n = 72`, where the three-cut balance residual falls from `2.640e-03` to `7.027e-09`) (`packet_361/raw/data.json`).

| Case $`k`$ | $`\epsilon`$ | $`n`$ | Central flux $`/\epsilon^2`$ | $`[21] E_-/\epsilon^2`$ | $`[21] E_+/\epsilon^2`$ | $`[11] Y/\epsilon^2`$ | Three-cut residual |
|:---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `0.12` | `24` | `-0.007055059333` | `0.007055793128` | `-0.00705580576` | `0.04746514119` | `2.505e-05` |
| `1` | `0.12` | `48` | `-0.007055792977` | `0.007055793233` | `-0.007055793236` | `0.04745907107` | `7.079e-09` |
| `1` | `0.12` | `72` | `-0.007055793231` | `0.007055793233` | `-0.007055793233` | `0.04745907146` | `5.564e-11` |
| `1` | `0.06` | `24` | `-0.007219690978` | `0.007220472407` | `-0.007220484717` | `0.04487830919` | `1.000e-04` |
| `1` | `0.06` | `48` | `-0.007220472159` | `0.007220472495` | `-0.007220472498` | `0.04487820698` | `2.824e-08` |
| `1` | `0.06` | `72` | `-0.007220472491` | `0.007220472495` | `-0.007220472495` | `0.04487821033` | `2.218e-10` |
| `1` | `0.03` | `24` | `-0.007259120809` | `0.007260073559` | `-0.007260086388` | `0.04410651965` | `3.999e-04` |
| `1` | `0.03` | `48` | `-0.007260073005` | `0.007260073651` | `-0.007260073655` | `0.04412903362` | `1.129e-07` |
| `1` | `0.03` | `72` | `-0.007260073639` | `0.007260073651` | `-0.007260073652` | `0.04412904842` | `8.875e-10` |
| `1.414213562` | `0.12` | `24` | `-0.007963350041` | `0.007963909859` | `-0.007963919784` | `0.00919130671` | `1.602e-05` |
| `1.414213562` | `0.12` | `48` | `-0.007963909757` | `0.007963909951` | `-0.007963909953` | `0.009186737608` | `4.528e-09` |
| `1.414213562` | `0.12` | `72` | `-0.007963909949` | `0.007963909951` | `-0.007963909951` | `0.009186737712` | `3.554e-11` |
| `1.414213562` | `0.06` | `24` | `-0.008190276614` | `0.008190862466` | `-0.008190871975` | `0.002395891107` | `6.392e-05` |
| `1.414213562` | `0.06` | `48` | `-0.008190862291` | `0.008190862534` | `-0.008190862536` | `0.002395479769` | `1.805e-08` |
| `1.414213562` | `0.06` | `72` | `-0.00819086253` | `0.008190862533` | `-0.008190862533` | `0.002395481596` | `1.418e-10` |
| `1.414213562` | `0.03` | `24` | `-0.008243407089` | `0.008244101296` | `-0.008244111084` | `0.0005889590397` | `2.555e-04` |
| `1.414213562` | `0.03` | `48` | `-0.008244100923` | `0.008244101362` | `-0.008244101365` | `0.0006040190888` | `7.214e-08` |
| `1.414213562` | `0.03` | `72` | `-0.008244101354` | `0.008244101362` | `-0.008244101362` | `0.0006040269632` | `5.667e-10` |
| `2` | `0.12` | `24` | `-0.007109657483` | `0.007110037008` | `-0.007110043908` | `-0.03760808835` | `9.975e-06` |
| `2` | `0.12` | `48` | `-0.007110036947` | `0.007110037078` | `-0.007110037079` | `-0.03761121416` | `2.821e-09` |
| `2` | `0.12` | `72` | `-0.007110037076` | `0.007110037078` | `-0.007110037078` | `-0.03761121416` | `2.214e-11` |
| `2` | `0.06` | `24` | `-0.007334921781` | `0.007335314179` | `-0.007335320703` | `-0.0510539879` | `3.978e-05` |
| `2` | `0.06` | `48` | `-0.007335314066` | `0.007335314225` | `-0.007335314227` | `-0.05105387814` | `1.124e-08` |
| `2` | `0.06` | `72` | `-0.007335314223` | `0.007335314225` | `-0.007335314225` | `-0.05105387707` | `8.820e-11` |
| `2` | `0.03` | `24` | `-0.007386416012` | `0.00738687506` | `-0.007386881729` | `-0.05439748898` | `1.590e-04` |
| `2` | `0.03` | `48` | `-0.007386874821` | `0.007386875104` | `-0.007386875106` | `-0.05438532127` | `4.490e-08` |
| `2` | `0.03` | `72` | `-0.007386875099` | `0.007386875104` | `-0.007386875105` | `-0.05438531604` | `3.528e-10` |
| `odd` | `0.12` | `24` | `0.0001670196213` | `-2.298e-06` | `2.304e-06` | `-9.274e-06` | `1.647e-04` |
| `odd` | `0.12` | `48` | `2.352e-06` | `-2.298e-06` | `2.298e-06` | `-1.972e-05` | `5.396e-08` |
| `odd` | `0.12` | `72` | `2.299e-06` | `-2.298e-06` | `2.298e-06` | `-1.972e-05` | `4.384e-10` |
| `odd` | `0.06` | `24` | `0.0006603527175` | `-5.871e-07` | `6.118e-07` | `3.958e-05` | `6.598e-04` |
| `odd` | `0.06` | `48` | `8.032e-07` | `-5.871e-07` | `5.871e-07` | `-3.903e-06` | `2.162e-07` |
| `odd` | `0.06` | `72` | `5.888e-07` | `-5.871e-07` | `5.871e-07` | `-3.907e-06` | `1.756e-09` |
| `odd` | `0.03` | `24` | `0.002640090264` | `-1.475e-07` | `2.487e-07` | `0.0001747556033` | `2.640e-03` |
| `odd` | `0.03` | `48` | `1.012e-06` | `-1.475e-07` | `1.475e-07` | `-8.941e-07` | `8.650e-07` |
| `odd` | `0.03` | `72` | `1.545e-07` | `-1.475e-07` | `1.475e-07` | `-9.124e-07` | `7.027e-09` |

---

## 6. Tier III — Explicit Exclusions and `OPEN` Ledger

### 6.1 Ruled-Out Interpretations (`REJECTED` Summary Across Packages 358–361)

1. **Package 358 (transcribed faithfully from omitted `packet_358/REJECTED.md`, pure-PDE items only):**
   - *Colour-share shifts do not imply spatial energy exchange:* Theorem 2.2(2) exhibits repeated $`O(3)`$-invariant colour shifts across an empty separating gap with identically zero spatial work/traction transfer.
   - *A loaded colour region of positive solid angle at $`H \neq 0`$ cannot empty at fixed $`E`$ without raising the peak area density $`L_*`$:* ruled out by Theorem 2.1(2) (no such floor applies to a single exact fibre curve).
   - *Negative mean curvature of $`I(t)`$ alone does not force $`I(t) < I(0)`$:* the initial slope $`I'(0)`$ enters, and even contraction does not prove subsequent re-expansion or blow-up.
   - *Ablation of one spatial part breaking near-constant size does not prove mutual force:* in Theorem 2.2(2) deleting either component destroys the cancellation of two independent stress traces even when spatial exchange is identically zero; causal interaction requires overlapping light cones and Theorem 2.1(3) cut balances.
   - *A change in the modulus of a single spatial harmonic does not establish energy capture:* a superposition of counter-propagating linear waves already modulates the harmonic modulus.
2. **Package 359 (`packet_359/REJECTED.md`):**
   - *Hopf invariant conservation does not fix fibre size:* Theorem 3.1 produces opposite radius and length accelerations on the same connected $`H = +1`$ map.
   - *Knowledge of $`e`$ and global momentum does not determine initial fibre motion:* local $`S`$ varies with $`q`$ (and full $`(N, S)`$ at rank 2 does recover $`\Pi`$, so Cauchy determinism is preserved).
   - *Length growth does not imply fibre separation or decompression:* Table 6 displays $`R_\chi'' < 0 < M_\chi''`$ at $`q_{\mathrm{mid}}`$, and Theorem 3.1(3) forces concentration growth $`Z_\chi'' > 0`$ even on the expanding branch.
   - *Large initial acceleration does not imply large finite displacement:* velocity gradients grow with $`\lvert q\rvert`$ at fixed $`e`$, and no uniform in $`q`$ lifespan is proved.
   - *Threshold numbers $`q_R, q_M`$ are preparation-specific, not universal:* reflecting the disk across $`z = 0`$ reverses the sign of $`A_w`$.
   - *The sign reversal is not a gauge artefact of a linking potential:* $`R_\chi, M_\chi`$ directly measure closed preimages without any auxiliary vector potential $`A`$.
3. **Package 360 (`packet_360/REJECTED.md`):**
   - *Decrease of $`Z_\chi = \int \chi L^2\,dx`$ alone does not prove rarefaction:* when $`0 < 2\lvert\sigma\rvert\gamma^2 < b`$, $`Z_\chi'' < 0`$ occurs while both $`d_\pm'' > 0`$ (Tables 9–10).
   - *Rarefaction in a narrow core does not imply rarefaction of a broader bundle:* Theorem 4.2(2) proves non-commuting limits and opposite signs in nested caps on a single solution.
   - *Reversing the sign of the entire velocity does not reverse core compression:* the $`L = 1`$ threshold law is even in $`A`$; reversal requires changing the sign of $`\det A`$ (rotation vs. shear).
   - *Deformations at $`L = 1`$ do not keep density constant:* only the relative increment $`\Delta\mathcal{D}^2\log L`$ vanishes; at $`\lambda = 2`$, $`L''/L = +1/4`$.
   - *Compared torus states do not share the full pointwise stress-energy tensor:* they share $`e, \mathrm{tr}\,T, \lvert S\rvert`$, while the direction of $`S`$ differs (preserving Cauchy uniqueness).
   - *No long-time confinement mechanism is claimed:* all dynamic bounds here are strictly local in time.
4. **Package 361 (`packet_361/REJECTED.md`):**
   - *Peak displacement does not prove energy transfer:* when $`g_0 = 0, g_1 \neq 0`$, $`w_{11}^{\mathrm{right}}`$ shifts the pulse while leading $`[21] E_+ = 0`$.
   - *Monitoring peak $`S`$ or a coarse-grid flux integral is insufficient:* moving colour boundaries add $`-v e`$ of the same order, and Table 13 (`n = 24`, odd $`G`$) exhibits a large false-positive flux integral despite negligible energy change; both sides of the balance and grid refinement are required.
   - *Visible $`Y`$ variation is not purely dynamical interaction, nor does $`\Delta Y = 0`$ exclude transfer:* Theorem 5.1(3) includes a nonlinear cross-readout term, and Theorem 5.2(1) achieves exact $`\Delta Y = 0`$ at strictly nonzero $`\Delta\mathcal{E}_+`$.
   - *No independent bound remnant is created in the gap at leading order:* $`w_{11}`$ vanishes identically between exits at $`O(\epsilon^2)`$.
   - *The numerical runs solve variational amplitude equations, not direct full finite-amplitude $`\epsilon^9`$ evolution:* Theorem 5.2(1) is an analytical existence proof.
   - *Global self-assembly and persistence of the static support are not proved:* the static patch is prepared locally inside the smooth $`H = +1`$ map and holds only before exterior returns arrive.

### 6.2 Structured `OPEN` Ledger (Table 14)

Note on provenance: `packet_359/OPEN.md`, `packet_360/OPEN.md`, and `packet_361/OPEN.md` are bundled verbatim in `PAPER_XCV_PRIMARY_INPUTS.zip`. Because `packet_358/OPEN.md` contains a single reference to an external numerical archive in item 3, it is omitted from the curated ZIP (itemized in `manifest.json`), and its three pure-PDE open questions are transcribed faithfully below and cross-indexed to their bundled verbatim derivation files in `packet_358/`.

**Table 14.** Complete `OPEN` problem ledger across Packages `358–361` (`13` items; every listed archive path resolves to a verbatim member of `PAPER_XCV_PRIMARY_INPUTS.zip`).

| ID | Package | Bundled Archive Path | Open Mathematical Problem | Status |
|---|---:|---|---|---|
| `OPEN-358.1` | 358 | `packet_358/CUT.md` | At fixed $`E`$, initial $`I`$, and $`H = 1`$, can a connected region remain long-lived specifically through repeated causal exchange after light-cone overlap (measured via spatial cut balances, sharp envelope sides, exterior flux, and response delay)? | `OPEN` |
| `OPEN-358.2` | 358 | `packet_358/SIZE.md` | Does a strict gap open in the sharp contraction-vs-exchange envelope under fixed initial radius and peak area density $`L_*`$ constraints over many returns, where saturation requires simultaneously small $`\mathrm{tr}\,G - 2 L`$, aligned $`K/b`$, and colour-visible transfer? | `OPEN` |
| `OPEN-358.3` | 358 | `packet_358/FLOOR.md` | How do the colour-measure floor, exchange rate, and contraction envelope generalize on a rotating background or in a moving spatial subdomain retaining only part of the work (requiring subtracted charge flux, traction, and multi-branch fibre tracking through critical values)? | `OPEN` |
| `OPEN-359.1` | 359 | `packet_359/OPEN.md` | What actual finite displacement is attained before turnaround or loss of regularity in the opposite-sign $`\pm q_*`$ pair (including the possible $`t = \tau/\lvert q\rvert`$ scaling where radius changes by $`O(1/\lvert q\rvert)`$ and concentration by $`O(1)`$)? | `OPEN` |
| `OPEN-359.2` | 359 | `packet_359/OPEN.md` | After initial expansion or contraction of the linked cap fibres, does the bundle return in radius and energy distribution while preserving fibre rank and connectedness across moving colour and exterior boundaries? | `OPEN` |
| `OPEN-359.3` | 359 | `packet_359/OPEN.md` | Can opposite initial fibre-acceleration signs be realized in an arbitrary nontrivial topological sector without a chosen symmetry axis and under a uniform bound on initial velocity gradients? | `OPEN` |
| `OPEN-360.1` | 360 | `packet_360/OPEN.md` | For the $`(J, F)`$ torus pair at $`\lambda = 4, \gamma = 1`$ as $`s_0 \downarrow 0`$, how does the turnaround/regularity horizon scale relative to transverse width $`\lambda\sqrt{s_0}`$, and does the relative density contrast persist at fixed $`\epsilon/s_0`$ or fixed $`\epsilon`$? | `OPEN` |
| `OPEN-360.2` | 360 | `packet_360/OPEN.md` | At the universal cancellation slice $`L = 1`$ (where $`\Delta\mathcal{D}^2\log L = 0`$ for traceless $`A`$), what is the first nonvanishing finite-width or higher-time-order correction distinguishing rotation from shear (including anisotropic cross-sections)? | `OPEN` |
| `OPEN-360.3` | 360 | `packet_360/OPEN.md` | In the four-sign preparation with disjoint inner torus and outer disk, what work and traction transfer occur across separating surfaces once their domains of influence overlap, and can mutual support yield sustained confinement? | `OPEN` |
| `OPEN-361.1` | 361 | `packet_361/OPEN.md` | Does a reverse transfer phase occur after the first causal pass in the moving-colour collision setup when tracked over longer horizons with larger exact static support and subtracted one-way single-pulse tails? | `OPEN` |
| `OPEN-361.2` | 361 | `packet_361/OPEN.md` | When both leading moments vanish ($`g_0 = g_1 = 0`$), removing both leading shift and leading $`[21]`$ transfer/$`[11]`$ density response, what is the first surviving higher-moment or higher-amplitude-order causal effect? | `OPEN` |
| `OPEN-361.3` | 361 | `packet_361/OPEN.md` | Does causal energy transfer persist at the level of entire closed linked fibres once $`z`$-invariance is relaxed and perturbations return from the exterior of the global $`H = +1`$ Hopf map? | `OPEN` |
| `OPEN-361.4` | 361 | `packet_361/OPEN.md` | At finite wave amplitudes and finite patch widths $`\epsilon`$, what is the quantitative domain of validity in $`\epsilon`$ of the exact cancellation curve $`k_\epsilon = \sqrt{2} + O(\epsilon)`$ when single-point $`Y`$, cap-averaged $`Y`$, side energies, and moving-cut flux are measured together? | `OPEN` |

---
