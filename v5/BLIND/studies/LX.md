# Study LX

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Doubled-Torus Geometry, Notation Disambiguation, and Verification Architecture

All variational, topological, spectral, and computer-assisted results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$) in the quiet uniform vacuum ($`a = 0, b_{\mathrm{vac}} = 1`$):

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(1)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha} = (1 - 2\beta)\sqrt{D} + \beta D, \qquad N(t_{\mathrm{phys}}, x) \in S^2 \subset \mathbb{R}^3,
```

with dimensionless parameters

```math
\alpha \ge 0, \qquad \beta = \frac{\alpha}{1 + 2\alpha} \in \Bigl[0, \frac{1}{2}\Bigr), \qquad h = \sqrt{\beta} \in \Bigl[0, \frac{1}{\sqrt{2}}\Bigr).
```

For static three-dimensional columns $`N : X \times \mathbb{R}_z \to S^2`$ (or transverse slices $`N : X \to S^2`$) with $`D_3 = 1 + \lvert dN\rvert^2 + \sum_{i < j} F_{ij}^2`$, $`F_{ij} = N \cdot (N_i \times N_j)`$, and $`j = F_{xy} = N \cdot (N_x \times N_y)`$, the fixed transverse domain throughout Packages **218–221** is the doubled Eisenstein triangular 2-torus

```math
X = \mathbb{C}/(2, \tau), \qquad \tau = \frac{1}{2} + i b_\tau, \qquad b_\tau = \frac{\sqrt{3}}{2}, \qquad \lvert X\rvert = 2 b_\tau = \sqrt{3}, \qquad w = x + i y = 2 X_1 + \tau X_2,
```

carrying topological degree $`d = (4\pi)^{-1}\int_X j\,dX = +4`$. The repeated primitive tetrahedral holomorphic background $`N_0`$ (represented by the even theta-section pair $`E = (f_0, f_2)`$) has integrated squared area density $`G_0 = G(N_0) = \int_X j_0^2\,dX \approx 1771.77007169`$ (twice the primitive-cell integral $`885.885036`$ of Paper LIX) and exact continued small-$`\beta`$ stationary orbit $`\mathcal{O}_{\beta, t}`$ with per-slice work $`w_{\beta, t} = 4\pi d + \rho G_0 + O(\rho^2)`$ ($`t_{\mathrm{sc}} = S^{-2}`$, $`\rho = \beta t_{\mathrm{sc}}`$). Along the slow axial coordinate $`Z = s = h z`$, the leading slow functional on the space $`\mathcal{M}`$ of degree-4 holomorphic maps $`p : X \to S^2`$ is

```math
\mathcal{A}[p] = \int_{\mathbb{R}} \left(\frac{1}{2}\|p_s\|_{L^2(X)}^2 + G(p) - G_0\right) ds, \qquad W_{\mathrm{pot}}(p) = G(p) - G_0 \ge 0.
```

**Explicit Notation Disambiguation Across Packages 218–221:** Because compact symbols recur in distinct roles across the four source packages, local meanings are explicitly disambiguated throughout this monograph:
- $`X = \mathbb{C}/(2, \tau)`$ is the doubled triangular 2-torus, whereas $`X_0 = \bigl(\begin{smallmatrix} 0 & 1 \\ 1 & 0 \end{smallmatrix}\bigr)`$, $`Z_0 = \mathrm{diag}(1, -1)`$, and $`Y_0 = i X_0 Z_0`$ denote the $`2 \times 2`$ Pauli matrices; $`L_{\mathrm{rot}} = (1 + i X_0)/\sqrt{2}`$.
- $`t_{\mathrm{sc}} = S^{-2}`$ denotes the diagnostic inverse-area scale in Section 2, whereas $`t \in [0, \pi/2]`$ denotes the holomorphic arc parameter in Sections 3–5 and $`t_{\mathrm{phys}}`$ denotes physical time.
- $`R_{\mathrm{rk}}`$ (rank excess), $`R_{\mathrm{res}}`$ (homogeneous resultant), $`R \in SO(3)`$ (target rotation), and $`R_{\mathrm{Ric}}`$ (Riccati boundary matrix) are kept strictly distinct, as are $`W_{\mathrm{slice}}`$ (3D/2D static slice work), $`W_i`$ (Weyl–Heisenberg matrix basis), and $`W_{\mathrm{pot}} = G - G_0`$ (slow-action potential).
- $`A, B`$ denote the two odd relative transition classes and explicit arcs in Sections 3–5 (whereas $`A_{\mathrm{du}}, B_{\mathrm{du}}`$ denote the dual pairing and positive quadratic form in Section 2, and $`M_{\mathrm{jac}}, B_{\mathrm{jac}}, C_{\mathrm{jac}}`$ denote the assembled Jacobi matrices in Section 5).
- $`y_{\mathrm{orb}}`$ denotes the orbit loop over $`(0, 1)`$ in Section 3, whereas $`y`$ denotes the odd type-1 infimum ($`u, v, x, y`$).

Throughout this monograph:
- **Tier I (Continuum & Computer-Assisted Theorems):** Exact algebraic identities, integer/rational positivity certificates, finite-$`\beta`$ compactness lifts, double-coset homotopy classifications, moving-axis/convex-hull obstructions, binary64 interval zero-Morse-index certification, and nonlinear relaxed tail-interaction theorems derived strictly from the unmodified action with complete hypotheses.
- **Tier II (Verified Certificates, Tables 1–8):** Every numeric token across every row, column, caption, and note of Tables 1–8 is sign-sensitively bound by `verify_paper_lx.py` directly against the 22 verbatim primary JSON certificates inside `PAPER_LX_PRIMARY_INPUTS.zip`, with strict outward-only rounding (`floor` on lower bounds, `ceil` on upper bounds) on all certified interval enclosures and `—` for non-applicable cells. *(Note on curated provenance: internal cross-check notes `packet_218/FREEZE.md`, `packet_220/COMPARE.md`, `packet_220/README.md`, and local-path `REPRO.md` files are omitted from `PAPER_LX_PRIMARY_INPUTS.zip` solely for internal-path and privacy hygiene, while every independently derived theorem — including the self-contained convex-hull six-pair theorem and four-pair midpoint realization underlying `packet_220/raw/pairs.json` — is proved completely from scratch inside this monograph and re-verified directly against the verbatim primary JSONs by `verify_paper_lx.py`.)*
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 9):** Every rejected probe, falsified numerical control, and remaining open PDE/variational problem across Packages 218–221 is itemized explicitly with verified `packet_218..221/` archive provenance.

---

<a id="p218"></a>
## 2. Global Degree-Four Minimum on the Doubled Triangular Cell and Open-Column Limit (Package 218)

### Tier I — Exact Continuum and Computer-Assisted Results

**Theorem 2.1 (Global Degree-Four Holomorphic Minimum $`G(N) \ge G(N_0)`$, Rank-Two Cubic Identity, and Exact Integer-Arithmetic Dual Sum-of-Squares Certificate).**
*Fix the doubled Eisenstein triangular torus $`X = \mathbb{C}/(2, \tau)`$ ($`\tau = \tfrac{1}{2} + i b_\tau`$, $`b_\tau = \sqrt{3}/2`$, Cartesian coordinates $`x, y`$, area $`\lvert X\rvert = 2 b_\tau = \sqrt{3}`$) and consider **all** smooth holomorphic maps $`N : X \to S^2`$ of topological degree $`d = +4`$ (including non-repeating maps and unequal row norms; periods and area are held fixed):*
1. *(Rank-two matrix parameterization and exact Fourier series.) After a transverse torus translation aligning the sum of four divisor zeros to the reference degree-4 holomorphic line bundle (unique up to common-zero-free pairs of sections), every holomorphic degree-4 map is written as $`C f`$ with $`C \in \mathbb{C}^{2 \times 4}`$ and theta-section basis*

```math
f_j(w) = \sum_{k \equiv j \pmod 4} e^{i\pi \tau k^2 / 8 + i\pi k w}, \qquad w = x + i y = 2 X_1 + \tau X_2, \qquad j \in \{0, 1, 2, 3\}.
```

   *Setting $`Y = 4 C^{\mathsf{T}} \bar C / \mathrm{tr}(C^{\mathsf{T}} \bar C)`$ produces a Hermitian positive-semidefinite $`4 \times 4`$ matrix of trace $`4`$ and rank $`2`$. In the unitary, trace-orthogonal Weyl–Heisenberg basis $`(W_i)_{\ell, \ell - a} = e^{-i\pi b'(\ell - a/2)/2}`$ indexed by $`i = (a, b') \in \mathbb{Z}_4^2`$ (numbered $`4 a + b' \in \{0, \dots, 15\}`$, $`W_i^* = W_{-i}`$), expanding $`Y = \sum_{i} r_i W_i`$ gives $`r_i = \tfrac{1}{4}\sum_{\ell=0}^3 Y_{\ell, \ell - a} e^{i\pi b'(\ell - a/2)/2}`$ with $`r_0 = 1`$, $`r_{-i} = \bar r_i`$, $`\lvert r_i\rvert \le 1`$, and real $`r_2 \in [0, 1]`$ (after a $`\tau/4`$ cyclic shift of sections fixing $`r_2 \ge 0`$). Choosing representative $`p_i = (a, b') \in \{0, 1, 2, 3\}^2`$ on the smaller of $`\{i, -i\}`$ and $`-p_{-i}`$ on the larger, the weighted squared spinor norm $`H`$ (weight $`e^{-4\pi b_\tau X_2^2}`$, normalized to torus mean $`1`$) has exact Fourier coefficients ($`k = (m, n)`$, $`\xi_k = (m - n, \sqrt{3}\,n)`$, $`q_k = \lvert\xi_k\rvert^2`$)*

```math
H_k = w_k r_{[k]}, \qquad w_k = (-1)^{(m n - a b')/4} e^{-\pi\sqrt{3}\,q_k / 24}, \qquad (a, b') = p_{[k]}.
```

   *With scaled derivative $`\partial`$ (symbol $`i\xi_k`$) and $`L = \partial^*\partial`$ (symbol $`q_k`$; physical $`-\Delta`$ has symbol $`(4\pi^2/3) q_k`$), direct differentiation of $`\log H`$ gives the exact area density and squared-area functional*

```math
j = \frac{8\pi}{b_\tau} - \frac{4\pi^2}{3} L\log H, \qquad G(N) = \int_X j^2\,dX = 2 b_\tau\left[\left(\frac{8\pi}{b_\tau}\right)^2 + \left(\frac{4\pi^2}{3}\right)^2 \mathcal{F}\right], \qquad \mathcal{F} = \bigl\langle\lvert L\log H\rvert^2\bigr\rangle,
```

   *where $`\langle\cdot\rangle`$ is the unit-measure torus average and the repeated background $`N_0`$ ($`(f_0, f_2)`$) has $`r_0 = r_2 = 1`$ with all other $`r_i = 0`$ ($`H_*, \mathcal{F}_* \approx 1.04362126, G_0 \approx 1771.77007169`$). Every admissible rank-two matrix satisfies the exact scalar positivity and cubic matrix identity*

```math
R_{\mathrm{rk}} = \sum_{i \neq 0}\lvert r_i\rvert^2 - 1 = \frac{1}{4}\mathrm{tr}(Y^2) - 2 \ge 0, \qquad Y^3 - 4 Y^2 + \Bigl(8 - 2\sum_i \lvert r_i\rvert^2\Bigr) Y = 0,
```

   *whose Weyl–Heisenberg coefficients $`E_i`$ vanish identically (and whose Hermitian conjugation pairing allows replacing $`E_i`$ by $`\Re E_i`$ before multiplying by $`r_{-i+s}`$, $`s \in \{0, 2\}`$).*
2. *(Dual quartic reduction and exact integer-arithmetic sum-of-squares proof.) For any real test vector field $`T`$ with Fourier coefficients $`i T_k`$ ($`T_{-k} = -\bar T_k`$, linear in $`r`$), define $`A_{\mathrm{du}} = \langle T \cdot \partial H\rangle = \sum_k (T_k \cdot \xi_k) H_{-k}`$ and $`K_k = (\xi_k / q_k) \cdot \sum_l T_l H_{k - l}`$ ($`k \neq 0`$). The exact identity $`\partial H = H\,\partial\log H`$ yields $`A_{\mathrm{du}} = \sum_{k \neq 0} K_k \overline{(L\log H)_k}`$, hence $`A_{\mathrm{du}}^2 \le \mathcal{F} \sum_{k \neq 0}\lvert K_k\rvert^2`$ without expanding $`\log H`$ of an unknown map. Therefore, for any strictly positive quadratic form $`B_{\mathrm{du}} = \sum_i b_i \lvert r_i\rvert^2`$ (ruling out $`K = 0`$), the quartic inequality*

```math
\mathcal{P} = 2 A_{\mathrm{du}} B_{\mathrm{du}} - B_{\mathrm{du}}^2 - \mathcal{F}_* \sum_{k \neq 0}\lvert K_k\rvert^2 \ge 0
```

   *implies $`\mathcal{F} \ge \mathcal{F}_*`$, saturating identically at $`N_0`$ with $`T_* = \partial L\log H_* / (H_* \mathcal{F}_*)`$ and $`B_{\mathrm{du}} = 1`$. Partitioning $`[0, 1]`$ into two overlapping closed regions — **outer** ($`0 \le r_2 \le 1/2`$, diagonal frequency blocks, $`C_1 = (\tfrac{1}{4} - r_2^2)\sum a_i\lvert r_i\rvert^2`$) and **near/mix** ($`1/2 \le r_2 \le 1`$, mixing characters $`g`$ with $`g + 2`$, exact $`T_*`$ anchor on $`[k] \in \{0, 2\}`$, $`b_0 = 1 - b_2`$, $`C_1 = (1 - r_2^2)\sum b'_i\lvert r_i\rvert^2 + (r_2 - \tfrac{1}{2})[a_0(1 - r_2)^2 + \sum_{i \neq 0, 2} a_i\lvert r_i\rvert^2]`$) — and subtracting $`D_{\mathrm{rank}} = \sum_i \Re[(h_i r_{-i} + h'_i r_{2-i}) E_i] = 0`$, $`C_{\mathrm{con}} = R_{\mathrm{rk}}\sum l_i\lvert r_i\rvert^2 + C_1 \ge 0`$, and the symmetry-grouped rational Gram squares $`\sum_g m_g Z_g^* Q_g Z_g`$, exact integer arithmetic at denominator $`D_{\mathrm{int}} = 10^{40}`$ ($`Q = 288, N = 24`$, cross-checked at $`Q = 144, N = 20`$) with exact Bareiss leading-minor positivity of $`Q_g - \gamma I > 0`$ certifies (`raw/proof.json`, `raw/outer.json`, `raw/mix.json`, `ERROR.md`):*
   - *Outer ($`0 \le r_2 \le 1/2`$): $`\gamma = 0.002`$, finite polynomial residual $`\ell^1`$-norm $`1.582126 \times 10^{-12}`$, infinite-series/rounding error $`< 2 \times 10^{-5}`$ (total $`< 0.001`$), giving $`\mathcal{P} \ge 0.002 - 0.001 = 0.001`$ everywhere on $`0 \le r_2 \le 1/2`$.*
   - *Near ($`1/2 \le r_2 \le 1`$): $`\gamma = 0.040`$, finite polynomial residual $`\ell^1`$-norm $`1.358307 \times 10^{-7}`$, total error $`< 0.001`$, exact cancellation on $`r_0 = r_2 = 1`$ yielding $`\lvert\mathcal{R}\rvert \le 0.004 s_0`$ ($`s_0 = \sum_{i \notin \{0, 2\}} \lvert r_i\rvert^2`$, $`1 - r_2 \le s_0`$), giving $`\mathcal{P} \ge (0.04 - 0.004) s_0 > 0.03 s_0`$ everywhere on $`1/2 \le r_2 \le 1`$.*
3. *(Uniqueness on the orbit, quadratic normal gap, and boundary exclusion.) Equality $`G(N) = G(N_0)`$ forces $`s_0 = 0`$ and (from $`R_{\mathrm{rk}} \ge 0, r_2 \ge 0`$) $`r_2 = 1`$, i.e. $`Y = \mathrm{diag}(2, 0, 2, 0)`$, returning uniquely to the translation and $`SO(3)`$-rotation orbit $`\mathcal{O}_0 = K`$ of $`N_0`$ with a strict quadratic normal gap transverse to the 5-dimensional symmetry orbit. Along any holomorphic sequence with bounded $`G`$, $`\int_X \lvert dN\rvert^4 = 4 G`$ yields Morrey uniform convergence preserving degree $`4`$, so any boundary degeneration toward a common zero or rank loss sends $`G \to \infty`$ (cannot hide a cheaper boundary competitor).*

**Theorem 2.2 (Global Finite-$`\beta`$ and Uniform Scale-Separation Coercivity Without Tube Restriction, and Existence of the Open-Column Limiting Coefficient $`\mu`$).**
*On the same fixed doubled torus $`X = \mathbb{C}/(2, \tau)`$ ($`d = +4`$, no lattice-matrix variation within a comparison), introduce the diagnostic transverse length scale $`S`$ via $`t_{\mathrm{sc}} = S^{-2} \in (0, T]`$ ($`T < \infty`$), $`\beta = \alpha/(1 + 2\alpha) \in (0, 1/2]`$, and $`\rho = \beta t_{\mathrm{sc}}`$ (unscaled cell: $`t_{\mathrm{sc}} = 1`$; $`\beta = 1/2`$ included as the mathematical limit):*
1. *(Global coercivity over all smooth degree-4 maps without tube or derivative cap.) With $`U = N_x + N \times N_y`$, $`Z_{\mathrm{vec}} = (1 + t_{\mathrm{sc}} j, \sqrt{t_{\mathrm{sc}}}\,U)`$, the exact static slice work is*

```math
W_{\mathrm{slice}}(N) - 4\pi d = (1 - 2\beta)\int_X \frac{\lvert Z_{\mathrm{vec}}\rvert - (1 + t_{\mathrm{sc}} j)}{t_{\mathrm{sc}}}\,dX + \beta\int_X \lvert U\rvert^2\,dX + \rho\int_X j^2\,dX.
```

   *The repeated primitive continuation $`m_\alpha`$ from Paper LIX yields the unique nearby smooth critical orbit $`\mathcal{O}_{\beta, t_{\mathrm{sc}}}`$ of cost $`w_{\beta, t_{\mathrm{sc}}} = 4\pi d + \rho G_0 + O(\rho^2)`$ (normal implicit-function sections $`S_{\beta, t_{\mathrm{sc}}}(p) = p + O(\rho)`$ have uniform $`O(\rho)`$ control up to the corner $`t_{\mathrm{sc}} = \beta = 0`$ because the holomorphic Cauchy–Riemann operator has zero cokernel). There exist constants $`c_T, \rho_T > 0`$ (no effective numerical threshold computed) such that for all $`0 < \rho < \rho_T`$ and **every** smooth degree-4 map $`N : X \to S^2`$ (no proximity, tube, or gradient restriction), the nearest $`L^2`$-orbit map $`O \in \mathcal{O}_{\beta, t_{\mathrm{sc}}}`$ satisfies*

```math
W_{\mathrm{slice}}(N) - w_{\beta, t_{\mathrm{sc}}} \ge c_T \rho\Bigl(\|N - O\|_{H^1(X)}^2 + \|j_N - j_O\|_{L^2(X)}^2\Bigr).
```

   *In particular, at fixed unscaled periods ($`t_{\mathrm{sc}} = 1`$) no cheaper transverse degree-4 map exists for all sufficiently small $`\beta > 0`$; and at sufficiently large fixed scale $`S`$ ($`T = 1`$), the inequality holds simultaneously for **all** $`\alpha > 0`$ with coefficient $`c_1 \beta / S^2`$ (this does not select an equilibrium area, nor does it establish all $`\beta \in (0, 1/2)`$ at $`t_{\mathrm{sc}} = 1`$; at $`\beta = 0`$ all holomorphic maps tie at $`16\pi`$). Proof outline: in a strong neighborhood of $`\mathcal{O}_{\beta, t_{\mathrm{sc}}}`$, comparing against the same-moment conditional section $`M`$ via $`R_0 = \int (\lvert Z_N\rvert - \widehat Z_M \cdot Z_N)/t_{\mathrm{sc}} \ge 0`$ and $`\|\nabla r\|_2^2 \le \|\Delta U\|_2^2 + C_T \|r\|_2 D_*`$ rules out $`o(\rho D_*^2)`$ excess; globally, any violating sequence at $`\rho \to 0`$ obeys $`\limsup \int (\lvert U\rvert^2/t_{\mathrm{sc}} + j^2) \le G_0`$, forcing $`U \to 0`$ in $`L^1`$, weak $`H^1`$ convergence to a smooth holomorphic degree-4 limit with $`G \le G_0`$, which by Theorem 2.1 must lie on $`\mathcal{O}_0`$ with strong $`H^1`$ and $`L^2(j)`$ convergence, reducing to the strong neighborhood.*
2. *(Closure of the Paper LIX open double-column alternative and existence of the exact limiting coefficient $`\mu`$. On the open column $`X \times \mathbb{R}_z`$ with $`t_{\mathrm{sc}} = 1`$, $`h = \sqrt{\beta} \downarrow 0`$, exact static background at both ends, compact axial perturbation, primary degrees $`(4, 0, 0)`$, and relative twist $`\nu = 1 \bmod 8`$, Part 1 eliminates the $`M_1^{\mathrm{all}} = -\infty`$ branch of Paper LIX's `FREE.md` alternative for all sufficiently small $`h > 0`$. Using Paper LIX's upper witness `TRIAL` (with `CERT` conditions) and profile-decomposition threshold $`> 239.97688`$, every $`o(h)`$-minimizing sequence obeys*

```math
0 < c \le \liminf_{h \downarrow 0}\frac{M_1^{\mathrm{all}}}{h} \le \limsup_{h \downarrow 0}\frac{M_1^{\mathrm{all}}}{h} < 223, \qquad \sup_{B_h} h^{-1}\int_{B_h} \sqrt{1 + \lvert dN\rvert^2 + \sum_{i < j}\lvert N_i \times N_j\rvert^2}\,dX\,dz \longrightarrow 0
```

   *(ruling out physical $`h`$-ball concentration while permitting localization in the slow coordinate $`Z = h z`$). Constructing an $`O(h^2)`$-close equivariant tubular-neighborhood diffeomorphism $`D_h`$ on the holomorphic moduli space $`\mathcal{M}`$ mapping $`\mathcal{O}_0`$ onto the nearest holomorphic projection orbit $`\mathcal{O}_h`$ of the exact continued background (using discreteness of the stabilizer of $`N_0`$, smoothness of the normal slice, and the quadratic normal gap of Theorem 2.1) yields the **relative** potential comparison*

```math
(1 - C h^2)\bigl(G(p) - G_0\bigr) \le \frac{V_h(D_h p)}{h^2} \le (1 + C h^2)\bigl(G(p) - G_0\bigr)
```

   *uniformly over arbitrarily long axial domains (with matching $`1 \pm C h^2`$ kinetic-metric equivalence). Consequently, the exact limiting cost coefficient exists without joint axial-box cutoffs:*

```math
\lim_{h \downarrow 0}\frac{M_1^{\mathrm{all}}}{h} = \mu := \inf_p \int_{\mathbb{R}} \left[\frac{1}{2}\|p_Z\|_{L^2(X)}^2 + G(p) - G_0\right] dZ = \inf_p \int \sqrt{2\bigl(G(p) - G_0\bigr)}\,\|dp\|_{L^2(X)}, \qquad 0 < \mu < 223,
```

   *taken over piecewise-regular holomorphic paths in $`\mathcal{M}`$ returning to $`N_0`$ outside a finite interval with primary degrees $`(4, 0, 0)`$ and $`\nu = 1`$. On a closed slow circle of fixed period $`P \ge 1`$, the corresponding periodic infimum applies; on the open axis, fixing total vector momentum and charge yields static envelope $`\sqrt{(M_1^{\mathrm{all}})^2 + P_z^2}`$ with distant zero-cost compensation of the other five integrals (a single-slice static infimum statement; neither dynamical stability nor existence of a stationary 3D extremum follows).*

### Tier II — Verified Primary Certificates (Tables 1–2)

**Table 1 (Package 218 · Exact Integer-Arithmetic Sum-of-Squares Certificates and Direct Dual-Equality Field Checks).** *Top block: exact $`D_{\mathrm{int}} = 10^{40}`$ integer-arithmetic certificates from `packet_218/raw/proof.json` across both cutoffs ($`Q = 144, N = 20`$ and primary $`Q = 288, N = 24`$), showing verified $`\mathcal{F}_*`$, active terms, finite $`\ell^1`$ polynomial residual (strictly below `0.000000000002` outer and `0.00000014` near, and `< 0.001` including infinite-series/rounding error `< 2e-5`), exact Bareiss margin $`\gamma`$, minimum constraint multiplier `minL`, and `maxNorm` of test field $`T`$. Bottom block: independent grid verification of $`A_{\mathrm{du}}`$, dual polynomial $`\mathcal{P}`$, SOS lower bound, and rank identity $`E_i = 0`$ on three representative maps from `packet_218/raw/read.json`.*

| Witness / Map | Grid / Cutoff | `N` / $`r_2`$ | `thetaTerms` / $`\mathcal{F}`$ | `terms` / $`A_{\mathrm{du}}`$ | $`\ell^1`$ Residual / $`\lvert A - \mathrm{rhs}\rvert`$ | Margin $`\gamma`$ / $`\mathcal{P}`$ | `minL` / SOS Lower | `maxNorm` / $`\lvert\mathcal{P} - \mathrm{lower}\rvert`$ | Block Dims / Rank Err |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `outer` (SOS) | `Q=144` | `20` | `257` ($`\mathcal{F}_* = 1.04362126`$) | `154` | `1.582126e-12` | `0.002` | `0.003682` | `111.248387` | `10,8,10,8,8,8,8,10,8,10` |
| `mix` (SOS) | `Q=144` | `20` | `257` ($`\mathcal{F}_* = 1.04362126`$) | `288` | `1.358307e-07` | `0.040` | `0.100285` | `226.477049` | `19,16,16,16,20,16` |
| `outer` (SOS) | `Q=288` | `24` | `515` ($`\mathcal{F}_* = 1.04362126`$) | `154` | `1.582126e-12` | `0.002` | `0.003682` | `111.248387` | `10,8,10,8,8,8,8,10,8,10` |
| `mix` (SOS) | `Q=288` | `24` | `515` ($`\mathcal{F}_* = 1.04362126`$) | `288` | `1.358307e-07` | `0.040` | `0.100285` | `226.477049` | `19,16,16,16,20,16` |
| `repeat` (read) | `48` | `1.000000` | `1.043621` | `1.000000` | `1.110e-16` | `4.441e-16` | `4.130e-32` | `4.441e-16` | `0.000e+00` |
| `near` (read) | `48` | `0.757742` | `5.107689` | `1.734886` | `0.000e+00` | `1.252434` | `1.252434` | `5.580e-10` | `2.665e-15` |
| `far` (read) | `48` | `0.111005` | `25.962027` | `1.396769` | `1.480e-07` | `1.208790` | `1.208790` | `3.708e-14` | `9.930e-16` |
| `repeat` (read) | `96` | `1.000000` | `1.043621` | `1.000000` | `2.220e-16` | `4.441e-16` | `4.130e-32` | `4.441e-16` | `0.000e+00` |
| `near` (read) | `96` | `0.757742` | `5.107689` | `1.734886` | `4.441e-16` | `1.252434` | `1.252434` | `5.580e-10` | `2.665e-15` |
| `far` (read) | `96` | `0.111005` | `25.962293` | `1.396769` | `3.997e-15` | `1.208790` | `1.208790` | `3.797e-14` | `9.930e-16` |

**Table 2 (Package 218 · Direct Holomorphic Degree-4 Grid Benchmark and Rejected Near-Degenerate Neck Control).** *All 18 entries (9 section pairs at $`N = 24`$ and $`N = 48`$) from `packet_218/raw/direct.json`. Every accepted pair confirms $`G \ge G_0 = 1771.77007`$ with exact degree $`4`$ and Fourier/$`\log H`$ agreement; the deliberately near-degenerate `neck` control fails the two-grid tolerance (`REJECT`, $`G`$ drops from `111202.74831` to `69177.34314` and degree misses `4`), illustrating why global boundary exclusion relies on Morrey $`W^{1,4}`$ compactness rather than finite-grid sampling.*

| Pair | Grid $`N`$ | Degree $`d`$ | $`G`$ (direct) | $`G(\log H)`$ | $`\min H`$ | Max $`H`$ Fourier Err | Max $`j`$ Lap Err | Two-Grid Tolerance |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `repeat0` | `24` | `4.000000` | `1771.77007` | `1771.77007` | `0.920371` | `1.332e-15` | `3.874e-05` | `PASS` |
| `repeat1` | `24` | `4.000000` | `1771.77007` | `1771.77007` | `0.920371` | `1.332e-15` | `3.874e-05` | `PASS` |
| `other-1,1` | `24` | `4.000000` | `1951.85450` | `1951.85450` | `0.822218` | `1.555e-15` | `1.086e-04` | `PASS` |
| `other-1,-1` | `24` | `4.000000` | `5291.74678` | `5291.74126` | `0.245033` | `2.221e-15` | `7.582e-03` | `PASS` |
| `other1,1` | `24` | `4.000000` | `5291.74678` | `5291.74126` | `0.245033` | `2.887e-15` | `7.582e-03` | `PASS` |
| `other1,-1` | `24` | `4.000000` | `1951.85450` | `1951.85450` | `0.822218` | `1.334e-15` | `1.086e-04` | `PASS` |
| `unbalanced` | `24` | `4.000000` | `1993.59689` | `1993.59689` | `0.670899` | `1.555e-15` | `7.176e-04` | `PASS` |
| `generic` | `24` | `4.000000` | `2990.75565` | `2990.75681` | `0.280141` | `2.665e-15` | `1.257e-01` | `PASS` |
| `neck` | `24` | `4.331794` | `111202.74831` | `88173.20740` | `0.018749` | `1.557e-15` | `4.870e+02` | `REJECT` |
| `repeat0` | `48` | `4.000000` | `1771.77007` | `1771.77007` | `0.920371` | `1.332e-15` | `2.086e-11` | `PASS` |
| `repeat1` | `48` | `4.000000` | `1771.77007` | `1771.77007` | `0.920371` | `1.332e-15` | `2.294e-11` | `PASS` |
| `other-1,1` | `48` | `4.000000` | `1951.85450` | `1951.85450` | `0.822218` | `1.999e-15` | `5.299e-11` | `PASS` |
| `other-1,-1` | `48` | `4.000000` | `5291.73882` | `5291.73882` | `0.245033` | `2.221e-15` | `1.541e-07` | `PASS` |
| `other1,1` | `48` | `4.000000` | `5291.73882` | `5291.73882` | `0.245033` | `2.888e-15` | `1.541e-07` | `PASS` |
| `other1,-1` | `48` | `4.000000` | `1951.85450` | `1951.85450` | `0.822218` | `1.666e-15` | `5.783e-11` | `PASS` |
| `unbalanced` | `48` | `4.000000` | `1993.59689` | `1993.59689` | `0.670899` | `1.555e-15` | `8.418e-10` | `PASS` |
| `generic` | `48` | `4.000000` | `2990.75561` | `2990.75561` | `0.274863` | `3.331e-15` | `2.281e-05` | `PASS` |
| `neck` | `48` | `4.001905` | `69177.34314` | `69015.79247` | `0.018749` | `1.556e-15` | `5.790e+01` | `REJECT` |

---

<a id="p219"></a>
## 3. Relative Homotopy Classification of Free Pieces, Separated Odd Transitions, Local Tail-Alignment Criterion, and Moving-Axis Obstruction (Package 219)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Six Double-Coset Classes of Free Relative Transitions, Exact Resultant Arcs $`A, B`$, Two Stationary Odd Solutions, Compactness Decomposition, and 3D Transfer).**
*Consider smooth degree-4 transitions on $`X \times \mathbb{R}_z`$ (mixed degrees $`(p, q)`$ ordered along $`(z, 2), (z, \tau)`$) whose endpoints lie on the background orbit $`K = \mathcal{O}_0`$ (or the nearby exact small-$`\beta`$ orbit $`\mathcal{O}_{\beta, 1}`$, which has no new stabilizer elements by tangent independence):*
1. *(Six double-coset classes $`H \backslash \Gamma / H`$.) Closing both free endpoints along $`K`$ to the marked map $`E = (f_0, f_2)`$ identifies free homotopy classes with double cosets $`H \backslash \Gamma / H`$ of the based-loop group $`\Gamma`$ (mixed-degree map $`\Gamma \to \mathbb{Z}^2`$, central kernel $`\mathbb{Z}/8 = \langle c\rangle`$ generated by the local unit insertion) modulo the orbit-loop image $`H`$. With section operators $`T f_j = f_{j+1}`$ (shift $`\tau/4`$ with bundle factor) and $`S f_j = i^j f_j`$ (shift $`1/2`$), let $`O = T E = (f_1, f_3)`$, let $`g`$ be the closed loop over $`(1, 0)`$ built from an $`r = 0`$ arc $`E \to U O`$ followed by translation return $`-\tau/4`$, and let $`y_{\mathrm{orb}}`$ be the orbit loop over $`(0, 1)`$ induced by $`S`$. Modulo $`c^4`$ (recoverable at the end by a target $`SO(3)`$ full turn on $`K`$), the exact homogeneous resultant $`R_{\mathrm{res}}(u, v) = \det\bigl[(a, b) \mapsto u a + v b : H^0(L \otimes P)^{\oplus 2} \to H^0(L^2 \otimes P)\bigr]`$ ($`P`$ nontrivial flat degree-0 bundle, $`R_{\mathrm{res}}(E) = 1`$, invariant under $`S, T`$, scaling by $`(\det U)^4`$ under left $`U`$, giving $`\nu = \mathrm{wind}\,R_{\mathrm{res}} \bmod 8`$ on closed fixed-bundle loops) assigns to every arc $`E \to U O`$ the invariant*

```math
r(A_{\mathrm{arc}}) = \frac{\Delta\arg R_{\mathrm{res}} - 4\arg\det U}{2\pi} \pmod 4,
```

   *and proves the exact group relations*

```math
y_{\mathrm{orb}} g y_{\mathrm{orb}}^{-1} = c^2 g \pmod{c^4}, \qquad H/\langle c^4\rangle = \bigl\{(2m, n, 2m \bmod 4) : m, n \in \mathbb{Z}\bigr\}
```

   *in word coordinates $`g^p y_{\mathrm{orb}}^q c^r`$ (multiplication adds $`2 q p'`$ to $`r \bmod 4`$). Consequently, $`H \backslash \Gamma / H`$ consists of **exactly six classes**: four even-$`p`$ classes $`e_0, e_1, e_2, e_3`$ ($`e = r - p \bmod 4`$, $`z`$-reversal $`e \mapsto -e`$) and two odd-$`p`$ classes $`A`$ ($`i = r \bmod 2 = 0`$) and $`B`$ ($`i = r \bmod 2 = 1`$, both preserved by $`z`$-reversal). Two identical odd pieces compose only into $`\{e_0, e_2\}`$; two **opposite** odd pieces ($`A`$ and $`B`$, with an arbitrary-length background plateau in $`K`$ between them) compose into $`\{e_1, e_3\}`$ (toggled by an intermediate orbit loop $`y_{\mathrm{orb}}`$) and close to $`(p, q) = (0, 0), \nu = 1 \bmod 8`$.*
2. *(Explicit regular arcs $`A, B`$ and two stationary slow solutions.) On $`C(t) = E\cos t + U O\sin t`$ ($`0 \le t \le \pi/2`$) with $`U_A = i Z_0`$ and $`U_B = e^{i\pi/4} I`$, exact divisor-shift algebra proves*

```math
R_{\mathrm{res}}(E + c U_j O) = (1 + c^4)^2 \quad (j = A, B), \qquad R_{\mathrm{res}}(E + c O) = (1 - c^4)^2,
```

   *so along the real arcs $`R_{\mathrm{res}}(C(t)) = (\cos^4 t + \sin^4 t)^2 \ge 1/4`$ with $`r(A) = 0`$ and $`r(B) = -1 \equiv 3 \pmod 4`$, whereas $`U = I`$ hits a common zero. On each fixed-point involution $`N(w) \mapsto X_0 N(w + \delta)`$ ($`\delta = 1 + \tau/2`$ for $`A`$, $`\delta = \tau/2`$ for $`B`$), $`K`$ is connected inside the fixed set, every odd transition has constant type ($`A`$ or $`B`$ respectively, since common zeros on any filling disk occur in $`\delta`$-shifted pairs), and minimizing the slow action yields **at least two distinct smooth stationary solutions** of the full unconstrained slow Euler–Lagrange equation $`\nabla_Z p_Z = \mathrm{grad}\,W_{\mathrm{pot}}`$ (one of each odd type), plus an unconstrained odd minimizer attaining $`\min(x, y)`$ with nonnegative second variation on all compactly supported slow variations (coincidence with global free minima $`x, y`$ remains open).*
3. *(Four slow infima, compactness exhaustion, and 3D finite-$`\beta`$ transfer.) Let $`u = \mu`$ ($`e = \pm 1`$), $`v`$ ($`e = 2`$), and $`x, y`$ (odd types $`0, 1`$) be the four strictly positive finite slow infima:*

```math
\lvert x - y\rvert \le u \le x + y, \qquad v \le 2\min(x, y, u),
```

   *with exact separated two-piece cost $`x + y`$. Profile compactness (`BIND.md`) shows that every minimizing sequence for $`u`$ falls into exactly one of two outcomes: (i) if $`u < x + y`$, every minimizing sequence converges (up to shifts and $`K`$-isometries) to a **single cohesive minimizer**; (ii) if $`u = x + y`$, separated minimizing sequences of two opposite-type odd minimizers exist (possibly coexisting with a cohesive minimizer). Three or more positive-cost pieces are strictly excluded. Every elementary minimizing piece satisfies $`\lvert p_Z\rvert^2 = 2 W_{\mathrm{pot}}`$, is orthogonal to all 5 isometry velocities, and approaches $`K`$-endpoints exponentially fast. For every $`b \in \{u, v, x, y\}`$ and its exact 3D static-excess infimum $`b_h`$ (divided by $`h = \sqrt{\beta}`$) with exact background ends, appending a fixed reverse-reference closure on conditional sections $`S(p)`$ and invoking Paper LIX's $`239.97688\ldots`$ profile threshold proves*

```math
\min(b_h, 223) \longrightarrow \min(b, 223) \qquad (h \downarrow 0).
```

**Theorem 3.2 (Local Tail-Alignment Criterion for Strict Binding, Simultaneous Half-Period Loss Criterion $`d_0 = 0`$, and Moving-Axis Chord Obstruction $`\ge 1/10`$).**
1. *(Orbit-orthogonality necessary condition for separation.) Suppose $`u = x + y`$, take any pair of odd-type slow minimizers aligned at one end to $`E`$, and let $`\xi, \eta \neq 0`$ be their leading normal exponential decay eigenvectors ($`\Lambda \xi = \lambda \xi`$, where $`\Lambda^2`$ is the $`L^2`$-raised normal Hessian of $`W_{\mathrm{pot}}`$ at $`E`$). Then necessarily*

```math
\langle \xi, Dg\,\eta\rangle_{L^2} = 0 \qquad \text{for every } g \in \mathrm{Stab}(E).
```

   *Indeed, because $`\mathrm{Stab}(E)`$ has no nonzero fixed normal vector (zero average over $`g`$), any violation yields $`c = \langle\xi, Dg\,\eta\rangle > 0`$, and cutting both tails at $`\epsilon = e^{-\lambda s}`$ and gluing over length $`T`$ produces quadratic work $`\lambda \epsilon^2[\coth(\lambda T) - c/\sinh(\lambda T)] < \lambda \epsilon^2`$ for $`e^{-\lambda T} < c`$, forcing strict binding $`u < x + y`$. However, on the 8-real-parameter $`A_{\mathrm{mat}} O`$ normal block, the two involutions of Theorem 3.1 act as $`X_0 A_{\mathrm{mat}} X_0`$ and $`-X_0 A_{\mathrm{mat}} X_0`$, whose odd fixed subspaces are strictly orthogonal under every invariant metric — proving that orthogonality is genuinely possible and cannot be ruled out without inspecting true unconstrained minimizers (while any two approaches through the $`S^2 = -1, T^2 = +1`$ eigenplane — identified numerically as the slowest mode in Table 4 — yield $`c \ge 1/\sqrt{2}`$ under best alignment).*
2. *(Exact simultaneous half-period loss criterion $`d_0 = 0`$.) Define the slice half-period distances ($`\delta \in \{1, \tau/2, 1 + \tau/2\}`$)*

```math
D_\delta(m) = \min_{R \in SO(3)}\|m(\cdot + \delta) - R m\|_{L^2(X)}, \qquad d_*(m) = \min_{\delta \in \{1, \tau/2, 1 + \tau/2\}} D_\delta(m),
```

   *let $`x_s, y_s`$ be the symmetric minima in the two fixed-point sets of Theorem 3.1, and let $`d_0`$ be the infimum over all unit-twist minimizing sequences of $`\liminf \sup_Z d_*`$ (identical for smooth 3D sequences at $`h \downarrow 0`$ with $`o(h)`$ excess). Real-analyticity of stationary slow solutions ($`R_\delta = (\int m(w+\delta)m(w)^{\mathsf{T}})(\int m m^{\mathsf{T}})^{-1}`$, zero-momentum forcing $`\Omega = R^{-1} R' = 0`$) proves*

```math
d_0 = 0 \quad \Longleftrightarrow \quad u = x_s + y_s \quad \Longleftrightarrow \quad \bigl(u = x + y,\;\; x = x_s,\;\; y = y_s\bigr).
```

   *In particular, **every cohesive unit minimizer** has an open interval where all three half-periods fail simultaneously (and when $`d_0 > 0`$, every sufficiently close 3D sequence has a physical interval of length $`\ge c/h`$ with $`d_* \ge c'`$), whereas the explicit separated pair $`A + B^{-1}`$ preserves $`d_* \equiv 0`$ on every slice (even lifted to exact small-$`\beta`$ 3D maps).*
3. *(Exact free-axis chord obstruction on arbitrary smooth 3D columns.) On **every** smooth 3D column $`N : X \times S^1_L \to S^2`$ (or open column returning to $`K`$) with degree $`4`$, zero mixed degrees $`(p, q) = (0, 0)`$, and odd relative twist $`\nu`$ (no assumption on $`\beta`$, cost, or holomorphicity), for **each** fixed half-period $`\delta \in \{1, \tau/2, 1 + \tau/2\}`$ individually (possibly attained at distinct slices $`z`$):*

```math
\max_z \min_{R \in SO(3)} \max_{w \in X} \bigl\lvert N(w + \delta, z) - R N(w, z)\bigr\rvert \ge \frac{1}{10}.
```

   *Proof mechanism: if the left-hand side is $`< \varepsilon = 1/10`$, partition-of-unity averaging, polar projection $`B(z)`$, and continuous selection of the nearest orthogonal involution $`J(z)`$ ($`J^2 = 1`$) produce a homotopic exactly symmetric map $`(N + J N(\cdot + \delta))/\lvert\cdot\rvert`$. Lifting $`J(z)`$ to $`U(z) \in SU(2)`$ along the torus $`(s \lambda, z)`$ ($`\lambda = 2\delta`$, $`U^2 = -1`$, $`U(L) = \sigma U(0)`$, $`\sigma = \pm 1`$) relates the gluing sign directly to the mixed-degree parity via $`\psi(1/2, z) = c(z) U(z) \psi(0, z)`$ ($`\mathrm{parity} = (1 - \sigma)/2`$ for $`p, q, p + q`$ respectively); zero mixed degrees force $`\sigma = +1`$, permitting a periodic frame trivializing $`J(z)`$ (shifting $`\nu`$ by at most $`4 \bmod 8`$) and descending to a double quotient where $`\nu`$ must be even — contradiction.*

### Tier II — Verified Primary Certificates (Tables 3–4)

**Table 3 (Package 219 · Double-Coset Multiplication, Resultant Winding, and Trial Path Length Reversal After 5-Isometry Removal).** *Top block: exact 6-class double-coset table from `packet_219/raw/classes.json`. Middle block: resultant regularity & winding verification from `packet_219/raw/arcs.json` and `single.json` (`bad` is the singular $`U = I`$ control; `217` is the Paper LIX cohesive trial loop). Bottom block: trial path lengths before (`Raw Length`) and after (`Isometry-Free`) removing 5 isometry velocities, showing that removing isometries reverses the order of the two trial curves (`241.78 vs. 221.53` raw $`\to`$ `196.09 vs. 207.47` free at $`N = 48`$; not a proof of the global infimum order).*

| Class / Arc | Words / Grid | Inv / Min $`\lvert R_{\mathrm{res}}\rvert`$ | `e0` / Arg Step | `e1` / $`r \bmod 4`$ | `e2` / Max Deg Err | `e3` / Min $`H`$ | `A` / Peak $`W_{\mathrm{pot}}`$ | `B` / Raw Length | Isometry-Free |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `e0` (coset) | `32` | `e0` | `e0` | `e1` | `e2` | `e3` | `A` | `B` | — |
| `e1` (coset) | `32` | `e3` | `e1` | `e2` | `e3` | `e0` | `B` | `A` | — |
| `e2` (coset) | `32` | `e2` | `e2` | `e3` | `e0` | `e1` | `A` | `B` | — |
| `e3` (coset) | `32` | `e1` | `e3` | `e0` | `e1` | `e2` | `B` | `A` | — |
| `A` (coset) | `64` | `A` | `A` | `B` | `A` | `B` | `e0/e2` | `e1/e3` | — |
| `B` (coset) | `64` | `B` | `B` | `A` | `B` | `A` | `e1/e3` | `e0/e2` | — |
| `A` (phase) | `64` | `0.250000` | `3.370e-15` | `0` | — | — | — | — | — |
| `A` (phase) | `128` | `0.250000` | `2.399e-15` | `0` | — | — | — | — | — |
| `B` (phase) | `64` | `0.250000` | `7.397e-15` | `3` | — | — | — | — | — |
| `B` (phase) | `128` | `0.250000` | `2.116e-15` | `3` | — | — | — | — | — |
| `bad` (phase) | `64` | `2.924e-31` | `3.135e-01` | `REJECT` | — | — | — | — | — |
| `bad` (phase) | `128` | `2.715e-31` | `2.009e+00` | `REJECT` | — | — | — | — | — |
| `217` (phase) | `64` | `0.118343` | `1.765e-01` | `1` | — | — | — | — | — |
| `217` (phase) | `128` | `0.118343` | `8.833e-02` | `1` | — | — | — | — | — |
| `A` (length) | `24` | `1.069128` (minG) | — | — | `7.797e-04` | `0.299555` | `2476.4206` | `153.749098` | `151.555418` |
| `A` (length) | `48` | `1.068648` (minG) | — | — | `2.316e-08` | `0.292609` | `2476.2230` | `153.476738` | `151.287117` |
| `B` (length) | `24` | `1.081603` (minG) | — | — | `3.328e-08` | `0.278191` | `510.9572` | `68.072313` | `56.203545` |
| `B` (length) | `48` | `1.081228` (minG) | — | — | `8.882e-16` | `0.275894` | `513.8722` | `68.052018` | `56.183231` |
| `217` (length) | `24` | `0.919864` (minG) | — | — | `5.859e-03` | `0.079502` | `3961.6135` | `243.448528` | `197.380719` |
| `217` (length) | `48` | `0.919947` (minG) | — | — | `3.589e-06` | `0.078572` | `3835.2891` | `241.776491` | `196.086457` |
| `A+B` (sum) | `24` | — | — | — | — | — | — | `221.821410` | `207.758963` |
| `A+B` (sum) | `48` | — | — | — | — | — | — | `221.528756` | `207.470348` |

**Table 4 (Package 219 · 11-Mode Normal Static Decay Exponents at $`E`$, Half-Period $`L^2`$ Distances $`D_\delta`$, and Moving-Axis Torus Lift Sign).** *Top block: all 11 static inverse-decay-length roots along $`Z`$ from `packet_219/raw/normal.json` (analytic vs. FD steps `0.001, 0.0005` on $`N = 24, 48`$; modes `1–2` at `17.205864` form the slowest $`S^2 = -1, T^2 = +1`$ eigenplane, modes `7–8` at `49.246381` correspond to arc $`A`$). Middle block: optimal-rotation half-period distances $`D_\delta`$ from `axis.json` + `single.json` (`A` preserves only $`1 + \tau/2`$, `B` preserves only $`\tau/2`$, `single` breaks all three simultaneously). Bottom block: moving-axis torus lift sign $`\sigma = (-1)^n`$ matching mixed-degree parity from `axis.json`.*

| Mode / Map / Torus | Id / Grid | Col A (`24` an / $`D_1`$ / deg) | Col B (`24` 1e-3 / $`D_{\tau/2}`$ / $`\sigma`$) | Col C (`24` 5e-4 / $`D_{1+\tau/2}`$ / min dot) | Col D (`48` an / sym err) | Col E (`48` 1e-3) | Col F (`48` 5e-4) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `mode 1` | `1` | `17.205921` | `17.205617` | `17.205845` | `17.205864` | `17.205561` | `17.205788` |
| `mode 2` | `2` | `17.205921` | `17.206000` | `17.205940` | `17.205864` | `17.205943` | `17.205884` |
| `mode 3` | `3` | `40.899405` | `40.899507` | `40.899431` | `40.900272` | `40.900374` | `40.900297` |
| `mode 4` | `4` | `40.899405` | `40.899668` | `40.899471` | `40.900272` | `40.900535` | `40.900337` |
| `mode 5` | `5` | `41.099825` | `41.099721` | `41.099799` | `41.099632` | `41.099528` | `41.099606` |
| `mode 6` | `6` | `41.099825` | `41.100005` | `41.099870` | `41.099632` | `41.099812` | `41.099677` |
| `mode 7` | `7` | `49.246653` | `49.246542` | `49.246625` | `49.246381` | `49.246270` | `49.246353` |
| `mode 8` | `8` | `49.246653` | `49.246720` | `49.246670` | `49.246381` | `49.246447` | `49.246397` |
| `mode 9` | `9` | `63.965990` | `63.966069` | `63.966010` | `63.966614` | `63.966658` | `63.966625` |
| `mode 10` | `10` | `63.966938` | `63.966982` | `63.966949` | `63.966614` | `63.966658` | `63.966625` |
| `mode 11` | `11` | `63.966938` | `63.967060` | `63.966967` | `63.966614` | `63.966771` | `63.966653` |
| `E` ($`D_\delta`$) | `24` | `1.951e-15` | `1.449e-15` | `1.582e-15` | — | — | — |
| `A` ($`D_\delta`$) | `24` | `1.681266` | `1.681266` | `1.807e-15` | — | — | — |
| `B` ($`D_\delta`$) | `24` | `1.712482` | `1.730e-15` | `1.712482` | — | — | — |
| `E` ($`D_\delta`$) | `48` | `2.376e-15` | `1.464e-15` | `1.678e-15` | — | — | — |
| `A` ($`D_\delta`$) | `48` | `1.681267` | `1.681267` | `1.956e-15` | — | — | — |
| `B` ($`D_\delta`$) | `48` | `1.712482` | `1.837e-15` | `1.712482` | — | — | — |
| `single` ($`D_\delta`$) | `24` | `1.527303` | `1.450502` | `1.254174` | — | — | — |
| `single` ($`D_\delta`$) | `48` | `1.527192` | `1.450551` | `1.254178` | — | — | — |
| `torus n=0` | `24` | `0` | `+1` | `0.918490` | `6.661e-16` | — | — |
| `torus n=-1` | `24` | `-1` | `-1` | `0.887193` | `8.882e-16` | — | — |
| `torus n=1` | `24` | `+1` | `-1` | `0.887193` | `8.882e-16` | — | — |
| `torus n=2` | `24` | `+2` | `+1` | `0.795435` | `8.882e-16` | — | — |
| `torus n=0` | `48` | `0` | `+1` | `0.979055` | `8.882e-16` | — | — |
| `torus n=-1` | `48` | `-1` | `-1` | `0.970679` | `9.992e-16` | — | — |
| `torus n=1` | `48` | `+1` | `-1` | `0.970679` | `9.992e-16` | — | — |
| `torus n=2` | `48` | `+2` | `+1` | `0.945694` | `8.882e-16` | — | — |

---

<a id="p220"></a>
## 4. Exact Stationary Circle Arcs, Paired Transverse Spectra, Invariant Area-Density Readout, and Sharp $`\sqrt{2}`$ Convex-Hull / Four-Pair Aperture Obstruction (Package 220)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Exact Stationary Holomorphic Circles $`C_j(t)`$, Continuous Regularity $`H > 0.23`$, Anticommuting Paired 3-Component Transverse Blocks, and Invariant Area-Density Readout $`b_*`$).**
*On $`X = \mathbb{C}/(2, \tau)`$ in the exact slow functional of Theorem 2.2(2) (no claim of finite-$`\beta`$ extremum continuation here), define $`L_{\mathrm{rot}} = (1 + i X_0)/\sqrt{2}`$ ($`\det L_{\mathrm{rot}} = 1`$), $`U_A = i Z_0`$, $`U_B = e^{i\pi/4} I`$, $`V_j = L_{\mathrm{rot}} U_j`$, and the closed embedded circles ($`t \sim t + \pi`$)*

```math
C_j(t) = E\cos t + V_j O\sin t \qquad (j \in \{A, B\}).
```

1. *(Exact continuous regularity $`H > 0.23`$ without $`t`$-discretization.) For $`C_j(t)`$, the normalized weighted spinor squared norm $`H`$ has nonzero Fourier classes strictly restricted to $`(0, 0)`$ ($`r = 1`$), $`(0, 2)`$ ($`r = \pm\cos 2t`$), and the cross-character pair $`\pm(1, 3)`$ ($`A`$) or $`\pm(1, 2)`$ ($`B`$) with constant-phase modulus $`\lvert\sin 2t\rvert/\sqrt{2}`$. Replacing $`e^{-\pi\sqrt{3}/24}`$ by the rational upper bound $`z = 4/5`$ and $`1/\sqrt{2}`$ by $`71/100`$, exact integer sums on $`\lvert m - n\rvert, \lvert n\rvert \le n_0`$ ($`n_0 = 8, 12`$) plus rigorous tail $`180 z^{(n_0 + 1)^2}`$ bound the four sector sums strictly below `0.057, 0.113, 0.599, 0.184` (`raw/cert.json`), proving $`H > 0.23`$ uniformly across **all** real $`t`$ and **all** $`(x, y) \in X`$ (zero spinor zeros anywhere on either circle).*
2. *(Exact three-isometry characterization and unconstrained stationarity.) Three explicit joint torus/target isometries — (i) half-period $`1 + \tau/2`$ ($`A`$) or $`\tau/2`$ ($`B`$) compensated by $`X_0`$; (ii) $`S J_{\mathrm{inv}}`$ ($`A`$) or $`S^{-1} J_{\mathrm{inv}}`$ ($`B`$, $`J_{\mathrm{inv}} f(w) = f(-w)`$) compensated by $`Z_0`$; and (iii) antilinear reflection $`\mathcal{R} f(w) = e^{2\pi i \tau w^2}\overline{f(\tau^2\bar w)}`$ (acting identically as $`L_{\mathrm{rot}}^{-1}`$ on $`E, O`$) composed with compensated $`S^2`$ ($`A`$) or $`S`$ ($`B`$) — leave $`C_j(t)`$ pointwise invariant and cut out a strictly 1-dimensional smooth connected fixed component coinciding with the circle. Consequently:*
   - *The homogeneous resultant $`R_{\mathrm{res}}(C_j(t))`$ is strictly real and positive everywhere ($`R_{\mathrm{res}}(E) = 1`$), certifying $`r(A) = 0`$ and $`r(B) = -1 \equiv 3 \pmod 4`$ (the two opposite odd classes).*
   - *The velocity $`C_j'(t)`$ is **identically orthogonal** to all 5 background isometries (zero frame subtraction along the curve).*
   - *Under the schedule $`dt/ds = \sqrt{2 W_{\mathrm{pot}}(t)/m(t)}`$, each open half-circle $`t \in (0, \pi/2)`$ solves the **full unconstrained** slow Euler–Lagrange equation on $`\mathbb{R}`$ with exact length $`\sigma_j = \int_0^{\pi/2}\sqrt{2 W_{\mathrm{pot}}(t) m(t)}\,dt`$ (`136.176846` for $`A`$, `21.008174` for $`B`$, sum `157.185021`, certifying $`x \le x_s \le \sigma_A`$, $`y \le y_s \le \sigma_B`$, $`u \le x + y \le \sigma_A + \sigma_B`$), while its tangent second variation factors as $`\int\lvert(\partial_s - \partial_l\sqrt{2 W_{\mathrm{pot}}})\eta\rvert^2\,ds`$ (unique kernel $`\mathbb{R} l'`$).*
3. *(Anticommuting paired 3-component transverse blocks and scalar tail-junction matrix.) On the 6-dimensional first-involution-breaking transverse sector ($`M = A_{\mathrm{mat}} V_j`$ at $`d = C_j'`$, plus Hermitian $`Z_0, i X_0 Z_0`$), the linearized second and third circle isometries obey $`J_2^2 = 1`$, $`J_2 J_3 = -J_3 J_2`$ ($`J_3^2 = +1`$ on $`A`$, $`-1`$ on $`B`$), splitting the 6-component quadratic form (including Schur elimination of frame velocities) orthogonally into **two isometric 3-component blocks**. Thus every negative mode, kernel direction, or invariant-norm eigenvalue has even multiplicity $`\ge 2`$, and on the 2-dimensional incoming $`B`$-direction $`(V_B, V'_B)`$ ($`V'_B = i Z_0 V_B Z_0`$) at $`t = \delta`$ of arc $`A`$, symmetry forces the reduced $`2 \times 2`$ junction matrix $`R_{\mathrm{jun}}`$ to be strictly scalar (exact equal eigenvalues for any common scalar basis).*
4. *(Orientation-free area-density readout $`b_*`$ and slow-jet wave threshold.) Define the three nontrivial half-period Fourier $`L^2`$-norms of $`j = N \cdot (N_x \times N_y)`$ and their second-largest value:*

```math
p_\ell = \left(\sum_{(m, n)\bmod 2 = \ell} \lvert\widehat j_{m, n}\rvert^2\right)^{1/2} \quad (\ell \in \{01, 10, 11\}), \qquad b_* = \text{second-largest of } (p_{01}, p_{10}, p_{11}).
```

   *Then $`b_*`$ is invariant under all $`SO(3)`$ rotations, torus translations, and sign reversal of $`j`$. On every holomorphic degree-4 map, $`b_* = 0 \iff d_* = 0`$ (since $`j(dx^2 + dy^2)`$ determines the conformal map up to target $`SO(3)`$ isometry); on $`C_A`$ only $`p_{11} > 0`$ and on $`C_B`$ only $`p_{10} > 0`$, allowing direct recovery of $`\lvert\sin 2t\rvert`$ and $`\lvert\cos 2t\rvert`$ from $`j`$ via $`\Delta f = j - \bar j, H = e^f/\langle e^f\rangle`$. Under strict binding $`u < x + y`$, every $`o(h)`$-minimizing 3D sequence retains $`b_* \ge c > 0`$ on a positive-length slow interval outside a set of slow length $`o(1)`$. Outside conformal maps, $`b_* > 0`$ still proves simultaneous loss of all three half-periods, whereas $`b_* = 0`$ does not (an explicit equatorial map with three small-amplitude cosines $`X_1, X_2, X_1 + X_2`$ breaks all three half-periods with $`j \equiv 0`$). In smooth time evolution, joint half-shift/rotation symmetry of $`(N, \Pi)`$ persists as long as smooth uniqueness holds (forbidding $`b_* > 0`$ from purely single-symmetry waves); in the leading slow-jet reduction $`\tfrac{1}{2}\|p_T\|_2^2 - \tfrac{1}{2}\|p_s\|_2^2 - (G - G_0)`$ ($`T = h t_{\mathrm{phys}}`$), any spatial profile along $`s`$ with both ends at $`E`$, reaching $`O`$ at an intermediate point, and returning to $`E`$ inside circle $`j`$ has instantaneous energy $`\ge 2\sigma_j`$ (sharp infimum over slices; does not guarantee pair creation).*

**Theorem 4.2 (Self-Contained Convex-Hull Six-Pair Matrix Obstruction, Sharp $`\sqrt{2}`$ Chord Bound, and Exact Four-Pair Midpoint Realization on Arcs $`A, B`$).**
*Let $`N : X \times [z_-, z_+] \to S^2`$ be **any** smooth degree-4 open transition connecting endpoints in $`K`$ (or within pointwise chord $`< 1/2`$ of $`K`$ on both ends, closed by short geodesic arcs), with **no** assumption on energy cost, small $`\beta`$, scale separation, or minimality:*
1. *(Six-pair zero-matrix witness and sharp $`\sqrt{2}`$ chord bound.) For every mandatory half-period $`\delta`$ — all three $`\{1, \tau/2, 1 + \tau/2\}`$ for odd-$`e`$ full transitions; $`\{1, \tau/2\}`$ for odd-$`A`$ ($`i = 0`$); $`\{1, 1 + \tau/2\}`$ for odd-$`B`$ ($`i = 1`$) — there exist a slice $`z`$ and **at most six** pairs $`u_i = N(w_i, z)`$, $`v_i = N(w_i + \delta, z)`$ with nonnegative weights $`\sum_i t_i = 1`$ such that*

```math
\sum_{i=1}^{m} t_i\,\frac{u_i v_i^{\mathsf{T}} + v_i u_i^{\mathsf{T}}}{2} = 0 \qquad (m \le 6),
```

   *and consequently, for every mandatory column,*

```math
\max_z \min_{R \in SO(3)} \max_{w \in X} \bigl\lvert N(w + \delta, z) - R N(w, z)\bigr\rvert \ge \sqrt{2},
```

   *sharpening Theorem 3.2's $`1/10`$ bound by more than a factor of 14 (and for $`\delta = 1`$ without rotation, an exact antipode $`\max\lvert v - u\rvert = 2`$ is forced; if the symmetric matrix sum has Frobenius error $`\eta`$, the weighted bidirectional squared chord is $`\ge 2 - 2\sqrt{3}\,\eta`$, and pointwise chord errors $`\le \varepsilon`$ perturb the matrix sum by at most $`2\varepsilon`$). Proof: if $`0`$ lies outside the compact convex hull of $`\{(u v^{\mathsf{T}} + v u^{\mathsf{T}})/2\}`$ in $`\mathrm{Sym}_3`$ ($`\dim 6`$, Carathéodory on the path-connected torus image lowers 7 to 6), separation yields $`v^{\mathsf{T}} S(z) u > 0`$ everywhere; gluing smoothly to the exact background involution $`J_0`$ yields nondegenerate $`S(z)`$ and continuous proper orthogonal involution $`J(z) = \mathrm{sign}\,S(z)`$ with $`u + J v \neq 0`$. On a closed odd-$`e`$ loop with $`(p, q) = (0, 0)`$, the moving-axis lift of Theorem 3.2 forces a double-quotient parity contradiction on $`\nu`$; for an open odd piece $`A`$ (resp. $`B`$), appending the reverse symmetric arc $`B^{-1}`$ (resp. $`A^{-1}`$, which preserves $`\tau/2`$ resp. $`1 + \tau/2`$ everywhere) and $`K`$-closures yields a closed odd-$`e`$ loop whose witness cannot lie on the added pieces, forcing it inside $`A`$ (resp. $`B`$) for the second half-period (and for $`\delta = 1`$, $`J \equiv I`$ would give even $`p`$, contradicting oddness).*
2. *(Exact four-pair midpoint realization on $`C_A, C_B`$.) At the midpoint $`t = \pi/4`$ of the exact stationary circles $`C_A, C_B`$, evaluating the four explicit points $`(w_1, w_2, w_3, w_4) = (3/4, (1+\tau)/4, \tau/8, -\tau/8 - 1/2)`$ for $`A`$ and $`(1/4, (1+\tau)/4, 3/4 + \tau/8, -1/4 - \tau/8)`$ for $`B`$ (where $`V_j O(w_3) = D_{\mathrm{op}} E(w_3)`$ with $`D_{\mathrm{op}} = (Z_0 - Y_0)/\sqrt{2}`$, making $`1 \pm D_{\mathrm{op}}`$ orthogonal projectors) gives $`v = u`$ along $`Z, Y`$ at $`w_1, w_2`$ and $`v = -u`$ along $`(Z \mp Y)/\sqrt{2}`$ at $`w_3, w_4`$. With equal weights $`1/4`$, even the **full non-symmetrized** outer-product average $`\frac{1}{4}\sum_{i=1}^4 u_i v_i^{\mathsf{T}} = 0`$ vanishes identically for **both** mandatory half-periods while attaining Frobenius norm $`1/\sqrt{2} \approx 0.707107`$ (and trace $`1`$ against the conserved rotation) on the conserved half-period (`raw/pairs.json`).*

### Tier II — Verified Primary Certificates (Tables 5–6)

**Table 5 (Package 220 · Exact Continuous Regularity Sums, Direct Stationary Circle Lengths, Released-Descent Checks, and Finite-Basis Second Variation).** *Top block: rational Fourier upper majorants in parts per million (`packet_220/raw/cert.json`, certifying $`H > 0.23`$ for all real $`t`$). Second block: direct lengths $`\sigma_j`$ and degree/class controls (`raw/direct.json`; $`n = 64`$ sum $`\sigma_A + \sigma_B = 157.1850205595`$). Third block: released-symmetry descent across 11 coordinates (`raw/brief.json` + `raw/coefs.json`, showing `A` at $`k = 4`$ suffers severe curvature error `12.255422` vs. `58.415214` on mesh refinement — rejected — while $`k = 8`$ matches to 6 digits and `phase defect` collapses to `5.780e-05` / `1.386e-06`). Bottom block: exact-circle second variation in finite sine bases (`raw/slow.json`, `—` for the auxiliary $`\gamma = 1/3`$ 4-component column not run).*

| Block / Arc | $`n`$ / Lim | $`k`$ / `00` | $`\gamma`$ / `02` | Cost / Sym / `A` | Grad / Minus / `B` | 6-Comp / Plus / $`\min H`$ | 4-Comp / Max $`d_*`$ / Deg Err | Ref Root / Class | Phase Defect |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `cert` (ppm) | `8` | `56346` | `112682` | `598881` | `183069` | — | — | — | — |
| `cert` (ppm) | `12` | `56344` | `112680` | `598878` | `183066` | — | — | — | — |
| `A` (direct) | `48` | — | — | `136.176861` | `1771.77007` ($`G_0`$) | `0.398851` | `2.096e-08` | `0` | — |
| `A` (direct) | `64` | — | — | `136.176846` | `1771.77007` ($`G_0`$) | `0.398503` | `1.719e-11` | `0` | — |
| `B` (direct) | `48` | — | — | `21.008174` | `1771.77007` ($`G_0`$) | `0.884782` | `8.882e-16` | `3` | — |
| `B` (direct) | `64` | — | — | `21.008174` | `1771.77007` ($`G_0`$) | `0.884707` | `8.882e-16` | `3` | — |
| `A` (brief) | — | `4` | — | `136.188446` | `136.188446` | `136.188446` | `5.828e-07` | `12.255422` / `58.415214` | `5.273e-03` |
| `B` (brief) | — | `4` | — | `21.008419` | `21.008419` | `21.008419` | `8.548e-08` | `127.008783` / `127.007647` | `8.260e-04` |
| `A` (brief) | — | `8` | — | `136.176853` | `136.176853` | `136.176853` | `3.898e-07` | `37.759979` / `37.760060` | `5.780e-05` |
| `B` (brief) | — | `8` | — | `21.008174` | `21.008174` | `21.008174` | `8.987e-08` | `78.479538` / `78.479532` | `1.386e-06` |
| `A` (slow) | `48` | `8` | `1` | `136.176861` | `5.107e-13` | `39.721126` | `123.278315` | — | — |
| `B` (slow) | `48` | `8` | `1` | `21.008174` | `2.318e-13` | `101.604522` | `27.638548` | — | — |
| `A` (slow) | `48` | `8` | `0.333333` | `136.176861` | `7.147e-07` | `75.861618` | — | — | — |
| `A` (slow) | `60` | `12` | `1` | `136.176846` | `2.004e-12` | `28.785725` | `89.960691` | — | — |
| `B` (slow) | `60` | `12` | `1` | `21.008174` | `3.464e-13` | `74.417606` | `19.713186` | — | — |
| `A` (slow) | `60` | `12` | `0.333333` | `136.176846` | `8.614e-08` | `74.895405` | — | — | — |

**Table 6 (Package 220 · Finite-Basis Tail-Junction Excess and Exact Four-Pair Midpoint Aperture Witness).** *Top block: incoming $`B`$-tail penetration through arc $`A`$ (`packet_220/raw/join.json` log-map and `raw/far.json` reciprocal $`p`$-map; endpoint parameters $`\lambda_A = 49.2463808, \lambda_B = 17.2058642, m_B = 2.42657237, r = \lambda_B/\lambda_A = 0.349383323`$; releasing the far end lowers the normalized excess at $`\delta = 0.005`$ from `8.467508` to `4.598822`, and refining $`p`$-quadrature from `104` to `132` nodes changes the result by `< 1e-6`). Bottom block: exact 4-pair midpoint ($`t = \pi/4`$) witness from `raw/pairs.json` (showing the coarse $`12^2`$ false positive `+0.159369` on `B`, `—` where no 4-point subset exists on $`12^2`$, machine-zero norms `< 5.7e-16` on both mandatory half-periods at $`24^2, 48^2`$, and `0.707107` = $`1/\sqrt{2}`$ on the conserved half-period).*

| Method / Arc | $`k`$ | Grid $`n`$ | Nodes | $`\delta`$ / $`\min u_1 v_1`$ | Block Low / Norm $`\delta = 1`$ | Norm Excess / Norm 2nd Mand. | Norm Conserved |
|---|---:|---:|---:|---:|---:|---:|---:|
| `log` (join) | `8` | `48` | `56` | `0.05` | `39.651611` | `21.301695` | — |
| `log` (join) | `8` | `48` | `56` | `0.02` | `37.030824` | `12.741222` | — |
| `log` (join) | `8` | `48` | `56` | `0.01` | `35.781605` | `11.156524` | — |
| `log` (join) | `8` | `48` | `56` | `0.005` | `34.877443` | `11.164209` | — |
| `log` (join) | `12` | `60` | `88` | `0.05` | `29.956819` | `20.130741` | — |
| `log` (join) | `12` | `60` | `88` | `0.02` | `27.968342` | `10.967134` | — |
| `log` (join) | `12` | `60` | `88` | `0.01` | `26.783513` | `8.921825` | — |
| `log` (join) | `12` | `60` | `88` | `0.005` | `25.862362` | `8.467508` | — |
| `p` (far) | `12` | `48` | `72` | `0.01` | `20.017436` | `5.684211` | — |
| `p` (far) | `12` | `48` | `72` | `0.005` | `19.955266` | `4.638697` | — |
| `p` (far) | `12` | `48` | `72` | `0.002` | `19.885444` | `4.135766` | — |
| `p` (far) | `20` | `60` | `104` | `0.01` | `12.565616` | `5.659629` | — |
| `p` (far) | `20` | `60` | `104` | `0.005` | `12.541798` | `4.598822` | — |
| `p` (far) | `20` | `60` | `104` | `0.002` | `12.514793` | `4.092520` | — |
| `p` (far) | `20` | `60` | `132` | `0.002` | `12.514793` | `4.092520` | — |
| `A` (pairs) | — | `12` | — | `-0.245702` | — | — | — |
| `A` (pairs) | — | `24` | — | `-0.370590` | `5.448e-16` | `3.992e-16` | `0.707107` |
| `A` (pairs) | — | `48` | — | `-0.370590` | `5.322e-16` | `3.950e-16` | `0.707107` |
| `B` (pairs) | — | `12` | — | `0.159369` | — | — | — |
| `B` (pairs) | — | `24` | — | `-0.017037` | `5.242e-16` | `4.779e-16` | `0.707107` |
| `B` (pairs) | — | `48` | — | `-0.017037` | `5.603e-16` | `4.899e-16` | `0.707107` |

---

<a id="p221"></a>
## 5. Exact Zero Morse Index on the Full Slow Line and Nonlinear Relaxed Tail-Interaction Asymptotics (Package 221)

### Tier I — Exact Continuum and Computer-Assisted Results

**Theorem 5.1 (Computer-Assisted Binary64 Interval Certificate of Exact Zero Morse Index and Strict Local $`H^1`$-Minimality of Arcs $`A`$ and $`B`$ on $`\mathbb{R}`$).**
*Consider the full holomorphic degree-4 slow functional $`\mathcal{A}[p] = \int_{\mathbb{R}} (\tfrac{1}{2}\|p_s\|_{L^2(X)}^2 + G(p) - G_0)\,ds`$ on $`X = \mathbb{C}/(2, \tau)`$ (allowing all holomorphic slices including bundle translations; not a theorem for non-holomorphic finite-$`h`$ slices or full-PDE time evolution) along the exact stationary arcs $`C_A(t), C_B(t)`$ of Theorem 4.1:*
1. *(Exact 11-coordinate decomposition and mandatory `(Xd, Xb)` coupling.) Parameterizing nearby holomorphic spinors as $`a = b + \sum q_i u_i`$ ($`b = C_j(t), d = \partial_t b`$, four complex matrices on $`d`$ and three Hermitian matrices on $`b`$), bundle translations are **identically orthogonal** to all fixed-bundle variations and rotations by the exact divergence identity*

```math
\partial_{\bar w}\frac{b^\dagger u}{b^\dagger b} = \frac{\overline{b \wedge b_w}\,(b \wedge u)}{(b^\dagger b)^2},
```

   *while the $`SO(3)`$ frame velocity $`\omega`$ along $`s`$ is eliminated pointwise by Schur complement (including the map derivative of the angular generator $`\Omega\,i M a`$). Under the three circle isometries of Theorem 4.1, the 11 reduced coordinates decompose orthogonally into:*
   - *Two isometric 3-component first-involution-odd blocks: `(Y_0 d, i Y_0 d, Y_0 b)` with angular generator `i Y_0` ($`J_2 = -1`$) and `(Z_0 d, i Z_0 d, Z_0 b)` with `i Z_0` ($`J_2 = +1`$), exchanged orthogonally by $`J_3`$.*
   - *Four first-involution-even directions ($`\epsilon = +1`$ on $`A`$, $`-1`$ on $`B`$): tangent `d` $`(+, +)`$, decoupled scalar `id` $`(+, -)`$ (zero angular velocity by character parity), **coupled 2×2 block** `(X_0 d, X_0 b)` $`(-, \epsilon)`$ (non-zero mixed kinetic/potential coupling — treating these as separate scalars was falsified in `MIXED.md`), and scalar `i X_0 d` with generator `i X_0` $`(-, -\epsilon)`$.*
2. *(Rigorous binary64 interval certificate and uniform $`H^1`$ transverse coercivity.) Adding exact total-derivative Riccati gauges $`(q^{\mathsf{T}} R_{\mathrm{g}} q)' = v q^{\mathsf{T}} R_{\mathrm{g}, t} q + 2 q'^{\mathsf{T}} R_{\mathrm{g}} q`$ ($`R_{\mathrm{g}} \equiv 0`$ on $`B`$; degree-16 rational Chebyshev polynomial `raw/trial.json`/1000 in $`4t/\pi - 1`$ on $`A`$'s 3-block, $`-70\sin(4t)`$ on `i X_0 d`, $`-15\sin(4t)`$ on `X_0 d`, all integrating to $`0`$ on $`C_c^\infty(\mathbb{R})`$), rational strip majorants (`major.py`: separate complex strip widths $`0.32/(2\pi)`$ in $`X_1`$, $`0.64/(2\pi)`$ in $`X_2`$, $`0.42`$ in $`t`$, proving $`\lvert H\rvert > 0.15`$, quadrature errors $`< 10^{-5}`$ for Hessian / $`< 10^{-12}`$ for $`G`$ and kinetic on $`224 \times 112`$ spatial grids, trigonometric interpolation errors $`< 10^{-4}`$ / $`< 10^{-10}`$ on 81 $`t`$-nodes) and conservative binary64 interval arithmetic (`bound.cpp`, standard round-to-nearest binary64 and correctly rounded `sqrt`, no system `sin`/`cos`/`exp`) certify strict positivity of all sequential Schur pivots after subtracting $`50 I`$ in rescaled variables $`(q, q'/50, \omega/50)`$ across the entire closed interval $`t \in [0, \pi/2]`$ with **zero failures** (`15542` subintervals, depth `15`, outward-floored min pivot lower edge `0.831997923` on $`A`$; `2` subintervals, depth `1`, min pivot `639.917184` on $`B`$; outward-rounded $`G_0 \in [1771.77006, 1771.77008]`$). Hence on all 10 transverse directions (extended from $`C_c^\infty`$ to all $`H^1(\mathbb{R})`$ by density and bounded coefficients),*

```math
\delta^2 \mathcal{A}_\perp \ge 50 \int_{\mathbb{R}} \left(\lvert q\rvert^2 + \frac{\lvert q'\rvert^2}{2500}\right) ds
```

   *(the constant `50` is coordinate-dependent, not a physical frequency; on arc $`A`$, the single-slice local 3-block Schur complement is strongly negative, `-7638.76` at $`\pi/8`$ and `-5342.35` at $`\pi/4`$, yet axial gradient cost completely overcomes it on $`\mathbb{R}`$).*
3. *(Exact zero Morse index and strict local $`H^1`$-minimality.) Combining Part 2 with the exact tangent factorization $`\int \lvert y' - (\partial_l\sqrt{2 W_{\mathrm{pot}}}) y\rvert^2\,ds`$ (whose unique $`H^1`$-kernel is $`\mathbb{R} l'`$, strictly coercive on the $`L^2`$-orthogonal complement of $`l'`$ by nondegenerate positive tail limits) proves that both arcs $`A`$ and $`B`$ have **exact Morse index 0 on the entire slow line $`\mathbb{R}`$** and are **strict local $`H^1`$-minima** modulo axial translation and discrete stabilizer representatives (since the Taylor remainder is $`O(\|\delta\|_{H^1}^3)`$ via $`H^1(\mathbb{R}) \hookrightarrow L^\infty(\mathbb{R})`$; in the unreduced full frame, global rotations/translations have no $`L^2`$ gap on $`\mathbb{R}`$, and neither global minimality nor 3D dynamical stability follows).*

**Theorem 5.2 (Exact Existence, Riccati/Green Formula, and Full Nonlinear Relaxed Asymptotics of the Tail-Interaction Coefficient $`\mathcal{D}`$).**
*Align an incoming arc $`B`$ and outgoing arc $`A`$ at the common background $`E`$ (oriented to unit twist $`\nu = 1 \bmod 8`$) with tail normalizations $`t_A(s) \sim e^{\lambda s}`$ ($`s \to -\infty`$) and $`t_B(s) \sim e^{-\mu s}`$ ($`s \to +\infty`$), where the certified left-endpoint interval bounds of `raw/bound.json` (`bound[2]`, `bound[6]`, expanded by `0.003` and `0.001`) establish the strict decay-rate separation*

```math
49 < 49.24094 \le \lambda \le 49.25182 < 50, \qquad 17 < 17.20223 \le \mu \le 17.20950 < 18, \qquad \lambda > 2\mu.
```

1. *(Exact existence and Green-operator formula for $`\mathcal{D}`$.) On the odd 3-component block of $`A`$ with frame velocity eliminated, let $`Q[q] = \int (q'^{\mathsf{T}} M_{\mathrm{jac}} q' + 2 q'^{\mathsf{T}} B_{\mathrm{jac}} q + q^{\mathsf{T}} C_{\mathrm{jac}} q)\,ds`$ and Jacobi operator $`J q = -(M_{\mathrm{jac}} q' + B_{\mathrm{jac}} q)' + B_{\mathrm{jac}}^{\mathsf{T}} q' + C_{\mathrm{jac}} q`$, which is boundedly invertible on $`H^1(\mathbb{R})`$ by Theorem 5.1. At the slice $`t_A(l) = \delta`$, the half-line minimal boundary matrix $`R_{\mathrm{Ric}}(l)`$ (with $`q(+\infty) = 0`$) is smooth and pole-free on all of $`\mathbb{R}`$, solving the Riccati ODE*

```math
R_{\mathrm{Ric}}' = (R_{\mathrm{Ric}} + B_{\mathrm{jac}})^{\mathsf{T}} M_{\mathrm{jac}}^{-1} (R_{\mathrm{Ric}} + B_{\mathrm{jac}}) - C_{\mathrm{jac}}, \qquad R_{\mathrm{Ric}}(+\infty) M_{\mathrm{jac},\infty}^{-1} R_{\mathrm{Ric}}(+\infty) = C_{\mathrm{jac},\infty} > 0.
```

   *Along the exact incoming $`B`$-direction $`e = (1, -1, 0)^{\mathsf{T}}/\sqrt{2}`$ ($`V_B V_A^* = e^{-i\pi/4} Y_0`$, norm-squared $`m_0`$ at $`E`$), let $`f`$ be any smooth cutoff matching $`e e^{-\mu s}`$ near $`-\infty`$ and $`0`$ near $`+\infty`$, with $`d_f = \lim_{l \to -\infty}\{Q_{[l,\infty)}[f] - \mu m_0 e^{-2\mu l}\}`$ (convergent since $`\lambda > 2\mu`$) and $`g = J f \in L^2(\mathbb{R})`$. Then the exact limiting junction coefficient exists, is finite, is independent of the cutoff $`f`$, and equals*

```math
\mathcal{D} = \lim_{\delta \downarrow 0} \frac{e^{\mathsf{T}} R_{\mathrm{Ric}}(l(\delta)) e - \mu m_0}{\delta^{2\mu/\lambda}} = d_f - \langle g, J^{-1} g\rangle
```

   *(note the strictly negative relaxation term $`-\langle g, J^{-1} g\rangle`$: bare linear superposition $`d_f`$ does not determine the sign of $`\mathcal{D}`$).*
2. *(Nonlinear local relaxed branch at large separation $`T`$.) Pin the two arc positions at separation $`T`$ by two compactly supported longitudinal-velocity secants (leaving all other shape, schedule, and frame coordinates completely free; no secants on odd directions). For all sufficiently large $`T`$, gluing at $`l = -2T/5`$ (where $`\lambda\cdot(2/5) > \mu`$, $`\epsilon = e^{-\mu T}`$, and odd-involution parity annihilates both linear and cubic terms in $`q`$), partition-of-unity coercivity (using Theorem 5.1 on two radius-$`2R`$ windows plus Theorem 2.1's positive background Hessian outside) and contraction in an $`O(\epsilon)`$ $`H^1`$-ball yield a unique local minimizing branch with exact full-relaxation expansion*

```math
\mathcal{A}_{\mathrm{loc}}(T) = \sigma_A + \sigma_B + \frac{1}{2}\mathcal{D}\,e^{-2\mu T} + o\bigl(e^{-2\mu T}\bigr).
```

   *Interpretation and honest boundary: if $`\mathcal{D} < 0`$, then $`u < \sigma_A + \sigma_B`$ (yielding strict binding $`u < x + y`$ whenever $`\sigma_A = x, \sigma_B = y`$); if $`\mathcal{D} > 0`$, the local branch approaches $`\sigma_A + \sigma_B`$ from above (any fixed increase in $`T`$ lowers static work at leading order), without ruling out a shorter-range bound state, global competitor, or higher-order $`h`$ effects, and without yielding the derivative of the remainder or dynamical acceleration. Furthermore, by Theorem 5.1, any smooth approximation $`y \approx J^{-1} g`$ gives the exact computable two-sided bracket $`D_y - \lVert g - J y\rVert_{L^2}^2/50 \le \mathcal{D} \le D_y`$ ($`D_y = d_f - 2\langle g, y\rangle + Q[y]`$), left open for future interval certification.*

### Tier II — Verified Primary Certificates (Tables 7–8)

**Table 7 (Package 221 · Rigorous Binary64 Interval Index Certificate and Independent Section-Matrix Audits).** *Top block: full-interval zero-Morse-index certification (`packet_221/raw/bound.json`, showing exact `0` failures, strictly outward-rounded $`G_0`$ enclosure `[1771.77006, 1771.77008]`, strictly outward-rounded left-endpoint decay-rate intervals — row `A (cert)` records $`\mu \in [17.20223, 17.20950]`$ from $`A`$'s left-endpoint odd 3-block `bound[2]` along the incoming $`B`$-direction, and row `B (cert)` records $`\lambda \in [49.24094, 49.25182]`$ from $`B`$'s left-endpoint odd 3-block `bound[6]` along the incoming $`A`$-direction — and outward-floored minimum accepted lower pivot edge `0.831997923` on `A`, `639.917184` on `B`). Bottom block: independent section-matrix audit across $`n = 32, 48, 64`$ (`raw/response.json['audit']`), documenting both $`A`$'s strongly negative single-slice 3-block Schur complement (`-7638.76`, `-5342.35`) overcome on $`\mathbb{R}`$ and the $`n = 32`$ coarse-grid false negative `-14.030056` in the coupled `(X_0 d, X_0 b)` block that flips cleanly to `+695.101895` at $`n = 64`$ (rejected as a descent witness in `REJECTED.md`).*

| Arc / Audit | $`t`$ / Depth | Grid $`n`$ / Intervals | Local 3-Blk / Min Pivot | Local 2-Blk / $`\min G_0`$ | Direct $`D^2`$ / $`\max G_0`$ | FD `2e-4` / Left Exp Lo | FD `1e-4` / Left Exp Hi | Failures |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `A` (cert) | `15` | `15542` | `0.831997923` | `1771.77006` | `1771.77008` | `17.20223` ($`\mu`$) | `17.20950` ($`\mu`$) | `0` |
| `B` (cert) | `1` | `2` | `639.917184` | `1771.77006` | `1771.77008` | `49.24094` ($`\lambda`$) | `49.25182` ($`\lambda`$) | `0` |
| `A` (audit) | `π/8` | `32` | `-7639.42725` | `4113.080691` | `6223.67730` | `6223.67722` | `6223.67734` | — |
| `A` (audit) | `π/8` | `48` | `-7638.76515` | `4118.272662` | `6222.95693` | `6222.95686` | `6222.95693` | — |
| `A` (audit) | `π/8` | `64` | `-7638.76493` | `4118.274682` | `6222.95661` | `6222.95654` | `6222.95674` | — |
| `A` (audit) | `π/4` | `32` | `-5345.66221` | `-14.030056` | `17415.54910` | `17415.54934` | `17415.54915` | — |
| `A` (audit) | `π/4` | `48` | `-5342.35768` | `692.199059` | `17338.47088` | `17338.47107` | `17338.47075` | — |
| `A` (audit) | `π/4` | `64` | `-5342.35137` | `695.101895` | `17338.15053` | `17338.15070` | `17338.15043` | — |
| `B` (audit) | `π/8` | `32` | `6949.69171` | `658.369972` | `3696.18392` | `3696.18404` | `3696.18397` | — |
| `B` (audit) | `π/8` | `48` | `6949.69149` | `658.369965` | `3696.18388` | `3696.18399` | `3696.18397` | — |
| `B` (audit) | `π/8` | `64` | `6949.69149` | `658.369965` | `3696.18388` | `3696.18399` | `3696.18392` | — |
| `B` (audit) | `π/4` | `32` | `6064.20359` | `601.197731` | `3817.90641` | `3817.90651` | `3817.90651` | — |
| `B` (audit) | `π/4` | `48` | `6064.20265` | `601.197725` | `3817.90622` | `3817.90633` | `3817.90628` | — |
| `B` (audit) | `π/4` | `64` | `6064.20265` | `601.197725` | `3817.90622` | `3817.90633` | `3817.90624` | — |

**Table 8 (Package 221 · Full-Line Riccati Matrix Runs and Normalized Tail-Junction Excess Down to $`\delta = 2 \times 10^{-5}`$).** *Top block: three full-line Riccati ODE integrations on $`x = \log\tan t_A`$ (`packet_221/raw/response.json['runs']`), verifying midpoint compatibility and asymmetry `< 2.2e-13`. Bottom block: normalized tail-junction excess $`(e^{\mathsf{T}} R_{\mathrm{Ric}}(l(\delta)) e - \mu m_0)/\delta^{2\mu/\lambda}`$ across all 9 cutoffs down to $`\delta = 2 \times 10^{-5}`$ compared with Package 220 `FAR` (`raw/reference.json`, `—` for $`\delta < 0.002`$), providing non-interval numerical evidence of $`\mathcal{D} \approx +3.88 > 0`$ (formal interval sign proof remains open).*

| Run / Cutoff $`\delta`$ | Grid $`n`$ / `48, x0=12` | Axial $`k`$ / `64, x0=14` | Edge $`x_0`$ / `64, x0=12` | Tol / `FAR` (220) | $`\lambda`$ | $`\mu`$ | $`m_0`$ | Midpoint Lowest Root |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `run 1` | `48` | `40` | `12` | `1e-08` | `49.2463776` | `17.2058643` | `2.42657237` | `74.685437` |
| `run 2` | `64` | `64` | `14` | `1e-10` | `49.2463807` | `17.2058643` | `2.42657237` | `74.701185` |
| `run 3` | `64` | `64` | `12` | `1e-08` | `49.2463807` | `17.2058643` | `2.42657237` | `74.701255` |
| `0.01` | `5.662677` | `5.658510` | `5.658418` | `5.659629` | — | — | — | — |
| `0.005` | `4.610243` | `4.599426` | `4.599334` | `4.598822` | — | — | — | — |
| `0.002` | `4.114406` | `4.095350` | `4.095258` | `4.092520` | — | — | — | — |
| `0.001` | `3.989769` | `3.965445` | `3.965353` | — | — | — | — | — |
| `0.0005` | `3.941963` | `3.913242` | `3.913150` | — | — | — | — | — |
| `0.0002` | `3.922346` | `3.888990` | `3.888898` | — | — | — | — | — |
| `0.0001` | `3.919194` | `3.883070` | `3.882978` | — | — | — | — | — |
| `5e-05` | `3.919312` | `3.880934` | `3.880842` | — | — | — | — | — |
| `2e-05` | `3.920949` | `3.880228` | `3.880136` | — | — | — | — | — |

---

## 6. Tier III — Explicit Exclusions, Falsified Controls, and Open Ledger (Table 9)

### 6.1 Rejected Probes and Falsified Shortcuts Across Packages 218–221

1. **Package 218 (`packet_218/REJECTED.md`):**
   - *Diagonal / single-norm dual test without rank identity:* failed to certify positivity; the exact rank-two cubic identity $`Y^3 - 4 Y^2 + (8 - 2\sum\lvert r_i\rvert^2) Y = 0`$ and character mixing across $`g, g + 2`$ on $`r_2 \ge 1/2`$ were essential.
   - *Preliminary zero-group column projection bug:* an early positive certificate with an erroneous zero-group column/projection choice was discarded and replaced by explicit monomial differences verified directly in the full canonical polynomial.
   - *Near-degenerate `neck` grid control:* at $`N = 24, 48`$, `neck` fails both degree and two-grid cost tolerances (`111202.75` vs. `69177.34`) and is excluded from grid verification; boundary exclusion is proved rigorously by Morrey $`W^{1,4}`$ compactness instead.
   - *Scope exclusions:* global optimality holds at fixed periods/area and does not select equilibrium area or free-lattice stability; zero mixed degrees belong to the full column (individual halves have no conserved charges).
2. **Package 219 (`packet_219/REJECTED.md`):**
   - *Half-Hopf assignment to single odd pieces:* strictly invalid because orbit closure on non-zero transverse degree is essential; only relative double-coset classes exist.
   - *Omitting determinant correction or taking $`U = I`$:* $`A`$ and $`B`$ share the same real resultant $`(\cos^4 t + \sin^4 t)^2`$, so removing $`4\arg\det U`$ destroys the class distinction, while $`U = I`$ hits a common zero ($`R_{\mathrm{res}} = (1 - c^4)^2`$).
   - *Comparing unoptimized trial parameterizations:* releasing the 5 isometry velocities reverses the trial cost ordering (`241.78 vs. 221.53` raw $`\to`$ `196.09 vs. 207.47` free), confirming that trial lengths cannot decide $`u`$ vs. $`x + y`$.
   - *Equating static decay exponents with dynamical frequencies or assuming symmetry survives unconstrained minimization:* both are explicitly rejected.
3. **Package 220 (`packet_220/REJECTED.md`):**
   - *Coarse $`24^2, k = 4`$ curvature on arc $`A`$:* gave `12.26` vs. `58.42` upon mesh refinement — rejected; replaced by exact-circle $`48^2, 60^2`$ verification.
   - *Auxiliary $`\gamma = 1/3`$ quadratic grading and log-map junction values:* the $`\gamma = 1/3`$ run used quadratic rather than planned cubic clustering (retaining an integrable $`u^{-1/3}`$ edge singularity), and the log-map junction excess (`8.47` at $`\delta = 0.005`$) dropped to `4.60` when the far end was released (`FAR`), disqualifying log-map values as asymptotic limits.
   - *Coarse $`12^2`$ false exclusion on midpoint pairs for arc $`B`$:* yielded `min u_1 v_1 = +0.159369 > 0` on every grid node, falsely missing the mandatory sign flip resolved at $`24^2, 48^2`$ (`-0.017037`).
4. **Package 221 (`packet_221/REJECTED.md`):**
   - *Single-slice negative 3-block Schur complement on $`A`$ as an instability witness:* persists under grid refinement (`-7638.76` at $`\pi/8`$, `-5342.35` at $`\pi/4`$), yet ignores axial gradient cost; Theorem 5.1 proves strict positivity on the full slow line $`\mathbb{R}`$.
   - *Incomplete 4-scalar even-sector split and coarse $`32^2`$ `-14.03` artifact:* `X_0 d` and `X_0 b` share both extra characters and have non-zero mixed coupling; the `-14.030056` root at $`n = 32`$ flips to `+692.199` ($`n = 48`$) and `+695.102` ($`n = 64`$) and is rejected as a descent witness.
   - *Intermediate development bugs caught before sealing:* missing factor of 2 in interpolant normalization, 3-variable dimension/kinetic label conflict (caught via $`G_0`$ mismatch), and a forbidden fictitious `i X_0` velocity on `id` were all fixed and verified against independent evaluations before final certification.

### 6.2 Complete Open Ledger (Table 9)

**Table 9 (Tier III · Complete `OPEN` Ledger Across Packages 218–221).** *Every open problem documented verbatim across `packet_218..221/OPEN.md` (`14` rows total: `4` from 218, `3` from 219, `4` from 220, `3` from 221), retaining exact scope and honest `open` polarity.*

| ID | Pkg | Archive Provenance | Open Mathematical / PDE Problem | Status |
|---|---|---|---|---|
| `OPEN-218-1` | 218 | `packet_218/OPEN.md` | Derive an explicit nonzero threshold $`\beta_* > 0`$ up to which global coercivity of Theorem 2.2(1) holds on $`X = \mathbb{C}/(2, \tau)`$, or extend it across the entire interval $`0 < \beta < 1/2`$ (quantitatively controlling non-holomorphic competitors near branch points via $`\lvert Z_{\mathrm{vec}}\rvert - (1 + t_{\mathrm{sc}} j)`$). | `open` |
| `OPEN-218-2` | 218 | `packet_218/OPEN.md` | Determine the optimal path attaining the open-column limiting coefficient $`\mu`$ in Theorem 2.2(2): single cohesive transition vs. separated transitions with cancelling mixed degrees (resolved structurally in Package 219 into $`u < x + y`$ vs. $`u = x + y`$, exact strict inequality still open). | `open` |
| `OPEN-218-3` | 218 | `packet_218/OPEN.md` | Extend the global transverse minimum certificate to variable lattice shapes (free torus moduli) and arbitrary cover degree $`d`$. | `open` |
| `OPEN-218-4` | 218 | `packet_218/OPEN.md` | Investigate real free-column time evolution, existence of exact localized 3D stationary extrema, and lifetime at finite $`\beta > 0`$ (conservation laws and positive static infimum do not imply dynamical persistence). | `open` |
| `OPEN-219-1` | 219 | `packet_219/OPEN.md` | Decide strict binding $`u < x + y`$ vs. equality $`u = x + y`$ globally across all holomorphic degree-4 paths (testing global unconstrained minimization of odd types $`A, B`$, verifying tail alignment and remote competitors). | `open` |
| `OPEN-219-2` | 219 | `packet_219/OPEN.md` | If both odd-type symmetries survive global minimization so leading tails remain orthogonal, resolve binding vs. separation via next-order interaction along transitions or a global lower bound (sharpening the $`d_*`$ criterion of Theorem 3.2(2)). | `open` |
| `OPEN-219-3` | 219 | `packet_219/OPEN.md` | At finite $`\beta > 0`$ in the full 3D problem, establish existence, stability, lifetime, free motion of separated pieces, explicit smallness radius $`\beta_*`$, and the sign of the next-order $`O(h^2)`$ correction when leading slow costs tie. | `open` |
| `OPEN-220-1` | 220 | `packet_220/OPEN.md` | Rigorously compute the full-line Morse index of the paired 3-component transverse systems and even-sector directions on arcs $`A, B`$ (closed for the reduced holomorphic slow problem in Package 221 Theorem 5.1; full 3D finite-$`\beta`$ and temporal spectrum remain open). | `open` |
| `OPEN-220-2` | 220 | `packet_220/OPEN.md` | Determine whether the stationary circle lengths $`\sigma_A, \sigma_B`$ equal the symmetric minima $`x_s, y_s`$ and global unconstrained odd minima $`x, y`$, or whether a remote lower-cost path or cohesive competitor exists outside their local neighborhoods. | `open` |
| `OPEN-220-3` | 220 | `packet_220/OPEN.md` | Construct the limiting $`\delta \downarrow 0`$ junction operator and nonlinear gluing to evaluate $`u - x - y`$ (operator and local expansion constructed in Package 221 Theorem 5.2; rigorous sign of $`\mathcal{D}`$ and global nonlinear comparison remain open). | `open` |
| `OPEN-220-4` | 220 | `packet_220/OPEN.md` | Establish finite-$`\beta`$ continuation of arcs $`A, B`$, next-order selection on ties, dynamical stability, wave-induced creation, sharpness of the $`\sqrt{2}`$ chord bound, and minimum number of aperture pair measurements ($`\le 6`$ vs. $`4`$) for arbitrary transitions. | `open` |
| `OPEN-221-1` | 221 | `packet_221/OPEN.md` | Obtain a rigorous interval-arithmetic proof of the sign of $`\mathcal{D}`$ via the exact two-sided bound $`D_y - \lVert g - J y\rVert_{L^2}^2/50 \le \mathcal{D} \le D_y`$ (with analytical tail density subtraction before rounding), upgrading the numerical evidence `3.88` to a theorem. | `open` |
| `OPEN-221-2` | 221 | `packet_221/OPEN.md` | Resolve the global outcome: whether $`A`$ and $`B`$ are global minimizers of their respective odd types and whether a cohesive or finite-separation global competitor satisfies $`u < x + y`$ (zero Morse index and large-$`T`$ positive $`\mathcal{D}`$ are strictly local). | `open` |
| `OPEN-221-3` | 221 | `packet_221/OPEN.md` | Move beyond the slow holomorphic limit: prove continuation of arcs $`A, B`$ at $`h > 0`$, include non-holomorphic transverse modes, control the joint limit $`T \to \infty, h \downarrow 0`$, and establish time-dependent stability and free wave-collision creation. | `open` |

---
