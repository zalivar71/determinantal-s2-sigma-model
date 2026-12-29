# Study LXI

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Parameterization, and Verification Architecture

All dynamical, variational, spectral, and topological results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$) specialized to the quiet uniform vacuum ($`a_{\mathrm{vac}} = 0, b_{\mathrm{vac}} = 1`$):

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(1)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad N(t, x, y, z) \in S^2 \subset \mathbb{R}^3,
```

with parameter $`\alpha \ge 0`$, rescaled parameter $`\beta = \alpha/(1 + 2\alpha) \in [0, 1/2)`$ ($`1 - 2\beta = (1 + 2\alpha)^{-1}`$), and spacetime determinant $`D = \det(I + \sum_{i=1}^3 B_i B_i^{\mathsf{T}} - u_{\mathrm{vel}} u_{\mathrm{vel}}^{\mathsf{T}}) > 0`$ ($`B_i = \partial_i N`$, $`u_{\mathrm{vel}} = \partial_t N`$). In terms of $`\beta`$, the action density is identically

```math
e_\beta(D) = -\mathcal{L}_\alpha = (1 - 2\beta)(\sqrt{D} - 1) + \beta(D - 1) = (\sqrt{D} - 1) + \beta(\sqrt{D} - 1)^2,
```

with canonical momentum, Noether $`SO(3)`$ charge density and axial flux, energy density, spatial momentum density, and pullback area two-form on $`D > 0`$ given by

```math
M_{\mathrm{kin}} = \bigl[(1 - 2\beta)\sqrt{D} + 2\beta D\bigr] C_{\mathrm{st}}^{-1}, \qquad \Pi = M_{\mathrm{kin}}\,u_{\mathrm{vel}}, \qquad q_{\mathrm{vec}} = N \times \Pi, \qquad J_i^{\mathrm{cur}} = -N \times M_{\mathrm{kin}} B_i, \qquad \mathcal{E} = \Pi \cdot u_{\mathrm{vel}} + e_\beta, \qquad p_i = -\Pi \cdot B_i,
```

where $`C_{\mathrm{st}} = I + \sum_{i=1}^3 B_i B_i^{\mathsf{T}} - u_{\mathrm{vel}} u_{\mathrm{vel}}^{\mathsf{T}}`$ acts on $`T_N S^2`$. Because several standard letters (`h`, `x`, `t`, `B`, `L`, `Q`) serve distinct canonical roles across Packages 222–225, every local symbol is declared explicitly inside each theorem and disambiguated by subscripts whenever two meanings coexist (specifically: $`h = \sqrt{\beta}`$ in Sections 2–3 vs. finite-element step $`\Delta x_{\mathrm{FE}}`$ in Section 3 vs. annular exponent $`h_{\mathrm{ring}} \in \{3/4, 5/4\}`$ and nine-sector strain $`h_{\mathrm{fan}} = 0.232107394032`$ in Section 5; $`x = \sin^2(2t)`$ in Section 2 vs. axial log-tangent coordinate $`x_{\mathrm{ax}} = \log\tan t`$ in Section 3 vs. precession-scale variable $`x_{\mathrm{cr}} = H u^2`$ in Section 4).

Throughout this monograph:
- **Tier I (Continuum Theorems & Exact Integer Certificates):** Exact PDE continuation theorems, spectral/coercivity bounds, Ward/symmetry prohibitions, second-variation scattering and memory identities, competing-compliance selection and precession-crossover proofs, and mapping-torus / shear-algebra theorems derived strictly from the unmodified action with complete hypotheses.
- **Tier II (Verified Certificates, Tables 1–8):** Every numeric token in every row and column of Tables 1–8 (including column 0–1 floats and table captions) is sign-sensitively bound by `verify_paper_lxi.py` directly against primary JSON certificates inside `PAPER_LXI_PRIMARY_INPUTS.zip`, with strict outward-only rounding (`floor` on lower bounds, `ceil` on upper bounds) for all certified enclosures. (Note on curated provenance: internal cross-check notes, local-path reproduction scripts, auxiliary `.sha256` digests, `science/*` generators, and `source table` bundles are omitted from `PAPER_LXI_PRIMARY_INPUTS.zip` solely for internal-path and privacy hygiene and itemized by exact SHA-256 in `manifest.json`, while every independently derived mathematical formula underlying `compare.json`, `weight.json`, `cross.json`, `fan.json`, and `centre.json` is stated self-containedly here and re-verified from scratch against the verbatim primary JSONs by `verify_paper_lxi.py`.)
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 9):** Every rejected reading, negative control, and remaining open PDE/variational/spectral problem across Packages 222–225 is documented explicitly with verified `packet_222..225/` archive provenance.

---

<a id="p222"></a>
## 2. Static Continuation, Full-Tube Local Minimality, Boosted Budgets, and Protected Threshold Exclusion (Package 222)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Exact Static Continuation of Both Degree-4 Transition Arcs, Unconstrained Morse Index Zero, Strict Tubular Local Minimality, and Exact Boosted Budgets).**
*Fix the flat double triangular torus $`X`$ with periods $`2`$ and $`\tau = e^{i\pi/3}`$ (cross-sectional area $`\sqrt{3}`$, transverse degree $`+4`$), axial line $`\mathbb{R}_z`$, quiet uniform vacuum ($`a = 0`$), $`\beta = \alpha/(1 + 2\alpha) > 0`$, and slow scale $`h = \sqrt{\beta}`$, $`s = h z`$. Let $`p_j(t) = [E\cos t + V_j O\sin t]`$ ($`j \in \{\mathrm{A}, \mathrm{B}\}`$) denote the two regular holomorphic transition arcs of Package 220 joining the periodic triangular support orbit $`K_\beta`$ of Package 218.*

1. *(Exact static continuation and excess-energy expansion, `LIFT.md`.) For all sufficiently small $`\beta > 0`$ (**no explicit numerical upper bound $`\beta_0`$ is established**), **each** of the two arcs `A` and `B` continues to a smooth exact static solution $`N_\beta`$ of the full unmodified determinantal Euler–Lagrange PDE on $`X \times \mathbb{R}_z`$, critical with respect to **all** smooth variations with compact axial support (not restricted to the symmetry subspace). As $`s \to \pm\infty`$, $`N_\beta`$ converges exponentially in $`s`$ (in every fixed $`H^k`$ norm) to exact reconstructed periodic triangular supports in $`K_\beta`$ (possibly with distinct registrations), preserving the relative transition types `A`, `B` of Package 219. On bounded smooth static jets ($`B = d_X N`$, $`j = N \cdot (N_x \times N_y)`$, $`C = I + B B^{\mathsf{T}}`$, $`D_2 = \det C = 1 + \lvert B\rvert^2 + j^2`$, $`A_{\mathrm{ax}} = D_2 N_s^{\mathsf{T}} C^{-1} N_s`$, $`D = D_2 + \beta A_{\mathrm{ax}} \ge 1`$), the cross-sectional density expands as $`F + \beta B_1 + \beta^2 B_2 + O(\beta^3)`$ with*

```math
F = \int_X (\sqrt{D_2} - 1), \qquad B_1 = \int_X \left[(\sqrt{D_2} - 1)^2 + \frac{A_{\mathrm{ax}}}{2\sqrt{D_2}}\right], \qquad B_2 = \int_X \left[A_{\mathrm{ax}}\left(1 - \frac{1}{\sqrt{D_2}}\right) - \frac{A_{\mathrm{ax}}^2}{8 D_2^{3/2}}\right],
```

   *and the total excess energy over the exact reconstructed support density $`w_\beta`$ satisfies*

```math
\mathcal{W}_\beta = \int_{\mathbb{R}} \left(\int_X e_\beta - w_\beta\right) dz = h\bigl(\sigma_j + \beta c_j + O(\beta^2)\bigr), \qquad \sigma_j = \int_0^{\pi/2}\sqrt{2 W m}\,dt, \qquad c_j = \int_{\mathbb{R}} \Bigl[B_2(p) - \tfrac12\bigl(\langle g, L_p^{-1} g\rangle - \langle g_e, L_e^{-1} g_e\rangle\bigr)\Bigr]\,ds,
```

   *where $`W = G - G(E)`$, $`G = \int_X j^2`$, $`m = \lVert p_t\rVert_2^2`$, $`L_p = (DU)^*(1 + j)^{-1} DU`$ is uniformly coercive on $`T_p\mathcal{M}^\perp \cap H^1(X)`$, $`g = \delta_w\int B_1\,ds\rvert_{p, 0}`$, and the endpoint subtraction is mandatory for integrability (the sign of $`c_j`$ is not fixed by this asymptotics). Existence uses **only** the 1D fixed-symmetry scalar sector ($`l_0' = \sqrt{2 W(l_0)}`$) and nondegeneracy of the support, never the full 11-coordinate index of Package 221. Every exact static profile satisfies the six exact axial first integrals*

```math
\int_X (N_z \cdot e_{N_z} - e_\beta) = -w_\beta, \qquad \int_X e_{N_z} \cdot Y(N) = 0
```

   *for all five continuous symmetry generators $`Y`$ (two transverse translations and three target rotations).*
2. *(Full second variation, unconstrained Morse index zero, zero modes, essential spectrum, and resolvent bound, `FORM.md`.) Parametrizing arbitrary variations around $`N_\beta`$ by the 11 holomorphic shape coordinates $`q`$ transverse to the 5 continuous isometries, the 5-dimensional isometry velocity $`r'`$ acting **after** normal reconstruction, and an arbitrary normal perturbation $`\eta \in H^1(X)`$, define $`D_q^2 = \lVert q\rVert_{H^1_s}^2 + \lVert r'\rVert_2^2`$ and $`D_n^2 = \beta^{-1}\lVert\eta\rVert_{L^2_s H^1_X}^2 + \lVert\eta_s\rVert_2^2`$. For all sufficiently small $`\beta > 0`$, the divided Hessian $`Q_\beta`$ satisfies uniform block estimates $`\lvert Q_{qq} - \mathcal{A}''[q, r]\rvert \le C\beta D_q^2`$, $`c D_n^2 \le Q_{nn} \le C D_n^2`$, and $`\lvert Q_{qn}\rvert \le C h D_q D_n`$ without frequency restriction. Invoking the interval-certified slow index of Package 221 solely to lift symmetry constraints yields on the single linear phase slice $`\int q_l y\,ds = 0`$ ($`y = l_0'`$):*

```math
Q_\beta \ge c_1\bigl(D_q^2 + D_n^2\bigr)
```

   *(with **no** $`\lVert r\rVert_2`$ gap). Consequently, for both `A` and `B`, the unconstrained Morse index is **0**, the unique $`L^2`$ zero mode is axial translation $`\partial_s N_\beta`$, all bounded smooth zero-frequency solutions are spanned by $`\partial_s N_\beta`$ and the five global isometries, and relative to the strictly positive static kinetic metric $`M_\beta = [(1 - 2\beta)\sqrt{D} + 2\beta D](C + \beta N_s N_s^{\mathsf{T}})^{-1}`$ (no gyroscopic term at rest) the full essential spectrum is $`[0, \infty)`$ (five massless support channels $`\omega^2 = k_z^2`$). Moreover, the resolvent of $`Q_\beta`$ relative to $`M_\beta`$ at spectral parameter $`-1`$ differs in operator norm by $`O(\beta)`$ from the leading slow resolvent extended by zero on normals (shifting isolated slow levels in a protected sector by $`O(\beta^2)`$ in $`\omega^2`$ and $`O(\beta^{3/2})`$ in $`\omega = O(h)`$, without by itself controlling thresholds, embedded levels, complex poles, or degenerate splittings).*
3. *(Strict tubular local minimality at fixed $`\beta`$, `LOCAL.md`.) For each sufficiently small **fixed** $`\beta > 0`$, both `A` and `B` strictly minimize the excess energy modulo global isometries and axial translation among all smooth configurations admitting a frame-tracked representation with $`g(s)`$ in the 5D connected isometry group, uniformly small $`q, q', \eta, d_X\eta, \eta_s`$ and logarithmic frame velocity $`\Omega = g^{-1} g'`$, and finite $`D_q, D_n`$ (with $`\Omega`$ replacing $`r'`$ and **no** smallness requirement on total accumulated angle/shift or fixed endpoints of $`g`$). This is a smooth tubular local minimum, **not** a uniform-in-time energy neighborhood: arbitrarily large accumulated angles can still be achieved over long intervals at vanishing energy cost, reconciling strict local minimality with the absence of a full spectral gap.*
4. *(Exact boosted family and slice-vanishing vector charge, `MOTION.md`.) For every $`\lvert v\rvert < 1`$ and $`\gamma = (1 - v^2)^{-1/2}`$, $`N_v(x, y, z, t) = N_\beta(x, y, \gamma(z - v t))`$ solves the full unmodified 3+1D PDE with unchanged determinant $`D`$. With resting axial derivative $`Z_{\mathrm{ax}} = e_{N_z} = M_\beta N_z`$ and $`K = Z_{\mathrm{ax}} \cdot N_z`$, pointwise densities and axial stress are*

```math
E_v = e_\beta + \gamma^2 v^2 K, \qquad p_z = \gamma^2 v K, \qquad p_i = \gamma v Z_{\mathrm{ax}} \cdot N_i \; (i = x, y), \qquad \mathbf{q} = -\gamma v\, N \times Z_{\mathrm{ax}}, \qquad T_{zz} = \gamma^2 K - e_\beta
```

   *(pointwise $`K`$ cannot be replaced by $`e_\beta`$; background subtraction is mandatory). Integrating over every cross-section via the six axial first integrals yields $`\int_X K = \int_X e_\beta - w_\beta`$ and exact global budgets*

```math
E_{\mathrm{exc}}(v) = \gamma\mathcal{W}_\beta, \qquad P_z(v) = \gamma v\mathcal{W}_\beta, \qquad \frac{dP_z}{dv} = \gamma^3\mathcal{W}_\beta, \qquad P_x(v) = P_y(v) = 0, \qquad \mathbf{Q}(v) \equiv \mathbf{0}
```

   *on **every** cross-section (even though pointwise charge density $`\mathbf{q}`$ is generally nonzero). Resting inertia $`dP_z/dv\rvert_{v=0} = \mathcal{W}_\beta`$ equals the kinetic norm squared $`\int N_z^{\mathsf{T}} M_\beta N_z\,dX\,dz`$ of the localized translation mode. Uniform boosts do not model acceleration, collisions, or dynamical creation.*

**Theorem 2.2 (Protected Fixed-Symmetry Threshold Exclusion via Exact Integer Partner Certification, `EDGE.md` & `CERT.md`).**
*Restrict to the common fixed subspace of the three joint symmetry operations of Package 220 (which eliminates all five massless support channels while allowing arbitrary symmetry-preserving normal deformations). Let $`\Lambda_\beta = \min_e \Lambda_e(\beta)`$ denote the exact lower continuum threshold in units $`\omega^2/\beta`$ relative to $`M_\beta`$, where at each reconstructed end $`e`$,*

```math
\Lambda_e(\beta) = \lambda^2 + \beta\bigl(\mathcal{V}''(l_e) - \lambda^2 \mathcal{M}_1(l_e)\bigr) + O(\beta^2), \qquad \mathcal{V}(l) = -\tfrac12\langle g_0, L_p^{-1} g_0\rangle, \qquad \lambda^2 = \frac{8 w'(0)}{m(0)},
```

*where $`g_0 = \delta_w \int_X (\sqrt{D_2} - 1)^2\rvert_{p, 0}`$ is the purely transverse first variation (distinct from the axially integrated $`g`$ of Theorem 2.1) and $`\mathcal{M}_1(l_e)`$ is the $`\beta`$-derivative at $`0`$ of $`\int_X \partial_l S_\beta \cdot M_\beta(S_\beta)\partial_l S_\beta`$ along the normal-stationary cross-sectional branch $`S_\beta(l) = p - \beta L_p^{-1} g_0 + O(\beta^2)`$.*

1. *(Exact third-order factorization identity and certified partner positivity.) In $`x = \sin^2(2t) \in [0, 1]`$ with $`w(x) = W(t)`$, $`m(x) = \lVert p_t\rVert_2^2`$, and $`b = x(1 - x)`$, the Darboux-factorized operator $`J = D_1^* D_1`$ ($`D_1 = \partial_s - y'/y`$) and its partner $`D_1 D_1^*`$ have potentials*

```math
U_+ = \frac{16 b w'' + 8(1 - 2x) w'}{m} - \frac{8 b w' m'}{m^2}, \qquad U_- = \frac{16 b (w')^2}{m w} - U_+.
```

   *For **every** smooth pair $`(w, m)`$ with $`w(0) = 0`$, the cleared polynomial combination $`P(x) = m_0 w m^2(U_- - \lambda^2)`$ ($`m_0 = m(0), w_1 = w'(0)`$) vanishes identically to order 3 at $`x = 0`$ ($`P(0) = P'(0) = P''(0) = 0`$). From the four certified fixed-point cosine series ($`S = 2^{94}`$, $`320 \times 160`$ spatial quadrature, $`k \le 56`$ Chebyshev modes, total quadrature-plus-aliasing bound $`< 10^{-21}`$, `series.json`), exact integer/rational Bernstein-basis certification of $`P(x)/x^3`$ (degree `165`) minus the third-derivative Leibniz remainder divided by `6` establishes strict uniform positivity $`P(x)/x^3 > 0`$ on all of $`[0, 1]`$ (`net_floor = 81928340` on `A` with outward-rounded $`\lambda_A^2 \in [2425.206009296, 2425.206009297]`$; `net_floor = 12215` on `B` with $`\lambda_B^2 \in [296.041766948, 296.041766949]`$), hence $`U_-(x) > \lambda^2`$ for all $`x \in (0, 1]`$ even though $`U_+(\pi/4) < 0`$ on both arcs (`-4946.490558` on `A`, `-306.061607` on `B`).*
2. *(Threshold coercivity and persistence to finite small $`\beta > 0`$.) Strict positivity $`U_- > \lambda^2`$ rules out both eigenvalues in $`(0, \lambda^2)`$ and bounded threshold solutions at $`\lambda^2`$ for $`J`$, yielding weighted coercivity $`\langle q, (J - \lambda^2) q\rangle \ge c\,Z(q)^2`$ on $`\int q y = 0`$ with $`Z(q)^2 = \lVert q'\rVert_2^2 + \int e^{-\delta\lvert s\rvert} q^2\,ds`$. Aligning the scalar basis on $`N_\beta`$ to the true $`M_\beta`$-normalized soft endpoint eigenvectors gives*

```math
(Q_\beta - \Lambda_\beta M_\beta)[q, \eta] \ge \langle q, (J - \lambda^2) q\rangle - C\beta Z(q)^2 - C h Z(q) D_n + c D_n^2,
```

   *which is strictly positive on codimension `1` for all sufficiently small $`\beta > 0`$. Therefore, inside the fixed symmetry subspace on the full reconstructed solution $`N_\beta`$ (including arbitrary symmetry-preserving normal deformations), **the axial translation zero mode is the unique eigenvalue below $`\Lambda_\beta`$, and no nonzero bounded solution exists at $`\Lambda_\beta`$ itself**. Other symmetry representations and complex poles are not covered by this theorem.*

### Tier II — Primary-Verified Data Tables (Package 222)

#### Table 1. Package 222: Exact Integer Partner Positivity Certificates (`proof.json`, Degree `165`, Divided by $`x^3`$) and Independent Direct Quadrature Convergence (`probe.json:curves`, Window $`t \in [0.025, \pi/2 - 0.025]`$)

| Certificate / Grid (`packet_222/raw/`) | Arc / Parameters | Threshold $`\lambda^2`$ (`ω²/β`) | Partner Sign / Margin & Degree Error | Window / Midpoint Diagnostics |
|---|---|---|---|---|
| `proof.json` (Bernstein cert, deg `165`) | Arc `A`, min index `0` | $`\lambda_A^2 \in [2425.206009296, 2425.206009297]`$ | floor `81929725`, err ceil `1385`, **net floor `81928340`** | $`P/x^3 > 0`$ on $`[0, 1]`$ (exact integer) |
| `proof.json` (Bernstein cert, deg `165`) | Arc `B`, min index `0` | $`\lambda_B^2 \in [296.041766948, 296.041766949]`$ | floor `12223`, err ceil `8`, **net floor `12215`** | $`P/x^3 > 0`$ on $`[0, 1]`$ (exact integer) |
| `probe.json` ($`n = 48, k = 24`$) | Arc `A`, $`t_{\mathrm{cut}} = 0.025`$ | `2425.20603072` | deg err `2.158e-08`, min $`(U_- - \lambda^2)/x^2 = 643.976377`$ | $`U_+(\pi/4) = -4946.516277`$, half `0.0725382732`, cost `136.037140`, int `46.9651052` |
| `probe.json` ($`n = 64, k = 40`$) | Arc `A`, $`t_{\mathrm{cut}} = 0.025`$ | `2425.20600929` | deg err `1.758e-11`, min $`(U_- - \lambda^2)/x^2 = 644.053871`$ | $`U_+(\pi/4) = -4946.490606`$, half `0.0725382751`, cost `136.037125`, int `46.9650657` |
| `probe.json` ($`n = 96, k = 48`$) | Arc `A`, $`t_{\mathrm{cut}} = 0.025`$ | `2425.20600930` | deg err `8.882e-16`, min $`(U_- - \lambda^2)/x^2 = 644.053835`$ | $`U_+(\pi/4) = -4946.490558`$, half `0.0725382752`, cost `136.037125`, int `46.9650656` |
| `probe.json` ($`n = 48, k = 24`$) | Arc `B`, $`t_{\mathrm{cut}} = 0.025`$ | `296.04176695` | deg err `8.882e-16`, min $`(U_- - \lambda^2)/x^2 = 9.53185534`$ | $`U_+(\pi/4) = -306.061607`$, half `0.213926879`, cost `20.9820847`, int `0.763812957` |
| `probe.json` ($`n = 64, k = 40`$) | Arc `B`, $`t_{\mathrm{cut}} = 0.025`$ | `296.04176695` | deg err `8.882e-16`, min $`(U_- - \lambda^2)/x^2 = 9.53187300`$ | $`U_+(\pi/4) = -306.061607`$, half `0.213926879`, cost `20.9820847`, int `0.763812958` |
| `probe.json` ($`n = 96, k = 48`$) | Arc `B`, $`t_{\mathrm{cut}} = 0.025`$ | `296.04176695` | deg err `8.882e-16`, min $`(U_- - \lambda^2)/x^2 = 9.53185462`$ | $`U_+(\pi/4) = -306.061607`$, half `0.213926879`, cost `20.9820847`, int `0.763812957` |

#### Table 2. Package 222: Static Taylor-Expansion Jets (`probe.json:jets`) and Exact 4D-Determinant Boosted Jets at $`\beta = 0.01`$ (`motion.json`, Local Pointwise Identities Without Global Stationarity)

| Certificate / Jet (`packet_222/raw/`) | Regime / Velocity $`v`$ | Determinant / $`\sqrt{D_2}, A_{\mathrm{ax}}`$ | Expansion / Energy & Momentum | Stress / Charge & $`O(\beta^3)`$ Remainder |
|---|---|---|---|---|
| `probe.json` (static jet `1`) | $`\beta = 0.01 \to 0.00125`$ | $`\sqrt{D_2} = 2.00000000`$, $`A_{\mathrm{ax}} = 0`$ | $`B_1 = 1.00000000`$, $`B_2 = 0`$ | $`\mathrm{rem}/\beta^3`$: first `0`, last `0` |
| `probe.json` (static jet `2`) | $`\beta = 0.01 \to 0.00125`$ | $`\sqrt{D_2} = 1.00000000`$, $`A_{\mathrm{ax}} = 2.00000000`$ | $`B_1 = 1.00000000`$, $`B_2 = -0.50000000`$ | $`\mathrm{rem}/\beta^3`$: first `1.48395948`, last `1.49797209` |
| `probe.json` (static jet `3`) | $`\beta = 0.01 \to 0.00125`$ | $`\sqrt{D_2} = 6.00000000`$, $`A_{\mathrm{ax}} = 78.0000000`$ | $`B_1 = 31.5000000`$, $`B_2 = 61.4791667`$ | $`\mathrm{rem}/\beta^3`$: first `10.7297554`, last `10.8399386` |
| `probe.json` (static jet `4`) | $`\beta = 0.01 \to 0.00125`$ | $`\sqrt{D_2} = 6.40312424`$, $`A_{\mathrm{ax}} = 55.0000000`$ | $`B_1 = 33.4885300`$, $`B_2 = 44.9701211`$ | $`\mathrm{rem}/\beta^3`$: first `3.81952847`, last `3.84328951` |
| `probe.json` (static jet `5`) | $`\beta = 0.01 \to 0.00125`$ | $`\sqrt{D_2} = 5.09901951`$, $`A_{\mathrm{ax}} = 7.00000000`$ | $`B_1 = 17.4883674`$, $`B_2 = 5.58098662`$ | $`\mathrm{rem}/\beta^3`$: first `0.0984855379`, last `0.0986033228` |
| `motion.json` (jet `1`, $`\beta = 0.01`$) | $`v = 0`$ | $`D = 4.00000000`$ | $`E_v = 1.01000000`$, $`p_z = 0`$ | $`q_1 = 0`$, $`q_2 = 0`$, $`T_{zz} = -1.01000000`$ |
| `motion.json` (jet `1`, $`\beta = 0.01`$) | $`v = 0.923076923`$ ($`12/13`$) | $`D = 4.00000000`$ | $`E_v = 1.01000000`$, $`p_z = 0`$ | $`q_1 = 0`$, $`q_2 = 0`$, $`T_{zz} = -1.01000000`$ |
| `motion.json` (jet `2`, $`\beta = 0.01`$) | $`v = 0`$ | $`D = 1.02000000`$ | $`E_v = 0.00995148396`$, $`p_z = 0`$ | $`q_1 = 0`$, $`q_2 = 0`$, $`T_{zz} = 0.00985540788`$ |
| `motion.json` (jet `2`, $`\beta = 0.01`$) | $`v = -0.6`$ | $`D = 1.02000000`$ | $`E_v = 0.0210928606`$, $`p_z = -0.0185689611`$ | $`q_1 = 0.0742758444`$, $`q_2 = 0.0742758444`$, $`T_{zz} = 0.0209967845`$ |
| `motion.json` (jet `2`, $`\beta = 0.01`$) | $`v = 0.6`$ | $`D = 1.02000000`$ | $`E_v = 0.0210928606`$, $`p_z = 0.0185689611`$ | $`q_1 = -0.0742758444`$, $`q_2 = -0.0742758444`$, $`T_{zz} = 0.0209967845`$ |
| `motion.json` (jet `2`, $`\beta = 0.01`$) | $`v = 0.923076923`$ ($`12/13`$) | $`D = 1.02000000`$ | $`E_v = 0.124039181`$, $`p_z = 0.123595005`$ | $`q_1 = -0.237682702`$, $`q_2 = -0.237682702`$, $`T_{zz} = 0.123943105`$ |
| `motion.json` (jet `3`, $`\beta = 0.01`$) | $`v = 0`$ | $`D = 36.7800000`$ | $`E_v = 5.32115865`$, $`p_z = 0`$ | $`q_1 = 0`$, $`q_2 = 0`$, $`T_{zz} = -5.17951678`$ |
| `motion.json` (jet `3`, $`\beta = 0.01`$) | $`v = -0.6`$ | $`D = 36.7800000`$ | $`E_v = 5.40083219`$, $`p_z = -0.132789247`$ | $`q_1 = -0.163432920`$, $`q_2 = 0.245149379`$, $`T_{zz} = -5.09984323`$ |
| `motion.json` (jet `3`, $`\beta = 0.01`$) | $`v = 0.6`$ | $`D = 36.7800000`$ | $`E_v = 5.40083219`$, $`p_z = 0.132789247`$ | $`q_1 = 0.163432920`$, $`q_2 = -0.245149379`$, $`T_{zz} = -5.09984323`$ |
| `motion.json` (jet `3`, $`\beta = 0.01`$) | $`v = 0.923076923`$ ($`12/13`$) | $`D = 36.7800000`$ | $`E_v = 6.13701578`$, $`p_z = 0.883845229`$ | $`q_1 = 0.522985343`$, $`q_2 = -0.784478014`$, $`T_{zz} = -4.36365965`$ |
| `motion.json` (jet `4`, $`\beta = 0.01`$) | $`v = 0.923076923`$ ($`12/13`$) | $`D = 41.5500000`$ | $`E_v = 6.28751390`$, $`p_z = 0.590420495`$ | $`q_1 = -0.0412881465`$, $`q_2 = -1.11477996`$, $`T_{zz} = -5.10288817`$ |
| `motion.json` (jet `5`, $`\beta = 0.01`$) | $`v = 0.923076923`$ ($`12/13`$) | $`D = 26.0700000`$ | $`E_v = 4.35991382`$, $`p_z = 0.0925734750`$ | $`q_1 = -0.203458187`$, $`q_2 = -0.559510014`$, $`T_{zz} = -4.17417345`$ |

---

<a id="p223"></a>
## 3. Open-Axis Charge Channels, All-Order Zero-Charge Prohibition, Second-Variation Leakage, and Neutral Rotation Memory (Package 223)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Complete 16-Mode Symmetry Decomposition, Exact All-Order Zero-Charge Prohibition in $`1, D, C`$, Quadratic Circular Charge Meter, and Unforced Rotating-Support Source, `TYPES.md` & `SIGN.md`).**
*Consider the degree-four transitions `A` ($`\varepsilon = +1`$) and `B` ($`\varepsilon = -1`$) on the quiet double triangular column $`X \times \mathbb{R}_z`$ in slow coordinates $`s = h z, T = h t_{\mathrm{phys}}`$ ($`h = \sqrt{\beta}`$), with spinor curve $`b = E\cos t + V O\sin t`$, $`d = \partial_t b`$, target triad $`N_i = b^\dagger \sigma_i b / (b^\dagger b)`$, and the three symmetries $`(g_1, g_2, g_3)`$ of Package 220:*

1. *(Exact 16-mode decomposition and holomorphic translation decoupling.) Under $`(g_1, g_2, g_3)`$, the 16 slow holomorphic tangent directions split into five sectors ($`1 + 1 + 3 + 3 + 8 = 16`$):*
   - *$`1 = (+, +, +)`$ (`1D`: $`d`$, `0` massless channels, `0` slice current);*
   - *$`D = (+, +, -)`$ (`1D`: $`i d`$, `0` massless channels, `0` slice current);*
   - *$`C = (+, -, \varepsilon)`$ (`3D`: $`X d, X b`$ plus one transverse translation, `1` massless translation channel, `0` slice current);*
   - *$`R = (+, -, -\varepsilon)`$ (`3D`: $`i X d, i X b`$ plus the orthogonal translation, `2` massless channels: translation and rotation, slice current along $`X`$-axis);*
   - *$`E_2`$ (real irreducible 2D representation, `8D`: $`Y d, i Y d, Y b, i Y b`$ paired with $`Z`$-partners, `2` massless rotation channels, slice current in the $`YZ`$-plane).*

   *On the holomorphic family, the identity $`\overline{b \wedge b_w}(b \wedge u)/H^2 = \partial_{\bar w}[(b^\dagger u)/H]`$ ($`H = b^\dagger b`$) decouples both transverse translations identically in the leading action with constant metric $`16\pi\mathbf{1}`$ (this holomorphic decoupling is **not** guaranteed on the nonholomorphic reconstructed profile at finite $`\beta > 0`$); in $`R`$ and $`E_2`$, angular velocity cannot be eliminated at nonzero frequency without replacing total-current conservation by a pointwise slice constraint.*
2. *(Exact all-order prohibition of net vector charge in $`1, D, C`$.) For any smooth initial data in the exponential chart and its cotangent lift belonging purely to row $`1`$, $`D`$, or $`C`$ (together with arbitrary fixed-subspace nonlinearities and finite sufficiently small $`\beta > 0`$ on the exact solution of Package 222), the preserved symmetry subgroup contains $`g_1`$ together with an element reversing the $`X`$-charge axis ($`g_2`$ on $`D`$, $`g_3`$ on $`C_A`$, $`g_2 g_3`$ on $`C_B`$), leaving zero fixed vector in $`\mathbb{R}^3`$. By uniqueness of smooth evolution, **every cross-sectional integral of the vector Noether charge $`\mathbf{Q}`$ and its axial flux vanishes identically for all time** (even if a genuine bound state existed in $`C`$, it cannot carry net vector charge in such a release; local pointwise densities may still be nonzero).*
3. *(Quadratic circular charge meter and exact rotating-support wave.) In $`E_2`$ with orthonormalized real coordinates $`U`$ ($`Y`$-block) and $`V = -g_3 U`$ ($`Z`$-block with signs $`-, +, -, +`$ for consistent laboratory orientation on both ends and both arcs), a closed-loop mode $`u = A(U\cos\theta + V\sin\theta)`$ ($`\theta = \nu T - k s`$) carries quadratic loop charge-to-energy ratio $`\chi/\nu`$ with*

```math
\chi = \int_X (U \times V)_X = 4\int_X N_X\,\mathrm{Im}\!\left[\frac{\overline{b \wedge u_Y}}{H}\frac{b \wedge u_Z}{H}\right].
```

   *At each triangular end ($`\int_X N_i N_j = \lvert X\rvert\delta_{ij}/3`$), exact endpoint values are $`\chi = +1/2`$ for the two rotations ($`i Y b, i Z b`$), $`\chi = -1/2`$ for the two $`b`$-shapes ($`Y b, -Z b`$), and $`\chi = 0`$ for both intermediate branches by target-invariant inversion ($`J`$ on $`E`$, $`T^2 J`$ on $`O`$) whenever eigenvalues are simple. Hence, for a narrow-band circular incident rotation packet after outgoing velocity separation, the first-harmonic charge retention ratio is $`r_{\mathrm{osc}} = p_0 - p_3`$ ($`p_j = \lvert S_{L j, 0}\rvert^2 + \lvert S_{R j, 0}\rvert^2`$, zero for closed channels). Independently, on any exact static cross-sectional support $`n`$, for **any** smooth path $`R(t_{\mathrm{phys}} - z) \in SO(3)`$ constant outside a compact interval (compactly supported angular velocity $`\widehat\Omega = R' R^{-1}`$), $`N = R(t_{\mathrm{phys}} - z)\,n`$ solves the full unmodified 3+1D PDE with slice charge $`\mathbf{q} = R\mathbb{I} R^{\mathsf{T}}\Omega`$ ($`\mathbb{I}_{ij} = \int_X (e_i \times n) \cdot M(n)(e_j \times n)`$) and excess energy and axial momentum $`\Omega \cdot \mathbf{q}`$. Specifically on the degree-four double triangular support of area $`\sqrt{3}`$ (Packages 222–223), triangular half-shift and $`C_3`$ symmetries force isotropic inertia $`\mathbb{I} = I_\infty\mathbf{1}`$ ($`I_\infty = 2\sqrt{3}/3`$ at $`\beta = 0`$), giving excess energy and axial momentum $`I_\infty\lvert\Omega\rvert^2`$ and closed-loop charge ($`R = \exp(\epsilon\widehat f)`$) $`\int q = I_\infty\epsilon^2\int(f \times f')/2 + O(\epsilon^3)`$ (reversing loop orientation flips charge at fixed energy; one-component closed loops have zero charge identically).*

**Theorem 3.2 (Second-Variation Charge Redistribution, Residual Rotation Memory, and Neutral Two-Band Preparation, `FRONTS.md`, `MEMORY.md`, `PAIR.md`).**
*Consider the exact first- and second-variation equations ($`\varepsilon^2`$ variational coefficients, **not** the fixed-amplitude $`t \to \infty`$ nonlinear limit) on transition `A` or `B` driven by a smooth $`C_c^\infty`$ narrow-band $`E_2`$ incident scattering packet supported strictly inside a regular band where all open $`Y`$-eigenvalues are simple, the matching matrix is regular, distinct outgoing massive branches have disjoint group-velocity intervals, and the second variation $`V`$ in $`R`$ is retarded with zero initial kinetic charge:*

1. *(Exact $`\mathrm{Sym}^2(E_2) \not\supset R`$ integrability and half-deficit charge leakage, `FRONTS.md`.) On every constant asymptotic end in symmetry-adapted normal coordinates, $`\mathrm{Sym}^2(E_2)`$ does not contain $`R`$, annihilating identically the quadratic $`R`$-source of any single isolated mass (stronger than time-averaging). Consequently the total $`R`$-source $`F`$ decays rapidly in $`T`$ in $`L^1 \cap L^2`$ (with all polynomial weights and derivatives), energy bounds keep $`V_T`$ bounded in $`L^2`$ with zero $`L^2`$-kernel in $`R`$, and the Cesàro long-time average ($`H^{-1}\int_0^H (\cdot)\,dT`$) of the second-order $`X`$-charge in **any** fixed spatial window converges to **0**. In **each** outer lightlike window $`\pm s > c T`$ ($`v_{\max,\mathrm{massive}} < c < 1`$, or $`0 < c < 1`$ if no massive branch is open), the Cesàro average total charge equals the outgoing massless first-harmonic charge **plus the identical half-deficit $`D_Q/2 = (Q_{\mathrm{in}} - Q_{\mathrm{osc,out}})/2`$**.*
2. *(Exact residual rotation memory, `MEMORY.md`.) Decomposing $`V = K\theta + Y l + u`$ along the Package 222 slices ($`K = e_X \times N`$, $`Y`$ the $`R`$-translation generator), integrating the scalar wave equation $`(\partial_T^2 - \partial_s^2)(C V) = f - \partial_s A(V)`$ over the past light cone cancels every core mixing term $`C(0) G_H(0)`$ identically and proves that on **any** fixed spatial interval the Cesàro average residual rotation angle converges to*

```math
\bar\theta_H = \frac{1}{H}\int_0^H \theta(T)\,dT \longrightarrow \frac{Q_{\mathrm{in}} - Q_{\mathrm{osc,out}}}{2 I_\infty}, \qquad I_\infty = \int_X \lvert e_X \times n_{\mathrm{end}}\rvert^2 = \frac{2\sqrt{3}}{3}
```

   *(in the leading slow system; both parts 1 and 2 transfer verbatim to the exact static profile of Package 222 at sufficiently small fixed $`\beta > 0`$ with the true endpoint mass pairing $`I_\infty(\beta)`$ and exact second-variation currents **conditionally** on the corresponding finite-$`\beta`$ scattering, smoothness, and velocity-separation hypotheses). Below the first massive threshold with two neutral orthogonal inputs, unitarity on the single outgoing rotation channel forces $`D_Q = 0`$ and zero average rotation memory even during long transient residence. Pointwise convergence and fixed-amplitude $`t \to \infty`$ retention are not proved.*
3. *(Neutral two-band preparation and all-order support-charge closure, `PAIR.md`.) Superposing two narrow separated $`E_2`$ bands centered at $`\nu = 12`$ (positive circular orientation, only massless rotation open) and $`\nu = 120`$ (opposite orientation, massive branches open, rescaled in time so quadratic input charge cancels identically $`Q_{\mathrm{in}} = 0`$) satisfies Theorem 3.2 without assuming independent evolution, giving*

```math
Q_{\mathrm{osc,out}} = Q\bigl(1 - r_{\mathrm{high}}\bigr), \qquad \frac{I_\infty\bar\theta}{Q} = \frac{r_{\mathrm{high}} - 1}{2} \le 0
```

   *(strictly negative whenever massive conversion occurs; reversing both polarizations reverses the sign; a pure spectral linear polarization at every frequency gives zero memory). On the isolated constant support, exact all-order closure of the full vector charge $`\int R' R^{-1} = 0`$ without introducing any new linear-band frequencies is achieved by implicit-function adjustment $`f \mapsto f + \sum_{j=1}^3 c_j g_j`$ ($`c_j = O(\epsilon^2)`$), while in the leading theory an arbitrary returning transverse translation wave from the opposite side cancels total axial momentum without altering $`\bar\theta`$ or $`\mathbf{Q}`$.*

### Tier II — Primary-Verified Data Tables (Package 223)

#### Table 3. Package 223: Closed-Sector `D`/`C` Thresholds & Bound Levels (`axis.json`, `refine.json`; $`\nu_C/\lambda`$ Divides by the Grid-Level Scalar Threshold $`\lambda`$), Finest-Grid Open-Axis `R`/`E_2` Scattering ($`n = 64, k = 48, L = 9`$), Transfer-Matrix Cross-Checks (`verify.json`), and Neutral Two-Band Memory

| Certificate / Sector (`packet_223/raw/`) | Arc / Grid / Freq $`\nu`$ | Threshold / Back-Power | Spectrum / Channel Powers $`p_0, p_1, p_2, p_3`$ | Retention / Memory / Residual |
|---|---|---|---|---|
| `axis.json` (`D`/`C`, $`n=40, k=40, L=6`$) | `A`, $`d=6, \Delta x_{\mathrm{FE}}=1`$ | $`\lambda_C = 49.2463807`$ | $`D_0 = 3.31932297`$, $`C_{0,1} = (-10.0091255, 1.92350577)`$ | $`\nu_C = 40.7141389`$, $`\nu_C/\lambda = 0.826743832`$, $`\ell_s = 0.0360946177`$ |
| `axis.json` (`D`/`C`, $`n=48, k=40, L=6`$) | `A`, $`d=7, \Delta x_{\mathrm{FE}}=0.5`$ | $`\lambda_C = 49.2463807`$ | $`D_0 = 1.44904244`$, $`C_{0,1} = (-4.27489393, 0.836228578)`$ | $`\nu_C = 40.7409199`$, $`\nu_C/\lambda = 0.827287649`$, $`\ell_s = 0.0361460185`$ |
| `axis.json` (`D`/`C`, $`n=48, k=40, L=9`$) | `A`, $`d=7, \Delta x_{\mathrm{FE}}=0.5`$ | $`\lambda_C = 49.2463807`$ | $`D_0 = 0.586537245`$, $`C_{0,1} = (-4.24220757, 0.402976072)`$ | $`\nu_C = 40.7408980`$, $`\nu_C/\lambda = 0.827287203`$, $`\ell_s = 0.0361459762`$ |
| `axis.json` (`D`/`C`, $`n=64, k=48, L=9`$) | `A`, $`d=8, \Delta x_{\mathrm{FE}}=0.5`$ | $`\lambda_C = 49.2463807`$ | $`D_0 = 0.513704157`$, $`C_{0,1} = (-3.71137478, 0.352910400)`$ | $`\nu_C = 40.7424050`$, $`\nu_C/\lambda = 0.827317759`$, $`\ell_s = 0.0361488762`$ |
| `refine.json` (`C` & `E_2`, $`n=64, k=80, L=12`$) | `A`, $`d=8, \Delta x_{\mathrm{FE}}=0.5`$ | $`\lambda_C = 49.2463807`$ | root res `-1.819e-12`, $`r_{\mathrm{osc}}(120) = -0.0984449752`$ | $`\nu_C = 40.7424010`$, $`\nu_C/\lambda = 0.827317672`$ |
| `axis.json` (`D`/`C`, $`n=40, k=40, L=6`$) | `B`, $`d=6, \Delta x_{\mathrm{FE}}=1`$ | $`\lambda_C = 17.2058643`$ | $`D_0 = 0.591496702`$, $`C_{0,1} = (-0.0349398477, 0.461442914)`$ | $`\nu_C = 17.1987738`$, $`\nu_C/\lambda = 0.999587898`$, $`\ell_s = 2.02465734`$ |
| `axis.json` (`D`/`C`, $`n=48, k=40, L=6`$) | `B`, $`d=7, \Delta x_{\mathrm{FE}}=0.5`$ | $`\lambda_C = 17.2058643`$ | $`D_0 = 0.258070965`$, $`C_{0,1} = (-0.0150853420, 0.200955103)`$ | $`\nu_C = 17.1987738`$, $`\nu_C/\lambda = 0.999587898`$, $`\ell_s = 2.02465732`$ |
| `axis.json` (`D`/`C`, $`n=48, k=40, L=9`$) | `B`, $`d=7, \Delta x_{\mathrm{FE}}=0.5`$ | $`\lambda_C = 17.2058643`$ | $`D_0 = 0.106574095`$, $`C_{0,1} = (-0.0103700679, 0.0898119223)`$ | $`\nu_C = 17.1987738`$, $`\nu_C/\lambda = 0.999587902`$, $`\ell_s = 2.02466681`$ |
| `axis.json` (`D`/`C`, $`n=64, k=48, L=9`$) | `B`, $`d=8, \Delta x_{\mathrm{FE}}=0.5`$ | $`\lambda_C = 17.2058643`$ | $`D_0 = 0.0933565272`$, $`C_{0,1} = (-0.00907797826, 0.0786629283)`$ | $`\nu_C = 17.1987737`$, $`\nu_C/\lambda = 0.999587897`$, $`\ell_s = 2.02465156`$ |
| `axis.json` (open `R`, finest) | `A`, $`\nu = 12`$ | back `0.0240655243` | $`p_0 = 1.00000000`$, $`p_1 =`$ `—` | $`r_{\mathrm{osc}} =`$ `—`, flux err `8.006e-14` |
| `axis.json` (open `R`, finest) | `A`, $`\nu = 120`$ | back `0.000184369566` | $`p_0 = 0.104559572`$, $`p_1 = 0.895440428`$ | $`r_{\mathrm{osc}} =`$ `—`, flux err `2.056e-14` |
| `axis.json` (open `E_2`, finest) | `A`, $`\nu = 12`$ | back `0.230217647` | $`p_0 = 1.00000000`$, $`p_{1,2,3} =`$ `—` | $`r_{\mathrm{osc}} = 1.00000000`$, $`D_Q/(2 Q_{\mathrm{in}}) = -6.772e-15`$, err `2.406e-13` |
| `axis.json` (open `E_2`, finest) | `A`, $`\nu = 25`$ | back `0.638982204` | $`p_0 = 0.742805592`$, $`p_1 = 0.257194408`$ | $`r_{\mathrm{osc}} = 0.742805592`$, $`D_Q/(2 Q_{\mathrm{in}}) = 0.128597204`$, err `3.189e-13` |
| `axis.json` (open `E_2`, finest) | `A`, $`\nu = 45`$ | back `0.0776533689` | $`p_0 = 0.344821405`$, $`p_1 = 0.0300376411`$, $`p_2 = 0.625140954`$ | $`r_{\mathrm{osc}} = 0.344821405`$, $`D_Q/(2 Q_{\mathrm{in}}) = 0.327589298`$, err `1.903e-13` |
| `axis.json` (open `E_2`, finest) | `A`, $`\nu = 80`$ | back `0.0550695728` | $`p_0 = 0.277870117`$, $`p_1 = 0.0807973336`$, $`p_2 = 0.487365186`$, $`p_3 = 0.153967363`$ | $`r_{\mathrm{osc}} = 0.123902755`$, $`D_Q/(2 Q_{\mathrm{in}}) = 0.438048623`$, err `1.015e-13` |
| `axis.json` (open `E_2`, finest) | `A`, $`\nu = 120`$ | back `0.0193815312` | $`p_0 = 0.133484956`$, $`p_1 = 0.221293272`$, $`p_2 = 0.413230251`$, $`p_3 = 0.231991521`$ | $`r_{\mathrm{osc}} = -0.0985065656`$, $`D_Q/(2 Q_{\mathrm{in}}) = 0.549253283`$, err `1.666e-13` |
| `axis.json` (open `R`, finest) | `B`, $`\nu = 12`$ | back `7.32349635e-09` | $`p_0 = 1.00000000`$, $`p_1 =`$ `—` | $`r_{\mathrm{osc}} =`$ `—`, flux err `4.692e-14` |
| `axis.json` (open `R`, finest) | `B`, $`\nu = 120`$ | back `2.02144259e-12` | $`p_0 = 0.983775204`$, $`p_1 = 0.0162247958`$ | $`r_{\mathrm{osc}} =`$ `—`, flux err `1.465e-14` |
| `axis.json` (open `E_2`, finest) | `B`, $`\nu = 12`$ | back `0.000305924158` | $`p_0 = 1.00000000`$, $`p_{1,2,3} =`$ `—` | $`r_{\mathrm{osc}} = 1.00000000`$, $`D_Q/(2 Q_{\mathrm{in}}) = -4.774e-15`$, err `1.769e-14` |
| `axis.json` (open `E_2`, finest) | `B`, $`\nu = 25`$ | back `0.000108097007` | $`p_0 = 1.00000000`$, $`p_{1,2,3} =`$ `—` | $`r_{\mathrm{osc}} = 1.00000000`$, $`D_Q/(2 Q_{\mathrm{in}}) = -9.215e-15`$, err `3.800e-14` |
| `axis.json` (open `E_2`, finest) | `B`, $`\nu = 45`$ | back `0.00312153064` | $`p_0 = 0.921178794`$, $`p_1 = 0.0788212056`$ | $`r_{\mathrm{osc}} = 0.921178794`$, $`D_Q/(2 Q_{\mathrm{in}}) = 0.0394106028`$, err `2.684e-14` |
| `axis.json` (open `E_2`, finest) | `B`, $`\nu = 80`$ | back `5.93093213e-08` | $`p_0 = 0.757085178`$, $`p_1 = 0.157441643`$, $`p_2 = 0.0756198800`$, $`p_3 = 0.00985329872`$ | $`r_{\mathrm{osc}} = 0.747231879`$, $`D_Q/(2 Q_{\mathrm{in}}) = 0.126384060`$, err `4.091e-14` |
| `axis.json` (open `E_2`, finest) | `B`, $`\nu = 120`$ | back `5.32072115e-10` | $`p_0 = 0.651773164`$, $`p_1 = 0.210465373`$, $`p_2 = 0.102253269`$, $`p_3 = 0.0355081928`$ | $`r_{\mathrm{osc}} = 0.616264971`$, $`D_Q/(2 Q_{\mathrm{in}}) = 0.191867514`$, err `4.698e-14` |
| `verify.json` (transfer, $`n=48, k=40`$) | `A`, $`\nu = 120, L = 9 / 12`$ | — | $`r_{\mathrm{osc}}(L=9) = -0.0985111322`$, $`r_{\mathrm{osc}}(L=12) = -0.0984500367`$ | flux err `4.544e-10` / `7.249e-10` |
| `verify.json` (transfer, $`n=48, k=40`$) | `B`, $`\nu = 120, L = 9 / 12`$ | — | $`r_{\mathrm{osc}}(L=9) = 0.616264966`$, $`r_{\mathrm{osc}}(L=12) = 0.616257411`$ | flux err `1.845e-09` / `2.575e-09` |
| `axis.json` (neutral two-band `12`/`120`) | `A` vs. `B` (finest) | $`Q_{\mathrm{osc}}/Q`$: `1.09850657` (`A`), `0.383735029` (`B`) | $`I_\infty\bar\theta/Q`$: `-0.549253283` (`A`), `-0.191867514` (`B`) | reversed `+0.549253283` / `+0.191867514`; ratio `A/B = 2.86267` |

#### Table 4. Package 223: Exact Rotating-Support Closed-Loop Charge (`loops.json`, $`I = 1, n = 64`$) and Targeted `B`-Arc `E_2` Outgoing Pole, Equal-Splitting Weights (`cos⁴` vs. `cos⁸`), and Center Response (`compare.json`, `weight.json`)

| Certificate / Probe (`packet_223/raw/`) | Parameters / Grid | Primary Output (`Q_X` / Pole $`w, \gamma`$) | Secondary Output (`E` / Cycles & Splitting) | Diagnostics / Center Response |
|---|---|---|---|---|
| `loops.json` ($`n = 64, \epsilon = 0.25`$) | sense `+1` / `0` / `-1` | $`Q_X = +0.193302802`$ / `0` / `-0.193302802` | $`E = 0.389652342`$ / `0.196349541` / `0.389652342` | $`Q_X/(\pi\epsilon^2) = +0.984483084`$ / `0` / `-0.984483084`, $`Q_Z = \pm 0.0242893566`$ |
| `loops.json` ($`n = 64, \epsilon = 0.125`$) | sense `+1` / `0` / `-1` | $`Q_X = +0.0488959702`$ / `0` / `-0.0488959702` | $`E = 0.0979833554`$ / `0.0490873852` / `0.0979833554` | $`Q_X/(\pi\epsilon^2) = +0.996100525`$ / `0` / `-0.996100525`, $`Q_Z = \pm 0.00305998249`$ |
| `loops.json` ($`n = 64, \epsilon = 0.0625`$) | sense `+1` / `0` / `-1` | $`Q_X = +0.0122598673`$ / `0` / `-0.0122598673` | $`E = 0.0245317136`$ / `0.0122718463` / `0.0245317136` | $`Q_X/(\pi\epsilon^2) = +0.999023861`$ / `0` / `-0.999023861`, $`Q_Z = \pm 0.000383245607`$ |
| `compare.json` + `weight.json` ($`28, 24, L=6`$) | `B` $`E_2`$, edge/$`\lambda_B = 2.38869910`$ | $`w = 2.37246915`$, $`\gamma = 0.000731337037`$ | cycles `516.301203` (amp) / `258.150601` (pow); split `2.37172911` / `2.37319179` | rev `0.00198224523`, $`T_0 = 3.531e-05`$; $`Q_L/J`$: `cos⁴` `+0.499804393`/`-0.499794873`, `cos⁸` `+0.499890321`/`-0.499884981`; geom(`6`) `-501.607416` (`8.091e-10`) |
| `compare.json` + `weight.json` ($`40, 40, L=9`$) | `B` $`E_2`$, edge/$`\lambda_B = 2.38869909`$ | $`w = 2.37247044`$, $`\gamma = 0.000727331739`$ | cycles `519.144672` (amp) / `259.572336` (pow); split `2.37173422` / `2.37318889` | rev `0.000474932472`, $`T_0 = 3.726e-05`$; $`Q_L/J`$: `cos⁴` `+0.499804516`/`-0.499794735`, `cos⁸` `+0.499890495`/`-0.499885015`; geom(`9`) `-504.401960` (`2.499e-09`) |
| `compare.json` + `weight.json` ($`48, 48, L=12`$) | `B` $`E_2`$, edge/$`\lambda_B = 2.38869909`$ | $`w = 2.37247041`$, $`\gamma = 0.000727276025`$ | cycles `519.184436` (amp) / `259.592218` (pow); split `2.37173425` / `2.37318880` | rev `0.000340281193`, $`T_0 = 3.731e-05`$; $`Q_L/J`$: `cos⁴` `+0.499804519`/`-0.499794731`, `cos⁸` `+0.499890498`/`-0.499885015`; geom(`9`) `-504.440121` (`2.684e-09`) |
| `compare.json` + `weight.json` ($`48, 48, L=16`$) | `B` $`E_2`$, edge/$`\lambda_B = 2.38869909`$ | $`w = 2.37247041`$, $`\gamma = 0.000727276227`$ | cycles `519.184291` (amp) / `259.592146` (pow); split `2.37173424` / `2.37318880` | rev `0.000340128826`, $`T_0 = 3.731e-05`$; $`Q_L/J`$: `cos⁴` `+0.499804519`/`-0.499794731`, `cos⁸` `+0.499890498`/`-0.499885015`; geom(`9`) `-504.439909` (`2.455e-09`) |
| `weight.json` (extra $`48, 80, L=12`$) | `B` $`E_2`$, edge/$`\lambda_B = 2.38869909`$ | $`w = 2.37247043`$, $`\gamma = 0.000727277199`$ | cycles `519.183603` (amp) / `259.591801` (pow); split `2.37173427` / `2.37318882` | rev `0.000340281464`, $`T_0 = 3.731e-05`$; $`Q_L/J`$: `cos⁴` `+0.499804519`/`-0.499794732`, `cos⁸` `+0.499890498`/`-0.499885015`; geom(`9`) `-504.439841` (`9.768e-09`) |

---

<a id="p224"></a>
## 4. Rotating Primitive Triangular Cell Selection, Free-Shape Stability, Compatible Three-Variant Laminates, and Dynamic Precession Crossover (Package 224)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Competing-Compliance Selection, Exact Integer Moment Certification, All-Wavelength Free-Shape Stability, and Fixed-Triangle Acoustic Instability, `CELL.md`, `CERT.md`, `WAVES.md`).**
*Consider the primitive degree-$`+2`$ triangular torus $`X`$ of fixed area $`b = \sqrt{3}/2`$ ($`1, \tau = 1/2 + i b`$), area-preserving inverse-basis strain $`F = \exp S`$ ($`S = \begin{pmatrix} u & v \\ v & -u \end{pmatrix}`$, $`\sigma = (u, v)`$, physical periods $`F^{-1} X`$), and rotating field $`N(t, x) = R_e(a t)\,m(F x)`$ in the two-parameter regime of **sufficiently small independent** $`0 < \beta < \beta_0`$ and $`0 < r = a^2/\beta < r_0`$ (**no explicit numerical upper bounds $`\beta_0, r_0`$ established**; distinct from fixed-$`a`$, $`\beta \to 0`$):*

1. *(Exact reduced co-rotating energy and certified dominance $`3L > A > 0`$.) Minimizing $`E - a e \cdot Q`$ over canonical momentum yields $`\mathcal{R}_a = \langle e_\beta(D)\rangle`$ ($`D = D_s(1 - a^2 K^{\mathsf{T}} C^{-1} K)`$, $`K = e \times m`$, $`N_t = a K`$). Eliminating the rigid normal, Möbius shifts $`t`$, and (when free) strain $`\sigma`$ in material axis coordinates $`n \in S^2`$ ($`x_i = n_i^2`$, $`U = x_1 x_2 + x_2 x_3 + x_3 x_1`$, $`w = \sum x_i d_i`$, $`\lvert w\rvert^2 = 1 - 3 U`$) produces*

```math
\mathcal{R}_{\mathrm{red}}(n) = \mathrm{const} - \frac{\beta r^2}{8}\bigl\{A U + L(1 - 3 U) + O_{C^2}(\beta + r)\bigr\}, \qquad A = \frac{16 T^2}{C_m} = \frac{6 T^2}{G_0}, \qquad L = \frac{B^2}{K_s},
```

   *where $`J = 8\pi/b = 16\pi/\sqrt{3}`$, $`G_0 = \langle j^2\rangle`$, $`C_m = 8 G_0/3`$, $`K_s = 4 J \gamma_T`$ (linking homogeneous shear stiffness to the transverse speed $`\gamma_T \in (53, 54)`$ of Package 214 via exact Schur complement $`W_{FF}[A, A] + 2 W_{Fm}[A, w] + W_{mm}[w, w]`$), $`T = \langle m_1 m_2 m_3\rangle`$, and $`B = \partial_u\langle m_Z^2\rangle`$. Exact finite-integer Laurent convolution certification (`cert.json`, unit $`10^{14}`$, cutoff $`q = m^2 - m n + n^2 \le 25`$, tail + binomial error $`< 0.001`$) proves $`T \in [0.045861, 0.047862]`$ ($`0.045 < T < 0.049`$) and $`B \in [0.819026, 0.821027]`$ ($`0.818 < B < 0.822`$), establishing **$`3L > A > 0`$** with $`3L/A > 10 > \gamma_L/\gamma_T`$ (direct quadrature `25.139813`). Therefore:*
   - *With **free shape (fixed area)**, the global minima on this branch are the three unoriented half-turn axes ($`x_i = 1`$), stretching the physical lattice along the selected real axis with logarithmic inverse-basis strain $`\sigma = -\frac{r B}{2 K_s} d_Z + O(r(\beta + r))`$ (`δ/r ≈ -6.581623e-5`), winning in fixed-$`q`$ energy density over the fixed-triangle diagonal by $`\beta r^2(L - A/3 + O(\beta + r))/8`$ (note that comparing lab energy $`E`$ at equal $`a`$ flips the sign: $`\Delta\mathcal{R} \sim -a^4`$ gives $`\Delta E \sim +3 a^4`$, so larger inertia is not lower $`E`$ at fixed $`a`$; fixed-$`q`$ Legendre comparison is required).*
   - *With **fixed triangular periods** ($`L = 0`$), the single-cell minima are the diagonals ($`x_i = 1/3`$, $`t_i = 2 r T n_j n_k / C_m + O(r(\beta + r))`$), and all other homogeneous critical points are Morse saddles.*
2. *(All-wavelength stability of the free-shape $`Z`$-axis branch, `WAVES.md`.) Around the exact reconstructed free-shape $`Z`$-axis branch, eliminating the rigid normal and the three gapped slow modes leaves five soft coordinates whose Hessian satisfies the uniform lower bound*

```math
c\beta\bigl\{\lvert p\rvert^2(\lvert u\rvert^2 + \lvert\vartheta\rvert^2) + r^2\lvert\vartheta_{\perp e}\rvert^2\bigr\}
```

   *across **all** transverse Bloch phases $`p`$ (including $`\lvert p\rvert \ll r`$), together with strictly positive axial gradient and canonical-momentum quadratic blocks. Hence there are **no exponentially growing linear modes** (even with gyroscopic mixing), and on every finite periodic cover the branch is a strict local energetic minimum modulo the three exact isometries (two translations and $`e`$-phase), both unconstrained and at fixed total $`Q, P`$ (without establishing a uniform-in-size nonlinear basin or global minimality).*
3. *(Fixed-triangle diagonal acoustic instability and non-commuting limits, `WAVES.md`.) On the fixed-triangle diagonal branch at fixed small $`\beta, r > 0`$, eliminating the two static tilts from compatible rank-1 displacement waves $`v h^{\mathsf{T}}`$ yields the long-wave second-differential symbol*

```math
\frac{\text{symbol}}{\beta J\lvert p\rvert^2} \longrightarrow \gamma_T P_{h^\perp} + \gamma_L P_h - \gamma_T\frac{3L}{A}\,\mathbf{1} + O(\beta + r),
```

   *both eigenvalues of which are strictly negative ($`3L/A > \gamma_L/\gamma_T`$). Retaining gyroscopic couplings in the long-wave scaling $`p = \rho h, \lambda = \rho c, \rho \to 0`$ leaves two distinct simple positive real growth roots $`c > 0`$, proving genuine linear exponential growth on sufficiently large covers at fixed frequency or charge density $`q`$ (including fixed total $`P, Q`$). Conversely, at fixed **total** charge $`Q`$ on growing $`N \times N`$ covers ($`r \sim N^{-4}/\beta \ll \lvert p\rvert_{\min} \sim N^{-1}`$), the fixed-triangle diagonal passes the energetic check — the limits $`N \to \infty`$ at fixed $`q`$ vs. fixed $`Q`$ do not commute.*

**Theorem 4.2 (Three-Variant Compatible Laminate Upper Bound and Dynamic Precession Crossover, `LAYERS.md` & `CROSS.md`).**
1. *(Rank-1 compatible three-variant laminates, `LAYERS.md`.) Although pairwise symmetric strain variants $`U_i = R(i\pi/3)\mathrm{diag}(e^z, e^{-z})R(-i\pi/3)`$ ($`i = 0, 1, 2`$) fail rank-1 compatibility without rotations ($`\det(U_1 - U_2) < 0`$), exact right rotations $`R_2, R_0`$ uniquely solve $`\det(U_1 - U_2 R_2) = 0`$ and $`\det(D - U_0 R_0) = 0`$ ($`D = t U_1 + (1 - t) U_2 R_2`$) with strictly interior weights $`(u, (1 - u) t, (1 - u)(1 - t))`$ near $`(1/3, 1/3, 1/3)`$ whose weighted average is orthogonal and hence $`I`$ after a global right rotation. Implementing nested two-scale sawtooth displacements ($`N^{3/4}, N^{1/4}`$) with smooth cutoff/rounding strips ($`N^{7/8}, N^{1/2}, N^{1/8}`$) and smooth interior paths to the three optimal periodic maps produces globally smooth degree-$`2 N^2`$ fields on undistorted $`N \times N`$ triangular covers with $`P = 0`$ and prescribed $`Q`$ whose energy density converges from above to the free-shape optimum as $`N \to \infty`$ (an upper bound only: neither lower bounds, positive wall tension, nor dynamical laminate formation are proved).*
2. *(Precession-scale dynamic crossover and negative-energy stabilization without growth, `CROSS.md`.) On the fixed-triangle diagonal branch without axial dependence, set $`I = 2/3`$, $`c = A/6`$, $`f = c/I = A/4`$, $`H = 3\gamma_T L/A`$, $`\Omega = f r^{3/2}`$, $`\lambda = \Omega z`$, $`\lvert p\rvert = \Omega u`$, $`x_{\mathrm{cr}} = H u^2 > 0`$, $`t = \gamma_T/H \in (0.03, 0.1)`$, and $`l = \gamma_L/H \in (2 t, 0.25)`$. Retaining dynamic tilt precession ($`a I\,e \cdot (dR\,R^{-1})`$ gyroscopic form) in the limit $`\beta, r \downarrow 0`$ at fixed $`x_{\mathrm{cr}} > 0`$ yields the exact 4-mode characteristic polynomial in $`y = z^2`$:*

```math
P(y) = y(y + t x_{\mathrm{cr}})(y + l x_{\mathrm{cr}}) + \bigl(y - (1 - t) x_{\mathrm{cr}}\bigr)\bigl(y - (1 - l) x_{\mathrm{cr}}\bigr).
```

   *Across all three open regimes below, the static Morse index of the transverse Bloch character is **2** (zero kernel):*
   - *Ultra-long wave ($`x_{\mathrm{cr}} = 10^{-6}`$): two distinct simple positive real roots $`y > 0`$ (two non-oscillatory growing modes);*
   - *Precession scale ($`x_{\mathrm{cr}} = 1`$): one negative real root and a complex-conjugate pair $`y_\pm`$ (an oscillatory exponentially growing pair);*
   - *Short-wave gyroscopic stabilization ($`x_{\mathrm{cr}} = 10^6`$): all three roots $`y < 0`$ are strictly negative, and the two purely imaginary modes ($`z = \pm i\omega`$) below $`\omega^2 < t x_{\mathrm{cr}}/2`$ satisfy $`\langle v, (K + \omega^2 M) v\rangle = -\omega\langle v, \partial_\omega D(i\omega) v\rangle < 0`$, exhausting the static Morse index **2** on an energy-orthogonal invariant subspace whose complement is strictly positive definite — thereby proving **zero exponential growth of the full linearized PDE operator** on that transverse Bloch character despite negative static stiffness! (This does not stabilize the full diagonal, since longer waves still grow, nor decide nonlinear stability of negative-energy modes.)*

### Tier II — Primary-Verified Data Tables (Package 224)

#### Table 5. Package 224: Exact Integer Laurent Moment Certificates (`cert.json`, Error $`< 0.001`$) and Direct Quadrature & Central-Difference Compliance Convergence (`quad.json`, `cross.json:c`)

| Certificate / Grid (`packet_224/raw/`) | Step $`\delta`$ / Norms | Moments $`T, B`$ (or Outward Bounds) | Stiffnesses $`K_s, \gamma_T, \gamma_L`$ | Selection Ratio $`3L/A`$, Strain $`\delta/r`$, & $`f = A/4`$ |
|---|---|---|---|---|
| `cert.json` (exact integer Laurent) | $`q \le 25`$, $`\lVert H - 1\rVert < 0.16`$ | $`T = 0.0468618087 \in [0.045861, 0.047862]`$, $`B = 0.8200264831 \in [0.819026, 0.821027]`$ | $`\gamma_T \in (53, 54)`$, $`\gamma_L \in (124, 125)`$ (Package 214) | certified $`3L/A > 10 > \gamma_L/\gamma_T`$, $`t \in (0.03, 0.1)`$, $`l \in (2 t, 0.25)`$ |
| `cross.json` ($`n = 24`$) | $`\delta = 0.01`$ | $`T = 0.0468618132`$, $`B = 0.819802072`$ | $`K_s = 6227.84666`$, $`\gamma_T = 53.6498722`$, $`\gamma_L = 124.146363`$ | $`3L/A = 25.1338300`$, $`\delta/r = -6.58174580\times 10^{-5}`$, $`f = 3.22019894\times 10^{-6}`$ |
| `cross.json` ($`n = 24`$) | $`\delta = 0.005`$ | $`T = 0.0468618132`$, $`B = 0.819970378`$ | $`K_s = 6229.21791`$, $`\gamma_T = 53.6616848`$, $`\gamma_L = 124.158176`$ | $`3L/A = 25.1386160`$, $`\delta/r = -6.58164789\times 10^{-5}`$, $`f = 3.22019894\times 10^{-6}`$ |
| `cross.json` ($`n = 24`$) | $`\delta = 0.0025`$ | $`T = 0.0468618132`$, $`B = 0.820012462`$ | $`K_s = 6229.56082`$, $`\gamma_T = 53.6646388`$, $`\gamma_L = 124.161130`$ | $`3L/A = 25.1398126`$, $`\delta/r = -6.58162337\times 10^{-5}`$, $`f = 3.22019894\times 10^{-6}`$ |
| `cross.json` ($`n = 48`$) | $`\delta = 0.01`$ | $`T = 0.0468618132`$, $`B = 0.819802072`$ | $`K_s = 6227.84666`$, $`\gamma_T = 53.6498722`$, $`\gamma_L = 124.146363`$ | $`3L/A = 25.1338300`$, $`\delta/r = -6.58174580\times 10^{-5}`$, $`f = 3.22019894\times 10^{-6}`$ |
| `cross.json` ($`n = 48`$) | $`\delta = 0.005`$ | $`T = 0.0468618132`$, $`B = 0.819970378`$ | $`K_s = 6229.21791`$, $`\gamma_T = 53.6616848`$, $`\gamma_L = 124.158176`$ | $`3L/A = 25.1386160`$, $`\delta/r = -6.58164789\times 10^{-5}`$, $`f = 3.22019894\times 10^{-6}`$ |
| `cross.json` ($`n = 48`$) | $`\delta = 0.0025`$ | $`T = 0.0468618132`$, $`B = 0.820012462`$ | $`K_s = 6229.56082`$, $`\gamma_T = 53.6646388`$, $`\gamma_L = 124.161130`$ | $`3L/A = 25.1398126`$, $`\delta/r = -6.58162338\times 10^{-5}`$, $`f = 3.22019894\times 10^{-6}`$ |
| `cross.json` ($`n = 72`$) | $`\delta = 0.01`$ | $`T = 0.0468618132`$, $`B = 0.819802072`$ | $`K_s = 6227.84666`$, $`\gamma_T = 53.6498722`$, $`\gamma_L = 124.146363`$ | $`3L/A = 25.1338300`$, $`\delta/r = -6.58174580\times 10^{-5}`$, $`f = 3.22019894\times 10^{-6}`$ |
| `cross.json` ($`n = 72`$) | $`\delta = 0.005`$ | $`T = 0.0468618132`$, $`B = 0.819970378`$ | $`K_s = 6229.21791`$, $`\gamma_T = 53.6616848`$, $`\gamma_L = 124.158176`$ | $`3L/A = 25.1386160`$, $`\delta/r = -6.58164789\times 10^{-5}`$, $`f = 3.22019894\times 10^{-6}`$ |
| `cross.json` ($`n = 72`$) | $`\delta = 0.0025`$ | $`T = 0.0468618132`$, $`B = 0.820012462`$ | $`K_s = 6229.56082`$, $`\gamma_T = 53.6646388`$, $`\gamma_L = 124.161130`$ | $`3L/A = 25.1398126`$, $`\delta/r = -6.58162338\times 10^{-5}`$, $`f = 3.22019894\times 10^{-6}`$ |

#### Table 6. Package 224: Rank-1 Compatible Three-Variant Laminates (`layers.json`) and Precession-Scale Diagonal Crossover Spectrum (`cross.json:curves`, Growth in Units $`\sqrt{\beta}\,\Omega`$; `comparison param` Tests a Second Sensitivity Point Inside the Certified Rectangle $`(0.03, 0.1) \times (2t, 0.25)`$)

| Certificate / Regime (`packet_224/raw/`) | Parameters ($`z`$ or $`t, l, x_{\mathrm{cr}}`$) | Weights / Roots $`y = z^2`$ | Mean Error / Max Growth $`\max\mathrm{Re}\,z`$ | Unrotated Failure / Dynamic Classification |
|---|---|---|---|---|
| `layers.json` (laminate) | $`z = +0.01`$ | $`w = (0.336650384, 0.334604621, 0.328744996)`$ | mean err `1.570e-16` | unrotated $`\det(U_1 - U_2) = -0.000300010000`$ |
| `layers.json` (laminate) | $`z = -0.01`$ | $`w = (0.336650384, 0.334604621, 0.328744996)`$ | mean err `1.571e-16` | unrotated $`\det(U_1 - U_2) = -0.000300010000`$ |
| `layers.json` (laminate) | $`z = +0.001`$ | $`w = (0.333666500, 0.333455858, 0.332877642)`$ | mean err `1.570e-16` | unrotated $`\det(U_1 - U_2) = -3.00000100\times 10^{-6}`$ |
| `layers.json` (laminate) | $`z = -0.001`$ | $`w = (0.333666500, 0.333455858, 0.332877642)`$ | mean err `1.570e-16` | unrotated $`\det(U_1 - U_2) = -3.00000100\times 10^{-6}`$ |
| `cross.json` (`224` limit) | $`t = 0.0397775440`$, $`l = 0.0920312690`$, $`x_{\mathrm{cr}} = 10^{-6}`$ | `y = -1.00000200, +9.60203114e-07, +9.07985205e-07` | $`\max\mathrm{Re}\,z = 0.000979899543`$ | two real non-oscillatory growing modes |
| `cross.json` (`224` limit) | $`t = 0.0397775440`$, $`l = 0.0920312690`$, $`x_{\mathrm{cr}} = 1`$ | `y = -2.17395372, +0.521072455 ± 0.359899841i` | $`\max\mathrm{Re}\,z = 0.759721370`$ | oscillatory growing complex-conjugate pair |
| `cross.json` (`224` limit) | $`t = 0.0397775440`$, $`l = 0.0920312690`$, $`x_{\mathrm{cr}} = 10^6`$ | `y = -92248.7509, -39320.7027, -240.359331` | $`\max\mathrm{Re}\,z = 0`$ | zero growth; two negative-energy modes exhaust index `2` |
| `cross.json` (`comparison` param) | $`t = 0.0316867628`$, $`l = 0.0971035137`$, $`x_{\mathrm{cr}} = 10^{-6}`$ | `y = -1.00000200, +9.68297464e-07, +9.02909389e-07` | $`\max\mathrm{Re}\,z = 0.000984021069`$ | two real non-oscillatory growing modes |
| `cross.json` (`comparison` param) | $`t = 0.0316867628`$, $`l = 0.0971035137`$, $`x_{\mathrm{cr}} = 1`$ | `y = -2.17341317, +0.522311449 ± 0.359798682i` | $`\max\mathrm{Re}\,z = 0.760445453`$ | oscillatory growing complex-conjugate pair |
| `cross.json` (`comparison` param) | $`t = 0.0316867628`$, $`l = 0.0971035137`$, $`x_{\mathrm{cr}} = 10^6`$ | `y = -97270.5774, -31232.9197, -287.779433` | $`\max\mathrm{Re}\,z = 0`$ | zero growth; two negative-energy modes exhaust index `2` |

---

<a id="p225"></a>
## 5. Unmarked Lattice Monodromy, Four-Pass Torsion Parity, Inversion Centers, Exact Charge-Decoupling Pulses, and Nine-Sector Shear Algebra (Package 225)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Unmarked Lattice Monodromy, Orbit Restriction $`M = \pm I`$, Four-Pass Torsion Parity $`\nu_4 = 2 b \pmod 4`$, Inversion-Center Reading, and Square/Annular Realizations, `REGISTER.md`, `FOUR.md`, `SQUARE.md`, `RING.md`, `CENTRE.md`).**
*Consider smooth closed families $`s \in [0, 1]`$ of primitive degree-$`+2`$ periodic cross-sections $`N(x) = m(B^{-1} x)`$ ($`B_1 = B_0 M, m_1(u) = m_0(M u)`$, $`M \in SL(2, \mathbb{Z})`$) on the mapping torus $`Y_M = (T^2 \times [0, 1])/((u, 1) \sim (M u, 0))`$:*

1. *(Full-space accessibility vs. deformed-triangle orbit restriction, `REGISTER.md`.) In the space of all fixed-area primitive degree-2 maps, every $`M \in SL(2, \mathbb{Z})`$ is realized by a smooth closed loop. By contrast, on the locally stable deformed free-shape orbit of Package 224 (sufficiently small $`\beta, r > 0`$), the three material-label variants form a **single connected orbit**, and lifted closed loops $`R_e(\chi) m(B_0^{-1}(R_{-\theta} x + c))`$ satisfy*

```math
\theta = \pi l, \qquad \chi = \pi k, \qquad B_0^{-1} c \in \mathbb{Z}^2 + \frac{k}{2} v_1 \qquad (k, l \in \mathbb{Z}),
```

   *where $`v_1 = (1, 0)`$ is the primitive lattice vector whose half-shift acts by the half-turn $`H_1`$ around the selected axis $`e`$, forcing **$`M = (-1)^l I`$**. Consequently, any quarter-turn monodromy $`M \sim S`$ **requires leaving the deformed-triangle orbit** (absence of an observable variant label does not lift this obstruction).*
2. *(Origin-free torsion invariant, four-pass twist parity, and inversion-center formula, `FOUR.md` & `CENTRE.md`.) Without assuming holomorphicity, inversion, or half-shifts along intermediate slices, the oriented preimage 1-cycle $`Z`$ of any regular value of $`N : Y_M \to S^2`$ satisfies $`[Z] = 2[o] + b \in H_1(Y_M) = \mathbb{Z}[o] \oplus \mathbb{Z}^2/(M - I)\mathbb{Z}^2`$ ($`b \bmod 2\,\mathrm{coker}(M - I)`$ is independent of the choice of origin $`o`$ and basis). Whenever $`M`$ is conjugate to a quarter-turn $`S^{\pm 1}`$ ($`\mathrm{coker}(M - I) \cong \mathbb{Z}/2`$), on the 4-fold lifted torus $`T^2 \times S^1_4`$ both mixed degrees vanish identically ($`1 + M + M^2 + M^3 = 0`$) and the relative Hopf/twist index against any constant-in-$`s`$ degree-2 map is **unconditionally***

```math
\nu_4 = 2 b \pmod 4,
```

   *invariant under arbitrary local 3D insertions, path reversal, and basis changes. (This theorem applies strictly to a genuine 4-fold lift of one glued loop, not four distinct bridges with matching endpoints, and fails on the 2-fold lift of $`M = -I`$, where a degree-1 insertion shifts $`\nu_2`$ by $`2 \pmod 4`$ at fixed $`b`$.) Whenever every slice possesses arrow-inversion symmetry $`m_s(p_s - u) = m_s(u)`$, the unique continuous primitive center sum $`p_s \bmod \mathbb{Z}^2`$ obeys*

```math
b = [d] \in \mathrm{coker}(M - I), \qquad d = M p_1 - p_0 \in \mathbb{Z}^2
```

   ***before** mod-2 reduction; after losing the origin, for any $`M \in SL(2, \mathbb{Z})`$, $`b \equiv 0 \pmod{2\,\mathrm{coker}(M - I)}`$ (equivalently $`d \in \mathrm{im}(M - I) + 2\mathbb{Z}^2`$) if and only if the four inversion centers $`(p_s + l)/2`$ admit a globally closing fixed center under $`l \mapsto M l + d \pmod 2`$. Specifically for quarter-turn monodromy $`M \sim S^{\pm 1}`$ (where $`\mathrm{coker}(M - I)/2 \cong \mathbb{Z}/2`$), $`b \equiv 0 \pmod 2`$ produces `2` fixed centers + `1` two-cycle, whereas $`b \equiv 1 \pmod 2`$ produces `0` fixed centers and a single `4`-cycle (by contrast, for $`M = \pm I`$ a nonzero $`b \bmod 2`$ gives two disjoint `2`-cycles rather than a `4`-cycle). Conversely, for any smooth lattice loop with monodromy $`M`$, every $`[d] \in \mathrm{coker}(M - I)`$ is realizable with inversion symmetry.*
3. *(Exact square-cell rotating continuations and physical annular realization with metric-distortion obstruction, `SQUARE.md` & `RING.md`.) On a square torus with $`m(S u) = R_e(k\pi/2) m(u)`$, degree $`+2`$ forbids $`k = 0`$; $`k = 2`$ ($`b = 0`$) sends the two fixed points $`o = 0, c = (1/2, 1/2)`$ to opposite poles $`\pm e`$, whereas $`k = 1, 3`$ ($`b = 1`$) sends both fixed points to the same pole (both to $`+e`$ for the chosen $`k = 1`$ witness; a target $`\pi`$-rotation about a transverse axis exchanges $`k = 1`$ with $`k = 3`$ and sends both to $`-e`$). Both $`k = 1`$ and $`k = 2`$ continue via equivariant implicit-function inversion (zero invariant Möbius/translation kernel) to exact smooth rotating solutions $`N(t, u) = R_e(a t) m_{\beta, a}(u)`$ of the full unmodified PDE on the fixed square for sufficiently small $`\beta \ge 0`$ and $`\lvert a\rvert`$ (including $`\beta = 0`$; no explicit numerical radius; stability open), carrying axial charge $`e \cdot \bar Q = a\langle K^{\mathsf{T}} M K\rangle`$. In the physical plane, smooth area-preserving annular maps $`y = (r/\sqrt{h_{\mathrm{ring}}})(\cos h_{\mathrm{ring}}\varphi, \sin h_{\mathrm{ring}}\varphi)`$ ($`h_{\mathrm{ring}} = 3/4, 5/4`$, and triangular-sector interpolations) realize physical $`S^{\pm 1}`$ monodromy recoverable purely from growing local windows ($`r^{1/4}`$) of $`N`$ without knowing $`y`$. Every unit-determinant developing coordinate $`y(\varphi + 2\pi) = S^{-1} y(\varphi) + c_0`$ on $`1 < r < 2`$ satisfies the strict geometric distortion bound*

```math
\inf \int_{1 < r < 2} \mathrm{dist}^2\bigl(dy, SO(2)\bigr)\,d^2 x > 0
```

   *(scaling as annular area; a geometric coordinate bound, not an energy bound over all $`S^2`$ maps), while $`\pi_1(S^2) = 0`$ allows smooth singularity-free interior filling of $`N`$ by breaking local periodicity.*

**Theorem 5.2 (Exact Travelling-Pulse Charge Decoupling and Nine-Sector Fan Tangential-Shear Obstruction, `PULSE.md`, `fan.json`, `centre.json`).**
1. *(Exact charge-decoupling travelling waves on the static square support, `PULSE.md`.) Let $`m`$ be the exact static ($`a = 0`$) square solution with $`m(S u) = G m(u)`$, $`G = R_e(k\pi/2)`$ ($`k \in \{1, 2\}`$), and let $`R(0) = I, R(L) = G`$ be any smooth endpoint-flat $`SO(3)`$ path extended by $`R(s + L) = R(s) G`$. Then $`N(t, u, z) = R(t - z)\,m(u)`$ solves the **full unmodified 3+1D PDE** (without small-speed assumption) with $`D = D_{\mathrm{static}}`$, $`\mathbf{j}_z = \mathbf{q} = R\mathbb{I} R^{\mathsf{T}}\Omega`$, $`E - E_s = P_z = \Omega \cdot \mathbf{q}`$, $`P_\perp = 0`$, and identically zero mixed area-form components $`\mathcal{F}_{sz} = \mathcal{F}_{tz} = 0`$ (zero averaged mixed geometric flux despite nonzero Noether flux). Prepending two contractible $`2\pi`$ turns around $`h_\pm = -c e \pm \sqrt{1 - c^2} f`$ ($`f \perp e`$ an orthogonal principal inertia axis) with $`c \in (0, 1)`$ solving*

```math
4\pi c\bigl[I_e c^2 + I_f(1 - c^2)\bigr] = \frac{k\pi}{2} I_e
```

   *and tuning subinterval durations of the monotone flat-ended schedule $`g(u) = (1 + \exp(1/u - 1/(1 - u)))^{-1}`$ preserves the exact step length, excess energy $`E - E_s`$, all three momenta $`(0, 0, P_z)`$, and relative homotopy/torsion class while switching the total Noether charge vector across $`\mathbf{0}`$ (`compensation`), $`\mathbf{Q}_0 = (k\pi/2) I_e e`$ (`direct`), $`2\mathbf{Q}_0`$ (`boosted`), or reversed sign ($`c \to 1`$). Hence geometry, energy, all three momenta, and monodromy/torsion class do **not** determine even the sign of the net Noether charge. (This does not construct the same wave atop a pre-rotating background where $`N_t \neq -N_z`$.)*
2. *(Nine-sector fan tangential-shear algebra, `fan.json` & `centre.json`.) Around a nine-ray fan of alternating $`4`$ even and $`5`$ odd interfaces between fixed-area strained triangular lattices, exact angle closure*

```math
4\arctan\!\left(\frac{\sqrt{3}\,x_{\mathrm{fan}}}{2 - x_{\mathrm{fan}}}\right) = 5\arctan\!\left(\frac{\sqrt{3}\,x_{\mathrm{fan}}}{2 + x_{\mathrm{fan}}}\right), \qquad x_{\mathrm{fan}} = \tanh h_{\mathrm{fan}}
```

   *isolates $`x_{\mathrm{fan}} \in (0.2279, 0.2282)`$ via exact arithmetic in $`\mathbb{Z}[\sqrt{-3}]`$ ($`h_{\mathrm{fan}} = 0.232107394032`$), fixing alternating fractional tangential shifts $`\Delta_{\mathrm{odd}} = -0.1781429227`$ and $`\Delta_{\mathrm{even}} = 0.8302268395`$. Allowing integer tangential shear $`m_i \in \mathbb{Z}`$ across each interface ($`i = 1, \dots, 9`$) with squared-shift geometric cost $`\sum_{i=1}^9 (m_i + \Delta_i)^2`$, exhaustive integer enumeration of all `625` shear words with certified lower bound $`\le 3`$ (all of which satisfy actual cost $`\le 2.987 < 3`$) establishes:*
   - *The locally shortest word `(0,-1,0,-1,0,-1,0,-1,0)` (cost `0.273966`) gives $`M = [[-4,-3],[-1,-1]]`$ ($`\mathrm{tr}\,M = -5, \det(M - I) = 7`$, `4` compatible half-turn axes), admitting **no** global lattice basis;*
   - *The **unique** basis-closing word ($`M = I`$) in the `625`-word certified lower-bound $`\le 3`$ set is `(0,0,0,0,0,0,0,0,0)` (cost `2.915781`, `0` compatible half-turn axes);*
   - *Preserving a constant half-turn axis across all `9` bridges forces every $`m_i`$ to be odd (minimal word `(1,-1,1,-1,1,-1,1,-1,1)` gives $`M = [[-1,18],[1,-19]]`$, $`\mathrm{tr}\,M = -20, \det(M - I) = 22`$, cost `3.492537`);*
   - *Exactly `36` words in the `625`-word certified lower-bound $`\le 3`$ set (all with actual cost $`\le 2.987 < 3`$) have $`\mathrm{tr}\,M = 0`$ (quarter-turn conjugacy class, $`\det(M - I) = 2`$), with minimal cost `0.917680` (`5` compatible axes) and exact $`S`$ realized at cost `0.934420` (`3` compatible axes).*

   *This is a purely geometric tangential-shear obstruction under fixed interface periods; energetic wall selection under the full PDE remains open.*

### Tier II — Primary-Verified Data Tables (Package 225)

#### Table 7. Package 225: Square-Cell Quarter-Turn Holomorphic Trial-Map Kinematics (`fields.json`, $`a = +0.05, \beta = 0.003`$; Kinematic Evaluation Without Numerical PDE Continuation; $`I_0`$ Is $`\beta = 0`$ Inertia While $`Q \cdot e`$ Evaluates at $`\beta = 0.003`$), Four-Pass Lift Degrees (`return.json:lift`, $`n = 48`$), and Physical Annular Seam Residuals (`return.json:ring`)

| Certificate / Case (`packet_225/raw/`) | Parameters | Degree / Determinant / Lift | Seam & Control Residuals | Kinematics (`I_0`, `Q · e`, `W`) / Unwrapped |
|---|---|---|---|---|
| `fields.json` ($`k = 2, b = 0`$) | $`n = 24`$, $`a = +0.05, \beta = 0.003`$ | deg `2.00000000`, faces `2.00000000`, $`D_{\min} = 0.9975`$ | chord `0.426843651`, seam `1.295e-15`, wrong `1.41421356` | $`I_0 = 0.604400089`$, $`Q \cdot e = 0.0352487361`$, $`W = 27.5936863`$ |
| `fields.json` ($`k = 1, b = 1`$) | $`n = 24`$, $`a = +0.05, \beta = 0.003`$ | deg `2.00000000`, faces `2.00000000`, $`D_{\min} = 0.9975`$ | chord `0.426843651`, seam `1.739e-15`, wrong `1.41421356` | $`I_0 = 0.791199822`$, $`Q \cdot e = 0.0445905159`$, $`W = 27.5939198`$ |
| `fields.json` ($`k = 2, b = 0`$) | $`n = 48`$, $`a = +0.05, \beta = 0.003`$ | deg `2.00000000`, faces `2.00000000`, $`D_{\min} = 0.9975`$ | chord `0.217209251`, seam `2.360e-15`, wrong `1.41421356` | $`I_0 = 0.604400089`$, $`Q \cdot e = 0.0352487263`$, $`W = 27.5936863`$ |
| `fields.json` ($`k = 1, b = 1`$) | $`n = 48`$, $`a = +0.05, \beta = 0.003`$ | deg `2.00000000`, faces `2.00000000`, $`D_{\min} = 0.9975`$ | chord `0.217209251`, seam `1.739e-15`, wrong `1.41421356` | $`I_0 = 0.791199822`$, $`Q \cdot e = 0.0445904962`$, $`W = 27.5939198`$ |
| `fields.json` ($`k = 2, b = 0`$) | $`n = 72`$, $`a = +0.05, \beta = 0.003`$ | deg `2.00000000`, faces `2.00000000`, $`D_{\min} = 0.9975`$ | chord `0.145284604`, seam `1.793e-15`, wrong `1.41421356` | $`I_0 = 0.604400089`$, $`Q \cdot e = 0.0352487262`$, $`W = 27.5936863`$ |
| `fields.json` ($`k = 1, b = 1`$) | $`n = 72`$, $`a = +0.05, \beta = 0.003`$ | deg `2.00000000`, faces `2.00000000`, $`D_{\min} = 0.9975`$ | chord `0.145284604`, seam `1.739e-15`, wrong `1.41421356` | $`I_0 = 0.791199822`$, $`Q \cdot e = 0.0445904961`$, $`W = 27.5939198`$ |
| `return.json:lift` ($`k = 1, n = 48`$) | sense `+1` / `-1` | lift deg `+2` / `-2` | $`\nu_4 \equiv 2 \pmod 4`$ (both senses) | $`b = 1`$ (`0` fixed centers, `4`-cycle in `centre.json`) |
| `return.json:lift` ($`k = 2, n = 48`$) | sense `+1` / `-1` | lift deg `+4` / `-4` | $`\nu_4 \equiv 0 \pmod 4`$ (both senses) | $`b = 0`$ (`2` fixed centers in `centre.json`) |
| `return.json:ring` ($`n = 24`$) | $`h_{\mathrm{ring}} = 0.75`$ (`+1`) | det err `4.441e-16` | basis `1.502e-15`, arrow `1.689e-14`, grad `1.188e-12` | unwrapped mismatch `1.99759035` |
| `return.json:ring` ($`n = 24`$) | $`h_{\mathrm{ring}} = 1.25`$ (`-1`) | det err `2.220e-16` | basis `1.839e-15`, arrow `2.162e-14`, grad `1.862e-12` | unwrapped mismatch `1.99861843` |
| `return.json:ring` ($`n = 48`$) | $`h_{\mathrm{ring}} = 0.75`$ (`+1`) | det err `4.441e-16` | basis `1.502e-15`, arrow `1.719e-14`, grad `1.204e-12` | unwrapped mismatch `1.99980221` |
| `return.json:ring` ($`n = 48`$) | $`h_{\mathrm{ring}} = 1.25`$ (`-1`) | det err `4.441e-16` | basis `1.839e-15`, arrow `2.162e-14`, grad `1.919e-12` | unwrapped mismatch `1.99986258` |

#### Table 8. Package 225: Exact Static-Support Travelling Pulse Charge Decoupling (`pulse.json`, $`\beta = 0`$) and Nine-Sector Fan Tangential-Shear Algebra (`fan.json`, `centre.json`; $`h_{\mathrm{fan}} = 0.232107394032`$, $`\Delta_{\mathrm{odd}} = -0.1781429227`$, $`\Delta_{\mathrm{even}} = 0.8302268395`$, `625` Certified Lower-Bound $`\le 3`$ Words — All With Actual Cost $`\le 2.987 < 3`$, `1` Closed, `36` Quarter-Turn)

| Certificate / Word (`packet_225/raw/`) | Parameters / Word $`m`$ | Exact $`c`$ & $`P`$ / Monodromy $`M`$ | Charge Channels / $`\mathrm{tr}\,M, \det(M - I)`$ | Precision / Cost, Outward Span, & Compatible Axes |
|---|---|---|---|---|
| `pulse.json` ($`k = 1, n = 48`$) | $`l = 64`$ nodes | $`c = 0.162311691`$, $`P = 492.093484`$ | $`Q_{\mathrm{dir}} = 1.24281377`$, $`Q_{\mathrm{comp}} = 0`$, $`Q_{\mathrm{boost}} = 2.48562755`$ | $`P`$-spread `5.684e-14` |
| `pulse.json` ($`k = 2, n = 48`$) | $`l = 64`$ nodes | $`c = 0.192664275`$, $`P = 667.316857`$ | $`Q_{\mathrm{dir}} = 1.89877888`$, $`Q_{\mathrm{comp}} = 2.355e-15`$, $`Q_{\mathrm{boost}} = 3.79755776`$ | $`P`$-spread `1.137e-13` |
| `pulse.json` ($`k = 1, n = 72`$) | $`l = 128`$ nodes | $`c = 0.162311691`$, $`P = 492.093484`$ | $`Q_{\mathrm{dir}} = 1.24281377`$, $`Q_{\mathrm{comp}} = 2.220e-16`$, $`Q_{\mathrm{boost}} = 2.48562755`$ | $`P`$-spread `5.684e-14` |
| `pulse.json` ($`k = 2, n = 72`$) | $`l = 128`$ nodes | $`c = 0.192664275`$, $`P = 667.316857`$ | $`Q_{\mathrm{dir}} = 1.89877888`$, $`Q_{\mathrm{comp}} = 2.198e-15`$, $`Q_{\mathrm{boost}} = 3.79755776`$ | $`P`$-spread `0` |
| `pulse.json` ($`k = 1, n = 72`$) | $`l = 256`$ nodes | $`c = 0.162311691`$, $`P = 492.093484`$ | $`Q_{\mathrm{dir}} = 1.24281377`$, $`Q_{\mathrm{comp}} = 1.110e-15`$, $`Q_{\mathrm{boost}} = 2.48562755`$ | $`P`$-spread `5.684e-14` |
| `pulse.json` ($`k = 2, n = 72`$) | $`l = 256`$ nodes | $`c = 0.192664275`$, $`P = 667.316857`$ | $`Q_{\mathrm{dir}} = 1.89877888`$, $`Q_{\mathrm{comp}} = 1.570e-15`$, $`Q_{\mathrm{boost}} = 3.79755776`$ | $`P`$-spread `1.137e-13` |
| `fan.json` + `centre.json` (shortest) | `0,-1,0,-1,0,-1,0,-1,0` | `M = [[-4,-3],[-1,-1]]` | $`\mathrm{tr}\,M = -5`$, $`\det(M - I) = 7`$ | cost `0.273966209` $`\in [0.2469, 0.2916]`$, `4` compatible axes |
| `fan.json` + `centre.json` (zero / closed) | `0,0,0,0,0,0,0,0,0` | `M = [[1,0],[0,1]]` | $`\mathrm{tr}\,M = 2`$, $`\det(M - I) = 0`$ | cost `2.915780925` $`\in [2.8341, 2.9844]`$, `0` compatible axes |
| `centre.json` (all-axes odd) | `1,-1,1,-1,1,-1,1,-1,1` | `M = [[-1,18],[1,-19]]` | $`\mathrm{tr}\,M = -20`$, $`\det(M - I) = 22`$ | cost `3.492536982` (span `—`), `9` compatible axes |
| `fan.json` + `centre.json` (quarter A) | `0,-1,0,-1,0,-1,0,-1,1` | `M = [[-13,-10],[17,13]]` | $`\mathrm{tr}\,M = 0`$, $`\det(M - I) = 2`$ | cost `0.917680363` $`\in [0.8904, 0.9481]`$, `5` compatible axes |
| `fan.json` + `centre.json` (quarter B) | `1,-1,0,-1,0,-1,0,-1,0` | `M = [[3,-10],[1,-3]]` | $`\mathrm{tr}\,M = 0`$, $`\det(M - I) = 2`$ | cost `0.917680363` $`\in [0.8904, 0.9481]`$, `5` compatible axes |
| `fan.json` + `centre.json` (quarter C) | `0,-1,0,-1,0,0,0,-1,0` | `M = [[-1,-1],[2,1]]` | $`\mathrm{tr}\,M = 0`$, $`\det(M - I) = 2`$ | cost `0.934419888` $`\in [0.8937, 0.9648]`$, `3` compatible axes |
| `fan.json` + `centre.json` (quarter `S`) | `0,-1,0,0,0,-1,0,-1,0` | `M = [[0,-1],[1,0]]` | $`\mathrm{tr}\,M = 0`$, $`\det(M - I) = 2`$ | cost `0.934419888` $`\in [0.8937, 0.9648]`$, `3` compatible axes |

---

## 6. Tier III — Explicit Exclusions and Consolidated `OPEN` Ledger

Every falsified reading, failed shortcut, and unresolved mathematical boundary documented in `packet_222..225/REJECTED.md` and `packet_222..225/OPEN.md` is recorded explicitly below without smoothing or extrapolation:

- **Package 222 Exclusions (`packet_222/REJECTED.md`):** Substituting a raw holomorphic arc ignores the normal force and shifts endpoints; inverting the full Hessian in $`L^2`$ fails due to the five massless channels; negative midpoint $`U_+(\pi/4)`$ does **not** create a protected bound state (factorization flips to $`U_- > \lambda^2`$); naive $`O(\beta)`$ norm bounds allow threshold eigenvalue birth without true endpoint eigenvector alignment; an added diagnostic check of $`0.001`$ absolute agreement on $`U_+`$ at seven points fails on the coarse `A` `(48, 24)` grid (kept transparently in `probe.json`, passing on `(64, 40)` and `(96, 48)`, and never used in the exact integer Bernstein proof); pointwise $`K`$ cannot be replaced by $`e_\beta`$ in boosted momentum.
- **Package 223 Exclusions (`packet_223/REJECTED.md`):** Low-lying shape levels in $`C, D, 1`$ cannot carry net vector charge (all-order symmetry ban); the `C` level is not an isolated full-operator eigenvalue because the massless translation lives in the same representation; blind pole scans do not prove pole absence (`B` in $`E_2`$ is an explicit counterexample, while targeted continuation after position guidance has distinct evidentiary status); global charge cannot be read from an open-mode eigenvector norm alone; vanishing fixed-window average charge does not erase residual rotation memory (nor does rotation memory equal trapped charge); Cesàro-mean zero does not establish pointwise decay or fixed-amplitude $`t \to \infty`$ convergence.
- **Package 224 Exclusions (`packet_224/REJECTED.md`):** Dropping shape compliance leaves a false diagonal preference, while dropping Möbius shifts removes the restoring tilt stiffness on the fixed triangle; negative homogeneous stiffness alone does not prove compatible-wave exponential growth (omitting dynamic tilt gyroscopics gives a false growth rate in the third regime $`x_{\mathrm{cr}} = 10^6`$); zero mean of three traceless strains does not yield rank-1 compatibility without right rotations; fixed-total-$`Q`$ stability on growing covers does not commute with fixed-$`q`$ instability; comparing lab energies $`E`$ at common $`a`$ does not decide fixed-$`Q`$ optimality; spectral roots are derived in the limiting matrix without full 3D time evolution.
- **Package 225 Exclusions (`packet_225/REJECTED.md`):** Three material labels do not split the free-shape minimum orbit into three disconnected components; neither internal phase nor one column of a period table determines $`M`$, and four bridges with matching endpoints do not imply $`\nu_4 = 2 b \pmod 4`$; shifting the rotation center relative to the pattern changes $`b`$ (unlike passive global coordinate shifts); zero averaged mixed geometric area-form flux neither implies zero twist nor forbids Noether charge transport; holomorphic trial kinematics on fixed squares do not prove stability or wall energetics; a travelling wave on a static square and perturbations of a pre-rotating square obey distinct linearized PDEs; a defect in local lattice bases does not force a singularity of $`N \in S^2`$.

#### Table 9. Consolidated Tier III `OPEN` Ledger Across Packages 222–225 (16 Explicit Open Problems)

| ID | Package | Open Mathematical Problem | Status | Archive Provenance |
|---|---|---|---|---|
| `O1` | `222` | Complete rigorous classification of positive-frequency bound states vs. outgoing radiation across the remaining symmetry representations beyond the fixed subspace | `open` | `packet_222/OPEN.md` |
| `O2` | `222` | Explicit numerical applicability threshold $`\beta_0`$, normal solutions for $`c_j`$ and threshold shifts $`\Lambda_e(\beta)`$, tubular minimality radius, and fixed-physical-length $`\beta \to 0`$ limit | `open` | `packet_222/OPEN.md` |
| `O3` | `222` | Existence of bound two-transition units, global minimality against distant competitors (Package 221), joint large-separation / small-$`\beta`$ scaling, and free transverse lattices / arbitrary supercells | `open` | `packet_222/OPEN.md` |
| `O4` | `222` | Dynamical creation from waves, nonlinear time stability, complex resonance poles, and accelerated / colliding transition dynamics beyond uniform boosts | `open` | `packet_222/OPEN.md` |
| `O5` | `223` | Outgoing transverse-translation radiation amplitude of the $`C`$-sector level at finite $`\beta > 0`$ on the reconstructed nonholomorphic profile (determining whether the level acquires finite width $`O(\beta^{2k})`$ or stays embedded) | `open` | `packet_223/OPEN.md` |
| `O6` | `223` | Direct nonlinear finite-$`\beta`$ time-domain execution of the neutral two-band protocol (`PAIR`), checking $`K, Y`$ Gram projections, expanding-window fluxes, fixed-window charge, center recoil, and higher-order accumulation | `open` | `packet_223/OPEN.md` |
| `O7` | `223` | Full all-time nonlinear scattering theorem at fixed amplitude (beyond $`\varepsilon^2`$ variational coefficients) and ultimate fate of residual orientation $`\bar\theta`$ as $`t \to \infty`$ | `open` | `packet_223/OPEN.md` |
| `O8` | `223` | Complete complex-pole and threshold-singularity inventory in $`R, E_2`$, rigorous continuum eigenvalue count in $`C, D`$, interval error bounds on open-axis numerics, and finite-$`\beta`$ continuation of the targeted `B` pole and scattering hypotheses | `open` | `packet_223/OPEN.md` |
| `O9` | `224` | Minimal energetic wall tension between two free-shape variants (testing whether freeing full orientation / a third variant splits a single interface and whether long-wave interface modes drive coarsening or pattern selection) | `open` | `packet_224/OPEN.md` |
| `O10` | `224` | Global lower energy bound under free lattice shape, classification of other stationary rotating branches, uniform-in-size nonlinear minimality radius, and unconstrained volume/area variation | `open` | `packet_224/OPEN.md` |
| `O11` | `224` | Explicit numerical thresholds $`\beta_0, r_0`$ (including transfer to finite parameter points such as $`\alpha = 0.003095`$), pure-root fixed-$`a \neq 0`$ regime, and $`\beta \ll a^2`$ reduction order | `open` | `packet_224/OPEN.md` |
| `O12` | `224` | Complete branch-collision locus in the precession crossover (`CROSS`), joint axial-wavenumber scaling, and nonlinear evolution of both the growing instability and the negative-energy short-wave oscillatory modes | `open` | `packet_224/OPEN.md` |
| `O13` | `225` | Full-action comparison of freely relaxed transitions across an even and an odd interface of the nine-sector fan (breaking half-shifts), testing whether the lower-energy wall preserves a continuously recognizable primitive lattice | `open` | `packet_225/OPEN.md` |
| `O14` | `225` | Rigorous full-action lower energy bound for a nontrivial-$`M`$ junction (beyond the coordinate-distortion bound of `RING`), comparing broken-periodicity cores vs. smooth shear, and connecting Package 224 small-strain parameters to $`h_{\mathrm{fan}}`$ | `open` | `packet_225/OPEN.md` |
| `O15` | `225` | Stability of the exact rotating square solutions ($`k = 1, 2`$) under free lattice shape and large covers, plus full charge/momentum transport of waves traversing a pre-rotating background | `open` | `packet_225/OPEN.md` |
| `O16` | `225` | Quantitative robustness of regular-value preimage and local-window lattice reconstruction under finite noisy windows (especially near smaller-cell boundaries) when inversion symmetry is lost | `open` | `packet_225/OPEN.md` |

---
