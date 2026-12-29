# Study LXVIII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, and Verification Architecture

All dynamical, variational, spectral, and topological results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$) with fixed parameter $`\alpha > 0`$ (and local pointwise checks including $`\alpha = 0`$ where stated):

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(1)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha} = (1 - 2\beta)\sqrt{D} + \beta D, \qquad \beta = \frac{\alpha}{1 + 2\alpha} \in \bigl[0, 1/2\bigr),
```

where $`N(t, x, y, z) \in S^2 \subset \mathbb{R}^3`$ and the tangent-plane determinant is

```math
D = \det_{\tan}\bigl(I + N_x N_x^{\mathsf{T}} + N_y N_y^{\mathsf{T}} + N_z N_z^{\mathsf{T}} - N_t N_t^{\mathsf{T}}\bigr) > 0.
```

Throughout Packages **250–253**, the reference spatial support is the static degree-$`+2`$ smooth triangular-torus branch $`m = m_\alpha : X \to S^2`$ on the primitive triangular torus $`X`$ (with periods $`1, e^{i\pi/3}`$ in Sections 2–3 and scaled lattice periods $`L(1, 0), L(1/2, \sqrt{3}/2)`$ in Sections 4–5). Its transverse metric, determinant, and kinetic operator on $`m^* T S^2`$ are

```math
C = I + m_x m_x^{\mathsf{T}} + m_y m_y^{\mathsf{T}}, \qquad S_{\mathrm{det}} = \det C \ge 1, \qquad K = 2 F'_\alpha(S_{\mathrm{det}})\,\mathrm{adj}\,C, \qquad Z_i = e_i \times m,
```

yielding scalar rotational inertia $`I > 0`$ by half-turn and threefold cyclic symmetries (integrated over $`X`$ in Section 2, averaged over the physical area of $`X`$ in Sections 3–5; each section states its normalization explicitly). Canonical momentum and $`SO(3)`$ Noether charge and current densities are

```math
\Pi = \partial_{N_t}\mathcal{L}_\alpha, \qquad q = N \times \Pi, \qquad j_l = N \times \partial_{N_l}\mathcal{L}_\alpha, \qquad q_t + \partial_l j_l = 0,
```

with cross-sectional averages or integrals denoted by $`q(t, z), j(t, z)`$ (satisfying $`q_t + j_z = 0`$ on $`X \times \mathbb{R}`$ and $`X \times S^1`$), excess energy $`\mathcal{E}`$ measured above the static support work density $`w_*`$, and linear momentum $`p_l = -\Pi \cdot N_l`$.

Throughout this monograph:
- **Tier I (Continuum Theorems, Theorems 2.1–5.2):** Exact $`SO(3)`$/$`SU(2)`$ commutator closures, rational Lax-pair splittings, integer-certified rank lifts, hyperbolic ray-energy and symmetry-generator Sobolev bootstraps, universal fixed-section and null-ray flux inequalities, spectral cosine inversions, boost-weighted stationary-phase asymptotics, resonant envelope variational/global-phase proofs, far-field Kirchhoff–Radon asymptotics, and axial d'Alembert recurrence laws derived strictly from the unmodified action with complete hypotheses and explicit limit orders.
- **Tier II (Verified Certificates, Tables 1–14):** Every numeric token in every row, column, column header, and caption of Tables 1–14 is sign-sensitively bound by `verify_paper_lxviii.py` directly against the `15` self-contained verbatim primary `raw/*.json` certificates inside `PAPER_LXVIII_PRIMARY_INPUTS.zip`, with strict outward-only rounding (`floor` on lower bounds, `ceil` on upper bounds) verified on all residual upper bounds and enclosures. (Curated provenance note: internal comparison notes, external-comparison JSONs `251/raw/meridian.json` and `252/raw/comparison.json` together with their summary tables `251/TABLES.md` and `252/TABLES.md`, external-hash notes, local-path reproduction logs, `science/*.py`, auxiliary `.sha256` files, and `source table` bundles are excluded from `PAPER_LXVIII_PRIMARY_INPUTS.zip` solely for internal-path/nickname/external-import hygiene and itemized by exact SHA-256 in `manifest.json`; every independently derived continuum theorem from Packages 250–253 is derived 100% self-containedly inside this monograph and independently re-verified from scratch against the `15` clean primary JSONs by `verify_paper_lxviii.py`.)
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 15):** Every rejected mechanism, failed preliminary quadrature (preserved verbatim in `packet_253/raw/response.json`), negative control, and open PDE/variational question across Packages 250–253 is documented explicitly with verified `packet_250..253/` archive paths inside `PAPER_LXVIII_PRIMARY_INPUTS.zip`.

---

<a id="p250"></a>
## 2. Neutral-Collision Current Separation, Endpoint-Orientation Rank, Polynomial Horizon, and Null-Flux Obstructions (Package 250)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Horizontal Neutral Commutator Words, Two-Way Current-Sign Identity, Tenth-Order Rational Splitting, Single- vs. Two-Turn Rank Lift, and Opposite Co-Moving Currents).**
*Consider the unmodified determinantal $`S^2`$ action at fixed sufficiently small $`\alpha > 0`$ on the primitive degree-$`+2`$ triangular column $`X \times \mathbb{R}_z`$ with cross-sectionally integrated inertia $`I = \int_X (e \times m)^{\mathsf{T}} K (e \times m) > 0`$, Noether vectors $`q(t, z) = \int_X N \times \Pi`$, $`j(t, z) = \int_X N \times \mathcal{L}_{N_z}`$, and slow characteristic coordinates $`u = \varepsilon(t - z)`$, $`v = \varepsilon(t + z)`$. Write $`[x] y = x \times y`$ for $`x, y \in \mathbb{R}^3`$ and $`a = (R_u R^{-1})^\vee`$, $`b = (S_{1,v} S_1^{-1})^\vee`$ for smooth compactly supported, flat-ended horizontal closed inputs satisfying $`\int a = \int b = 0`$, $`a_3 = b_3 = 0`$, and $`R_{\mathrm{end}} = S_{1,\mathrm{end}} = 1`$ (so $`q_3 = j_3 = 0`$ on every cross-section, $`\mathsf{Q} = \int q\,dz = 0`$, and $`\mathbf{P} = 0`$ after matching the two works):*
1. *(Exact two-way current-sign obstruction and slow Lax compatibility.) Substituting $`N = R(u, v) m`$ into the longitudinal quadratic part of the action gives $`2 I\varepsilon^2 a \cdot b`$ after integrating over $`X`$, yielding the exact leading slow system and zero-curvature Lax pair:*

```math
a_v = -\frac{1}{2} a \times b, \qquad b_u = \frac{1}{2} a \times b, \qquad B_+(\lambda)\, A(\mu) = A_+(\mu)\, B(\lambda), \qquad \mu(\lambda) = \frac{\lambda}{2\lambda - 1},
```

   *where $`A(\mu), B(\lambda)`$ and $`A_+(\mu), B_+(\lambda)`$ are the incoming and outgoing parallel transports with generators $`\mu[a]\,du + \lambda[b]\,dv`$, preserving $`\lvert a(u, v)\rvert = \lvert a_{\mathrm{in}}(u)\rvert`$ and $`\lvert b(u, v)\rvert = \lvert b_{\mathrm{in}}(v)\rvert`$ on every finite characteristic rectangle. Differentiating at $`\lambda = 0`$ ($`\mu'(0) = -1`$) yields $`\mathsf{Q}_R + \mathsf{Q}_L = 0`$. Since each exact unidirectional outgoing wave obeys $`j = \sigma q`$ ($`\sigma = +1`$ for right-moving $`u`$-waves, $`\sigma = -1`$ for left-moving $`v`$-waves), their time-integrated signed currents across fixed sections satisfy*

```math
\mathcal{J}_R = \mathsf{Q}_R, \qquad \mathcal{J}_L = -\mathsf{Q}_L = \mathsf{Q}_R = \mathcal{J}_R.
```

   *Hence two isolated counterpropagating unidirectional outputs with opposite charges and zero net charge **necessarily carry equal-sign integral currents**; producing two opposite non-zero integral currents requires a third structure or multi-stage crossing.*
2. *(Exact horizontal closed words and tenth-order rational splitting.) Setting $`X_i(t) = \exp(\lambda t [e_i])`$, $`C(A, B) = A B A^{-1} B^{-1}`$, and $`C_A^n(B)`$ for $`n`$ nested commutators, the horizontal closed word*

```math
P_\delta(\lambda) = C_{X_2(\delta)}^4\bigl(X_1(\delta)\bigr)\, C_{X_2(\delta)}^2\bigl(X_1(p\delta^3)\bigr)\, C_{X_1(\delta)}^2\bigl(X_2(q_0\delta^3)\bigr)\, C\bigl(X_1(\delta), X_2(r\delta^5)\bigr)
```

   *has identically zero vector integral at every $`(p, q_0, r)`$. Because the horizontal components of $`\log P_\delta`$ divide analytically by $`\delta^5`$ (with limit $`(\lambda^5 - p\lambda^3) e_1 - q_0\lambda^3 e_2`$) and the vertical component divides analytically by $`\delta^6`$ (by conjugation under a $`\pi`$-rotation about $`e_3`$, with leading $`r\lambda^2`$ from the final commutator), the triangular Jacobian at $`\lambda = 1`$ is invertible at $`(p, q_0) = (1, 0)`$ and the implicit function theorem yields exact closure $`P_\delta(1) = 1`$ for all sufficiently small $`\delta > 0`$, with $`P_\delta(\lambda) = 1 + \delta^5 h(\lambda)[e_1] + O(\delta^6)`$, $`h(\lambda) = \lambda^5 - \lambda^3`$. Pairing this right input with its $`\pi/2`$-rotated left copy ($`e_1 \mapsto e_2, e_2 \mapsto -e_1`$) in the Lax equation gives exact invariance through order $`\delta^9`$ and unique polynomial splitting $`h(\mu) h(\lambda) = G(\lambda) + G(\mu)`$, $`G(0) = 0`$, at order $`\delta^{10}`$, with exact rational coefficients*

```math
G(\lambda) = \frac{23}{256}\lambda + \frac{23}{256}\lambda^2 + \frac{3}{128}\lambda^3 - \frac{7}{64}\lambda^4 - \frac{3}{32}\lambda^5, \qquad G(1) = 0, \qquad \frac{\mathsf{Q}_{L,3}}{I} = -\frac{\mathsf{Q}_{R,3}}{I} = \frac{23}{256}\delta^{10} + O(\delta^{12}).
```

   *Because $`G(1) = 0`$, the leading axial charge transfer is not caused by an endpoint orientation mismatch. (This is the order of the chosen word, not a lower bound over all neutral horizontal inputs.)*
3. *(Finite neutral loop transfer, exact first-order rank-5 obstruction, and two-turn rank-6 lift.) Replacing the right input by a smoothly reparameterized finite neutral $`4\pi`$-turn $`a(s) = \sqrt{3}(\cos s, \sin s, 0)`$ ($`0 \le s \le 2\pi`$), whose transfer matrix in the co-rotating frame is $`P_1(\lambda) = \exp(2\pi[\sqrt{3}\lambda e_1 - e_3])`$, and colliding with a small horizontal left probe $`B(\lambda) = 1 + \delta^5 h(\lambda)[e_i] + O(\delta^6)`$ yields the exact linear transport operator $`f_u = a^- \times \mathcal{B} f`$, $`\mathcal{B} = \frac{1}{2} + J`$ ($`J\lambda^n = \sum_{d=1}^{n-1} \lambda^{n-d}/2^{d+1}`$, $`J^5 = 0`$), giving $`\mathsf{Q}_{L,3}/I = C_i\delta^5 + O(\delta^6)`$ with $`C_i = (-24 p_1 - 4 p_2 + 6 p_3 + p_4)/256 > 0`$ ($`p_j = [(\lambda - 1/2)^j](P_1)_{3i}`$). However, because the slow system preserves $`\lvert a(s)\rvert`$ pointwise, letting $`q := \mathsf{Q}_L / I`$ denote the inertia-normalized left-output integral charge and $`m \in \mathbb{R}^3`$ denote the endpoint rotation logarithm vector between the right and left outputs (distinct from the slice charge $`q(t, z)`$ and static base map $`m_\alpha`$ of Section 1), any first-order variation $`\delta a = X' + X \times a`$ ($`X(0) = 0, X(2\pi) = \delta m`$) satisfies $`0 = \int a\cdot\delta a = a(0)\cdot\delta m - \int (e_3 \times a)\cdot X`$ and $`-\delta q = \int\delta a`$, forcing the **exact boundary identity***

```math
\delta q_3 = (\sqrt{3}\,e_1 - e_3)\cdot \delta m.
```

   *Consequently, for a single neutral turn, the 6-component leading response $`(q, m)/\delta^d`$ over all horizontal probe families $`\delta^d\sum_{n\in\{5,7,9\}, i\in\{1,2\}} t_{ni}(\lambda^n - \lambda^3) e_i`$ has **exact rank `5`** (so exact $`m = 0`$ forces $`q_3 = O(\delta^{2 d})`$). Concatenating two orthogonal neutral turns $`P = P_2 P_1`$ (where $`P_2`$ is conjugated by a $`\pi/2`$-rotation about $`e_3`$) breaks the boundary tie at the junction, lifting the $`6 \times 6`$ response Jacobian to **full rank `6`** (certified by $`S = 10^{80}`$ scaled integer matrix exponentials with $`< 10^{-34}`$ minor error). Already at $`d = 7`$ (4 parameters, fixing $`t_{51} = \xi \neq 0`$ and freeing the other three), the implicit function theorem enforces exact endpoint return $`m = 0`$ in the slow system with continuous non-zero axial charge*

```math
m = 0, \qquad q_3 = \delta^7\left(\xi\,\frac{\det M_4}{\det M_3} + O(\delta)\right), \qquad 1 < \frac{\det M_4}{\det M_3} = 1.42769156174\ldots < 2.
```

4. *(Opposite co-moving integral currents at arbitrary separation.) Preparing the right input as a forward program $`A`$ followed after an arbitrary flat gap in $`u`$ by its exact time-space reverse $`\overleftarrow{A}`$ (either the small word, single turn, or two-turn program) and crossing both with one left input $`B`$ reverses the linear control evolution of $`b(v)`$ across the second segment: the left output returns identically to $`B`$, the intermediate plateau returns to the identity rotation, and the two separated right-moving windows emerge with exact opposite charges and opposite integral currents:*

```math
(\mathsf{Q}_{1,3}, \mathsf{Q}_{2,3}) = \bigl(-I c(\delta),\, +I c(\delta)\bigr), \qquad (\mathcal{J}_{1,3}, \mathcal{J}_{2,3}) = \bigl(-I c(\delta),\, +I c(\delta)\bigr),
```

   *maintaining any prescribed gap without attraction or scale selection (while a single detector integrating across both windows reads zero).*

**Theorem 2.2 (Polynomial-Horizon Full-PDE Retention, Parity-Breaking Perturbations, Universal $`O(T^{-1/2})`$ Fixed-Section Current Obstruction, and Exact Null-Ray Flux Bounds).**
*Under the setting of Theorem 2.1 (fixed $`\alpha > 0`$ in the transverse-gap regime on $`X \times \mathbb{R}_z`$):*
1. *(Polynomial-horizon full-PDE lift for every fixed exponent $`p \ge 1`$.) Fix smooth compactly supported flat-ended angular inputs (including fixed small $`\delta > 0`$ in Theorem 2.1(2)–(4)) first, and then take the stretching limit $`\varepsilon \to 0`$. After collision separation at $`t_0 = O(\varepsilon^{-1})`$ (where the asymptotic expansion on the finite slow rectangle produces an outgoing two-strip exact unidirectional comparison field $`R(t, z) m`$ to any finite order in $`\varepsilon`$), writing $`N = R\exp_m v`$ yields the exact quadratic operator without undifferentiated moving-strip potentials:*

```math
\mathcal{P} = K(\partial_t^2 - \partial_z^2) + H + \sum_{\sigma = \pm 1}\Bigl(C_\sigma D_\sigma^2 + (G_\sigma - G_\sigma^*) D_\sigma\Bigr), \qquad D_\sigma = \partial_t + \sigma\partial_z,
```

   *where $`C_\sigma = O(\varepsilon^2)`$ is symmetric, $`G_\sigma = O(\varepsilon)`$ is at most first order in $`X`$, and both commute with $`D_\sigma`$. Pairing $`\mathcal{P} w = f`$ with two monotonic ray weights $`\chi_\sigma(\sigma z - t)`$ (vanishing on the central plateau, equal to $`1`$ on strip $`\sigma`$) cancels the skew part $`G_\sigma - G_\sigma^*`$ identically and gives two monotone strip energies $`\mathcal{S}_\sigma(w)^2`$ whose commutators with $`\partial_z^j D_\sigma^k`$ ($`j + k \le s`$, $`s \ge 8`$) close inductively without exponential Grönwall growth: $`S_s \le C_s(1 + \tau)^s d`$ ($`\tau = t - t_0`$, $`d = Z(t_0) + (1 + \tau)^{1/2}\eta^{3/2}`$). Combining with global $`w_t`$ energy and static elliptic recovery by $`H - K\partial_z^2`$ yields*

```math
\max_{[0, \tau]} Z \le C_s(1 + \tau)^{s+4}\Bigl[Z(t_0) + (1 + \tau)^{1/2}\eta^{3/2}\Bigr], \qquad Z = \sum_{i=0}^{s+1}\lVert\partial_t^i v\rVert_{H^{s+1-i}(X \times \mathbb{R})}.
```

   *For every pre-assigned $`p \ge 1`$ and $`l > 0`$, choosing $`\eta = \varepsilon^b`$ with $`b > 2 p(s + 5)`$ and matching the outgoing asymptotic order so $`Z(t_0) = o(\varepsilon^{b + p(s+4)})`$ closes the bootstrap up to $`t_0 + \varepsilon^{-p}`$ with $`D > 0`$: the full PDE solution tracks the leading slow charges and currents to $`O_{\delta,p}(\varepsilon^2)`$ (and the higher-order outgoing asymptotics to $`O_{\delta,p,l}(\varepsilon^l)`$), with zero change to the initial data. Moreover, injecting an inversion-breaking tangent momentum $`\Pi = \eta\,g(z) h(x, y)[e_3 - (m\cdot e_3) m]`$ in the quiet initial gap with $`h`$ in the kernel of the finite linear constraints $`\int_X h(m \times e_3) = 0`$, $`\int_X h\partial_i(m\cdot e_3) = 0`$ and $`\eta = \varepsilon^{b'}`$ (for sufficiently large finite $`b'`$) adds zero $`q_3`$ pointwise and zero $`(q, j)`$ per slice, preserving exact initial slice $`q_3 = j_3 = 0`$ and global $`\mathsf{Q} = \mathbf{P} = 0`$ while retaining both moving signs across $`[t_0, t_0 + \varepsilon^{-p}]`$ (neither uniformity as $`\delta \to 0`$ nor $`t \to \infty`$ at fixed $`\varepsilon`$ is claimed).*
2. *(Universal $`O(T^{-1/2})`$ fixed-section current decay obstruction.) Independently of any slow expansion or collision ansatz, suppose every cross-section has static work $`\ge w`$ (valid on the primitive degree-two torus for small $`\alpha > 0`$ and at $`\alpha = 0`$) and a smooth solution with $`D > 0`$ has total excess energy $`\le \mathcal{E}`$. Setting $`\gamma = (1 + 2\alpha)^{-1}`$, $`\beta = \alpha\gamma`$, $`f = \gamma/\sqrt{D} + 2\beta`$, $`A = \mathrm{adj}(1 + N_x N_x^{\mathsf{T}} + N_y N_y^{\mathsf{T}})`$, $`M = S_{\mathrm{det}} + Z^{\mathsf{T}} A Z`$, $`W = U^{\mathsf{T}} A U + \lvert U \wedge Z\rvert^2`$, $`D = M - W`$ ($`U = N_t, Z = N_z`$), and $`C_X = w + (\gamma + \beta)\lvert X\rvert`$, pointwise energy decomposition gives $`\int_X f W \le 2 e(z)`$, $`\int_X f Z^{\mathsf{T}} A Z \le 2 e(z)`$, $`\int_X f M \le 2(e(z) + C_X)`$, and hence on every interval of length $`R`$,*

```math
\int_R \lvert q\rvert\,dz \le 2\sqrt{\mathcal{E}(\mathcal{E} + C_X R)}, \qquad \int_R \lvert j\rvert\,dz \le 4\sqrt{\mathcal{E}(\mathcal{E} + C_X R)}.
```

   *Integrating $`q_t + j_z = 0`$ over $`[z_0, z_0 + r]`$ and averaging $`r \in [0, R]`$ yields for all $`z_0, t_0`$ and all $`T, R > 0`$,*

```math
\left\lvert\frac{1}{T}\int_{t_0}^{t_0+T} j(t, z_0)\,dt\right\rvert \le 4\sqrt{\mathcal{E}(\mathcal{E} + C_X R)}\left(\frac{1}{R} + \frac{1}{T}\right) \underset{R=T}{=} O(T^{-1/2}).
```

   *Thus no stationary non-zero average current can persist at any fixed cross-section on the open axis (nor relative to any bounded-speed moving section). The exponent $`-1/2`$ is sharp over the general finite-energy neutral class (attained by a $`T`$-stretched single-axis lightlike pulse of speed $`T^{-1/2} g((t - z)/T)`$ with zero integral and fixed energy). This bound does not exclude stationary charge $`q \neq 0`$ at $`j = 0`$ or time-oscillating zero-mean currents.*
3. *(Exact null-ray exterior energy loss, relative-current inequality, and unit-speed rigidity.) Along null coordinate $`r = \sigma z - t`$ ($`\sigma = \pm 1`$) with $`V = U + \sigma Z`$, $`B = N\cdot(U \times Z)`$, $`J Y = N \times Y`$, $`h = e - \sigma p \ge \frac{1}{2}\int_X f(V^{\mathsf{T}} A V + B^2) \ge 0`$, and exterior integrals $`\mathcal{E}_>(t, r_0) = \int_{r>r_0} e\,dz`$, $`\mathcal{H}_>(t, r_0) = \int_{r>r_0} h\,dz`$, exact cancellation of $`B^2`$ in $`E + L - Z\cdot L_Z`$ yields the two exact pointwise/integrated balances*

```math
-\partial_t\mathcal{E}_> = h, \qquad -\partial_t\mathcal{H}_> = e - 2\sigma p + s = \int_X f V^{\mathsf{T}} A V =: d, \qquad L_Z - \sigma\Pi = f(-\sigma A V + B J V),
```

   *and the amplitude-free Cauchy bound $`\lvert j - \sigma q\rvert \le 2\sqrt{d\int_X f M} \le \sqrt{8 d(e + C_X)}`$. For any smooth moving window $`\chi(r)`$ supported to the right of $`r_*`$ ($`Q_\chi = \int \chi q\,dz`$, $`J_\chi = \int \chi j\,dz`$),*

```math
\int_0^T \lvert Q'_\chi\rvert^2\,dt \le K(\chi')\,\mathcal{H}_>(0, r_*), \qquad \int_0^T \lvert J_\chi - \sigma Q_\chi\rvert^2\,dt \le K(\chi)\,\mathcal{H}_>(0, r_*), \qquad K(g) = 8\lvert\mathrm{supp}\,g\rvert\bigl(\lVert g\rVert_\infty^2\mathcal{E} + C_X\lVert g\rVert_2^2\bigr).
```

   *Consequently: (a) whenever $`T K(\chi')\mathcal{H}_>(0, r_*) < \lvert Q_{\chi,3}(0)\rvert^2/4`$, $`Q_{\chi,3}`$ preserves its sign above half its initial magnitude; (b) on any globally smooth solution, $`Q'_\chi \in L^2(0, \infty)`$, excluding infinite fixed-amplitude sign oscillations over bounded switch times (though not ruling out sublinear logarithmic drift); and (c) any strictly periodic localized pattern moving at unit speed $`\sigma`$ (even modulo a global target rotation per period) has periodic $`\mathcal{H}_>`$ at every $`r_0`$, forcing $`h \equiv 0`$, $`U + \sigma Z \equiv 0`$, and minimal cross-sections everywhere — eliminating internal periodic dynamics or dynamical separation locking at unit speed (leaving subluminal bound states open).*

### Tier II — Primary-JSON Verified Certificates (Package 250)

**Table 1.** Exact high-precision horizontal closed commutator words $`P_\delta`$ (`packet_250/raw/word.json`, 72-digit arithmetic verified by `decimal` recomputation): closure parameters $`(p, q_0, r)`$, normalized $`e_1`$-component at $`\lambda = 1/2`$ (converging to $`h(1/2) = -3/32 = -0.09375`$), and final quaternion vector norm $`\lVert \mathbf{v}(1)\rVert`$ (certified closure $`< 1.139 \times 10^{-80}`$).

| $`\delta`$ | $`p`$ | $`q_0`$ | $`r`$ | $`e_1(\lambda = 1/2)`$ (norm.) | $`\lVert \mathbf{v}(1)\rVert`$ |
|---|---|---|---|---|---|
| 0.1 | 0.982465518606 | -0.00492254714454 | 0.99925857302 | -0.0915612370503 | 1.13804155393e-80 |
| 0.05 | 0.995622820613 | -0.00124507896044 | 0.999797529683 | -0.0932030459472 | 1.56386306351e-81 |
| 0.025 | 0.998906113408 | -0.000312191175546 | 0.999948284969 | -0.0936132763074 | 1.92415055982e-83 |

**Table 2.** Exact rational splitting polynomial $`G(\lambda)`$ (`23/256, 23/256, 3/128, -7/64, -3/32`), transport functional weights (`0, -3/32, -1/64, 3/128, 1/256`), and fourth-order RK4 convergence of single-turn neutral transfer (`packet_250/raw/coeff.json` against `packet_250/raw/rank.json`, convergence factor $`> 8`$ per step halving).

| Steps $`N`$ | $`C_1`$ | $`C_2`$ | Max $`6 \times 2`$ matrix error | Max reverse-pass error |
|---|---|---|---|---|
| 64 | 1.23289712446 | 0.60932034488 | 3.53821006112e-05 | 1.93944299043e-06 |
| 128 | 1.2329097162 | 0.609315978914 | 2.36872975501e-06 | 6.08002503899e-08 |
| 256 | 1.23291051197 | 0.609315788435 | 1.52715715629e-07 | 1.90151561164e-09 |

**Table 3.** Endpoint-orientation $`6 \times 6`$ response rank and minors for 1 neutral turn (exact rank `5` by boundary identity $`\delta q_3 = (\sqrt{3}\,e_1 - e_3)\cdot\delta m`$) versus 2 orthogonal neutral turns (full rank `6`, `packet_250/raw/rank.json`, certified to $`< 10^{-34}`$ by $`S = 10^{80}`$ scaled integer matrix exponentials).

| Turns | Rank | First $`5 \times 5`$ minor | $`\det_{6 \times 6}`$ | $`\det M_4`$ | $`\det M_3`$ | Ratio $`\det M_4 / \det M_3`$ |
|---|---|---|---|---|---|---|
| 1 | 5 | -0.00216330708043 | 0 | 0 | 1.14204682063 | 0 |
| 2 | 6 | -67.3178118887 | 9.87493271534 | 58.7913047028 | 41.1792758871 | 1.42769156174 |

**Table 4.** Deterministic tangent-jet verification of the exact null-ray energy-momentum loss balance $`e - 2\sigma p + s = d`$ and relative-current identity $`L_Z - \sigma\Pi = f(-\sigma A V + B J V)`$ across $`8`$ jets (`packet_250/raw/flux.json`, transverse jets $`(2, 1), (-1, 1)`$, $`Z = (1/2, -1/4)`$, $`U \in \{Z, -Z, (1/3, 1/2), (-1/2, -1/2)\}`$; outward upper residual caps $`\le 3.34 \times 10^{-15}`$ and $`\le 1.90 \times 10^{-15}`$).

| $`\alpha`$ | $`\min D`$ | Max loss residual $`\lvert e - 2\sigma p + s - d\rvert`$ | Max $`\lVert L_Z - \sigma\Pi\rVert`$ at $`V = 0`$ | Max Cauchy ratio $`\lVert L_Z - \sigma\Pi\rVert^2 / (4 d f M)`$ |
|---|---|---|---|---|
| 0 | 16.484375 | 2.44249065418e-15 | 1.44755372249e-15 | 0.0854827157663 |
| 0.04 | 16.484375 | 3.33066907388e-15 | 1.89064168387e-15 | 0.0854827157663 |

---

<a id="p251"></a>
## 3. Circular-Delay Spectral Inversion, Interior-Ray Charge Decay, Delay-Sign Non-Uniqueness, and Sixth-Order Meridian Exchange (Package 251)

### Tier I — Exact Continuum Results

**Theorem 3.1 (All-Frequency Circular-Probe Transfer Law, Triplet Spectral Cosine Inversion, Single-Frequency Delay Relation, and Two Negative Controls).**
*Consider the static degree-$`+2`$ triangular column $`X \times \mathbb{R}_z`$ at fixed sufficiently small $`\alpha > 0`$ (cross-sectional average $`\langle \cdot \rangle_X`$, rotational inertia $`I > 0`$, inversion-even kinetic basis $`p_i = K^{1/2} Z_i / \sqrt{I}`$, lowest non-zero triplet $`K^{1/2} V_i`$ with common squared mass $`M^2 = O(\alpha) > 0`$ separated from all higher levels $`h \ge h_* > 0`$, metric-derivative coupling $`T \to 2\sqrt{3/2}\langle m_1 m_2 m_3\rangle \neq 0`$, and charge-form curvature $`2\gamma = d\mathcal{A}_3(V_1, V_2)`$ with $`\gamma \to 1/2 > 0`$ as $`\alpha \downarrow 0`$). Fix smooth compactly supported profiles $`F_0, G \in C^\infty_c(0, 1)`$ and pause $`D_0 > 1`$, and let the exact neutral left-moving double-return wave be $`R_-(v) = \exp(\delta F_0(M v - D_0)[e_1])\exp(\delta F_0(M v)[e_2])`$ ($`\sigma = +1`$; swapped order $`\sigma = -1`$). Probing $`R_-`$ with weak right-moving harmonic waves $`e^{-i\omega u}`$ ($`\omega > 0`$) via $`X'_1 = -i H X_1/(4\omega) + C_\Omega X_1 + i\omega D_\Omega X_1`$ ($`(K^{1/2} V_l, C_i p_j) = c_0 \mathbf{1}_{\{l,i,j\}\text{ distinct}}`$, $`c_0 = T/(2\sqrt{I})`$) defines the soft-block scattering matrix $`S = 1 + \delta^2 S_2 + O(\delta^3)`$, circular channels $`b_\pm = (p_1 \pm i p_2)/\sqrt{2}`$, circular phase difference $`\Theta = \arg(b_+^\dagger S b_+) - \arg(b_-^\dagger S b_-)`$, circular group-delay difference $`\Delta\tau = \partial_\omega\Theta`$, and quadratic circular contrast $`Z = [\delta^2](b_+^\dagger S b_+ - b_-^\dagger S b_-) = i(S_{2,12} - S_{2,21})`$, $`[\delta^2]\Theta = \Im Z`$:*
1. *(Exact all-frequency quadratic transfer formula.) Writing $`x = M/(4\omega)`$, $`A_0(x) = \lvert\widehat{F'_0}(x)\rvert^2`$, $`r_h = h/M^2`$, and $`w_h = (E_h C_1 p_2, E_h C_2 p_1) - (E_h C_1 p_1, E_h C_2 p_2)`$ ($`w_{M^2} = c_0^2`$), **for every** $`\omega > 0`$:*

```math
Z(x) = i\sigma\sum_{h > 0} w_h A_0(r_h x)\exp(-i D_0 r_h x),
```

   *because the direct vertex $`D_\Omega`$ and same-segment double insertions $`P C_i E_h C_i P`$ are symmetric and cancel in $`Z`$, while the $`h = 0`$ insertion vanishes by $`\int F'_0 = 0`$. On any compact frequency band $`0 < x_- < x < x_+ < \infty`$ and compact $`D_0`$, all non-triplet levels $`r_h \ge h_*/M^2`$ contribute $`O_N(M^N)`$ together with any fixed number of $`x`$-derivatives for every $`N`$.*
2. *(Single-frequency delay law vs. general-pause derivative term.) At $`x = 1/2`$ ($`\omega = M/2`$) and $`D_0 = (2n + 1)\pi`$ ($`n \in \mathbb{Z}_{\ge 0}`$),*

```math
\Re Z = \sigma c_0^2 A_0(1/2)(-1)^n + O_N(M^N), \qquad M[\delta^2]\Delta\tau = D_0\Re Z + O_N(M^N),
```

   *whereas for arbitrary $`D_0`$ the leading triplet contribution to $`M[\delta^2]\Delta\tau`$ carries the extra term $`-\sigma c_0^2 A'_0(1/2)\cos(D_0/2)`$ (in particular, at $`D_0 = 2\pi`$, leading $`\Re Z = 0`$ while $`\Delta\tau \neq 0`$).*
3. *(Exact cosine-transform band isolation of the triplet.) Setting $`C_F(d) = \int F'_0(s + d) F'_0(s)\,ds`$ (even, supported in $`[-1, 1]`$) and $`K_*(y) = \sigma\sum_{h>0} (w_h / r_h) C_F(y/r_h - D_0)`$ gives $`Z(x) = i\int_0^\infty K_*(y) e^{-i x y}\,dy`$, inverted by*

```math
K_*(y) = \frac{2}{\pi}\int_0^\infty \Im Z(x)\cos(x y)\,dx.
```

   *Whenever $`h_*/M^2 > (D_0 + 1)/(D_0 - 1)`$, the interval $`[D_0 - 1, D_0 + 1]`$ contains exclusively the triplet response, recovering $`\Re Z_{\mathrm{tr}}(x) = \int_{D_0-1}^{D_0+1} K_*(y)\sin(x y)\,dy`$ **exactly** at fixed $`\alpha`$ without knowing $`F_0`$ or higher-level couplings, with $`L^2`$-band truncation stability $`\lvert \Re Z_{\mathrm{tr}}^{\mathrm{est}}(x) - \Re Z_{\mathrm{tr}}(x)\rvert \le 2\lVert\Im Z_{\mathrm{est}} - \Im Z\rVert_{L^2(0, \infty)}/\sqrt{\pi}`$.*
4. *(Two exact negative controls.) (a) As $`\omega \downarrow 0`$, the soft transfer matrix satisfies $`S(\omega) = 1 + i\omega B + O(\omega^2)`$ with real symmetric $`B`$ even at finite $`\delta`$, so circular group delays coincide identically in the long-wave limit; (b) in the two linear channels $`p_1, p_2`$, the mixed diagonal matrix element $`(E_h C_1 p_j, E_h C_2 p_j)`$ vanishes identically for every $`h`$ by half-shift characters, making both linear diagonal transmissions blind to the pause $`D_0`$ at order $`\delta^2`$.*

**Theorem 3.2 (Pointwise Interior-Ray Charge Decay, Full-PDE Joint-Limit Bootstrap, Optical-Delay Bridge, Single-Frequency Non-Uniqueness Counterexample, and Sixth-Order Uniform-Map Meridian Charge).**
*Colliding the exact left double return $`R_-(v)`$ of Theorem 3.1 against a single neutral right return $`R_+(u) = \exp(\mu G(M u)[e_3])`$ with equal-work zero-momentum balance $`\mu\lVert G'\rVert_2 = \sqrt{2}\,\delta\lVert F'_0\rVert_2`$ ($`\Delta E = 4 I M\delta^2\lVert F'_0\rVert_2^2`$, $`P = Q = 0`$, independent of $`\sigma`$ and $`D_0`$):*
1. *(Pointwise interior-ray Noether asymptotics via skew-derivative cancellation.) In normal coordinates $`N = R\exp_m y`$, the $`[\mu\delta]`$ Taylor coefficient $`Y`$ is purely normal, with retarded triplet amplitudes $`(\partial_t^2 - \partial_z^2 + M^2)(s_1, s_2)^{\mathsf{T}} = 2 T g'(u)(f'(v), f'(v - D_0/M))^{\mathsf{T}}`$ ($`s_3 \equiv 0`$). Using the exact skew balance $`(\partial_t \pm \partial_z)(q \pm j) = \pm(q_z + j_t)`$, $`q_z + j_t = d\mathcal{A}(N_z, N_t) + \text{(higher)}`$ eliminates the unknown fourth-order global rotation identically; subtracting the conserved same-mass bilinears $`q^= = \frac{1}{2}\sum_{m_0} d\mathcal{A}_m(Y_0, \partial_t Y_0)`$, $`j^= = -\frac{1}{2}\sum_{m_0} d\mathcal{A}_m(Y_0, \partial_z Y_0)`$ leaves cross-mass integrals $`\int [d\mathcal{A}_m(\partial_z Y_i, \partial_t Y_j) - d\mathcal{A}_m(\partial_t Y_i, \partial_z Y_j)]\,ds`$ ($`m_i \neq m_j`$). Substituting $`\partial_z = s^{-1}(\mathcal{B} - z'\partial_t)`$ with the boost $`\mathcal{B} = s\partial_z + z'\partial_t`$ cancels the $`z'`$-terms identically, yielding summable $`O(C_{ij} s^{-2})`$ bounds without high-level gap assumptions and uniform $`o(1/t)`$ cross-mass decay on $`\lvert z\rvert \le v_* t`$ ($`v_* < 1`$) by stationary phase. Hence, uniformly on every compact interior velocity interval $`\lvert V\rvert \le v_* < 1`$ ($`V = \tanh r`$, $`x = e^{-r}/2`$):*

```math
\lim_{t \to \infty} t\,[\mu^2\delta^2](q_3, j_3)(t, V t) = (1, V)\,\rho(V), \qquad \rho(V) = \frac{\sigma\gamma T^2}{2\pi(1 - V^2)}\lvert\widehat{G'}(e^r/2)\rvert^2 A_0(x)\sin(D_0 x) + O_N(M^N).
```

   *Matching the probe resonance condition $`4 p \ell = M^2`$ at $`\omega = p = M e^r/2`$, $`x = \ell/M = e^{-r}/2`$ links interior charge directly to Theorem 3.1:*

```math
\rho(V) = \frac{4 I\gamma}{2\pi(1 - V^2)}\lvert\widehat{G'}(e^r/2)\rvert^2\Re Z(e^{-r}/2) + O_N(M^N), \qquad \rho(0)\Big\rvert_{D_0=(2n+1)\pi} = \frac{4 I\gamma}{2\pi}\lvert\widehat{G'}(1/2)\rvert^2\,\frac{M}{D_0}[\delta^2]\Delta\tau(M/2) + O_N(M^N).
```

   *Thus fixed windows $`[-R, R]`$ decay as $`2 R\mu^2\delta^2\rho(0)/t`$ (real interior wave dispersion, not static capture), whereas expanding velocity cones $`\lvert z\rvert \le v_* t`$ retain the finite signed charge $`\mu^2\delta^2\int_{-v_*}^{v_*}\rho(V)\,dV + o(\mu^2\delta^2)`$ (balanced globally by the lightlike fronts).*
2. *(Full-PDE joint-limit bootstrap.) Fixing $`\alpha > 0`$, profiles $`F_0, G`$, compact $`D_0 > 1`$, and $`\delta = \lambda, \mu = b\lambda`$, the fourth-order Taylor approximation has residual $`O(\lambda^5 L_*^6)`$ on $`t \le L_* = 1 + \lambda^{-\nu_2}`$, and the $`\kappa = L_*^{-1}`$-weighted $`s \ge 8`$ Sobolev energy bootstrap gives $`Z \le C(Y/\kappa + \lambda^5 L_*^6)`$, $`Y' \le C(\kappa + \lambda/\kappa^2) Y + C\lambda^5 L_*^6`$, closing $`Z \le C\lambda^5 L_*^8 = o(\lambda)`$ and $`t\lambda^{-4}\cdot \lambda^5 L_*^8 = \lambda L_*^9 \to 0`$ uniformly for all $`0 < \nu_1 < \nu_2 < 1/9`$:*

```math
\sup_{\lvert V\rvert \le v_*}\left\lvert\frac{t}{b^2\lambda^4}(q_3, j_3)(t, V t) - (1, V)\rho(V)\right\rvert \longrightarrow 0 \qquad (\lambda \downarrow 0,\; \lambda^{-\nu_1} \le t \le \lambda^{-\nu_2}).
```

3. *(Exact counterexample to a universal single-frequency delay-sign law.) Take $`F_0 = G`$ equal to the symmetric smooth bump $`\exp(4 - [s(1-s)]^{-1})`$ on $`(0, 1)`$, so $`B = A'_0(1/2)/A_0(1/2) \in (3, 4)`$. At $`\sigma = +1`$ and $`\omega = M/2`$, the normalized circular delay difference has sign determined up to uniformly small error by $`d(D_0) = D_0\sin(D_0/2) - B\cos(D_0/2)`$, which changes sign strictly inside both $`(1, \pi)`$ (where $`\sin(D_0/2) > 0`$) and $`(2\pi, 3\pi)`$ (where $`\sin(D_0/2) < 0`$). Fixing small $`\alpha > 0`$ and then sufficiently small $`\delta > 0`$, continuity yields two pauses $`D_0^{(1)} \in (1, \pi)`$ and $`D_0^{(2)} \in (2\pi, 3\pi)`$ with identical budgets ($`P = Q = 0`$, identical works) and **exact zero circular delay splitting** ($`\Delta\tau(M/2) = 0`$), yet strictly opposite non-zero nonlinear interior charges on the same late-time window.*
4. *(Contrast: uniform $`(1+1)`$-dimensional background and sixth-order orthogonal-meridian front charge.) On a spatially uniform reference background $`N \equiv Y \in S^2`$ (no transverse torus, $`N = N(t, z)`$), characteristic support estimates confine small smooth collisions of right $`Z`$-meridian ($`f(u)`$) and left $`X`$-meridian ($`g(v)`$) pulses to two separated lightlike strips, leaving **exact zero interior charge** after separation. Expanding in coordinates $`N = \sqrt{1 - r^2}(Y\cos\theta + Z\sin\theta) + X r`$, $`\theta = f(u) + \eta`$, $`h = 2\alpha/(1 + 2\alpha)`$ at orthogonal angle $`\beta = \pi/2`$ (where the fourth-order $`\sin(2\beta)`$ transfer vanishes identically) yields $`(\partial_u + (1 - h) a^2\partial_v)\partial_v\eta_2 = a r_1 r_{1,v} - a' r_{1,v}^2`$ ($`a = f'`$, $`r_1 = g(v - \int^u a^2)`$) and the exact sixth-order front-charge law (for smooth compact profiles scaled by $`A`$):*

```math
Q_L^Y = -Q_R^Y = 2 h\bigl(J_f J_g - K_f K_g\bigr) + O(A^8), \qquad J_f = \int f(f')^2\,du, \qquad K_f = \int (f')^3\,du, \qquad h = \frac{2\alpha}{1 + 2\alpha}.
```

   *Choosing a smooth non-negative asymmetric pulse $`f = g = A H(u/\ell)`$ rising over $`\ell/3`$ and falling over $`2\ell/3`$ gives $`K_f \propto A^3/\ell^2 > J_f \propto A^3/\ell > 0`$ for fixed sufficiently small $`\ell`$ (so $`Q_L^Y < 0`$), while reversing the argument of $`f`$ alone flips $`K_f \mapsto -K_f`$ and reverses the sign of $`Q_L^Y`$ to positive despite preserving $`J_f, E, P = Q = 0`$ and the **entire** all-frequency linear transmission operator through $`f`$ (two exact delays in the returned frame).*

### Tier II — Primary-JSON Verified Certificates (Package 251)

**Table 5.** Triplet circular-probe transfer $`\Re Z / c_0^2`$, $`\Im Z / c_0^2`$, circular group-delay difference $`M[\delta^2]\Delta\tau / c_0^2`$, and single linear-polarization diagonal delay at $`x = M/(4\omega) = 1/2`$ ($`\omega = M/2`$, $`\sigma = +1`$, $`F_0(s) = \exp(4 - [s(1-s)]^{-1})`$) across `N = 64, 128, 256` and $`O(N^{-2})`$ Richardson extrapolation `(a - 20b + 64c)/45` (`packet_251/raw/optical.json`; exact $`\Re Z = 0`$ with non-zero delay difference at $`D_0 = 2\pi`$).

| $`N`$ | $`D_0 / \pi`$ | $`\Re Z / c_0^2`$ | $`\Im Z / c_0^2`$ | $`M[\delta^2]\Delta\tau / c_0^2`$ | Linear diagonal |
|---|---|---|---|---|---|
| 64 | 1 | 0.03665322196 | 0 | 0.11514949299 | 0.28055764312 |
| 128 | 1 | 0.036653221936 | -5.5511151231e-17 | 0.11514949291 | 0.28045795467 |
| 256 | 1 | 0.036653221936 | 0 | 0.11514949291 | 0.28043305127 |
| extrap | 1 | 0.036653221936 | 2.4671622769e-17 | 0.11514949291 | 0.2804247518 |
| 64 | 2 | 0 | -0.03665322196 | 0.14591160158 | 0.28055764312 |
| 128 | 2 | 0 | -0.036653221936 | 0.14591160148 | 0.28045795467 |
| 256 | 2 | 2.7755575616e-17 | -0.036653221936 | 0.14591160148 | 0.28043305127 |
| extrap | 2 | 3.9474596431e-17 | -0.036653221936 | 0.14591160148 | 0.2804247518 |
| 64 | 3 | -0.03665322196 | 0 | -0.34544847869 | 0.28055764312 |
| 128 | 3 | -0.036653221936 | 0 | -0.34544847847 | 0.28045795467 |
| 256 | 3 | -0.036653221936 | -5.5511151231e-17 | -0.34544847847 | 0.28043305127 |
| extrap | 3 | -0.036653221936 | -7.8949192862e-17 | -0.34544847848 | 0.2804247518 |

**Table 6.** Off-resonance triplet circular-probe verification at $`x = 0.375`$ and $`x = 0.75`$ (`N = 256`, $`\sigma = +1`$, `packet_251/raw/optical.json`; ordered-triangle common diagonal error reduces by factor `3.8..4.2` per doubling of `N`, verified across all `54` `(N, k, x, order)` records).

| $`x`$ | $`D_0 / \pi`$ | $`\Re Z / c_0^2`$ | $`\Im Z / c_0^2`$ | $`M[\delta^2]\Delta\tau / c_0^2`$ | Linear diagonal |
|---|---|---|---|---|---|
| 0.375 | 1 | 0.019087927369 | 0.0079064783938 | 0.010075523003 | 0.15987566054 |
| 0.375 | 2 | 0.014609267125 | -0.014609267125 | 0.095343314972 | 0.15987566054 |
| 0.375 | 3 | -0.0079064783938 | -0.019087927369 | 0.015194038395 | 0.15987566054 |
| 0.75 | 1 | 0.057967191392 | -0.057967191392 | 0.75380376618 | 0.60681523371 |
| 0.75 | 2 | -0.081977988239 | 0 | -1.1589365066 | 0.60681523371 |
| 0.75 | 3 | 0.057967191392 | 0.057967191392 | 0.88517996501 | 0.60681523371 |

**Table 7.** Central-ray ($`z = 0`$) retarded triplet Noether charge $`t q_3 / (T^2\gamma\mu^2\delta^2)`$ for $`D_0 / \pi = 1, 3`$ and $`M t = 64, 128, 256, 512, 1024`$ across `N = 64, 128, 256` (`packet_251/raw/wave.json`), converging monotonically to the independent optical-delay bridge of Theorem 3.2(1) evaluated from `packet_251/raw/optical.json` (`F_0 = G`, discrepancy at $`M t = 1024`$ under `0.3%`).

| $`M t`$ | $`D_0 / \pi`$ | $`N = 64`$ | $`N = 128`$ | $`N = 256`$ |
|---|---|---|---|---|
| 64 | 1 | 0.00021828429328 | 0.00021828429299 | 0.00021828429299 |
| 128 | 1 | 0.00021598879325 | 0.00021598879296 | 0.00021598879296 |
| 256 | 1 | 0.00021490090159 | 0.0002149009013 | 0.0002149009013 |
| 512 | 1 | 0.00021435654172 | 0.00021435654144 | 0.00021435654144 |
| 1024 | 1 | 0.00021408688347 | 0.00021408688319 | 0.00021408688319 |
| limit | 1 | 0.00021381809004 | 0.00021381808977 | 0.00021381808976 |
| 64 | 3 | -0.00022104336508 | -0.00022104336479 | -0.00022104336479 |
| 128 | 3 | -0.00021795132316 | -0.00021795132287 | -0.00021795132287 |
| 256 | 3 | -0.00021608106226 | -0.00021608106198 | -0.00021608106198 |
| 512 | 3 | -0.00021497347689 | -0.0002149734766 | -0.0002149734766 |
| 1024 | 3 | -0.00021440518648 | -0.0002144051862 | -0.0002144051862 |
| limit | 3 | -0.00021381808988 | -0.00021381808959 | -0.0002138180896 |

---

<a id="p252"></a>
## 4. Second-Harmonic Resonant Envelopes, Free-Rotation Phase Reversal, Acoustic Charge-Release Windows, and Far-Field Radon Layers (Package 252)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Second-Harmonic Envelope Ground States, Global Phase-Minimum Optimality, Free-Rotation Filling-Fraction Reversal, Universal Inertia Bounds, and Small-Action Torus Uniformity).**
*Consider the static degree-$`+2`$ triangular-lattice support $`m`$ repeated periodically across $`\mathbb{R}^3`$ (lattice periods $`L(1, 0), L(1/2, \sqrt{3}/2)`$, independent of $`z`$) under the explicit conditional hypotheses:*
- **Hypothesis `H`:** *Smooth support $`m`$ with transverse inversion (trivial in target), half-shifts coupled with target half-turns along three orthogonal axes, threefold cycle, and triangular mirror; nonnegative static Bloch Hessian with exactly five zero modes at $`\Gamma`$ (two transverse translations and three rotations $`Z_i = e_i \times m`$) having strictly positive quadratic acoustic speeds in all directions, and a uniform spectral gap outside a neighborhood of $`\Gamma`$.*
- **Hypothesis `R`:** *Two isolated triplets of $`K`$-orthonormal real eigenmodes $`V_{Ai}, V_{Bi}`$ at $`\Gamma`$ (one simple line per non-trivial half-shift character) with exact doubling $`\omega_A = \omega > 0, \omega_B = 2\omega`$, positive transverse curvature matrices $`H_{ri} > 0`$, and non-zero mirror-allowed cubic coupling $`g > 0`$ (with exact non-resonance on acting harmonics up to $`6\omega`$ required for the PDE lift in Theorem 4.2).*

*With slow variables $`X = \varepsilon(x, y, z)`$, $`T = \varepsilon^2 t`$, $`s = \varepsilon t`$, $`D_{ri} = \mathrm{diag}(H_{ri}, 1)/\omega_r`$, and carrier $`\varepsilon^2\sum_i[(2\omega)^{-1/2} A_i V_{Ai} e^{-i\omega t} + (4\omega)^{-1/2} B_i V_{Bi} e^{-2i\omega t}] + \mathrm{c.c.}`$:*
1. *(Leading resonant Hamiltonian, ground-state existence, and carrier charge.) The leading envelope dynamics $`i U_T = \delta_{\bar U}\mathcal{H}`$ ($`U = (A, B)`$) preserve the action $`\mathcal{N} = \int\sum_i(\lvert A_i\rvert^2 + 2\lvert B_i\rvert^2)`$ (and three component actions $`n_i = \int(\lvert A_i\rvert^2 + \lvert B_j\rvert^2 + \lvert B_k\rvert^2)`$) with*

```math
\mathcal{H} = K_s - W, \qquad K_s = \frac{1}{2}\sum_{r, i}\int \nabla\bar U_{ri}\cdot D_{ri}\nabla U_{ri}, \qquad W = 2 g\Re\int (A_2 A_3 \bar B_1 + A_3 A_1 \bar B_2 + A_1 A_2 \bar B_3).
```

   *At every $`n > 0`$, $`\inf_{\mathcal{N} = n}\mathcal{H} = -c n^3 < 0`$ ($`c > 0`$) is attained by smooth, exponentially decaying positive profiles $`a_i, b_i`$ (chosen even in $`z`$ by symmetric rearrangement) whose $`H^1`$-set of minimizers is orbitally stable; active supports are either all `6` components or a single resonant triple $`(a_i, a_j, b_k)`$ (excluding a single edge whenever $`1 + \frac{2}{3}\max d_r < (2/\sqrt{3})^{4/3}`$, where $`d_r = (\lambda_{\max}(H_{r1}) - \lambda_{\min}(H_{r1}))/(2\lambda_{\min}(H_{r1}))`$, and requiring non-negativity of $`L_{Ak} - g^2(a_i L_{Bj}^{-1} a_i + a_j L_{Bi}^{-1} a_j)`$ for stability of a single triple). Stationary phases obey $`A_i = a_i e^{i\theta_i + i\lambda T}`$, $`B_i = b_i e^{i(\theta_j + \theta_k) + 2 i\lambda T}`$ (cyclic $`i, j, k`$), producing order-$`\varepsilon^4`$ carrier charge density and integral*

```math
S_k(X) = 2(\gamma_A a_i a_j - \gamma_B b_i b_j)\sin(\theta_j - \theta_i), \qquad \mathcal{Q}_k = 2 d_{ij}\sin(\theta_j - \theta_i), \qquad d_{ij} = \int(\gamma_A a_i a_j - \gamma_B b_i b_j).
```

2. *(Fourth-order phase splitting and exact global optimality of every local minimum.) Under smooth normal-form reduction to energy order $`\varepsilon^5`$ without extra resonances, all symmetry-allowed cubic and quartic phase monomials reduce to*

```math
\Phi(\theta) = \sum_{i < j} J_{ij}\cos(2\theta_i - 2\theta_j).
```

   *For arbitrary real weights $`J_{ij}`$, **every stationary point of $`\Phi`$ with nonnegative second variation is a global minimizer**: defining $`v_i = (\cos 2\theta_i, \sin 2\theta_i)`$ and symmetric $`3 \times 3`$ matrix $`M_{ij} = J_{ij}`$ ($`i \neq j`$), $`M_{ii} = -\sum_{j\neq i} J_{ij} v_i \cdot v_j`$, stationarity is $`M V = 0`$, giving $`M \ge 0`$ in both rank-1 and rank-2 cases, so $`\Phi(\theta_{\mathrm{new}}) - \Phi(\theta) = \frac{1}{2}\mathrm{tr}(V_{\mathrm{new}}^{\mathsf{T}} M V_{\mathrm{new}}) \ge 0`$. In particular, for local quartic weights $`J = \int \frac{1}{2}(A X^2 + 4 C X Y + B Y^2)`$ ($`X = a_i a_j, Y = b_i b_j`$) with $`A, B, C > 0`$ and opposite curvature signs $`\gamma_A\gamma_B < 0`$ (so the two frequencies add in $`S_k`$), every locally stable phase choice satisfies $`\sum J_{ij}\sin^2(\theta_i - \theta_j) \ge \frac{3}{4}\sum J_{ij}`$ and enforces a uniform open-space lower bound $`\lvert\mathcal{Q}\rvert \ge c_0\mathcal{N}`$ ($`c_0 > 0`$) across all ground states.*
3. *(Free global rotation on a periodic volume $`V`$, overlap filling fraction, universal inertia bounds, and small-action uniformity.) Adding uniform slow target rotation $`\varepsilon^4\Omega`$ on a periodic slow volume $`V`$ couples via $`\frac{1}{2} I V\lvert\Omega\rvert^2 + \Omega\cdot\mathcal{Q}`$. Eliminating $`\Omega`$ at fixed total charge $`Q/\varepsilon = Q_0 = 0`$ shifts*

```math
J_{ij} \longmapsto J_{ij} - \frac{d_{ij}^2}{I V}, \qquad \frac{J_{\mathrm{box}}}{\int u^2} = \frac{\int h}{\int u^2} - \frac{f}{I}, \qquad f = \frac{(\int u)^2}{V\int u^2} \in (0, 1],
```

   *where $`u = \lvert\gamma_A\rvert X + \lvert\gamma_B\rvert Y`$ and $`h = \frac{1}{2}(A X^2 + 4 C X Y + B Y^2)`$. Hence $`f < I R_-`$ ($`R_- = \min\{A/(2\gamma_A^2),\, C/\lvert\gamma_A\gamma_B\rvert,\, B/(2\gamma_B^2)\}`$) is sufficient for positive $`J_{\mathrm{box}}`$. Moreover, on any exact static degree-$`+2`$ triangular cross-section (with transverse metric $`G = C`$ from Section 1) having $`j_* = 8\pi/(\frac{\sqrt{3}}{2} L^2)`$ and static excess work $`W = \langle F_\alpha(\det G) - F_\alpha(1)\rangle`$, the algebraic identities $`\sqrt{\det G} \ge 1 + \lvert j\rvert`$ and $`\mathrm{tr}\,G = \det G + 1 - j^2 \ge 2\sqrt{\det G}`$ enforce exact universal inertia bounds:*

```math
I_- = \frac{2\bigl(1 + 2\alpha(1 + j_*)\bigr)}{3(1 + 2\alpha)} \le I \le I_+ = I_- + \frac{2}{3}(W - W_*), \qquad W_* = \frac{j_* + \alpha\bigl((1 + j_*)^2 - 1\bigr)}{1 + 2\alpha}.
```

   *Finally, on a fixed slow periodic 3-torus $`V`$ at sufficiently small action $`n`$ ($`C_V\sqrt{n} < 1`$ by Poincaré and $`L^2`$–$`L^3`$–$`L^6`$ interpolation), the leading ground state is **spatially uniform** with equal lower amplitudes $`a_i = h_0`$ and $`b_i = h_0/2`$, yielding on every edge:*

```math
\frac{J_{\mathrm{box}}}{V h_0^4} = \frac{1}{2}\left(A + C + \frac{B}{16}\right) - \frac{(\lvert\gamma_A\rvert + \lvert\gamma_B\rvert/4)^2}{I}.
```

   *Whenever this quantity is negative, exact global neutrality reverses the phase selection on the filled torus to $`\theta_i \equiv \theta_j \pmod{\pi}`$ ($`S \equiv 0`$, zero counterrotation), contrasting sharply with the open-space limit.*

**Theorem 4.2 (Conditional 3D Full-PDE Lift with Acoustic Charge Release, Far-Field Ellipsoidal Radon Shells, and Pointwise-Resting Pure-Acoustic Control).**
*Assume Hypotheses `H` and `R` of Theorem 4.1 (including non-resonance up to $`6\omega`$ at $`\Gamma`$) and fix a $`z`$-even standing ground state of Theorem 4.1(1) with smooth compact spatial window $`\chi(X)`$ and any finite horizon $`0 < T_* < \infty`$:*
1. *(Full-PDE lift via 5-symmetry-generator decomposition and period-averaged window charge.) Constructing the multi-scale approximation $`R(X) n(\xi + d(X), \tau, X, T)`$ through order $`\varepsilon^6`$ together with the free acoustic rotation $`\exp(\varepsilon^3[\theta(s, X)]_\times)`$ solving $`\theta_{i,ss} + \mathcal{D}_i\theta_i = 0`$, $`\theta_i(0) = 0`$, $`I\theta_{i,s}(0) = -S_i`$ (and correcting the $`O(\varepsilon^2)`$ total-charge/momentum residual once at $`t = 0`$ by five compactly supported $`O(\varepsilon^5)`$ tangent momentum shifts) yields residual $`\int_0^{T_*/\varepsilon^2}\lVert f(t)\rVert_{H^b}\,dt = O(\varepsilon^{7/2})`$. Decomposing the exact PDE error as $`w = r + Z^a c(h)`$ ($`r = h - Z c(h)`$, where $`c(h)`$ projects onto the five static zero modes $`Z_l`$ in a small Bloch ball around $`\Gamma`$ and $`Z^a_l`$ are the exact symmetry generators on the approximation $`a`$, obeying $`F'(a) Z^a_l = O(f, \nabla f)`$) avoids $`\exp(C\varepsilon t)`$ blowup and closes the $`b \ge 9`$ energy bootstrap with $`U(t) \le C_{T_*}\varepsilon^{7/2}`$ on $`0 \le t \le T_*/\varepsilon^2`$ ($`D > 0`$, exact global $`P = Q = 0`$). Averaging over one fast period $`2\pi/\omega`$ gives uniformly:*

```math
\frac{1}{\varepsilon}\int_{\mathbb{R}^3}\chi(\varepsilon x)\,\bar q_i(t, x)\,d^3 x = \int_{\mathbb{R}^3}\chi(X)\Bigl[S_i(X) - \cos\bigl(s\sqrt{\mathcal{D}_i}\bigr) S_i(X)\Bigr]\,d^3 X + O_{T_*, \chi}(\varepsilon), \qquad s = \varepsilon t.
```

   *As $`s \to \infty`$ within the theorem window, the compensating wave exits the core, leaving $`\int\chi S_i\,d^3X`$ (physical core charge $`O(\varepsilon) \to 0`$ as $`\varepsilon \to 0`$, balanced globally by the outgoing wave).*
2. *(Unscaled $`O(1)`$ opposite-sign far-field Radon shells.) Set $`B = C_i^{1/2}`$, $`Y = B^{-1} X`$, $`r = \lvert Y\rvert`$, $`n = Y/r`$, $`p = r - s`$, $`F(Y) = S_i(B Y)`$, and Radon transform $`\mathcal{R} F(n, p) = \int_{n\cdot y = p} F(y)\,d^2 y`$. At fixed $`0 < T \le T_*`$ ($`t = T/\varepsilon^2`$, shell area $`O(\varepsilon^{-4})`$), for every smooth window $`\chi(n, p)`$ compactly supported in depth $`p`$, the **unscaled** shell charge satisfies (even without fast time averaging):*

```math
\lim_{\varepsilon \to 0}\int_{\mathbb{R}^3}\chi(n, p)\,q_i(t, x)\,d^3 x = \frac{T\det B}{4\pi}\int_{S^2}\int_{\mathbb{R}}\chi(n, p)\,\partial_p\mathcal{R} F(n, p)\,dp\,dn.
```

   *For every $`F \not\equiv 0`$, $`\partial_p\mathcal{R} F`$ has zero integral and non-zero values of both signs, producing two separated outer-shell windows with **finite $`O(1)`$ opposite charges** despite $`O(\varepsilon)`$ total energy and $`O(\varepsilon)`$ core charge.*
3. *(Pointwise-resting pure-acoustic control without doubling.) Under Hypothesis `H` alone (no upper-level resonance `R` needed, valid on the small-$`\alpha`$ branch), taking zero carriers, initial angle $`I\theta(0, Y) = F_0(Y)`$ ($`O(\varepsilon^3)`$), and $`\theta_s(0, Y) = 0`$ builds an all-even-in-time linear acoustic corrector tower with **exact pointwise initial rest $`\Pi \equiv 0`$ everywhere**, exact $`P = Q = 0`$, initial energy $`O(\varepsilon^5)`$, zero core remnant at order $`\varepsilon`$, and finite $`O(1)`$ opposite-sign outer-shell limits governed by $`+\partial_p^2\mathcal{R} F_0`$. Hence observing finite opposite-sign outer-shell integrals from pointwise resting, vanishing-energy data does **not** distinguish a bound core from a free acoustic release.*

### Tier II — Primary-JSON Verified Certificates (Package 252)

**Table 8.** Symmetry-allowed resonant envelope algebra (`packet_252/raw/algebra.json`: `4` active component masks `[14, 21, 35, 63]`, `51` allowed monomials = `6` cubic + `45` quartic, all phase vectors in $`\{(0, 0, 0), \mathrm{perm}(-2, 0, 2)\}`$) and direct phase minimization on synthetic couplings $`J = 1, I = 1, d = 1/2`$ (`packet_252/raw/boxes.json`), exhibiting the exact free-rotation phase reversal across $`V = 1/4`$.

| Grid $`n`$ | Volume $`V`$ | Minimum indices | $`\lvert\mathcal{Q}\rvert^2`$ | Bare $`\Phi`$ | Total $`\Phi_{\mathrm{box}}`$ |
|---|---|---|---|---|---|
| 48 | 0.125 | (0, 0) | 0 | 3 | 3 |
| 48 | 1 | (16, 32) | 2.25 | -1.5 | -0.375 |
| 48 | 8 | (16, 32) | 2.25 | -1.5 | -1.359375 |
| 96 | 0.125 | (0, 0) | 0 | 3 | 3 |
| 96 | 1 | (32, 64) | 2.25 | -1.5 | -0.375 |
| 96 | 8 | (32, 64) | 2.25 | -1.5 | -1.359375 |

**Table 9.** Spherical acoustic compensation wave release for the normalized Gaussian source $`F(Y) = e^{-\lvert Y\rvert^2}`$ (`packet_252/raw/release.json`, `n = 64, 128` nodes): core charges $`Q_2, Q_3`$, outward radial fluxes across $`r = 2, 3`$, acoustic energy inside $`r = 2`$, and extended-ball neutrality $`Q_{s+10}`$ and total wave energy $`E_{s+10}`$.

| Nodes $`n`$ | $`s`$ | $`Q_2`$ | Flux at $`r = 2`$ | $`Q_3`$ | Flux at $`r = 3`$ | Energy in $`r \le 2`$ | $`Q_{s+10}`$ | $`E_{s+10}`$ |
|---|---|---|---|---|---|---|---|---|
| 64 | 0 | -1.079178133e-17 | 0 | -1.852410054e-18 | 0 | 0.9988660157 | -9.402479035e-18 | 1 |
| 64 | 1 | 0.4478956936 | -1.036863599 | 0.03289969405 | -0.1343338175 | 0.8422905232 | 6.817463261e-16 | 1 |
| 64 | 2 | 1.582367596 | -0.5641885042 | 0.700871 | -1.452876241 | 0.3005289047 | 4.187622471e-15 | 1 |
| 64 | 4 | 0.9723164122 | 0.07233444874 | 1.543571793 | 1.037768744 | 0.000500077032 | 7.716050021e-15 | 1 |
| 64 | 8 | 0.9539882943 | 3.009896425e-15 | 0.9995601504 | 2.272275647e-10 | 2.486106117e-31 | 4.218847494e-15 | 1.000000001 |
| 128 | 0 | -1.356059267e-18 | 0 | 1.319399697e-18 | 0 | 0.9988660157 | 1.750580794e-18 | 1 |
| 128 | 1 | 0.4478956936 | -1.036863599 | 0.03289969405 | -0.1343338175 | 0.8422905232 | 5.145188136e-15 | 1 |
| 128 | 2 | 1.582367596 | -0.5641885042 | 0.700871 | -1.452876241 | 0.3005289047 | 5.598792914e-15 | 1 |
| 128 | 4 | 0.9723164122 | 0.07233444874 | 1.543571793 | 1.037768744 | 0.000500077032 | 9.53208866e-15 | 1 |
| 128 | 8 | 0.9539882943 | 3.009896425e-15 | 0.9995601504 | 2.272275647e-10 | 2.486106117e-31 | 9.194034423e-15 | 1 |

**Table 10.** Outgoing far-field compensation shells (`-B < r - s < 0` inner vs. `0 < r - s < B` outer) for the Gaussian source at `n = 128` (`packet_252/raw/layers.json`; `n = 64` agrees to `< 1e-10`), confirming linear growth $`\pm s(1 - e^{-B^2})/\sqrt{\pi}`$ within `< 2%` at `s = 128` and exact total sum `-1` at `B = 8`.

| Half-depth $`B`$ | $`s`$ | Inner / $`s`$ | Outer / $`s`$ | Total (inner + outer) | Asymptotic $`(1 - e^{-B^2})/\sqrt{\pi}`$ |
|---|---|---|---|---|---|
| 2 | 16 | 0.5240439567 | -0.5836682251 | -0.9539882943 | 0.5538560909 |
| 2 | 32 | 0.5389500238 | -0.568762158 | -0.9539882943 | 0.5538560909 |
| 2 | 64 | 0.5464030573 | -0.5613091244 | -0.9539882943 | 0.5538560909 |
| 2 | 128 | 0.5501295741 | -0.5575826076 | -0.9539882943 | 0.5538560909 |
| 4 | 16 | 0.5329395364 | -0.5954395037 | -0.9999994767 | 0.5641895201 |
| 4 | 32 | 0.5485645282 | -0.5798145119 | -0.9999994767 | 0.5641895201 |
| 4 | 64 | 0.5563770241 | -0.572002016 | -0.9999994767 | 0.5641895201 |
| 4 | 128 | 0.5602832721 | -0.568095768 | -0.9999994767 | 0.5641895201 |
| 8 | 16 | 0.5329395835 | -0.5954395835 | -1 | 0.5641895835 |
| 8 | 32 | 0.5485645835 | -0.5798145835 | -1 | 0.5641895835 |
| 8 | 64 | 0.5563770835 | -0.5720020835 | -1 | 0.5641895835 |
| 8 | 128 | 0.5602833335 | -0.5680958335 | -1 | 0.5641895835 |

---

<a id="p253"></a>
## 5. Finite-Wave-Number Axial Current Law, Pointwise-Resting Resonant Readout, and Periodic Free-Rotation Recurrence (Package 253)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Axial Finite-Wave-Number Current Wave Equation, Conditional Pointwise-Resting Full-PDE Lift, and Orientation Readout at Identical Budgets).**
*Consider the primitive degree-$`+2`$ triangular torus $`X`$ with periodic longitudinal axis $`z`$ of length $`2\pi/(k\delta)`$ (cross-sectional averages $`q = \langle N \times L_{N_t}\rangle_X`$, $`j = \langle N \times L_{N_z}\rangle_X`$, scalar rotational inertia and axial stiffness $`I > 0`$, unit axial rotational speed) under the spectral doubling hypotheses of `packet_253/CURRENT.md` (five symmetry zero modes on the primitive cell, simple triplets at $`\omega, 2\omega`$ with real coupling $`g > 0`$, no extraneous cell resonances up to $`8\omega`$ for the PDE lift; transverse Bloch curvature signs are not required). Scale $`Z = \delta z`$, $`T = \delta t`$, and expand $`N = \exp(\delta[\theta(Z, T)]_\times)\exp_m(\delta w + \cdots)`$:*
1. *(Exact delayed current law and non-commuting frequency/wave-number limits.) At order $`\delta^2`$, the resonant carrier ODEs are pointwise in $`Z`$,*

```math
i A_{i,T} = -g(\bar A_j B_l + \bar A_l B_j), \qquad i B_{i,T} = -g A_j A_l \qquad (\text{cyclic } i, j, l),
```

   *while the cross-sectionally averaged total charge and current $`q = \delta^2 Q + o(\delta^2)`$, $`j = \delta^2 J + o(\delta^2)`$ obey the exact Noether-derived axial wave system*

```math
S_i = 2\sum_{r=A,B}\gamma_r\Im(\bar U_{rj} U_{rl}), \qquad Q = S + I\theta_T, \qquad J = -I\theta_Z, \qquad I(\theta_{TT} - \theta_{ZZ}) = -S_T, \qquad Q_{TT} - Q_{ZZ} = -S_{ZZ}.
```

   *For zero initial data, the $`\cos(k Z)`$-projection of $`Q`$ and $`\sin(k Z)`$-projection of $`J`$ satisfy*

```math
Q_k(T) = k\int_0^T \sin\bigl(k(T - u)\bigr) S_k(u)\,du, \qquad J_k = -\frac{Q'_k}{k}.
```

   *On $`k = 0`$, neutrality forces $`Q_0 \equiv 0`$ and $`I\theta'_0 = -S_0`$; on $`k \neq 0`$, a single harmonic $`S_k = \sin(\nu T)`$ yields forced amplitude $`k^2/(k^2 - \nu^2)`$ (sign reversal for $`\nu > k`$, non-commutativity of $`k \to 0`$ vs. $`\nu \to 0`$, and secular growth $`\frac{1}{2}(\sin k T - k T\cos k T)`$ at $`\nu = k`$). In particular, enforcing $`Q(T, Z) \equiv 0`$ identically on a circle forces spatially constant $`S`$ — uniform zero-mode counterrotation cannot cancel a non-zero spatial harmonic.*
2. *(Conditional full-PDE lift from exact pointwise rest $`\Pi \equiv 0`$.) For any smooth real initial carrier $`U(Z, 0)`$ and $`\theta(Z, 0) = \theta_T(Z, 0) = 0`$ ($`S(0) = 0`$, time-reversibility $`U(-T) = \overline{U(T)}`$) and any finite horizon $`T_* < \infty`$, constructing the fourth-order expansion with $`R = \exp([\delta\theta + \delta^2\eta]_\times)`$ yields exact pointwise initial velocity $`0`$ and residual $`\int_0^{T_*/\delta}\lVert f\rVert_{H^b}\,dt = O(\delta^{7/2})`$. Decomposing $`w_e = r + D_a c(h)`$ with 1D axial cutoff $`\lvert\xi_z\rvert \le 1`$ and handling the sharper 1D circle embeddings $`\lVert c\rVert_2 \le C\delta^{-1} Y`$, $`\lVert c\rVert_\infty \le C\delta^{-1/2} Y`$, $`\lVert c\rVert_4^2 \le C\delta^{-3/2} Y^2`$ closes the $`b \ge 9`$ bootstrap $`\widetilde{Y}' \le C(\delta\widetilde{Y} + \delta^{-3/2}\widetilde{Y}^2 + f_b)`$ with $`U \le C_{T_*}\delta^{7/2}`$ ($`D > 0`$, degree `2`, exact global $`P = Q = 0`$), giving*

```math
\sup_{0 \le T \le T_*}\Bigl(\lVert\delta^{-2} q(T/\delta, Z/\delta) - Q(T, Z)\rVert_{L^2_Z} + \lVert\delta^{-2} j(T/\delta, Z/\delta) - J(T, Z)\rVert_{L^2_Z}\Bigr) \le C_{T_*}\delta.
```

   *(Physical integrated charge over an axial segment scales as $`O(\delta) \to 0`$ as $`\delta \to 0`$, and the theorem does not assert unbounded growth at fixed $`\delta`$.)*
3. *(Distinguishing orientation at identical cross-sectional work and exact $`\Pi \equiv 0`$.) Restricting to the invariant single edge $`A_1 = u, A_2 = i v, B_3 = b`$ ($`u_T = g v b, v_T = g u b, b_T = -g u v`$, $`S_3 = 2\gamma_A u v = -2\gamma_A b_T/g`$) with real initial amplitudes $`u(0) = d(x)`$, $`v(0) = 0`$, $`b(0) = \sigma r d(x)`$ ($`r > 0, \sigma = \pm 1`$) yields exact periodic elliptic oscillations of frequency $`\nu(d) = \pi g d/(2 K_r)`$ ($`K_r = \int_0^{\pi/2}(1 + r^2\sin^2\phi)^{-1/2} d\phi`$) and pure odd sine expansion $`S_3 = \sigma d^2\sum_{l\text{ odd}} s_l\sin(l\nu(d) T)`$ ($`s_1 \neq 0`$ whenever $`\gamma_A \neq 0`$). Placing two disjoint identical non-negative copies of $`d`$ centered at $`x = 0, \pi`$ ($`x = k Z`$) with either aligned signs $`(+, +)`$ or opposite signs $`(+, -)`$ (generated microscopically on the second copy by the exact half-shift-plus-half-turn symmetry $`H_1`$ around axis `1`) yields **exact pointwise initial rest** ($`\Pi \equiv 0`$), identical cross-sectional work on every slice, and exact $`P = Q = 0`$, yet exact vanishing of the first harmonic $`Q_k \equiv 0`$ for $`(+, +)`$ versus resonant excitation of $`Q_k`$ for $`(+, -)`$.*

**Theorem 5.2 (Flat-Crest Linear vs. Quadratic-Peak Square-Root Resonant Readout, Rotational Launch Cost Contrast, and Exact Periodic Free-Rotation Recurrence).**
*Within the axial reduction of Theorem 5.1 (taking first the PDE reduction limit $`\delta \to 0`$ at fixed integer cycle count $`m`$, and then $`m \to \infty`$ for part 1):*
1. *(Multi-period accumulation criterion: flat crest vs. smooth quadratic maximum.) At whole axial periods $`T_m = 2\pi m / k`$ ($`m \in \mathbb{Z}_{>0}`$),*

```math
\lim_{m \to \infty}\frac{Q_k(T_m)}{T_m} = -\frac{k}{2\pi}\sum_{l\text{ odd}} s_l\int_{\{x : l\nu(d(x)) = k\}} \sigma(x) d(x)^2\cos x\,dx.
```

   *For two opposite-orientation flat-top profiles ($`d = 1`$ on $`\lvert x - x_c\rvert \le h < \pi/2`$, strictly monotone outside) at $`k = \nu(1)`$, the three exchange amplitudes return simultaneously to $`S = 0`$ on the crests at $`T_m`$ while the accumulated rotational wave yields **linear** growth with alternating sign every half-period and zero time average:*

```math
\lim_{m \to \infty}\frac{(Q_k, J_k)(T_m + \tau)}{T_m} = -\frac{2 k s_1\sin h}{\pi}\,(\cos k\tau, \sin k\tau).
```

   *Conversely, for two identical opposite-orientation smooth quadratic peaks centered at $`x = 0`$ and $`x = \pi`$ (specifically the registered bump $`d(x) = \exp[-u^2/(1 - u^2)]`$ on $`\lvert u\rvert = 3\lvert x - x_c\rvert/\pi < 1`$, where $`d(x) = 1 - c(x - x_c)^2 + O((x - x_c)^4)`$ with $`c = 9/\pi^2 > 0`$, both opposite-orientation crests add identically under $`\sigma\cos x`$, and on each resonant flank $`1/2 < l d < 3/2`$ one has $`d \le 1/2`$ and the magnitude of the logarithmic derivative is uniformly bounded away from zero so all higher odd harmonics $`l \ge 3`$ contribute at most $`O(1 + \log T_m)`$) at $`k = \nu(1)`$, the linear limit vanishes, while substituting $`y = \sqrt{k c T_m}(x - x_c)`$ near both centers and integrating $`\int_{\mathbb{R}}\mathrm{sinc}(y^2)\,dy = \sqrt{2\pi}`$ and $`\int_{\mathbb{R}}[(1 - \cos y^2)/(-y^2)]\,dy = -\sqrt{2\pi}`$ yields exact **square-root** growth with **opposite-sign equal-magnitude** current at $`T_m`$:*

```math
\lim_{m \to \infty}\frac{Q_k(T_m)}{\sqrt{T_m}} = -s_1\sqrt{\frac{2 k}{\pi c}}, \qquad \lim_{m \to \infty}\frac{J_k(T_m)}{\sqrt{T_m}} = +s_1\sqrt{\frac{2 k}{\pi c}},
```

   *providing a simultaneous single-time $`(Q_k, J_k)`$ discriminant between flat-crest and quadratic-peak envelopes.*
2. *(Global-zero vs. sectionwise-compensated rotational energy cost.) For fixed carrier charge density $`S(Z)`$, the variable part of the leading order-$`\delta^4`$ rotational energy density is*

```math
\mathcal{E}_{\mathrm{rot}} = \frac{1}{2 I}\int\bigl(\lvert Q - S\rvert^2 + \lvert J\rvert^2\bigr)\,dZ.
```

   *Minimizing over $`(Q, J)`$ at fixed global zero $`\int Q = 0`$ attains $`\lvert\int S\rvert^2/(2 I V)`$ (achieved by uniform counterrotation $`Q = S - \langle S\rangle, J = 0`$), whereas launching from sectionwise compensation $`Q(Z, 0) = J(Z, 0) = 0`$ costs $`\int\lvert S\rvert^2/(2 I)`$ — larger by the spatial variance of $`S`$ divided by $`2 I`$. On a single edge $`S = 2\gamma_A a_1 a_2\sin\varphi`$, this local launch cost shifts the $`\cos(2\varphi)`$ quartic coefficient directly to $`(A/2 - \gamma_A^2/I)\int(a_1 a_2)^2 dZ`$, independently of the spatial filling fraction, so static global-zero phase gains cannot be credited as launch energy under sectionwise compensation.*
3. *(Exact periodic free-rotation recurrence of a constant-$`S`$ standing domain.) For two disjoint opposite standing single-edge domains $`A_1 = a e^{i\lambda T}`$, $`A_2 = i\sigma a e^{i\lambda T}`$, $`B_3 = i\sigma a e^{2 i\lambda T}/\sqrt{2}`$ ($`\lambda(Z) = g a(Z)/\sqrt{2}`$, $`a(Z + V/2) = a(Z)`$, $`\sigma(Z + V/2) = -\sigma(Z)`$), the carrier charge $`S_3(Z) = 2\gamma_A\sigma a^2`$ is strictly constant in $`T`$. Releasing the support from initial sectionwise compensation $`\theta(0) = 0, I\theta_T(0) = -S`$ gives the exact d'Alembert recurrence at constant rotational work $`\mathcal{E}_{\mathrm{rot}} = \int S^2/(2 I)`$:*

```math
Q(T, Z) = S(Z) - \frac{1}{2}\bigl[S(Z + T) + S(Z - T)\bigr], \qquad J(T, Z) = \frac{1}{2}\bigl[S(Z + T) - S(Z - T)\bigr].
```

   *Across one axial period (at $`k = 1`$, $`V = 2\pi`$), the observable charge of the first domain cycles through $`0 \to S \to 2 S \to S \to 0`$ at $`T/\pi = 0, 1/2, 1, 3/2, 2`$ (doubling when the counterpropagating wave aligns with $`S`$, returning to exact zero at $`T = 2\pi`$ despite unchanged $`S`$, with time average $`S`$ and zero net charge at all times). Under the lift hypotheses of Theorem 5.1, setting $`\eta(0) = 0, \eta_T(0) = -q_{3,\mathrm{known}}/I`$ at order $`\delta^3`$ (where the subscript `3` on the 3-vector $`q_{3,\mathrm{known}}`$ denotes perturbative order $`\delta^3`$, not axis `3`) and applying one covariant $`O(\delta^4)`$ Gram-matrix momentum correction at $`t = 0`$ realizes this periodic vanishing-and-doubling recurrence from quadrature carrier initial data ($`\Pi \not\equiv 0`$, distinct from the pointwise resting starts of Theorem 5.1(2)–(3)) in the full nonlinear $`S^2`$ PDE with **exact initial $`q(0, Z) \equiv 0`$ on every cross-section** and exact global $`P = Q = 0`$ (to $`O(\delta^2)`$ in physical integrated charge).*

### Tier II — Primary-JSON Verified Certificates (Package 253)

**Table 11.** Autonomous single-edge internal three-wave clock at $`r = 1/2, g = \gamma_A = 1`$ (`packet_253/raw/clock.json`, `M = 128, 256` angular samples, independently cross-checked by 4096-step RK4 elliptic integration): period $`2\pi/\nu(1)`$, leading odd Fourier sine coefficients $`s_1, s_3, s_5`$, max even harmonic, and max conservation residual of the two quadratic invariants.

| Samples $`M`$ | Period $`2\pi/\nu(1)`$ | $`s_1`$ | $`s_3`$ | $`s_5`$ | Max even harmonic | Max invariant error |
|---|---|---|---|---|---|---|
| 128 | 5.937649894 | 1.072739713 | -0.04424565774 | 0.001028182032 | 9.215520751e-16 | 1.298960939e-14 |
| 256 | 5.937649894 | 1.072739713 | -0.04424565774 | 0.001028182032 | 5.700488104e-16 | 1.298960939e-14 |

**Table 12.** Resonant multi-period accumulation ($`k = \nu(1)`$, opposite orientation pair, `384` composite Legendre panels, `packet_253/raw/panels.json`): flat-top crest ($`D = T`$, linear asymptotic limit `-0.3613347813`, `13.15566544%` residual at `m = 64`) versus smooth quadratic peak ($`D = \sqrt{T}`$, square-root asymptotic limit `-0.9220313313`, `0.3531450218%` charge residual at `m = 64`, with $`J/\sqrt{T}`$ rising toward `+0.9220313313`).

| Shape | $`m`$ | $`T`$ | $`S`$ | $`Q`$ | $`J`$ | $`Q / D`$ | $`J / D`$ | Limit $`Q / D`$ | Dev. $`Q / D`$ (%) |
|---|---|---|---|---|---|---|---|---|---|
| flat | 1 | 5.937649894 | -0.05675801415 | -2.773889811 | 0.1276983087 | -0.467169648 | 0.02150654063 | -0.3613347813 | 29.28997489 |
| flat | 2 | 11.87529979 | -0.04259369923 | -5.351786859 | 0.2773320617 | -0.4506654109 | 0.02335368931 | -0.3613347813 | 24.72239991 |
| flat | 3 | 17.81294968 | -0.03692545315 | -7.88815228 | 0.4024129617 | -0.4428324574 | 0.02259103455 | -0.3613347813 | 22.55461702 |
| flat | 4 | 23.75059957 | -0.03350689942 | -10.40144529 | 0.51439169 | -0.4379445352 | 0.02165805071 | -0.3613347813 | 21.20187646 |
| flat | 6 | 35.62589936 | -0.02937061056 | -15.3855705 | 0.7146550395 | -0.4318647605 | 0.02005998592 | -0.3613347813 | 19.51928872 |
| flat | 8 | 47.50119915 | -0.02684224837 | -20.33284675 | 0.8948583964 | -0.4280491253 | 0.01883864855 | -0.3613347813 | 18.46330536 |
| flat | 12 | 71.25179872 | -0.02375572404 | -30.1586365 | 1.219119329 | -0.4232684232 | 0.01711001478 | -0.3613347813 | 17.14023811 |
| flat | 16 | 95.0023983 | -0.02185463468 | -39.92412289 | 1.512792294 | -0.420243316 | 0.01592372741 | -0.3613347813 | 16.30303468 |
| flat | 32 | 190.0047966 | -0.01806641808 | -78.6583302 | 2.530102025 | -0.4139807605 | 0.01331599028 | -0.3613347813 | 14.56986207 |
| flat | 64 | 380.0095932 | -0.01514531771 | -155.3748173 | 4.227766653 | -0.4088707762 | 0.01112542085 | -0.3613347813 | 13.15566544 |
| peak | 1 | 5.937649894 | -0.2405566546 | -1.806107742 | 0.4806594001 | -0.7412016222 | 0.1972559658 | -0.9220313313 | 19.61210026 |
| peak | 2 | 11.87529979 | -0.2097664099 | -2.843272679 | 1.178322404 | -0.8250803059 | 0.3419336516 | -0.9220313313 | 10.51493828 |
| peak | 3 | 17.81294968 | -0.1819621607 | -3.612692425 | 1.793230373 | -0.8559789169 | 0.4248818364 | -0.9220313313 | 7.163792834 |
| peak | 4 | 23.75059957 | -0.1620741715 | -4.249482984 | 2.337720471 | -0.8719645034 | 0.4796840645 | -0.9220313313 | 5.430057117 |
| peak | 6 | 35.62589936 | -0.135889405 | -5.302015383 | 3.280935532 | -0.8882967334 | 0.5496861297 | -0.9220313313 | 3.658725767 |
| peak | 8 | 47.50119915 | -0.1191807254 | -6.179400292 | 4.093320004 | -0.896590313 | 0.5939137926 | -0.9220313313 | 2.759235769 |
| peak | 12 | 71.25179872 | -0.09850652465 | -7.638908966 | 5.475919222 | -0.9049684076 | 0.6487227326 | -0.9220313313 | 1.850579596 |
| peak | 16 | 95.0023983 | -0.08581776881 | -8.861796569 | 6.653060522 | -0.9091896677 | 0.6825809912 | -0.9220313313 | 1.392757832 |
| peak | 32 | 190.0047966 | -0.06121317493 | -12.62034675 | 10.32518887 | -0.9155646266 | 0.7490584754 | -0.9220313313 | 0.7013541233 |
| peak | 64 | 380.0095932 | -0.04346908373 | -17.91045238 | 15.55431067 | -0.9187752236 | 0.79790923 | -0.9220313313 | 0.3531450218 |

**Table 13.** Detuning ($`k/\nu = 0.8, 1.0, 1.2`$) and quadrature-refinement convergence (`packet_253/raw/response.json`, `packet_253/raw/panels.json`, `packet_253/raw/direct.json`): preserved failed single-interval quadrature `768 -> 1536` (`> 1e-7`, up to `2.49e-5`), preregistered composite panel convergence (`96 -> 192` and `192 -> 384`, `<= 1.8e-14`), and independent direct ODE convergence (`48 -> 96` and ODE-96 vs. convolution at `m = 1`, `<= 1.2e-11`).

| Shape | $`k / \nu`$ | $`Q`$ at $`m = 64`$ | Single `768 -> 1536` | Panels `96 -> 192` | Panels `192 -> 384` | Direct ODE `48 -> 96` | ODE `96` vs. conv. (`m = 1`) |
|---|---|---|---|---|---|---|---|
| flat | 0.8 | -0.2272965379 | 2.482833254e-05 | 1.38573597e-10 | 3.497202528e-15 | 2.340949656e-11 | 4.41735537e-12 |
| flat | 1 | -155.3748173 | 4.887344797e-06 | 2.611468333e-12 | 1.776356839e-14 | 1.786348847e-13 | 6.765699112e-12 |
| flat | 1.2 | 2.186969873 | 2.087720852e-06 | 3.075317778e-14 | 8.881784197e-16 | 3.193001419e-13 | 1.167665964e-11 |
| peak | 0.8 | -0.9427028886 | 1.175700528e-05 | 6.987982415e-10 | 8.437694987e-15 | 3.727351761e-12 | 2.430278201e-12 |
| peak | 1 | -17.91045238 | 1.013022579e-05 | 5.06953507e-12 | 3.552713679e-15 | 6.263878305e-13 | 4.897637851e-12 |
| peak | 1.2 | 0.2214773621 | 1.266658463e-05 | 8.704148513e-14 | 2.636779683e-16 | 6.428191313e-13 | 8.935963081e-12 |

**Table 14.** Exact periodic free-rotation recurrence of two opposite constant-$`S`$ standing domains (`k = I = 1`, half-period window $`[-\pi/2, \pi/2]`$, `packet_253/raw/return.json`, `n = 2048` with Richardson extrapolations `512 -> 1024` and `1024 -> 2048`), cycling observable domain charge through `0 -> 1 -> 2 -> 1 -> 0` in units of window source `S = 1.472051098` at constant rotational work `1.391959384` (max shift-formula residual `<= 2.27e-15`).

| $`T / \pi`$ | Window $`S`$ | $`Q`$ (`512 -> 1024`) | $`Q`$ (`1024 -> 2048`) | Outward flux | $`Q_{\cos}`$ | $`J_{\sin}`$ | Rotation work | Max shift error |
|---|---|---|---|---|---|---|---|---|
| 0 | 1.472051098 | -5.618174396e-17 | -4.333097872e-17 | 0 | -2.894126562e-17 | 0 | 1.391959384 | 4.440892099e-16 |
| 0.25 | 1.472051098 | 0.02276617828 | 0.02276617992 | -0.5 | 0.24973815 | -0.6029212289 | 1.391959384 | 4.996003611e-16 |
| 0.5 | 1.472051098 | 1.472051098 | 1.472051098 | -2 | 0.8526593789 | -0.8526593789 | 1.391959384 | 6.661338148e-16 |
| 0.75 | 1.472051098 | 2.921336019 | 2.921336017 | -0.5 | 1.455580608 | -0.6029212289 | 1.391959384 | 5.551115123e-16 |
| 1 | 1.472051098 | 2.944102197 | 2.944102197 | 2.84960712e-16 | 1.705318758 | -1.044206579e-16 | 1.391959384 | 1.133648333e-15 |
| 1.5 | 1.472051098 | 1.472051098 | 1.472051098 | 2 | 0.8526593789 | 0.8526593789 | 1.391959384 | 7.21644966e-16 |
| 2 | 1.472051098 | -5.618174396e-17 | -4.333097872e-17 | -5.699214241e-16 | -2.894126562e-17 | 2.088413158e-16 | 1.391959384 | 2.267296666e-15 |

---

## 6. Tier III — Explicit Exclusions, Negative Controls, and Honest `OPEN` Ledger

### 6.1 Explicitly Rejected Mechanisms & Negative Controls Across Packages 250–253

1. **Package 250 (`packet_250/REJECTED.md`):**
   - Two isolated counterpropagating unidirectional fronts with zero net charge cannot carry opposite integral currents ($`\mathcal{J}_R = \mathcal{J}_L`$); a third participant or double crossing is structurally mandatory.
   - A single finite neutral turn cannot transmit leading axial charge at fixed endpoint orientation (exact rank `5` by boundary identity $`\delta q_3 = (\sqrt{3}\,e_1 - e_3)\cdot\delta m`$; an early Rodrigues-formula draft error that artificially suggested rank `6` was caught against the boundary identity and corrected before independent sealing).
   - Closedness of the combined forward-plus-reverse right input does not topologically protect either sub-window; the leading coefficient is continuous and unquantized.
   - Polynomial-horizon retention $`[t_0, t_0 + \varepsilon^{-p}]`$ as $`\varepsilon \to 0`$ does not prove $`t \to \infty`$ retention at fixed finite $`\varepsilon`$, and $`Q'_\chi \in L^2(0, \infty)`$ does not imply convergence of $`Q_\chi(t)`$ as $`t \to \infty`$.
2. **Package 251 (`packet_251/REJECTED.md`):**
   - Linear diagonal probes $`p_1, p_2`$ are blind to the pause $`D_0`$ at order $`\delta^2`$, and circular group delays coincide at $`\omega \downarrow 0`$ even at finite $`\delta`$.
   - Single-frequency circular delay splitting at $`\omega = M/2`$ is not a universal function of the interior charge sign (two exact zero-delay pauses yield opposite charges; at $`D_0 = 2\pi`$, $`\Delta\tau \neq 0`$ while leading $`\rho(0) = 0`$).
   - Zero spatial velocity of the central ray $`V = 0`$ and vanishing leading current $`j_3(t, 0)`$ do not signify localization (fixed-window charge decays as $`O(1/t)`$).
   - The unextrapolated ordered-triangle diagonal quadrature missed the `1e-8` / `1e-6` plan tolerance on raw `N = 256` (`6.23e-6` / `1.87e-5` due to diagonal kink); all raw grids were preserved alongside the preregistered $`O(N^{-2})`$ extrapolation (`packet_251/REFINE.md`).
3. **Package 252 (`packet_252/REJECTED.md`):**
   - Frequency doubling $`\omega_B = 2\omega_A`$ alone does not guarantee a non-zero cubic vertex (mirror/inversion/half-shift parity can kill it), and leading action minimization does not select phases or charge sign.
   - Exact global neutrality $`Q = 0`$ does not force zero window charge, and conversely observing finite $`O(1)`$ opposite outer-shell charges does not prove core trapping (refuted by the pointwise-resting pure-acoustic control in `packet_252/SHELL.md`).
   - Imposing pointwise local neutrality $`q(t, x) \equiv 0`$ or freezing $`\Omega \equiv 0`$ alters the equations of motion and replaces the zero-mode Routhian term $`(\int S)^2/(2 I V)`$ by the artificial local term $`\int S^2/(2 I)`$.
4. **Package 253 (`packet_253/REJECTED.md`):**
   - On non-zero wave numbers $`k \neq 0`$, uniform counterrotation cannot eliminate $`Q_k`$; enforcing $`Q \equiv 0`$ everywhere forces spatially constant $`S`$.
   - Constant-sign carrier charge $`S`$ does not guarantee persistent observable domain charge (exact recurrence from quadrature carrier data with $`\Pi \not\equiv 0`$ cycles $`Q`$ repeatedly through `0` and `2 S`).
   - A single-interval Legendre quadrature (`768 -> 1536`) failed the `1e-7` convergence threshold at `m = 64` (reaching up to `2.49e-5` on oscillatory transition slopes); all failed rows were preserved verbatim in `packet_253/raw/response.json` before registering composite panel refinement (`packet_253/REFINE.md`, `packet_253/raw/panels.json`).

### 6.2 Comprehensive `OPEN` Ledger (Table 15)

**Table 15.** Complete open-problem ledger across sealed primary Packages 250–253 with verified archive provenance inside `PAPER_LXVIII_PRIMARY_INPUTS.zip` and explicit open epistemic polarity.

| ID | Package | Open Question & Explicit Boundary | Primary Archive Path | Status |
|---|---|---|---|---|
| **O-250.1** | 250 | Does a non-zero charge survive in a fixed moving strip as $`t \to \infty`$ at fixed finite width $`\varepsilon > 0`$ (whether weak counterpropagating tails can accumulate unbounded drift despite $`Q'_\chi \in L^2_t`$, plus global smoothness)? | `packet_250/OPEN.md` | **OPEN** |
| **O-250.2** | 250 | Existence of subluminal ($`\lvert v\rvert < 1`$) internally dynamic bound pairs, static localized charge $`q \neq 0`$ at $`j = 0`$, or pairwise separation attraction (only unit-speed periodic patterns are ruled out). | `packet_250/OPEN.md` | **OPEN** |
| **O-250.3** | 250 | Stability under finite-relative-amplitude symmetry breaking as $`\varepsilon \to 0`$, uniformity over growing covers, explicit numerical smallness range for $`\alpha`$, $`\alpha = 0`$ analogue of `LONG.md`, and free 3D boundaries. | `packet_250/OPEN.md` | **OPEN** |
| **O-250.4** | 250 | Minimal small-angle degree across all neutral horizontal programs, higher-order charge transfer at $`m = 0`$ for one turn, exact full-$`S^2`$ plateau recovery at finite $`\varepsilon`$, and direct spatial PDE simulation. | `packet_250/OPEN.md` | **OPEN** |
| **O-251.1** | 251 | Late-time ($`t \to \infty`$) full-PDE evolution at fixed finite amplitude beyond the joint window $`t \le \lambda^{-\nu_2}`$ ($`\nu_2 < 1/9`$): global smoothness, nonlinear phase/circularity evolution $`\Im(\bar A_1 A_2)`$ near $`k = 0`$, or capture vs. dispersion. | `packet_251/TIME.md` | **OPEN** |
| **O-251.2** | 251 | Stable finite-band delay inversion outside small $`M`$ when spectral supports overlap in $`y`$, explicit continuum calculation of $`(I, \gamma, T)`$ for absolute amplitude, and reconstruction of $`d\mathcal{A}`$ from arbitrary delay data. | `packet_251/DELAY.md` | **OPEN** |
| **O-251.3** | 251 | Uniformity across transverse covers, free 3D boundaries, $`\alpha = 0`$ (enlarged kernel and $`1/M`$ flight time), pointwise $`q_3 \equiv 0`$ collisions producing slow interior charge, and full-PDE spatial verification of the asymmetric sixth-order meridian sign flip. | `packet_251/RAY.md` | **OPEN** |
| **O-252.1** | 252 | Rigorous continuum verification of Hypotheses `H` and `R` (positive Bloch gap across all phases, exact doubling $`\omega_B = 2\omega_A`$, non-resonance on multiples $`3\omega\dots 6\omega`$, and positive curvatures) on an actual reconstructed lattice cell. | `packet_252/OPEN.md` | **OPEN** |
| **O-252.2** | 252 | Intermediate-volume transition between open-space localized phase selection ($`f < I R_-`$) and filled-torus uniform counterrotation reversal: whether inhomogeneity loss precedes, coincides with, or jumps across phase-sign reversal. | `packet_252/OPEN.md` | **OPEN** |
| **O-252.3** | 252 | Completeness of the $`O(\varepsilon^5)`$ local quartic phase functional on all ground states (including dynamic mean flows and long-wave small denominators), dynamical phase-selection timescale beyond $`O(\varepsilon^{-2})`$, and existence of exact localized time-periodic states. | `packet_252/OPEN.md` | **OPEN** |
| **O-252.4** | 252 | Angular distribution of the subleading $`O(\varepsilon)`$ compensating charge across the expanded $`O(\varepsilon^{-4})`$ area far-field shell at $`s = O(\varepsilon^{-1})`$ and microscopic fixed-window separation. | `packet_252/OPEN.md` | **OPEN** |
| **O-253.1** | 253 | Nonlinear back-reaction and saturation timescale of resonant axial accumulation beyond fixed $`T_*`$ at fixed $`\delta > 0`$ (axial-dispersion detuning vs. rotational-to-carrier energy back-transfer vs. side-mode escape). | `packet_253/OPEN.md` | **OPEN** |
| **O-253.2** | 253 | Continuum proof of exact $`2\omega`$ doubling, non-resonance up to $`8\omega`$ (or symmetry-reduced sufficient subset), and non-zero $`\gamma_A`$ on a concrete microscopic cell. | `packet_253/OPEN.md` | **OPEN** |
| **O-253.3** | 253 | Unified crossover between the $`\delta k`$ axial scale (Package 253) and the $`\sqrt{\delta}`$ 3D envelope scale (Package 252) with unconstrained transverse Bloch waves, multiple acoustic speeds, and geometric spreading. | `packet_253/OPEN.md` | **OPEN** |
| **O-253.4** | 253 | Whether spatial-gradient coupling or multi-edge triad interactions can generate a non-zero time-averaged localized charge after a single open-axis transit (distinguishing open space, finite period, and period averages). | `packet_253/OPEN.md` | **OPEN** |

---
