# Study LXVI

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, and Verification Architecture

All dynamical, variational, spectral, and topological results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$) with fixed sufficiently small parameter $`\alpha > 0`$:

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(1)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha} = (1 - 2\beta)\sqrt{D} + \beta D, \qquad \beta = \frac{\alpha}{1 + 2\alpha} \in \bigl(0, 1/2\bigr),
```

where $`N(t, x, y, z) \in S^2 \subset \mathbb{R}^3`$ and the tangent-plane determinant is

```math
D = \det_{\tan}\bigl(I + N_x N_x^{\mathsf{T}} + N_y N_y^{\mathsf{T}} + N_z N_z^{\mathsf{T}} - N_t N_t^{\mathsf{T}}\bigr) > 0.
```

Throughout Packages **242–245**, the reference spatial support is the static degree-$`+2`$ smooth triangular-torus branch $`m = m_\alpha : X \to S^2`$ on the primitive triangular torus $`X = \mathbb{C}/(\mathbb{Z} + e^{i\pi/3}\mathbb{Z})`$ (cross-sectional average $`\langle \cdot \rangle_X`$ divided by physical area; longitudinal axis $`z \in S^1_L`$ in Section 2 and open axis $`z \in \mathbb{R}`$ in Sections 2–5). Its transverse metric, determinant, and kinetic operator on $`m^* T S^2`$ are

```math
B = I + m_x m_x^{\mathsf{T}} + m_y m_y^{\mathsf{T}}, \qquad A = \det B \ge 1, \qquad K = 2 A F'_\alpha(A) B^{-1}, \qquad Z_i = e_i \times m, \qquad \langle Z_i \cdot K Z_j \rangle_X = I \delta_{ij}, \quad I > 0.
```

Here $`K`$ denotes the transverse kinetic operator (while in Section 2, $`K = 2\pi`$ denotes the full $`SO(3)`$ angle, and in Section 5, $`K(\cdot)`$ also denotes the off-diagonal three-wave coupling matrix; local notation is declared explicitly in every theorem). Canonical momentum, cross-sectionally averaged Noether $`SO(3)`$ charge density and spatial current, excess energy (subtracting the static cross-sectional work density $`w_*`$), and axial momentum are

```math
\Pi = \partial_{N_t}\mathcal{L}_\alpha, \qquad q = \langle N \times \Pi \rangle_X, \qquad j = \langle N \times \mathcal{L}_{N_z} \rangle_X, \qquad q_t + j_z = 0, \qquad Q = \int q\,dz, \qquad \mathcal{E} = E - \int w_*\,dz, \qquad P_z = -\int \langle \Pi \cdot N_z \rangle_X\,dz.
```

Throughout this monograph:
- **Tier I (Continuum Theorems, Theorems 2.1–5.2):** Exact geometric variational bounds, $`SO(3)`$/$`SU(2)`$ loop inequalities, implicit-function static branch and Floquet/spectral perturbation proofs, complex-plane continuation and Grönwall rigidity proofs, Lax-pair/inverse-function-theorem exchange proofs, high-order Sobolev energy bootstraps, exact integer-arithmetic Fourier-theta rational certifications, and Morawetz-virial / action-flux decay proofs derived strictly from the unmodified action with complete hypotheses and explicit limit orders.
- **Tier II (Verified Certificates, Tables 1–15):** Every numeric token in every row, column, column header, and caption of Tables 1–15 is sign-sensitively bound by `verify_paper_lxvi.py` directly against the `10` self-contained verbatim primary `raw/*.json` certificates inside `PAPER_LXVI_PRIMARY_INPUTS.zip`, with strict outward-only rounding (`floor` on lower bounds, `ceil` on upper bounds) verified on all certified intervals (`packet_245/raw/grid.json`) and residual upper bounds. (Curated provenance note: internal comparison notes, external-comparison JSONs `243/raw/empty.json` and `244/raw/flat.json` together with their summary tables `243/TABLES.md` and `244/TABLES.md`, local-path reproduction logs, `science/*.py`, auxiliary `.sha256` files, and `source table` bundles are excluded from `PAPER_LXVI_PRIMARY_INPUTS.zip` solely for internal-path/nickname/external-import hygiene and itemized by exact SHA-256 in `manifest.json`; every independently derived continuum theorem from Packages 242–245 is derived 100% self-containedly inside this monograph and independently re-verified from scratch against the clean primary JSONs by `verify_paper_lxvi.py`.)
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 16):** Every rejected attempt, negative control, and remaining open PDE/variational question across Packages 242–245 is documented explicitly with verified `packet_242..245/` archive paths inside `PAPER_LXVI_PRIMARY_INPUTS.zip`.

---

<a id="p242"></a>
## 2. Relative Internal Memory, Neutral-Winding Variational Thresholds, Static Helical Branch, and Sixth-Order Third-Probe Transport (Package 242)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Frame-Free Relative Observability, Neutral $`SO(3)`$ Loop Lemma, Variational Cost Infimum on $`X \times S^1_L`$, and Exact Finite-$`L`$ Lightlike Charge Bound).**
*Consider the unmodified determinantal $`S^2`$ action at fixed sufficiently small $`\alpha > 0`$ on the primitive degree-$`+2`$ triangular torus $`X`$ with rotational inertia $`I > 0`$, full turn $`K = 2\pi`$, and normalization scale $`a_0 = I K^2 / 2 = 2\pi^2 I`$. Write $`[w] v = w \times v`$ for $`w, v \in \mathbb{R}^3`$:*
1. *(Absence of local force from a constant global rotation and frame-free cross-section comparison.) Global $`SO(3)`$ symmetry of $`\mathcal{L}_\alpha`$ implies that a uniform constant rotation $`N \mapsto R N`$ applied jointly to the field and any co-rotated observer leaves all local scalar observables and linearized probe evolution operators invariant; no local force arises inside a constant rotated plateau. Between two spatially registered cross-sections satisfying $`N_2 = R N_1`$ (nonzero transverse degree guarantees invertibility of the second moment $`\langle N_1 N_1^{\mathsf{T}}\rangle_X`$), the relative rotation is recovered without an external frame by*

```math
C = \langle N_2 N_1^{\mathsf{T}}\rangle_X \langle N_1 N_1^{\mathsf{T}}\rangle_X^{-1} = R, \qquad \cos\theta = \frac{\mathrm{tr}\,C - 1}{2},
```

   *where on the reference triangular branch $`\langle m m^{\mathsf{T}}\rangle_X = \frac{1}{3} I_3`$ by half-turns and cyclic symmetry. Without pre-registered transverse coordinates, minimizing registration error over translations and rotations identifies $`R`$ only modulo the discrete stabilizer of $`m`$ (where a $`\pi`$-rotation can coincide with a half-period shift), resolvable by continuous lifting along a chain of cross-sections; determining the sign of the rotation axis requires a second experimental vector (such as the Noether current of a second probe contracted with the axial part of $`C`$). For a trivial-class ($`\nu = 0`$) static transition of angle $`0 \le \theta \le \pi`$ and return across available transition lengths $`L_1, L_2`$ between registered cross-sections, the Cauchy–geodesic static cost is $`\frac{I}{2}\theta^2(L_1^{-1} + L_2^{-1})`$, which has no length-independent positive lower bound and spreads at leading order under $`\theta_{tt} - \theta_{zz} = 0`$ on free ends (whereas a unidirectional wave $`R(t - z) m`$ is exact in the full nonlinear action).*
2. *(Exact neutral $`SO(3)`$ loop lemma.) For any non-trivial closed $`H^1`$ loop $`R : [0, 1] \to SO(3)`$ (lifting to an antipodal path $`U(1) = -U(0)`$ in $`SU(2) \cong S^3`$, secondary class $`\nu \equiv 2 \pmod 4`$ when applied to $`m`$) with right logarithmic angular velocity $`[a] = R_s R^{-1}`$, mean-speed ratio $`x = \lvert\int_0^1 a\,ds\rvert / K`$, and quadratic action $`A_1 = \int_0^1 \lvert a\rvert^2 ds / K^2`$,*

```math
A_1 \ge 1, \qquad A_1 \ge x^2, \qquad A_1 \ge 3 - 2 x \quad (0 \le x \le 1).
```

   *Proof:* $`A_1 \ge 1`$ follows from geodesic length $`\pi`$ between antipodes on $`S^3`$ at speed $`\lvert a\rvert / 2`$, and $`A_1 \ge x^2`$ is Cauchy–Schwarz. Fixing $`\int_0^1 a\,ds`$ with $`x < 1`$ and parity $`\nu = 2`$, weak $`L^2`$ compactness achieves the minimum. Left variations $`\delta a = \eta' + \eta \times a`$ with $`\eta(0) = \eta(1) = 0`$ have surjective differential onto $`\int a`$ unless $`a`$ is collinear almost everywhere (which forces an odd integer number of full turns, hence $`x \ge 1`$). For $`x < 1`$, a constant Lagrange multiplier $`c \in \mathbb{R}^3`$ yields $`a' = c \times a`$ (smooth by distributional regularity), integrating to $`R(s) = \exp(s[c])\exp(s[a_* - c])`$ with $`a(0) = a_*`$ non-collinear with $`c`$. Closure at $`s = 1`$ in the non-trivial lift requires $`\lvert c\rvert = K n`$, $`\lvert a_* - c\rvert = K m`$ for positive integers $`n, m`$ of opposite parity. The mean of $`a`$ is its projection onto $`c`$, with signed component $`b = \pm K x`$, giving $`m \ge n - x`$, hence $`m \ge n + 1`$ by opposite parity, and
   $`A_1 = m^2 - n^2 + 2 n b / K \ge 1 + 2 n(1 - x) \ge 3 - 2 x`$.
   *Equality holds across the entire interval $`0 \le x \le 1`$ at $`n = 1, m = 2, b = -K x`$ via the explicit two-axis helical loop $`c = K e`$, $`a_* = K(-x e + \sqrt{3 - 2 x - x^2}\,f)`$ ($`e \perp f`$ unit), $`a(s) = \exp(s[c]) a_*`$. In particular, at $`x = 0`$ (zero net angular integral), the minimum quadratic cost is **exactly three times** the free-charge geodesic cost ($`A_1 = 3`$ vs. $`1`$).
3. *(Exact long-ring Cauchy-data variational infimum on $`X \times S^1_L`$.) Let $`(N, \Pi)`$ range over all smooth Cauchy data on $`X \times S^1_L`$ with primary degrees $`(2, 0, 0)`$, secondary class $`\nu \equiv 2 \pmod 4`$ relative to the straight column, $`P_\perp = 0`$, and $`P_z = \pm a_0 p / L`$ ($`p \ge 0`$ fixed). Under the neutral constraint $`Q = \int_0^L \langle N \times \Pi\rangle_X dz = 0`$,*

```math
\lim_{L \to \infty} \frac{L}{a_0} \inf \mathcal{E} = \begin{cases} 5 + 4 v^2 - \dfrac{3}{v^2}, & 0 \le p \le 6, \quad p = 8 v - \dfrac{2}{v^3}, \quad \dfrac{1}{\sqrt{2}} \le v \le 1, \\ p, & p \ge 6, \end{cases}
```

   *with resting cost $`1`$ ($`p = 0, v = 1/\sqrt{2}`$) and initial one-sided slope $`1/\sqrt{2}`$. When $`Q`$ is released (free $`Q`$), the limit drops to $`1 + p^2/4`$ for $`0 \le p \le 2`$ and $`p`$ for $`p \ge 2`$; in the trivial class $`\nu = 0`$, the limit is $`p`$ for all $`p \ge 0`$.*
   *Proof sketch:* Using $`D_3 = A + \lvert Y_N(N_z)\rvert^2`$ ($`Y_N(w) = (w, \mathcal{F}(w, N_x), \mathcal{F}(w, N_y))`$, $`\lvert Y_N(w)\rvert^2 = A w^{\mathsf{T}} B^{-1} w`$, $`K_N = 2 A F'_\alpha(A) B^{-1}`$) and $`F'_\alpha \ge \beta > 0`$, any sequence with $`\mathcal{E} = O(L^{-1})`$ has $`\int_0^1 \langle \lvert Y_N(N_s)\rvert^2\rangle_X ds = O(1)`$ ($`s = z/L`$) and converges (after a subsequence) uniformly in $`L^2_X`$ to an $`H^1_s`$ orbit loop $`M = R(s) m(x + t(s))`$ preserving secondary class $`\nu = 2`$ via the quartic-block degree stability bound $`\lvert\deg U\rvert \le C \sum b_i^4 \to 0`$. Testing the Legendre inequality with admissible velocity $`u_* = -v N_z + L^{-1} c \times N`$ ($`0 \le v < 1`$, constant $`c \in \mathbb{R}^3`$) and the convex quadratic lower bound $`q_L(y) = (1 - v^2)\lvert y\rvert^2 + 2 v y \cdot b - \lvert b\rvert^2 - L^{-2}\lvert c\rvert^2\lvert y\rvert^2`$ yields after optimizing $`c = v\int_0^1 a\,ds`$ the sharp dual bound $`\liminf L\mathcal{E}/a_0 \ge v p + (1 - v^2) A_1 + v^2 x^2`$ (without $`v^2 x^2`$ when $`Q`$ is free). Minimizing over $`x \in [0, 1]`$ using part 2 yields $`\Phi(v) = 1`$ for $`0 \le v \le 1/\sqrt{2}`$ and $`5 - 4 v^2 - 1/v^2`$ for $`1/\sqrt{2} \le v < 1`$ (achieved at $`x = v^{-2} - 1`$), whose supremum over $`v`$ is the stated formula (taking $`v \uparrow 1`$ for $`p \ge 6`$). Conversely, matching Cauchy data $`N = R(z/L) m`$, $`\Pi = L^{-1} K_N[(-v(a - \bar a)) \times N]`$ (using the sharp equality loop of part 2 at $`x = v^{-2} - 1`$) achieve exact $`Q = 0`$, $`P_\perp = 0`$, $`L P_z / a_0 = 8 v - 2/v^3`$, and $`L\mathcal{E}/a_0 = A_1 + v^2(A_1 - x^2) + O(L^{-2})`$ for $`0 < p < 6`$, while reparameterizing the $`x = 0`$ loop by $`f(s) = s + h\sin(K s)/K`$ ($`h = \sqrt{2(p/6 - 1)}`$) along $`(z - t)/L`$ yields an **exact** lightlike solution with $`\mathcal{E} = P_z`$, $`Q = 0`$, $`P_\perp = 0`$ for every $`p \ge 6`$. *(Important scope: this is a Cauchy-data theorem; the dual multiplier $`v`$ does NOT automatically establish a traveling-wave solution at finite $`L`$ for $`0 < p < 6`$, which remains open.)*
4. *(Exact finite-$`L`$ lightlike charge bound.) At every finite ring length $`L > 0`$, $`\mathcal{E} \ge \lvert P_z\rvert`$ holds unconditionally (setting $`v = \pm 1, c = 0`$ in Legendre). Exact equality $`\mathcal{E} = \lvert P_z\rvert`$ requires minimal cross-sections almost everywhere and $`N_t = \mp N_z`$ by strict convexity, confining the field to the orbit with $`x = \lvert Q\rvert/(I K)`$ and $`p \ge 2 A_1`$. Consequently, in secondary class $`\nu \equiv 2 \pmod 4`$, exact lightlike saturation exists if and only if $`p \ge 2`$ and enforces*

```math
\frac{\lvert Q\rvert}{I K} \ge \max\!\left(0, \frac{6 - p}{4}\right) \qquad (p \ge 2).
```

   *In particular, the lightlike saturation threshold is **exactly** $`p = 6`$ at $`Q = 0`$ (tripled relative to $`p = 2`$ for free $`Q`$) at every finite $`L`$, whereas $`\nu = 0`$ saturates $`\mathcal{E} = \lvert P_z\rvert`$ at every $`p \ge 0`$ via single-axis back-and-forth profiles. Smooth collisions of closed even-class ($`\nu = 0`$) inputs on $`X \times S^1_L`$ cannot nucleate the $`\nu \equiv 2 \pmod 4`$ sector without violating smoothness or periodicity.*

**Theorem 2.2 (Exact Static Helical Branch, Single- vs. Doubled-Period Stability, Spectral Return-Probe Holonomy, and Sixth-Order Third-Probe Transport).**
*Under the setting of Theorem 2.1 (fixed sufficiently small $`\alpha > 0`$, unit axis $`e \in S^2`$, $`k = K/L = 2\pi/L`$):*
1. *(Exact static helical solution, non-zero spatial current at zero charge, and axial load.) For every sufficiently large $`L`$, there exists a smooth exact static solution on $`X \times S^1_L`$ in secondary class $`\nu \equiv 2 \pmod 4`$:*

```math
N_k(x, z) = \exp(k z [e]) m_k(x), \qquad \Pi \equiv 0, \qquad m_k = R m(x + t) + O(k^2),
```

   *constructed by eliminating the $`L^2`$-normal slice in $`H^j \to H^{j-2}`$ ($`j \ge 5`$) via the implicit function theorem for the reduced functional $`w_k(n) = \langle F_\alpha(A_n + k^2\lvert Y_n(e \times n)\rvert^2) - F_\alpha(1)\rangle_X`$ and minimizing the resulting smooth function on the compact 5D orbit (giving $`w_k = w_* + I k^2 / 2 + O(k^4)`$, $`\mathcal{E} = a_0/L + O(L^{-3})`$ — matching the leading global infimum of Theorem 2.1(3) at $`p = 0`$). Despite $`\Pi \equiv 0`$ (zero Noether charge density and zero momentum), the helical branch carries a strictly non-zero, frame-free measurable constant spatial current and axial period-variation load*

```math
\bar j_z = \langle N \times \mathcal{L}_{N_z}\rangle_X = -e\,\partial_k w_k(m_k) = -I k e + O(k^3) \neq 0, \qquad k\,\partial_k w_k - (w_k - w_*) = \frac{a_0}{L^2} + O(L^{-4}) > 0.
```

   *(With $`k = 2\pi/L`$, the positive load $`k\,\partial_k w_k - (w_k - w_*) = -d\mathcal{E}/dL = +a_0/L^2 + O(L^{-4})`$ is minus the derivative of the excess ring energy with respect to total ring length $`L`$ at fixed total $`2\pi`$ twist; it does NOT establish a pairwise inverse-square force law between localized free bodies.)*
2. *(Full linearized spectrum on single vs. doubled period.) In the co-rotating frame along $`z`$, axial Fourier modes $`q`$ decouple with static Hessian $`H(k, q)`$ and positive kinetic metric $`M(k)`$ (no gyroscopic term). For small $`(\lvert q\rvert + k)`$, the five low squared frequencies of the full linearized pencil $`H(k, q) - \omega^2 M(k)`$ are*

```math
\omega^2 \in \bigl\{\, q^2,\; q^2,\; q^2,\; q^2 + k q,\; q^2 - k q \,\bigr\} + O\bigl((\lvert q\rvert + k)^4\bigr),
```

   *corresponding respectively to the two transverse translations, rotation around $`e`$, and the two circular transverse internal rotations (obtained from the soft orbit variation $`\int(T\lvert h_z\rvert^2 + I\lvert\eta_z\rvert^2 + I k\, e \cdot (\eta \times \eta_z))\,dz`$). For sufficiently large $`L`$, all modes on the single period $`X \times S^1_L`$ ($`q = n k, n \in \mathbb{Z}`$) have **non-negative** static Hessian (with $`q = 0`$ non-negative by orbit minimization, exact symmetry zero modes at $`\lvert q\rvert = k`$ from global rotations perpendicular to $`e`$, and strict positivity for all $`\lvert q\rvert \ge 2 k`$ and $`\lvert q\rvert \ge q_0 > 0`$). On the **doubled** periodic ring $`X \times S^1_{2L}`$ (where the repeated twist returns to trivial class $`\nu = 0`$), the odd half-harmonic $`q = k/2`$ yields a strictly negative eigenvalue $`\omega^2 = -k^2/4 + O(k^4) < 0`$ with linear $`e`$-folding growth time $`2/k + O(k) = L/\pi + O(1/L)`$ at zero linear variation of $`P`$ and $`Q`$ (leaving nonlinear late-time evolution open).*
3. *(Return-probe holonomy across one period $`L`$.) Let $`b(z, t) = \langle \delta(N \times \Pi)\rangle_X`$ be the probe Noether charge density on the static helical branch $`N_k`$, and define the frame-free normalized correlation $`\mathcal{C}(t) = \int b(z, 0)\cdot b(z, t)\,dz / (\lVert b(\cdot, 0)\rVert_2\lVert b(\cdot, t)\rVert_2)`$ (equivalently reconstructed from cross-section scalar correlations $`b \cdot N`$ via the invertible second moment $`M_z = \frac{1}{3} I_3 + O(k^2)`$). In the sequential limit (**first** linearize around $`N_k`$, **then** take $`L \to \infty`$) for probe wavepackets supported in the spectral window $`1 \ll n_{\min} \le \lvert n\rvert \le n_{\max}`$ with $`n_{\max}^3 k^2 = o(1)`$ ($`q = n k`$), the circular frequencies obey $`\omega_{n, \tau} L = 2\pi\sqrt{n^2 + \tau n} + O(n^3 k^2) = 2\pi n + \tau\pi + O(n^{-1} + n^3 k^2)`$ ($`\tau = \pm 1`$), yielding*

```math
\mathcal{C}(L) \to -1 \quad (\text{transverse internal rotations } \perp e), \qquad \mathcal{C}(L) \to +1 \quad (\text{longitudinal } \parallel e),
```

   *and overall return matrix $`2 e e^{\mathsf{T}} - I_3`$ on $`b`$ (versus $`+I_3`$ on the straight column). This half-turn holonomy is a kinetic-metric transport property of the minimal helical branch `STILL` (not a universal topological rule for arbitrary $`\nu = 2`$ loops, and invariant under $`e \mapsto -e`$; distinguishing the sign of $`\bar j_z`$ requires an oriented probe prior to a full period or contraction with a second vector).*
4. *(Sixth-order third-probe transport with vanishing charge and mid-plateau turn.) Return to the trivial class $`\nu = 0`$ on the open axis with variables $`u = t - z`$, $`s = \varepsilon(t + z)`$, right-moving first train on $`0 < u < U`$, small left probe of amplitude $`\delta`$ on $`0 < s < S`$, and a trailing small right third probe of amplitude $`\tau`$ placed at $`u > U`$ (missing the first train and crossing only the outgoing left front after subtracting free propagation). In the sequential limit **first take finite Taylor jets in $`(\delta, \tau)`$ on fixed separated supports, then $`\varepsilon \to 0`$ on the separation timescale** (in the leading slow system $`a_s = -a \times b / 2, b_u = a \times b / 2`$ lifted to the full PDE via the finite-loss linear inverse around the first train), the outgoing left Lax matrix $`\mathcal{T}(\lambda, u) = 1 + \delta^j [f(\lambda)] + \cdots`$ obeys $`f_{\mathrm{out}} = \sum_{i = 0}^{j - 1} C_i J^i f_{\mathrm{in}}`$ ($`C_i = P^{(i)}(1/2)/i!`$, $`J f(\lambda) = \frac{\lambda}{2}\frac{f(\lambda) - f(1/2)}{\lambda - 1/2} - \frac{1}{2} f(\lambda)`$), with the four frame-free/laboratory readouts $`\Delta f'(0)`$ (outgoing left charge in units of $`I`$), $`\Delta f(1)`$ (mid-plateau turn), $`\Delta f(1/2)`$ (third-probe laboratory transport change), and $`\Delta f(1/2) - \Delta f(1)`$ (third-probe change in the surrounding pattern frame). Double-commutator framing of the fourth-order probe produces an exact neutral closed sixth-order input $`f_{\mathrm{in}} = \lambda^5(1 - \lambda) d`$ ($`d = 2\pi e_z`$), and smooth reachability on the connected jet group provides a neutral closed right train with $`P(1) = 1, P'(0) = 0`$, and $`P(1/2 + r) = 1 + X(r^3 - 6 r^4 + 24 r^5) + O(r^6)`$ ($`X = [e_x]`$). Direct divided-difference transport ($`J^3 h = -\lambda^2/128 - \lambda^3/64`$, $`J^4 h = -(\lambda + \lambda^2)/256`$, $`J^5 h = -\lambda/1024`$) yields rank $`3`$ across the three functionals and exact simultaneous suppression of charge and turn with non-zero third-probe readout:*

```math
\Delta f(\lambda) = \frac{\lambda^2(1 - \lambda)}{64} X d, \qquad \Delta f'(0) = 0, \qquad \Delta f(1) = 0, \qquad \Delta f(1/2) = \frac{1}{512} X d,
```

   *corresponding to rotation vector $`-\pi e_y / 256`$ at order $`\tau\delta^6`$ (reversing sign under train reversal; setting either the first or last of the three jet coefficients to zero destroys all non-trivial solutions of $`\Delta f'(0) = \Delta f(1) = 0`$). This signal resides strictly in the moving left front (vanishing if the third probe does not cross it) and applies to the limiting mixed current jet; it does NOT assert exact vanishing of charge or turn at finite $`(\delta, \tau, \varepsilon)`$.*

### Tier II — Primary-JSON Verified Certificates (Tables 1–5)

**Table 1.** Neutral-Winding Limiting Variational Cost Curve (`packet_242/raw/loops.json`, `curve` & `quad` at $`N = 128`$, $`\mathrm{sign} = +1`$; units of $`a_0/L`$; exact analytical $`x = 0`$ at $`p \ge 6`$ corresponds to the 70-step bisection midpoint $`2^{-71} \approx 4.2351647363 \times 10^{-22}`$).

| $`p = L\lvert P_z\rvert/a_0`$ | Dual $`v`$ | Mean Speed $`x`$ | Neutral ($`\nu = 2, Q = 0`$) | Scan $`N = 64`$ | Scan $`N = 128`$ | Scan $`N = 256`$ | Free $`Q`$ ($`\nu = 2`$) | Class $`\nu = 0`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0.70710678119` | `1` | `1` | `1` | `1` | `1` | `1` | `0` |
| `0.25` | `0.7150506834` | `0.95580858392` | `1.1777641676` | `1.1780714756` | `1.1780714756` | `1.1778337577` | `1.015625` | `0.25` |
| `1` | `0.74055548271` | `0.82341195055` | `1.7234538403` | `1.7237128942` | `1.7235610052` | `1.7234612629` | `1.25` | `1` |
| `3` | `0.82318121706` | `0.47573743888` | `3.2832969478` | `3.2834856916` | `3.2832996185` | `3.2832996185` | `3` | `3` |
| `5` | `0.93290892052` | `0.14900391463` | `5.034264472` | `5.0344013568` | `5.034265301` | `5.034265301` | `5` | `5` |
| `6` | `1` | `4.2351647363e-22` | `6` | `6` | `6` | `6` | `6` | `6` |
| `8` | `1` | `4.2351647363e-22` | `8` | `8` | `8` | `8` | `8` | `8` |

**Table 2.** Rotational Path Lift, Momentum, Neutral-Charge, and Centered-Stencil Controls (`packet_242/raw/loops.json`, maxima across all $`42`$ preparations per $`N`$: $`7`$ values of $`p`$, $`3`$ classes, both signs $`\pm 1`$; note that the 6th-order stencil is kept as an honest coarse-grid control while the 28th-order stencil reaches $`< 4 \times 10^{-14}`$).

| Nodes $`N`$ | Max $`S^3`$ Lift Defect | Max $`p`$ Defect | Max Neutral $`\lvert Q\rvert/(I K)`$ | 6th-Order Stencil Max Diff | 28th-Order Stencil Max Diff |
|---:|---:|---:|---:|---:|---:|
| `64` | `1.0771096306e-15` | `1.7763568394e-15` | `1.2091359754e-16` | `2.4283306232e-05` | `2.4502256132e-14` |
| `128` | `1.0771096306e-15` | `1.7763568394e-15` | `1.5411491929e-16` | `3.9129304606e-07` | `3.9468127597e-14` |

**Table 3.** Static Helical Second-Variation Minima on Single and Doubled Periods (`packet_242/raw/spectrum.json`, `angles`: periodic spectral differentiation on circular modes $`r \in \{\pm 1/2, \pm 1, \pm 2, \pm 4, \pm 8\}`$ omitting $`r = 0`$, finite-rotation step $`\tau = 0.7`$; at $`N = 128`$, single-period `turn` $`\pm 1`$, `-4.7211828168e-16` is FP64 roundoff at the exact zero mode $`r = \mp 1`$, whereas doubling to $`2`$ periods yields exact $`-0.25`$ at $`r = \mp 1/2`$).

| Nodes $`N`$ | Periods | Twist (`turn`) | $`\min \omega^2 / k^2`$ | Max Error vs. $`r(r + \mathrm{turn})`$ |
|---:|---:|---:|---:|---:|
| `64` | `1` | `0` | `1` | `3.4106051316e-13` |
| `64` | `1` | `1` | `0` | `3.694822226e-13` |
| `64` | `1` | `-1` | `0` | `3.694822226e-13` |
| `64` | `2` | `0` | `0.25` | `6.039613254e-13` |
| `64` | `2` | `1` | `-0.25` | `6.536993169e-13` |
| `64` | `2` | `-1` | `-0.25` | `6.536993169e-13` |
| `128` | `1` | `0` | `1` | `4.2632564146e-14` |
| `128` | `1` | `1` | `-4.7211828168e-16` | `4.2632564146e-14` |
| `128` | `1` | `-1` | `-4.7211828168e-16` | `4.2632564146e-14` |
| `128` | `2` | `0` | `0.25` | `3.1263880373e-13` |
| `128` | `2` | `1` | `-0.25` | `3.2684965845e-13` |
| `128` | `2` | `-1` | `-0.25` | `3.2684965845e-13` |

**Table 4.** Principal-Symbol Return-Wave Holonomy Across One Period $`L`$ (`packet_242/raw/spectrum.json`, `return_wave`: $`\omega/k = \sqrt{n(n + \mathrm{sign})}`$, signal $`(\cos(2\pi\omega/k), \sin(2\pi\omega/k))`$ converging monotonically to $`(-1, 0)`$ with defect $`< 0.03`$ at $`n = 64`$).

| Mode $`n`$ | Sign $`\tau`$ | $`\omega / k`$ | $`\cos(2\pi\omega/k)`$ | $`\sin(2\pi\omega/k)`$ | Distance to $`(-1, 0)`$ |
|---:|---:|---:|---:|---:|---:|
| `4` | `1` | `4.472135955` | `-0.98471348532` | `0.17418195038` | `0.17485144943` |
| `4` | `-1` | `3.4641016151` | `-0.97466986357` | `0.22364851228` | `0.22507837048` |
| `8` | `1` | `8.4852813742` | `-0.99572678525` | `0.092348086803` | `0.092446900979` |
| `8` | `-1` | `7.4833147735` | `-0.99450969906` | `0.1046444383` | `0.10478836706` |
| `16` | `1` | `16.492422502` | `-0.99886681894` | `0.047592835889` | `0.047606324446` |
| `16` | `-1` | `15.491933385` | `-0.99871583909` | `0.050662340572` | `0.050678613058` |
| `32` | `1` | `32.496153619` | `-0.99970797952` | `0.024165174934` | `0.024166939309` |
| `32` | `-1` | `31.496031496` | `-0.99968914284` | `0.024932261949` | `0.024934199768` |
| `64` | `1` | `64.498061986` | `-0.99992586249` | `0.012176597726` | `0.012176823418` |
| `64` | `-1` | `63.498031466` | `-0.99992350902` | `0.012368351366` | `0.01236858789` |

**Table 5.** Exact Rational Fourth- and Sixth-Order Third-Probe Transport Coefficients (`packet_242/raw/echo.json`, units of $`X d`$; exact fractions verified independently via binomial closed-form powers of $`J`$).

| Degree $`j`$ | Jet Coefficients | Charge $`\Delta f'(0)`$ | Turn $`\Delta f(1)`$ | Third Probe $`\Delta f(1/2)`$ | Pattern Frame $`\Delta f(1/2) - \Delta f(1)`$ |
|---:|---|---:|---:|---:|---:|
| `4` | `[2, 0]` | `0` | `-1/8` | `-1/32` | `3/32` |
| `4` | `[2, -8]` | `1/8` | `0` | `1/32` | `1/32` |
| `6` | `[1, -6, 24]` | `0` | `0` | `1/512` | `1/512` |
| `6` | `[-1, 6, -24]` | `0` | `0` | `-1/512` | `-1/512` |
| `6` | `[0, -6, 24]` | `0` | `3/128` | `3/512` | `-9/512` |
| `6` | `[1, -6, 0]` | `3/128` | `3/128` | `7/512` | `-5/512` |
| `6` | `[0, 0, 0]` | `0` | `0` | `0` | `0` |

---

<a id="p243"></a>
## 3. Finite-Band Delay-Order Distinction, Iterative Dispersion Suppression, Reciprocity, and Bandwidth Rigidity (Package 243)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Positive-Definite Reconstructed Delay Trace Law, Matched-Budget Order Distinction, Iterative Dispersion Suppression, and Exact All-Frequency Reciprocity).**
*Consider the static triangular degree-$`+2`$ support $`m`$ on $`X \times \mathbb{R}_z`$ at fixed sufficiently small $`\alpha > 0`$, with null variables $`u = t - z`$, $`v = t + z`$, and an exact unidirectional closed rotational wave $`N = R(u) m`$ ($`R(u) = I_3`$ outside a compact interval, $`[a] = R' R^{-1}`$, $`[\Omega] = R^{-1} R'`$, carrying exact Noether current $`q = I a`$, excess energy and axial momentum $`\Delta E = P_z = I\int\lvert a\rvert^2 du`$, and $`P_\perp = 0`$):*
1. *(Exact counterpropagating linear evolution and positive-definite delay trace law.) In the co-rotating frame $`R`$, conjugating tangent perturbations by $`K^{1/2}`$ to the standard $`L^2(X)`$ inner product, stretching the profile by $`d > 0`$ ($`r = u/d, \eta = \omega/d`$), and testing a counterpropagating wave $`e^{-i\omega v}`$ inside the dynamically preserved inversion-even sector $`m(-x, -y) = m(x, y)`$ (where the two odd translations decouple identically while all even internal modes remain coupled) yields*

```math
X_r = -\frac{i}{4\eta} H X + C_\Omega X + i\eta D_\Omega X,
```

   *where $`H = K^{-1/2} H_{\mathrm{stat}} K^{-1/2}`$ is self-adjoint elliptic with 3D rotational kernel $`P`$ ($`e \mapsto K^{1/2}(e \times m)/\sqrt{I}`$) and strictly positive spectral gap on $`Q_n = 1 - P`$, $`C_\Omega = -\frac{1}{2} K^{-1/2}(\mathcal{A}_\Omega - \mathcal{A}_\Omega^\dagger) K^{-1/2}`$ ($`\mathcal{A}_\Omega V = \nabla_V(K(\Omega \times m))`$) is skew-adjoint of first order, and $`D_\Omega = K^{-1/2} D_Y K^{-1/2}`$ ($`D_Y[V, V] = 2 A F'_\alpha(A)\lvert V \wedge Y\rvert_g^2 - 4 A^2 F''_\alpha(A) g(V, Y)^2`$, $`Y = \Omega \times m`$, $`g = B^{-1}`$) is symmetric positive semi-definite. For every real $`\eta \neq 0`$, the propagator $`S(\eta)`$ is $`L^2`$-unitary. For sufficiently small $`\lvert\eta\rvert`$, the instantaneously commuting graph powers $`B_\eta = 1 + H + 4 i \eta C_\Omega - 4\eta^2 D_\Omega`$ are equivalent to the standard $`H^{2j}`$ Sobolev scales and satisfy $`(B_\eta^j)' B_\eta^{-j} = O_j(\lvert\eta\rvert)`$, preserving smoothness uniformly on spectral cutoffs; for fixed larger $`\lvert\eta\rvert`$, the same smooth propagation holds after enlarging the constant scalar shift in $`B_\eta`$. With soft parallel transport $`U' = P C_\Omega P U = -\frac{1}{2}[\Omega] U`$ ($`U(0) = I_3, H_0 = U_{\mathrm{end}}`$), the asymptotic transfer matrix as $`\eta \to 0`$ obeys to every finite order $`Q_n S(\eta) P = O_j(\lvert\eta\rvert^j)`$ and*

```math
P S(\eta) P = H_0\bigl(1 + i\eta M + O(\eta^2)\bigr), \qquad M = \int U^{\mathsf{T}} B(\Omega) U\,dr, \qquad B(\Omega) = P D_\Omega P + 4(Q_n C_\Omega P)^\dagger H^+ (Q_n C_\Omega P).
```

   *Both terms in $`B(\Omega)`$ are positive/non-negative (freezing internal deformations on the orbit omits the second, strictly non-negative reconstruction term). Since $`F'_\alpha > 0, F''_\alpha < 0`$ and $`\deg m \neq 0`$, $`P D_\Omega P`$ is already strictly positive definite for every $`\Omega \neq 0`$, and joint lattice symmetries make $`\mathrm{tr}\,B(\Omega)`$ isotropic:*

```math
c = \frac{1}{3}\,\mathrm{tr}\,B(e) > 0 \quad (\lvert e\rvert = 1), \qquad \frac{1}{3}\,\mathrm{tr}\,M = c\int\lvert\Omega\rvert^2 dr = \frac{c}{I}\,\Delta E_{\mathrm{block}}.
```

   *Hence no non-zero rotational record can cancel first-order delay across all three polarizations simultaneously, and on duration $`U`$ with final transport angle $`\gamma \in [0, \pi]`$, Cauchy–Schwarz forces $`U\Delta E \ge 4 I\gamma^2`$ and $`U\,\mathrm{tr}\,M_{\mathrm{phys}}/3 \ge 4 c\gamma^2`$ (strict for $`\gamma > 0`$ at $`Q = 0`$). Moreover, because $`N = R(u) m`$ is an exact solution for every smooth $`R(u)`$, the unidirectional PDE imposes no self-selection toward matched schedules.*
2. *(Matched-budget, matched-delay order distinction via 12-element $`6\pi`$-turn words.) Along the six unit axes $`0..5 = (1, \pm 1, 0)/\sqrt{2}, (1, 0, \pm 1)/\sqrt{2}, (0, 1, \pm 1)/\sqrt{2}`$, build each $`6\pi`$-turn element from six consecutive smooth $`\pi`$-arcs of inverse durations $`w = (1, 1, 2, 2, 1, 1)`$ using a symmetric compact bump $`h`$ ($`\int_0^1 h = 1`$, $`J = 8\pi^2\int_0^1 h^2 dt`$). Because $`\sum_{j = 0}^5 w_j i^j = \sum_{j = 0}^5 w_j(-1)^j = 0`$, both first and second half-angle harmonics cancel algebraically, giving element delay $`J[b_\perp I_3 + (b_\parallel - b_\perp) e e^{\mathsf{T}}]`$ ($`b_\perp = (3 c - b_\parallel)/2`$) and half-turn transport $`H_e = 2 e e^{\mathsf{T}} - I_3`$. Executing the two 12-element permutations (first appearance $`+`$, second $`-`$) `A = 0 0 1 1 2 2 3 3 4 4 5 5` and `B = 3 1 2 3 2 4 4 0 0 5 1 5` yields identical exact budgets $`Q = 0`$, $`\Delta E = P_z = 12 I J`$, $`P_\perp = 0`$, span $`60`$, trivial class $`\nu = 0`$, identical transversely averaged pressure profiles, and identical scalar delay matrices*

```math
M_A = M_B = 12 J c\,I_3, \qquad H_A = I_3, \qquad H_B(x, y, z) = (y, z, x) \quad (120^\circ\text{ cyclic turn}).
```

   *Notice that permuting only the first two elements of `B` (`swap` in Table 6) breaks isotropy of the transported second moment (`7 0 1 / 0 9 -1 / 1 -1 8`), showing that naive laboratory axis counting does NOT guarantee scalar delay.*
3. *(Iterative $`K_4`$/$`G`$ dispersion suppression on arbitrary fixed bands.) Let $`G \subset SO(3)`$ be the 12-element tetrahedral rotation symmetry group of $`m`$ (positive-determinant diagonal sign group $`K_4`$ times cyclic coordinate permutations). Conjugating $`R \mapsto h R h^{-1}`$ ($`h \in G`$) conjugates $`S(\eta)`$ by $`h`$ **in the full PDE** without moving the initial/final torus section. Writing $`\log(V^{\mathsf{T}} T) = i\eta M + \eta^2 Z_2 + \eta^3 Z_3 + \cdots`$ ($`Z_{2k}`$ real skew, $`Z_{2k+1}`$ pure imaginary symmetric by $`S(-\eta) = \overline{S(\eta)}`$):*
   - *Four sequential copies of `A` or `B` conjugated via $`h_l = U_{l-1} g_l`$ ($`g_l \in K_4`$) annihilate $`Z_2`$ identically while preserving the $`\mathbb{Z}_3`$ class of $`H_B`$ (giving $`S P = e^{i\eta 48 J c} V_{\mathrm{total}} P + O(\lvert\eta\rvert^3)`$). Repeating the 4-block train $`M`$ times with $`M`$-fold stretching ($`M \equiv 1 \pmod 3`$) keeps exact $`\Delta E = P_z = 48 I J`$, $`Q = 0`$, span $`240 M^2`$, and bounds full-space error on every fixed band $`0 < \lvert\omega\rvert \le W`$ (even $`W = o(M^{2/3})`$) by*

```math
\sup_{0 < \lvert\omega\rvert \le W} \bigl\lVert S_{\mathrm{train}} P - e^{i\omega\,48 J c} V_{\mathrm{total}} P\bigr\rVert \le \frac{C W^3}{M^2}.
```

   - *For any fixed order $`j \ge 3`$, a 25-block palindromic pass through $`G`$, the identity $`I_3`$, and $`G^{\mathrm{rev}}`$ with durations $`d = (3/2)^{1/j}`$ on the three identity blocks (total weight $`\sum d_l^{-j} = 2`$ on each $`g \in G`$, with $`d^{-j} = 2/3`$ per identity block) reduces $`Z_{j, \mathrm{total}} = 8\,\mathrm{tr}(Z_j)\,I_3`$ (removing all polarization-splitting dispersion to any fixed finite order while keeping matched energy/delay profiles, though scalar odd dispersion is not forced to vanish and remainders are not uniform in $`j`$).*
4. *(Exact all-frequency reciprocity.) Reversing any closed record $`R_{\mathrm{rev}}(r) = R(r_{\mathrm{end}} - r)`$ sends $`\Omega \mapsto -\Omega`$ while leaving $`D_\Omega`$ unchanged, transposing the real-basis generator at every frequency and yielding **exact** reciprocity without any long-wave limit:*

```math
S_{\mathrm{rev}}(\eta) = S(\eta)^{\mathsf{T}}, \qquad T_{\mathrm{rev}}(\eta) = T(\eta)^{\mathsf{T}} \qquad (\forall\,\eta \in \mathbb{R} \setminus \{0\}).
```

   *Consequently, `B` and `inverse` ($`R_{\mathrm{rev}}`$) share identical trace, determinant, singular values, determinant phase derivative, and every real diagonal probe readout $`y^{\mathsf{T}} T(\eta) y`$ across the entire spectrum, while differing in cross-polarized measurements $`z^{\mathsf{T}} T(\eta) y`$ ($`z \neq y`$; at low frequency, reading the third vs. second axis on an input along the first).*

**Theorem 3.2 (Exact Finite-Band Leakage Rigidity on the Degree-Two Column).**
*Let $`R(u)`$ be smooth, constant outside a compact interval, closed at its endpoints, and satisfy the hypotheses of Theorem 3.1 on the degree-two triangular column $`m`$ at fixed sufficiently small $`\alpha > 0`$. Then on **any** non-empty open real frequency band $`I \subset \mathbb{R} \setminus \{0\}`$ (not required to adjoin $`0`$), **neither** of the following regimes can occur unless $`\Omega \equiv 0`$:*
1. *All three rotational inputs exit entirely inside $`P`$ ($`Q_n S(\eta) P = 0`$ on $`I`$), for any frequency-dependent unitary matrix $`T(\eta)`$ on $`P`$.*
2. *At least one fixed non-zero polarization $`p_v \in P`$ exits inside a single **fixed** complex line of $`P`$ while preserving full $`L^2`$ norm across $`I`$ (arbitrary frequency-dependent scalar phase allowed).*

*Proof:*
- **Step 1 (Non-vanishing branch-point normal element and finite-rank lower bound).** At each of the four branch points of the degree-two map $`m`$ (where $`dm = 0`$ by inversion and periodicity, $`K = I`$, and the values $`n`$ lie close to the four tetrahedral vertices $`(\pm 1, \pm 1, \pm 1)/\sqrt{3}`$ with positive coordinate product — pairwise non-orthogonal and spanning $`\mathbb{R}^3`$), the $`K`$-variation divergence cancels by the static equation $`\sum_i \nabla_i m_i = 0`$, leaving $`C_\Omega p_v = -(\Omega \cdot n)(v - (v \cdot n) n)/\sqrt{I}`$ at the branch point. Subtracting the soft projection $`P C_\Omega p_v = p_{-\Omega \times v / 2}`$ yields pointwise at all four branch points

```math
(Q_n C_\Omega p_v)(x) = -\frac{1}{2\sqrt{I}}(I - n n^{\mathsf{T}})(v \Omega^{\mathsf{T}} + \Omega v^{\mathsf{T}}) n.
```

  If $`Q_n C_\Omega p_v = 0`$ in $`L^2`$, smoothness makes all four pairwise non-orthogonal vectors $`n`$ eigenvectors of the symmetric rank-$`\le 2`$ matrix $`v\Omega^{\mathsf{T}} + \Omega v^{\mathsf{T}}`$, forcing it to be scalar and hence identically zero, so $`\Omega = 0`$ for every $`v \neq 0`$ (extending to complex $`v`$ via real/imaginary parts since $`\Omega`$ is real). By compactness of the unit spheres and spectral-projection convergence on the 9-vector span, there exists a **fixed finite** spectral projection $`F`$ onto positive eigenvalues of $`H`$ and $`b > 0`$ such that $`\lVert F C_\Omega p_v\rVert \ge b\lvert\Omega\rvert\lvert v\rvert`$. (Independently, adding a compactly supported $`G`$-symmetrized budget-matched excursion $`\exp(\delta f(u)[e])`$ before any record injects first-order leakage $`e^{-i h b/(4\omega)} P_h C_e p_e \int f'(u) e^{i h u/(4\omega)} du`$ on some $`h > 0`$, whose Fourier transform is entire and non-zero on every open band, independently refuting open-band stability.)
- **Step 2 (Two-sided complex continuation across $`\eta = 0`$).** For complex $`\eta`$, the generator satisfies $`\mathrm{Re}(X, X') = -\mathrm{Im}(\eta)\bigl[(X, H X)/(4\lvert\eta\rvert^2) + (X, D_\Omega X)\bigr]`$, so forward evolution contracts in $`\mathrm{Im}\,\eta > 0`$ and backward evolution contracts in $`\mathrm{Im}\,\eta < 0`$, with holomorphic dependence on compact subsets of the open half-planes and continuous boundary values on $`\mathbb{R} \setminus \{0\}`$ (via shifted graph norms and density). In case (1) (resp. case (2)), the vanishing of $`Q_n S(\eta) P`$ (resp. projection onto the orthogonal complement of the fixed output line) on the real interval $`I`$ extends by Schwarz reflection and identity to the entire upper half-plane and hence both real rays $`\mathbb{R} \setminus \{0\}`$. Thus the finite-dimensional transmission map $`T(\eta)`$ (size $`3 \times 3`$ or $`1 \times 1`$) is holomorphic in $`\mathrm{Im}\,\eta > 0`$, unitary on $`\mathbb{R} \setminus \{0\}`$, and tends to a unitary limit as $`\eta \to 0`$ from above (via parallel transport $`X_0`$). Setting $`T_-(\eta) = (T(\bar\eta)^\dagger)^{-1}`$ in a small lower half-disk and continuing $`X(r, \eta)`$ backward from the exit with boundary data $`T_-(\eta)`$ glues holomorphically across the real diameter into a punctured disk around $`0`$; uniform boundedness removes the singularity at $`\eta = 0`$.
- **Step 3 (Cauchy–Grönwall closure).** From the leading expansion at $`\eta = 0`$, $`X(r, 0) = p_{v(r)}`$ ($`\lvert v(r)\rvert = 1`$) and $`F\partial_\eta X(r, 0) = -4 i H^+ F C_{\Omega(r)} p_{v(r)}`$. On a fixed small circle $`\lvert\eta\rvert = \rho`$ in the disk of holomorphicity, define $`Y(r) = \sup_{\lvert\eta\rvert = \rho}\lVert F X(r, \eta)\rVert`$. By Step 1, boundedness of $`H`$ on $`F`$, and Cauchy's derivative estimate, $`\lvert\Omega(r)\rvert \le C_F Y(r)/\rho`$. Projecting the PDE onto $`F`$ on the same circle gives $`\lVert\partial_r F X\rVert \le (\lVert H F\rVert/(4\rho)) Y + C_F'(\lvert\Omega\rvert + \rho\lvert\Omega\rvert^2)\sup\lVert X\rVert \le C_\rho Y`$. Since $`F X = 0`$ at entry on the entire circle, Grönwall's inequality forces $`Y \equiv 0`$ and hence $`\Omega \equiv 0`$ identically. *(Exact scope: does NOT rule out a single input polarization exiting into a **frequency-varying** output line, empty transverse backgrounds lacking $`H`$, translations, off-orbit maps, infinite-$`u`$ records, or a single isolated frequency.)*

### Tier II — Primary-JSON Verified Certificates (Tables 6–9)

**Table 6.** Matched 12-Element $`6\pi`$-Turn Rotational Words and Negative Controls (`packet_243/raw/words.json`, `words`; `charge` in units of $`6\pi I/\sqrt{2}`$, $`U`$ is the zero-frequency half-turn transport matrix, and the final column lists the doubled transported second moment $`2\sum f_j f_j^{\mathsf{T}}`$, which equals $`8 I_3`$ for every isotropic word and fails under `swap`).

| Path | Net Integral Vector `charge` | Transport Matrix $`U`$ (Rows) | Doubled Second Moment (Rows) |
|---|---|---|---|
| `A` | `[0, 0, 0]` | `1 0 0 / 0 1 0 / 0 0 1` | `8 0 0 / 0 8 0 / 0 0 8` |
| `B` | `[0, 0, 0]` | `0 1 0 / 0 0 1 / 1 0 0` | `8 0 0 / 0 8 0 / 0 0 8` |
| `broken` | `[-2, 0, 2]` | `0 1 0 / 0 0 1 / 1 0 0` | `8 0 0 / 0 8 0 / 0 0 8` |
| `flip` | `[0, 0, 0]` | `0 1 0 / 0 0 1 / 1 0 0` | `8 0 0 / 0 8 0 / 0 0 8` |
| `inverse` | `[0, 0, 0]` | `0 0 1 / 1 0 0 / 0 1 0` | `8 0 0 / 0 8 0 / 0 0 8` |
| `swap` | `[0, 0, 0]` | `0 0 1 / 1 0 0 / 0 1 0` | `7 0 1 / 0 9 -1 / 1 -1 8` |

**Table 7.** Smooth Six-Arc Harmonic Cancellation: Rejected Midpoint vs. Accepted Two-Point Gauss Quadrature (`packet_243/raw/midpoint.json` and `packet_243/raw/words.json`, `shapes`; bump $`\exp(-1/[t(1 - t)])`$, normalized integral `0.00702985840661`; $`\sum w = 8`$ is the cancelling schedule $`(1, 1, 2, 2, 1, 1)`$, $`\sum w = 6`$ is the equal-weight control $`(1, 1, 1, 1, 1, 1)`$ where midpoint failed the $`10^{-7}`$ grid-convergence threshold while 2-point Gauss converged within $`< 4.9 \times 10^{-11}`$).

| Angle Scheme | Nodes $`N`$ | $`\sum w_j`$ | Element Action $`J`$ | $`\mathrm{Im}`$ (1st Harmonic) | Modulus (2nd Harmonic) |
|---|---:|---:|---:|---:|---:|
| `midpoint` | `64` | `8` | `154.95603595` | `1.3795788402e-17` | `7.2466640576e-17` |
| `midpoint` | `64` | `6` | `116.21702696` | `0.21903643076` | `8.5411541672e-17` |
| `midpoint` | `128` | `8` | `154.95603595` | `-3.1855533044e-18` | `4.0464777502e-17` |
| `midpoint` | `128` | `6` | `116.21702696` | `0.21902236212` | `4.225388038e-17` |
| `gauss` | `64` | `8` | `154.95603595` | `1.2413727378e-17` | `3.5957889543e-17` |
| `gauss` | `64` | `6` | `116.21702696` | `0.21901767261` | `3.5626250841e-17` |
| `gauss` | `128` | `8` | `154.95603595` | `1.0907103534e-17` | `4.2475394387e-17` |
| `gauss` | `128` | `6` | `116.21702696` | `0.21901767256` | `5.211740437e-17` |

**Table 8.** Iterative $`K_4`$/$`G`$ Dispersion-Suppression Conjugations Prior to Final Re-Orientation (`packet_243/raw/words.json`, `stacks`; orders $`j = 2, 3, 4, 5`$, comparing full stack max traceless/off-diagonal error against the negative control removing the last block).

| Base Word | Order $`j`$ | Blocks | Output Matrix $`U`$ (Rows) | Full-Stack Max Error | Cut-Last-Block Max Error |
|---|---:|---:|---|---:|---:|
| `A` | `2` | `4` | `1 0 0 / 0 1 0 / 0 0 1` | `0` | `1` |
| `A` | `3` | `25` | `1 0 0 / 0 1 0 / 0 0 1` | `1.1102230246e-16` | `0.66666666667` |
| `A` | `4` | `25` | `1 0 0 / 0 1 0 / 0 0 1` | `8.881784197e-16` | `0.66666666667` |
| `A` | `5` | `25` | `1 0 0 / 0 1 0 / 0 0 1` | `5.5511151231e-16` | `0.66666666667` |
| `B` | `2` | `4` | `0 1 0 / 0 0 -1 / -1 0 0` | `0` | `1` |
| `B` | `3` | `25` | `0 1 0 / 0 0 1 / 1 0 0` | `1.1102230246e-16` | `0.66666666667` |
| `B` | `4` | `25` | `0 1 0 / 0 0 1 / 1 0 0` | `8.881784197e-16` | `0.66666666667` |
| `B` | `5` | `25` | `0 1 0 / 0 0 1 / 1 0 0` | `5.5511151231e-16` | `0.66666666667` |

**Table 9.** Exact Rational Rank Certificate on Symmetric Traceless Branch-Point Projections (`packet_243/raw/rank.json`, `ranks`: image of the 5-dimensional space of symmetric traceless $`3 \times 3`$ matrices under $`S \mapsto 3\sqrt{3}(I - n n^{\mathsf{T}}) S n`$ at the $`1, 2, 3, 4`$ tetrahedral vertices $`(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)`$, independently checked over $`\mathbb{Q}`$ and $`\mathbb{F}_{101}`$).

| Tetrahedral Vertices Included | Exact Rank on 5 Traceless Components |
|---:|---:|
| `1` | `2` |
| `2` | `4` |
| `3` | `5` |
| `4` | `5` |

---

<a id="p244"></a>
## 4. Neutral-Input Charge Exchange with Exact Mid-Plateau Return, Polarization-Delay Splitting, and Massive Interior Velocity Windows (Package 244)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Six-Component Exact Slow-System Exchange, Full-PDE Slow-Cauchy Lift, and Single-Axis Polarization-Delay Splitting).**
*On the static degree-$`+2`$ triangular column $`m`$ at fixed sufficiently small $`\alpha > 0`$ on $`X \times \mathbb{R}_z`$, introduce slow null coordinates $`u = \varepsilon(t - z)`$, $`v = \varepsilon(t + z)`$ and exact single-wave neutral closed rotational inputs supported in $`0 < u < U`$, $`0 < v < V`$:*
1. *(Exact six-component open-neighborhood exchange in the slow rotational system.) In the leading slow system $`a_v = -a \times b / 2, b_u = a \times b / 2`$, global smoothness and uniqueness hold on every rectangle $`[0, U] \times [0, V]`$ (since $`\lvert a\rvert`$ is constant in $`v`$ and $`\lvert b\rvert`$ is constant in $`u`$), leaving a constant rotation $`R_*`$ in the interior plateau $`u > U, v > V`$ and opposite outgoing charges $`Q_L + Q_R = 0`$. Pair the exact neutral closed left input $`f_{\mathrm{in}} = h_3 e_x + h_4 e_z`$ ($`h_3 = \lambda^2(1 - \lambda), h_4 = \lambda^3(1 - \lambda)`$, realized at order $`\delta^4`$ via a difference of double loops $`C(\delta + \delta^2/3) C(\delta)^{-1}`$ plus a $`y`$-commutator with $`C(\delta)`$) with a smoothly parameterized neutral closed right train whose Lax jet at $`r = \lambda - 1/2`$ is $`P(1/2 + r) = 1 + r^2[c] + r^3[d] + O(r^4)`$ ($`P(1) = 1, P'(0) = 0`$). Writing $`Q_L / (2\pi I\delta^4) = q_4 + O(\delta)`$ and $`\mathrm{ax}\log R_* / (2\pi\delta^4) = m_4 + O(\delta)`$ yields*

```math
q_4 = -\frac{c \times e_x}{16} - \frac{d \times e_z}{64}, \qquad m_4 = q_4 - \frac{c \times e_z}{16}.
```

   *At $`c = 2 e_x, d = -8 e_x`$, $`m_4 = 0`$ and $`q_4 = -e_y / 8`$. Varying the six parameters $`(c_y, d_x, d_y)`$ (spanning $`m_4`$), simultaneous conjugations of both input paths around $`x, z`$, and left amplitude rescaling $`\delta \mapsto (1 + \sigma)\delta`$ (spanning $`q_4`$ at fixed $`m_4 = 0`$) produces a $`6 \times 6`$ Jacobian matrix with exact determinant $`2^{-23} = 1/8388608`$. By the inverse function theorem, for every sufficiently small $`\delta \neq 0`$, there exist smooth neutral closed inputs attaining **exact** $`R_* = I_3`$ and **exact** $`Q_L = -I\pi\delta^4 e_y / 4 = -Q_R \neq 0`$, together with a full 6D open neighborhood of $`(R_*, Q_L)`$ (with input energies preserved and $`P_z = 0`$ achievable by independent characteristic reparameterizations; continuity rules out discrete charge quantization by this mechanism).*
2. *(Full-PDE nonlinear Cauchy lift on the separation timescale.) Fix a small $`\delta \neq 0`$ from part 1, a compact neighborhood of the six parameters, and any fixed slow separation time $`2\varepsilon t = T > U + V`$. Starting from the exact initial data consisting of the two separated unidirectional waves (both stretched by $`\varepsilon^{-1}`$, finite angles allowed) and $`\Pi`$ from the action, the formal expansion in $`\varepsilon^2`$ inside the inversion-even sector builds smooth normal corrections $`h_j`$ (by inverting the gapped transverse Hessian) and angular corrections $`R_j`$ (by integrating the linearized slow system on rectangles), which remain strictly unidirectional outside the overlap and constant in the interior plateau to every finite order $`D`$. In physical coordinates $`(t, z)`$, writing the exact map as $`R_{\mathrm{ap}}\exp_m(h_{\mathrm{ap}} + w)`$ and defining the high-order Sobolev norm $`Z = \sum_{j = 0}^{s + 1}\lVert\partial_t^j w\rVert_{H^{s + 1 - j}}`$ ($`s \ge 8`$) and second-variation energy $`Y`$ with added $`C_0 \varepsilon^2\lVert w_j\rVert^2`$ ($`Y^2 \asymp \sum_{j = 0}^s(\lVert\partial_t w_j\rVert^2 + \lVert\partial_z w_j\rVert^2 + \lVert(1 - P) w_j\rVert_{L^2_z H^1_X}^2 + \varepsilon^2\lVert w_j\rVert^2)`$), elliptic regularity in $`X`$ gives $`Z \le C_s(Y/\varepsilon + \varepsilon^D)`$ and energy differentiation under the bootstrap $`Z \le \varepsilon^5`$ yields $`Y' \le C_s\varepsilon Y + C_s\varepsilon^D`$, hence $`Y = O(\varepsilon^{D - 1}), Z = O(\varepsilon^{D - 2})`$ on $`[0, T/(2\varepsilon)]`$ (closing the bootstrap for $`D > 7`$). Applying topological degree (homotopy to identity on a small ball of radius $`O(\varepsilon^2)`$ in output coordinates) proves that for every finite $`l`$ and sufficiently small $`\varepsilon > 0`$, pre-launch parameters exist giving: (i) **exact** polar-factor rotation $`R_{\mathrm{polar}} = I_3`$ (from $`\langle N m^{\mathsf{T}}\rangle_X \langle m m^{\mathsf{T}}\rangle_X^{-1}`$) at the chosen mid-section at time $`T`$; (ii) **exact** opposite non-zero left/right half-line charges $`Q_L = -Q_R`$ in an open neighborhood; and (iii) recovery of all $`(N, \Pi)`$ and any pre-selected finite number of physical derivatives throughout the interior plateau $`u > U, v > V`$ up to $`O_l(\varepsilon^l)`$ (with front-band charges matching half-line charges up to $`O_l(\varepsilon^l)`$). (This does NOT assert exact identical coincidence of $`(N, \Pi)`$ on an open interval at finite $`\varepsilon`$.)*
3. *(Polarization-delay charge exchange for single-axis return pulses.) For two single-axis smooth compactly supported return pulses $`R_+ = \exp(\mu g(u)[a])`$ and $`R_- = \exp(\delta f(v)[b])`$ (each individually neutral, closed, and zero-area), the leading slow system returns both waves identically with zero charge transfer. Taking the next slow order — in the sequential limit (**first** fixed small $`\alpha > 0`$, **then** $`\varepsilon \to 0`$) (the limits do not commute because $`1/h \sim \alpha^{-1}`$) — differential delay via the delay matrix $`B(a)`$ of Theorem 3.1(1) yields*

```math
\bigl[\varepsilon^2 \mu^2 \delta^2\bigr]\bigl(Q_L / I - \Delta\theta\bigr) = \lVert f'\rVert_2^2 \lVert g'\rVert_2^2\, b \times B(a) b,
```

   *and $`a \times B(b) a`$ on the right exit (with the leading mid-plateau turn given by minus half their sum). Near $`\alpha \downarrow 0`$, the raised conformal triplet ($`h = 4\alpha G_0 + O(\alpha^2) > 0`$, $`G_0 = \langle j^2\rangle_{\alpha = 0}`$, orthonormal modes $`V_i \to \sqrt{3/2}(e_i - m_i m)`$, cubic rotation-shape coupling $`T_{ijk} = T`$ for distinct $`i, j, k`$ and $`0`$ otherwise) dominates $`B(a)`$:*

```math
b^{\mathsf{T}} B(a) b = \frac{T^2}{I h}\sum_{j < k}(a_j b_k + a_k b_j)^2 + O\bigl(\lvert a\rvert^2\lvert b\rvert^2\bigr), \qquad T \to 2\sqrt{\frac{3}{2}}\langle m_1 m_2 m_3\rangle > 0.
```

   *Strict positivity $`\langle m_1 m_2 m_3\rangle > 0`$ is proved **analytically without grids**: on the double cover branched at the four positive-product tetrahedral vertices $`n`$, the pullback of flat torus area to $`S^2`$ is proportional to $`w(m)\,dS = \prod_n(1 - n \cdot m)^{-1/2} dS`$; under a single coordinate sign flip, the reflection-odd part of the product $`w(m)^{-2} = \prod_n(1 - n \cdot m)`$ under the inverse square root is $`-8 m_1 m_2 m_3 / (3\sqrt{3})`$, so $`w(m)^{-2}`$ is strictly smaller — and hence the density $`w(m)`$ is strictly larger — wherever $`m_1 m_2 m_3 > 0`$ almost everywhere. Setting $`a = (1, 1, 1)`$ and $`b = (1, -1, -1)`$ yields $`b \times B(a) b = 2 d(0, 1, -1)`$ and $`a \times B(b) a = -2 d(0, 1, -1)`$ ($`d = T^2/(I h) + O(1) > 0`$), giving **non-zero opposite intrinsic charge exchange with exact zero leading endpoint turn** (whereas coordinate axes $`(1, 0, 0)`$ with $`(1, 0, 0)`$ or $`(0, 1, 0)`$ give zero by half-turns).*

**Theorem 4.2 (Massive Interior Velocity-Window Charge in the Full Noether Current).**
*In physical coordinates $`u = t - z, v = t + z`$ at fixed sufficiently small $`\alpha > 0`$ with raised-triplet rest frequency $`M = \sqrt{h} > 0`$, let $`F, G \in C^\infty_c(0, 1)`$ be non-trivial real profiles, $`g(u) = G(M u)`$, $`f(v) = F(M v)`$, and launch a neutral single-axis right return $`\mu g(u) e_3`$ against two disjoint neutral single-axis left returns $`\delta f(v) e_2`$ and $`\delta f(v - d) e_1`$ ($`d = D_0 / M, D_0 > 1`$). Take the sequential limit (**first** the Taylor coefficient $`[\mu^2\delta^2]`$ of the full Cauchy solution at fixed finite time, **then** $`t \to \infty`$ paired with a smooth strictly interior velocity window $`\phi(z/t) \in C^\infty_c(-1, 1)`$, and **finally** $`\alpha \downarrow 0`$):*
1. *(Exact bilinear source and non-vanishing interior massive wave.) At order $`\mu\delta`$, there is no soft rotational source (bi-invariant kinetics has no cubic vertex and normal-rotation coupling vanishes on $`Y = 0`$), while the raised triplet $`s_i = (V_i, y)_K`$ satisfies*

```math
(\partial_t^2 - \partial_z^2 + M^2)\begin{pmatrix} s_1 \\ s_2 \\ s_3 \end{pmatrix} = 2 T g'(u)\begin{pmatrix} f'(v) \\ f'(v - d) \\ 0 \end{pmatrix}, \qquad (A_1, A_2)(k) = \frac{i T}{2 E_k}\widehat{g'}(p)\widehat{f'}(\ell)\bigl(1, e^{i\ell d}\bigr),
```

   *where $`E_k = \sqrt{k^2 + M^2}`$, $`p = (E_k + k)/2`$, $`\ell = (E_k - k)/2`$, $`4 p\ell = h > 0`$, and $`s_i = \int A_i(k) e^{i k z - i E_k t} dk/(2\pi) + \mathrm{c.c.}`$ after contact. Because $`\widehat{g'}`$ and $`\widehat{f'}`$ are non-zero entire functions, no open subinterval of velocities $`-1 < k/E_k < 1`$ can vanish identically, proving that an identically empty interior plateau is impossible as a weak-amplitude identity (and reconciling with Theorem 4.1(2) because $`A_i`$ becomes super-algebraically small when input widths grow as $`\gg 1/M`$). All higher massive modes satisfy analogous Klein–Gordon equations and are retained.*
2. *(Full total Noether current in interior velocity windows.) Define the intrinsic antisymmetric form $`q_j^{\mathrm{int}} = \frac{1}{2}(d\mathcal{A}_j)_m(y, y_t)`$, $`j_j^{\mathrm{int}} = -\frac{1}{2}(d\mathcal{A}_j)_m(y, y_z)`$ ($`\mathcal{A}_j(n)[w] = \langle (e_j \times n) \cdot K(n) w\rangle_X`$; on the triplet pair $`(1, 2)`$, $`q_3^{\mathrm{int}} = \gamma(s_1 \dot s_2 - s_2 \dot s_1)`$ with $`\gamma \to \frac{3}{2}\langle m_3^2\rangle_X = 1/2 > 0`$ as $`\alpha \downarrow 0`$). Subtracting the sum of conserved equal-mass intrinsic currents from the full fourth-order Noether pair $`(q, j)`$ leaves a conserved remainder $`\tilde q = \partial_t \Theta + B, \tilde j = -\partial_z \Theta + C`$ (absorbing the unknown fourth-order global angle in $`\Theta`$) satisfying $`(\partial_t \pm \partial_z)(\tilde q \pm \tilde j) = \pm(\partial_z B + \partial_t C)`$, where inside the lightcone $`B, C`$ contain only cross-mass pairs while lightlike-band additions are unidirectional $`(b(u), b(u))`$, $`(c(v), -c(v))`$ (contributing zero to $`\partial_z B + \partial_t C`$) plus rapidly decaying $`L^1`$ tails. Integrating along characteristics and pairing with $`\phi(z/t) \in C^\infty_c(-1, 1)`$ proves that **every cross-mass term and the entire global-angle potential** $`\Theta`$ vanish as $`t \to \infty`$, leaving exactly the sum of equal-mass intrinsic spectral integrals. As $`\alpha \downarrow 0`$ at fixed input width $`1/M`$, every non-triplet mass $`h' \ge c_0 > 0`$ has at least one Fourier argument $`\ge \sqrt{h'}/(2 M)`$ and is super-algebraically suppressed to all powers of $`M`$, leaving for the **full** Noether current $`q_3(t, z)`$:*

```math
\lim_{t \to \infty} \int_{\mathbb{R}} \phi(z/t)\, \bigl[\mu^2 \delta^2\bigr] q_3(t, z)\,dz = \gamma T^2 \int_{\mathbb{R}} \phi(\tanh r)\, \bigl\lvert\widehat{G'}(e^r/2)\bigr\rvert^2 \bigl\lvert\widehat{F'}(e^{-r}/2)\bigr\rvert^2 \sin\!\bigl(D_0 e^{-r}/2\bigr)\,\frac{dr}{2\pi} + O(M^\infty),
```

   *with $`k = M\sinh r`$ (and no contamination from $`(\mu^3\delta, \mu\delta^3)`$ or lower monomials inside $`\phi \in C^\infty_c(-1, 1)`$). For $`D_0 = \pi`$, $`\sin(\pi e^{-r}/2)`$ is strictly positive on $`\lvert r\rvert \le 1/4`$ and strictly negative on $`\lvert r + \log 3\rvert \le 1/10`$; swapping the left axis order $`(2, 1) \leftrightarrow (1, 2)`$ reverses both signs while preserving energy and neutrality, whereas a single left axis yields identically zero. Moreover, the unweighted total triplet integral over $`r \in \mathbb{R}`$ is the sine transform of a smooth flat-at-zero Schwartz function in $`\ell = e^{-r}/2`$, hence non-zero at arbitrarily large separations $`D_0`$ (without constant sign or non-zero limit). Replacing $`\phi`$ by $`1`$ over all $`\mathbb{R}`$ is invalid because boundary terms carry the opposite lightlike-front charges keeping global $`Q \equiv 0`$; in any fixed spatial ball, the free massive wave disperses to zero.*

### Tier II — Primary-JSON Verified Certificates (Tables 10–12)

**Table 10.** Exact Rational Slow-System Charge and Mid-Plateau Turn Jets (`packet_244/raw/jets.json`, `jets.cases`; units of $`2\pi\delta^4`$, charge additionally divided by $`I`$; exact 6-column Jacobian determinant $`\det = 1/8388608 = 2^{-23}`$).

| Preparation | Left Charge $`q_4`$ | Mid-Plateau Turn $`m_4`$ | Subtracted $`q_4 - m_4`$ |
|---|---|---|---|
| `both` | `(0, -1/8, 0)` | `(0, 0, 0)` | `(0, -1/8, 0)` |
| `empty` | `(0, 0, 0)` | `(0, 0, 0)` | `(0, 0, 0)` |
| `four` | `(0, -1/8, 0)` | `(0, 0, 0)` | `(0, -1/8, 0)` |
| `reverse` | `(0, 1/8, 0)` | `(0, 0, 0)` | `(0, 1/8, 0)` |
| `three` | `(0, 0, 0)` | `(0, 0, 0)` | `(0, 0, 0)` |
| `turn` | `(0, 0, 0)` | `(0, 1/8, 0)` | `(0, -1/8, 0)` |

**Table 11.** Exact Raised-Triplet Polarization-Delay Splitting Vectors (`packet_244/raw/jets.json`, `shifts`, fourth invariant form without $`T^2/(I h)`$ and profile factor $`\lVert f'\rVert_2^2\lVert g'\rVert_2^2`$; `middle` equals minus half the sum of `left` and `right`).

| Right Axis $`a`$ | Left Axis $`b`$ | Left Vector $`b \times B_{\mathrm{tr}}(a) b`$ | Right Vector $`a \times B_{\mathrm{tr}}(b) a`$ | Leading Mid-Turn |
|---|---|---|---|---|
| `(1, 1, 1)` | `(1, -1, -1)` | `(0, 2, -2)` | `(0, -2, 2)` | `(0, 0, 0)` |
| `(1, -1, -1)` | `(1, 1, 1)` | `(0, -2, 2)` | `(0, 2, -2)` | `(0, 0, 0)` |
| `(1, 1, 1)` | `(-1, 1, 1)` | `(0, 2, -2)` | `(0, -2, 2)` | `(0, 0, 0)` |
| `(1, 0, 0)` | `(1, 0, 0)` | `(0, 0, 0)` | `(0, 0, 0)` | `(0, 0, 0)` |
| `(1, 0, 0)` | `(0, 1, 0)` | `(0, 0, 0)` | `(0, 0, 0)` | `(0, 0, 0)` |

**Table 12.** Massive-Triplet Interior Velocity-Window Spectral Charge Integrals (`packet_244/raw/windows.json`, without factor $`\gamma T^2`$, $`D_0 = \pi`$, bump $`F(x) = G(x) = \exp(4 - 1/[x(1 - x)])`$; profile integrals at both $`N = 64`$ and $`N = 128`$: $`\lVert F'\rVert_2^2 = \int(F'^2 - F F'')/2 = 6.5266463481`$, product $`42.597112554`$; rapidity intervals $`\lvert r\rvert \le 0.25`$ and $`\lvert r + \log 3\rvert \le 0.1`$, relative $`N = 64/128`$ agreement $`< 10^{-6}`$, independently verified in the $`\ell/M`$ variable).

| Grid $`N`$ | Velocity $`v_{\min}`$ | Velocity $`v_{\max}`$ | Order $`(2, 1)`$ | Order $`(1, 2)`$ | Single Axis |
|---:|---:|---:|---:|---:|---:|
| `64` | `-0.2449186624` | `0.2449186624` | `0.0001040828178` | `-0.0001040828178` | `0` |
| `64` | `-0.83323083733` | `-0.76101073658` | `-3.9802584482e-05` | `3.9802584482e-05` | `0` |
| `128` | `-0.2449186624` | `0.2449186624` | `0.00010408281782` | `-0.00010408281782` | `0` |
| `128` | `-0.83323083733` | `-0.76101073658` | `-3.9802584474e-05` | `3.9802584474e-05` | `0` |

---

<a id="p245"></a>
## 5. Lower-Triplet Defocusing Quartic Certification, Dispersive Decay, Open-Channel Exchange Obstruction, and Neutral Narrow-Band Reachability (Package 245)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Conformal-Root Quartic Normal Form and Exact Integer-Arithmetic Defocusing Certification for the Lower Triplet).**
*On the primitive triangular degree-$`+2`$ column $`m_\alpha`$ at fixed sufficiently small $`\alpha > 0`$ (inversion-even sector, open axis $`z`$, raised-triplet rest frequency $`M^2 = 4\alpha\langle j^2\rangle + O(\alpha^2) > 0`$), rescale $`\tau = M t, \zeta = M z`$, divide the averaged Lagrangian density by $`M^2`$, and evaluate the resonant fourth-order effective energy $`\mathcal{H}_\alpha`$ of a monochromatic rest oscillation $`f(\tau) = C\cos\tau + S\sin\tau`$ after eliminating all induced DC ($`0`$-th) and $`2`$-nd harmonics and all gapped normal modes, **without** imposing a local $`Q_{\mathrm{local}} = 0`$ slice constraint (allowing free global $`SO(3)`$ rotation):*
1. *(Limiting six-dimensional Möbius action and two distinct sphere measures.) Because the normal static Hessian is invertible with a uniform gap while the conformal-orbit force is $`O(\alpha)`$ and kinetic normal corrections at harmonics $`0, 1, 2, 3`$ are $`O(M^2) = O(\alpha)`$, the scaled quartic coefficient converges smoothly as $`\alpha \downarrow 0`$ uniformly over normalized polarizations to the Möbius-orbit coefficient $`\mathcal{H}_0`$. Writing $`N = R n_b`$ ($`R \in SO(3)`$, $`b \in \mathbb{R}^3`$, $`A = \sqrt{1 + \lvert b\rvert^2}`$, $`n_b = [m + b + b(b \cdot m)/(1 + A)]/(A + b \cdot m)`$), the rescaled limiting Lagrangian is*

```math
\mathcal{L}_0 = \frac{1}{2}\bigl\langle \lvert (R n_b)_\tau\rvert^2 - \lvert (R n_b)_\zeta\rvert^2\bigr\rangle - U(b), \qquad U(b) = \frac{1}{4}\Bigl[\bigl\langle (A + b \cdot m)^{-4}\bigr\rangle_+ - 1\Bigr],
```

   *involving **two distinct** probability measures on $`S^2`$: the uniform-torus pullback $`\langle \cdot\rangle`$ (weight $`Y^{-1/2} dS`$) and the Jacobian-squared measure $`\langle \cdot\rangle_+ = \langle j^2 \cdot\rangle / \langle j^2\rangle`$ (weight $`Y^{1/2} dS`$), where $`Y(x, y, z) = 1 - x^2 y^2 - y^2 z^2 - z^2 x^2 - 2\sqrt{3}\,x y z = \frac{9}{4}\prod_v(1 - v \cdot n)`$. Both measures have second moment $`1/3`$ per axis and inertia $`I = 2/3`$, whereas their third moments have **opposite strict signs** $`t_3 = \langle m_1 m_2 m_3\rangle > 0`$ and $`u_3 = \langle m_1 m_2 m_3\rangle_+ < 0`$ (with fourth moments $`D_- = \langle m_1^4\rangle`$, $`D_+ = \langle m_1^4\rangle_+`$, $`C_\pm = (1/3 - D_\pm)/2`$). Because the leading angular current $`I\Omega + \frac{1}{3} b \times \dot b`$ is constant in time on a single harmonic $`f`$, no second-harmonic global rotation is induced; leaving global rotation free leaves the intrinsic polarization $`b \times \dot b`$ uncancelled.*
2. *(Exact quartic expansion, DC/2nd-harmonic elimination, and invariant decomposition.) Expanding $`\mathcal{L}_0`$ at $`\Omega = 0`$ ($`d = \dot b, c = b \cdot m, h = b \cdot d`$) gives*

```math
L_3 = 2 t_3 \sum_{\mathrm{cyc}} b_i d_j d_k + 30 u_3 b_1 b_2 b_3, \qquad L_4 = -\frac{\lvert b\rvert^2\lvert d\rvert^2 + h^2}{12} - \frac{3}{2}\langle c^2 \dot c^2\rangle - U_4, \qquad U_4 = \frac{1}{4}\bigl(35\langle c^4\rangle_+ - 7\lvert b\rvert^4\bigr).
```

   *(Note the exact coefficient $`-7\lvert b\rvert^4`$ inside $`U_4`$, coming from $`-20(A - 1 + c)^3 \to -30\lvert b\rvert^2\langle c^2\rangle_+ = -10\lvert b\rvert^4`$ plus $`+3\lvert b\rvert^4`$ from lower terms; an initial manual expansion had $`-11/3`$ in place of $`-7`$, inflating $`\mathcal{H}_0`$ by $`+\frac{5}{6}\overline{\lvert f\rvert^4}`$, caught and rejected by direct Möbius action evaluation in Table 15.) Substituting $`b = \delta f + \delta^2 y`$ with $`I(\ddot y + y) = F`$, $`F_i = -2 t_3 \dot f_j \dot f_k + (4 t_3 + 30 u_3) f_j f_k`$, $`F_0 = \bar F`$, $`F_2 = F - \bar F`$, $`y = (F_0 - F_2/3)/I`$, yields $`-\mathcal{H}_0 = \overline{L_4(f, \dot f)} + \lvert F_0\rvert^2/(2 I) - \overline{\lvert F_2\rvert^2}/(6 I)`$. In terms of the polarization second-moment matrix $`G_f = \overline{f f^{\mathsf{T}}} = (C C^{\mathsf{T}} + S S^{\mathsf{T}})/2`$ and its three $`O(2) \times G`$-invariants $`a = \mathrm{tr}\,G_f`$, $`r = \mathrm{tr}\,G_f^2`$, $`k = \sum_{i = 1}^3 (G_f)_{ii}^2`$ (noting $`2(a^2 - r) = \lvert C \times S\rvert^2`$):*

```math
\mathcal{H}_0(C, S) = A_{\mathrm{tr}}\,a^2 + A_{\mathrm{area}}\,\lvert C \times S\rvert^2 + A_{\mathrm{diag}}\sum_{i = 1}^3\bigl((G_f)_{ii} - a/3\bigr)^2,
```

   *where $`p = \frac{3}{4} C_- + \frac{105}{8} C_+ - \frac{7}{8}`$, $`l = \frac{3}{8}(2 t_3 + 30 u_3)^2`$, $`w = \frac{1}{16}(6 t_3 + 30 u_3)^2`$, $`A_0 = \frac{1}{12} + p + w`$, $`A_r = 2 p - l`$, $`A_k = \frac{3}{4}(D_- - 3 C_-) + \frac{105}{8}(D_+ - 3 C_+) + l - w`$, and $`A_{\mathrm{tr}} = A_0 + A_r + A_k/3`$, $`A_{\mathrm{area}} = -A_r/2`$, $`A_{\mathrm{diag}} = A_k`$.*
3. *(Exact integer Fourier-theta certification of strict positivity.) On the primitive triangular torus ($`Z = X + \tau Y`$, $`\tau = e^{i\pi/3}`$, $`q = i^2 - i j + j^2`$, $`e = \exp(-\pi/(2\sqrt{3}))`$), the normalized denominator $`R`$ ($`q \le 4`$, frequencies $`(2 i, 2 j)`$, $`e^{4 q}`$), area numerator $`H`$ ($`q \le 13`$, $`(-1)^q e^{2 q}`$), and coordinate numerators $`X_1, X_2, X_3`$ ($`q \le 27`$, parity classes $`(1, 0), (1, 1), (0, 1)`$, $`(-1)^{\lfloor i j / 2\rfloor} e^q`$) have uniform truncation error $`< 2 \times 10^{-8}`$ (since $`q = 5, 6`$ do not occur and $`e < 0.404`$). Exact integer arithmetic at scale $`D = 10^{15}`$ on $`128^2`$ nodes (`grid.json`, Machin's formula + 6-step positive-half-angle cosine table with $`\cos \ge 1/24`$ giving grid-realization error $`< 10^{-9}`$, gradient sum $`< 400`$ on $`\lvert R - 1\rvert < 0.17, \lvert X_i\rvert < 1, \lvert H\rvert < 2.1`$, and degree-$`19`$ expansion of $`R^{-p}`$ giving aliasing frequency $`\le 116 < 128`$) certifies all five sums to absolute error $`< 3 \times 10^{-5}`$. Exact rational interval arithmetic over monotone pieces certifies (strict outward-rounded 6-digit brackets, Table 13):*

```math
A_{\mathrm{tr}} \in [0.096800,\; 0.099619] \subset (0.09, 0.11), \qquad A_{\mathrm{area}} \in [0.057750,\; 0.058480] \subset (0.05, 0.07), \qquad A_{\mathrm{diag}} \in [0.285867,\; 0.288536] \subset (0.27, 0.31).
```

   *All three coefficients remain strictly positive for every sufficiently small $`\alpha > 0`$. Consequently, $`\mathcal{H}_\alpha(C, S) \ge c_{\mathrm{tr}} a^2 > 0`$ across **all** polarization ellipses; at fixed action $`a`$, the unique minima are linear oscillations along the four tetrahedral diagonals ($`\lvert C \times S\rvert = 0`$, equal diagonal entries $`a/3`$), and intrinsic circular polarization incurs a strict positive, sign-symmetric energy penalty $`A_{\mathrm{area}}\lvert C \times S\rvert^2 > 0`$ (on circular lines, $`H = -\beta_0\lvert B\rvert^4/2`$ has **strictly negative** $`\beta_0 < 0`$ — strictly defocusing, ruling out the focusing square-root criterion).*

**Theorem 5.2 (Autonomous Vector-Envelope Decay, Open-Channel Coupled Axial Obstruction, and Narrow-Band Circular Neutral-Entry Reachability).**
*Under the regime of Theorem 5.1 (fixed sufficiently small $`\alpha > 0`$, rest frequency $`M > 0`$):*
1. *(Autonomous defocusing vector-NLS decay and conditional full-PDE obstruction.) Rescaling the first harmonic as $`N = m_\alpha + \varepsilon\sum_i V_i(B_i e^{-i M t} + \mathrm{c.c.})/\sqrt{2 M} + O(\varepsilon^2)`$ (sequentially $`\varepsilon \ll \sqrt{M}`$ at fixed small $`\alpha > 0`$, $`s = \varepsilon^2 t, x = \varepsilon z`$, $`C + i S = \sqrt{2/I}\,B`$, $`d = 1/M`$ at rest and $`d = M^2/\omega^3, H_k = (M/\omega)^2 H`$ under an axial boost $`(k, \omega = \sqrt{M^2 + k^2})`$), the slow envelope obeys*

```math
i B_s = -\frac{d}{2} B_{xx} + \partial_{\bar B} H(B), \qquad H(B) \ge c\lvert B\rvert^4 \quad (c > 0),
```

   *where the induced acoustic global rotation generated by the slow spatial divergence of the intrinsic polarization $`\varepsilon^2\gamma\,\mathrm{Im}(\bar B \times B)`$ has $`O(\varepsilon^3)`$ derivatives on smooth localized wavepackets and does not alter the cubic normal form. By phase invariance and quartic homogeneity, $`\rho = \lvert B\rvert^2`$ and $`m = \mathrm{Im}(\bar B \cdot B_x)`$ obey $`\rho_s = -d m_x`$ and $`m_s = -\partial_x(d\lvert B_x\rvert^2 - d\rho_{xx}/4 + H)`$, conserving $`\int\rho`$ and $`\int(d\lvert B_x\rvert^2/2 + H)`$ (yielding global $`H^1(\mathbb{R}; \mathbb{C}^3)`$ well-posedness). Differentiating the bounded Morawetz-virial functional $`A = \iint m(x)\,\mathrm{sign}(x - y)\rho(y)\,dx\,dy`$ ($`\lvert A\rvert \le \lVert B\rVert_2^3\lVert B_x\rVert_2`$) yields*

```math
A'(s) = 2\int_{\mathbb{R}} \Bigl[d\bigl(\rho\lvert B_x\rvert^2 - m^2\bigr) + \frac{d}{4}\rho_x^2 + \rho H\Bigr]\,dx \ge 2 c\int_{\mathbb{R}} \lvert B\rvert^6\,dx,
```

   *giving $`\iint_{\mathbb{R}^2}\lvert B\rvert^6 dx\,ds < \infty`$, the sliding-window bound $`\int_0^T\int_{\lvert x - X(s)\rvert < D}\lvert B\rvert^2 dx\,ds \le (2 D T)^{2/3}(\iint\lvert B\rvert^6)^{1/3}`$, and hence uniform local mass extinction*

```math
\lim_{s \to \infty} \sup_{X \in \mathbb{R}} \int_{\lvert x - X\rvert < D} \lvert B(s, x)\rvert^2\,dx = 0 \qquad (\forall\,D > 0).
```

   *Conditionally for the full PDE, no regular weak-amplitude localized return family exists whose cubic asymptotic expansion differentiates term-by-term to this autonomous leading order with a non-zero $`H^1`$ envelope periodic in $`s`$ up to translation and overall phase.*
2. *(Open-channel exchange obstruction in the coupled axial resonant model.) Consider the coupled three-component axial resonant model combining resonant three-wave exchange ($`4 p\ell = M^2`$, $`V = (p - \ell)/(p + \ell)`$, $`u = 1 - V > 0`$, $`v = 1 + V > 0`$, $`g = \lvert T\rvert\sqrt{p\ell}/(I_\alpha\sqrt{2(p + \ell)})`$, totally symmetric off-diagonal tensor $`K(R)_{ij} = \lvert\epsilon_{ijk}\rvert R_k`$ (i.e., $`K(R)_{ij} = R_k`$ for $`\{i, j, k\} = \{1, 2, 3\}`$ and $`K(R)_{ii} = 0`$)) with the defocusing cubic normal form at fixed $`\varepsilon > 0`$:*

```math
R_t + u R_x = -g K(B)\bar L, \qquad L_t - v L_x = -g K(B)\bar R, \qquad B_t = g K(R) L - i\varepsilon\Bigl(-\frac{d}{2} B_{xx} + \partial_{\bar B} H_k(B)\Bigr).
```

   *(Explicit status: this is a coupled reduced axial test combining the two leading mechanisms, NOT a complete next-order multiscale derivation of the full $`S^2`$ PDE.) Setting $`r = \lvert R\rvert^2, l = \lvert L\rvert^2`$, the two conserved actions $`\int(r + \lvert B\rvert^2) = A_R`$ and $`\int(l + \lvert B\rvert^2) = A_L`$ subtract **identically** to $`(r - l)_t + (u r + v l)_x = 0`$, giving without any smallness hypothesis the exact interior-tube feeding bound along every trajectory $`X(t)`$ with $`-v + \eta \le X'(t) \le u - \eta`$ ($`\eta > 0, D > 0`$):*

```math
\int_0^\infty \!\int_{\lvert x - X(t)\rvert < D} \lvert g K(R) L\rvert\,dx\,dt \le \frac{\sqrt{2}\,\lvert g\rvert D(A_R + A_L)}{\eta}.
```

   *For every finite-action global solution satisfying the explicit regularity hypothesis $`\sup_{t \ge 0}\lVert B(t)\rVert_{H^1} < \infty`$ (which does NOT follow automatically from the two $`L^2`$ action laws), every fixed $`D > 0`$, and every $`\eta > 0`$,*

```math
\lim_{T \to \infty} \sup_{t_0 \ge 0,\; X} \frac{1}{T}\int_{t_0}^{t_0 + T}\!\int_{\lvert x - X(t)\rvert < D} \lvert B(t, x)\rvert^2\,dx\,dt = 0.
```

   *Proof sketch:* If the limsup were $`\ge \delta > 0`$, partitioning long intervals into blocks of large length $`J`$ and using the finite spacetime feeding bound selects a sequence of translated blocks with mean $`\ge \delta/2`$ on which the feeding source tends to $`0`$ in $`L^1`$ on expanding tubes. Compactness in $`C([0, J]; L^2_{\mathrm{loc}})`$ (via $`H^1`$ interpolation and $`H^{-1}`$ time-derivative control) passes to a unique Duhamel solution of the autonomous equation of part 1 with time $`\varepsilon t`$, whose mean is bounded above by $`C(D, \sup\lVert B\rVert_{H^1}, d, c)(\varepsilon J)^{-1/3} < \delta/2`$ for large $`J`$, a contradiction. In particular, finite-action $`H^1`$ relative periodic orbits strictly inside the lightlike cone are excluded (rare intermittent spikes and uniformity as $`\varepsilon \to 0`$ remain open).*
3. *(Narrow-band circular neutral-entry reachability.) Let $`h \in C^\infty_c(-\pi/4, \pi/4)`$ be even, non-negative, non-zero, extended $`2\pi`$-periodically, and set $`c(\psi) = C_h[h(\psi) - h(\psi - \pi)]`$, $`s(\psi) = c(\psi - \pi/2)`$ (disjoint supports on $`S^1`$, first harmonics $`\cos\psi, \sin\psi`$, all remaining harmonics odd $`\ge 3`$). Launch exact unidirectional zero-charge neutral return trains at $`\omega_0 = M/2`$:*

```math
\theta_R = \mu\varepsilon e_3 G(\varepsilon u)\cos(\omega_0 u), \qquad \theta_L = \delta\varepsilon F(\varepsilon v)\bigl[e_2 c(\omega_0 v) + \sigma e_1 s(\omega_0 v)\bigr], \qquad \sigma = \pm 1,
```

   *with smooth compactly supported $`F, G`$. Taking the sequential limit (**first** the bilinear derivative $`[\mu\delta]`$ of the full Cauchy solution at fixed $`\varepsilon`$, **then** $`\varepsilon \to 0`$), the positive-frequency triplet amplitude at $`k = \varepsilon K`$ converges in $`L^1 \cap L^2`$ (with arbitrary polynomial weights) to the exact circular narrow-band profile*

```math
A(\varepsilon K) \longrightarrow -\frac{i T M}{32}\,\widehat{G}(K/2)\,\widehat{F}(-K/2)\,(1, i\sigma, 0),
```

   *propagating on the dispersive scale $`t = S/\varepsilon^2, z = X/\varepsilon`$ via $`e^{-i K^2 S/(2 M)}`$ with intrinsic polarization density $`\sigma\gamma\lvert B\rvert^2 e_3`$ (in units of $`\varepsilon^2`$, reversing sign under $`\sigma \mapsto -\sigma`$ at unchanged input budgets while global total $`Q \equiv 0`$ is preserved). Thus zero-charge inputs reach the circular lower-triplet seed cleanly, yet self-trapping fails because of the certified defocusing sign of Theorem 5.1(3). (Cubic self-interaction cannot enter the bilinear $`[\mu\delta]`$ derivative, and full-PDE $`O(\varepsilon^{-2})`$ evolution at fixed non-zero $`(\mu, \delta)`$ remains open.)*

### Tier II — Primary-JSON Verified Certificates (Tables 13–15)

**Table 13.** Certified Rational Enclosures for Conformal-Root Sphere Moments and Lower-Triplet Quartic Energy Coefficients (`packet_245/raw/grid.json`: $`128^2`$ exact integer Fourier-theta sums at $`D = 10^{15}`$, $`\eta_{\mathrm{int}} = 403774113610048`$, certified error budget $`< 3 \times 10^{-5}`$ per sum; all 6-digit endpoints strictly outward-rounded — `floor` on lower bounds, `ceil` on upper bounds).

| Certified Quantity | Certified Lower Bound (Outward) | Certified Upper Bound (Outward) |
|---|---:|---:|
| $`t_3 = \langle m_1 m_2 m_3\rangle`$ | `0.046831` | `0.046892` |
| $`D_- = \langle m_1^4\rangle`$ | `0.183229` | `0.183290` |
| $`u_3 = \langle m_1 m_2 m_3\rangle_+`$ | `-0.024913` | `-0.024867` |
| $`D_+ = \langle m_1^4\rangle_+`$ | `0.205222` | `0.205276` |
| $`A_{\mathrm{tr}} = A_0 + A_r + A_k/3`$ (trace-squared) | `0.096800` | `0.099619` |
| $`A_{\mathrm{area}} = -A_r/2`$ (area-squared) | `0.057750` | `0.058480` |
| $`A_{\mathrm{diag}} = A_k`$ (diagonal spread) | `0.285867` | `0.288536` |

**Table 14.** Independent Sphere and Torus FP64 Moment Cross-Checks (`packet_245/raw/cell.json`, `sphere` & `torus`: all torus moments lie strictly inside the certified rational enclosures of Table 13; theta-section checks at $`N = 24, 48`$: `degree` = `2`, `jacobian_square` = `1022.931928`, unit-norm error $`\le 7.772 \times 10^{-16}`$, $`j^2 \propto Y`$ relation error $`\le 6.884 \times 10^{-15}`$).

| Domain | Grid $`N`$ | $`t_3`$ | $`u_3`$ | $`D_-`$ | $`D_+`$ |
|---|---:|---:|---:|---:|---:|
| `sphere` | `32` | `0.04508154263` | `-0.02488882305` | `0.1842495922` | `0.2052486498` |
| `sphere` | `64` | `0.04597012398` | `-0.02488953107` | `0.1836698731` | `0.2052494334` |
| `torus` | `24` | `0.04686181324` | `-0.02488963127` | `0.1832595924` | `0.2052494431` |
| `torus` | `48` | `0.04686181324` | `-0.02488963127` | `0.1832595924` | `0.2052494431` |

**Table 15.** Direct Möbius-Orbit Action Verification of Quartic Energy vs. Rejected Formula (`packet_245/raw/cell.json`, `torus` cases at $`N = 24, 48`$, units of Theorem 5.1 before rescaling to $`B`$; five polarization ellipses — axis $`([1,0,0],[0,0,0])`$, circles $`([1,0,0],[0,\pm 1,0])`$, general ellipse $`([0.6,-0.3,0.7],[0.3,0.9,0.2])`$, tetrahedral diagonal $`([0.5,0.5,0.5],[0,0,0])`$; note exact sign-symmetry of `circle +` and `circle -`, monotonic convergence of direct Möbius action at $`r = 0.02, 0.01`$ to $`\mathcal{H}_0`$ within $`< 0.01`$, and clear rejection of the initial manual formula in the final column).

| Grid $`N`$ | Polarization | DC Term | 2nd-Harmonic Term | Formula $`\mathcal{H}_0`$ | Direct $`r = 0.02`$ | Direct $`r = 0.01`$ | Rejected Formula |
|---:|---|---:|---:|---:|---:|---:|---:|
| `24` | `axis` | `0` | `0` | `0.07241924206` | `0.07240251613` | `0.0724150596` | `0.3849192421` |
| `24` | `circle +` | `4.423620341e-34` | `0.006772095715` | `0.2041913378` | `0.2041462118` | `0.2041800575` | `1.037524671` |
| `24` | `circle -` | `4.423620341e-34` | `0.006772095715` | `0.2041913378` | `0.2041462118` | `0.2041800575` | `1.037524671` |
| `24` | `ellipse` | `0.0191384005` | `0.007588133249` | `0.1462591866` | `0.1462330329` | `0.1462526504` | `0.8836341866` |
| `24` | `diagonal` | `0.01498934876` | `0.001269767947` | `0.01381070341` | `0.01380791174` | `0.01381000852` | `0.1895919534` |
| `48` | `axis` | `0` | `0` | `0.07241924207` | `0.07240251599` | `0.07241505544` | `0.3849192421` |
| `48` | `circle +` | `1.228783428e-35` | `0.006772095715` | `0.2041913378` | `0.2041462117` | `0.2041800535` | `1.037524671` |
| `48` | `circle -` | `1.228783428e-35` | `0.006772095715` | `0.2041913378` | `0.2041462117` | `0.2041800535` | `1.037524671` |
| `48` | `ellipse` | `0.0191384005` | `0.007588133249` | `0.1462591866` | `0.1462330327` | `0.146252647` | `0.8836341866` |
| `48` | `diagonal` | `0.01498934876` | `0.001269767947` | `0.01381070341` | `0.01380791148` | `0.01381000505` | `0.1895919534` |

---

## 6. Tier III — Explicit Exclusions, Negative Controls, and `OPEN` Ledger

Every negative control, rejected attempt, and strict scope limit across Packages **242–245** is preserved alongside its positive counterpart:
- **Package 242 exclusions (`packet_242/REJECTED.md`):** An external-frame angle is NOT an intrinsic local observable; the third-probe signal of Theorem 2.2(4) comes strictly from intersecting the moving left front (not from an empty middle) and does not certify exact finite-amplitude zeros; trivial-class closed collisions cannot nucleate secondary class $`\nu = 2`$; single-period static Hessian non-negativity does NOT imply stability on doubled or infinite domains; zero charge density does NOT forbid a measurable static spatial current on $`S^1_L`$; the $`+a_0/L^2`$ period-variation load is NOT a two-body force law; and the coarse 6th-order stencil failed $`10^{-9}`$ on complex paths (kept honestly alongside the passing 28th-order stencil in Table 2).
- **Package 243 exclusions (`packet_243/BAND.md`, `packet_243/LIMIT.md`, `packet_243/RIGID.md`, `packet_243/STACK.md`, `packet_243/WORD.md`):** Matching $`E, P_z, Q`$ and transversely averaged pressure does NOT fix the counterpropagating signal; laboratory axis counts alone do NOT guarantee isotropic delay (`swap` in Table 6); sign-flipping all axes is distinct from path reversal; the initial midpoint-angle quadrature on the equal-weight control failed the $`10^{-7}`$ convergence threshold (preserved honestly in `packet_243/raw/midpoint.json` and Table 7 before upgrading to 2-point Gauss); cutting the last block of the $`K_4`$/$`G`$ stack destroys tensor cancellation (`Table 8`); asymptotic flatness $`Q_n S(\eta) P = O(\lvert\eta\rvert^\infty)`$ is NOT exact transparency; and rigidity on the degree-two column does NOT transfer to empty transverse backgrounds lacking $`H`$.
- **Package 244 exclusions (`packet_244/REJECTED.md`):** Zero leading endpoint turn at a single order does NOT guarantee exact return (removing $`h_3`$ drops the third independent turn-control direction); setting $`d = 0`$ zeroes $`q_4`$ while keeping $`m_4`$; exact half-line charge and mid-section polar rotation in Theorem 4.1(2) do NOT prove exact absence of exponentially small massive tails; uniform isotropic delay gives zero polarization-delay charge, as do parallel or orthogonal coordinate axes; swapping left axes in Theorem 4.2 preserves work and flips the sine; and replacing $`\phi \in C^\infty_c(-1, 1)`$ by $`1`$ on all of $`\mathbb{R}`$ is forbidden by boundary terms carrying the opposite lightlike-front charges.
- **Package 245 exclusions (`packet_245/REJECTED.md`, `packet_245/CERT-PLAN.md`):** The initial manual potential formula ($`-11/3`$ instead of $`35\langle c^4\rangle_+ - 7\lvert b\rvert^4`$ under $`1/4`$) failed direct Möbius action evaluation by $`+\frac{5}{6}\overline{\lvert f\rvert^4}`$ and is preserved honestly in `cell.json` and Table 15; imposing $`Q_{\mathrm{local}} = 0`$ on every slice alters the global-rotation problem; taking a positive square root of the focusing coefficient $`\beta_0`$ is forbidden because $`\beta_0 < 0`$ at small $`\alpha`$; the averaged lightlike tension law $`(r - l)_t + (u r + v l)_x = 0`$ does NOT prove unconditional infinite-time monotonicity in the full $`S^2`$ PDE or $`H^1`$ bounds for the coupled reduced system; and no finite tabulated $`\alpha`$ or $`\alpha = 0`$ massive resonance is certified.

**Table 16.** Complete `OPEN` Problem Ledger (Packages 242–245; all `16` items remain explicitly `open`, with every cited archive path verified inside `PAPER_LXVI_PRIMARY_INPUTS.zip`).

| ID | Pkg | Open Mathematical / PDE Problem | Status | Archive Provenance |
|---|---:|---|---|---|
| **O-242.1** | 242 | Nonlinear late-time evolution on the doubled period $`2 L`$ starting from the static helix plus its odd half-harmonic $`q = k/2`$ at $`\Pi = 0`$: distinguish segment transport, unwinding, and return beyond the linear instability | `open` | `packet_242/OPEN.md`, `packet_242/STILL.md` |
| **O-242.2** | 242 | Finite-$`L`$ attainment of the global $`\nu = 2`$ cost infimum below the lightlike threshold ($`0 < p < 6, Q = 0`$): existence of traveling or rotating PDE solutions realizing the limit and survival of helical orientation at higher order | `open` | `packet_242/OPEN.md`, `packet_242/PRICE.md`, `packet_242/LOOP.md` |
| **O-242.3** | 242 | Extension beyond a single primitive transverse torus: long transverse phases and cost of returning primary degree inside a finite 3D region rather than a periodic column | `open` | `packet_242/OPEN.md` |
| **O-242.4** | 242 | Explicit short word realizing the sixth-order third-probe jet of `ECHO`, finite-amplitude resolution against dispersion with all three subtractions, scaled gap dependence, and late non-intersecting probe controls | `open` | `packet_242/OPEN.md`, `packet_242/ECHO.md` |
| **O-242.5** | 242 | Nonlinear stability and finite lifetime of the trivial-class relative trace beyond limiting equations, joint $`\alpha \downarrow 0`$ and $`L \to \infty`$ limit, $`\alpha = 0`$ regime, and movable transverse support | `open` | `packet_242/OPEN.md`, `packet_242/READ.md` |
| **O-243.1** | 243 | Single input polarization exiting into a **frequency-varying** output line inside $`P`$ (without square inversion), and sharp lower bound on minimal broadband error at fixed work, length, and non-zero angle | `open` | `packet_243/OPEN.md`, `packet_243/RIGID.md` |
| **O-243.2** | 243 | Quantitative separation of soft phase deformation vs. hard-mode leakage at laboratory frequency $`\omega + h/(4\omega)`$ using grid-resolved transverse eigenvalues $`h`$ and transition matrix elements of the section | `open` | `packet_243/OPEN.md`, `packet_243/LIMIT.md` |
| **O-243.3** | 243 | Sign and cancellability of the scalar cubic dispersion coefficient after `STACK` with active transverse modes, plus practical length bounds and minimal turn count for a prescribed error | `open` | `packet_243/OPEN.md`, `packet_243/STACK.md` |
| **O-243.4** | 243 | Simultaneous duration and finite-amplitude limit, probe back-reaction onto the record, spontaneous dynamical assembly from generic excitations, oblique bands, large transverse covers, $`\alpha = 0`$, and finite 3D aperture | `open` | `packet_243/OPEN.md`, `packet_243/BAND.md` |
| **O-244.1** | 244 | Beyond-all-orders massive-shell tail for the exact-return family of `RETURN`/`FULL`: prove a non-zero $`o(\varepsilon^\infty)`$ massive emission or an exact cancellation identity across the full section spectrum | `open` | `packet_244/OPEN.md`, `packet_244/FULL.md`, `packet_244/RETURN.md` |
| **O-244.2** | 244 | Grid-resolved discriminating experiment on the $`(2, 1)`$ vs. $`(1, 2)`$ axis-swap sign reversal of `MASS` near $`z/t = 0`$ and $`z/t = -4/5`$ from weak to finite amplitudes, testing spatial localization vs. dispersive spreading | `open` | `packet_244/OPEN.md`, `packet_244/MASS.md` |
| **O-244.3** | 244 | Validity timescale of the perturbative `MASS` formula at fixed non-zero amplitudes, competition with secondary decay, and possible nonlinear self-localization of positive-rest-mass remnants at large times | `open` | `packet_244/OPEN.md`, `packet_244/MASS.md` |
| **O-244.4** | 244 | Coverage of $`\alpha = 0`$, explicit admissible quantitative ranges for $`(\alpha, \varepsilon, \mu, \delta)`$, large transverse covers, oblique waves, self-assembly of inputs, and finite 3D isolated supports | `open` | `packet_244/OPEN.md`, `packet_244/POLAR.md` |
| **O-245.1** | 245 | Direct finite-amplitude PDE test of the `ENTRY` preparation at $`t = S/\varepsilon^2`$ across a sequence of $`\varepsilon`$, tracking lower-triplet projection, moving total-current windows, spatial gradient of $`B`$, and higher-harmonic leakage | `open` | `packet_245/OPEN.md`, `packet_245/ENTRY.md` |
| **O-245.2** | 245 | Proof or disproof of a uniform $`H^1`$ bound for the coupled three-component axial resonant model (`EXCHANGE`) on neutral data, and classification of possible rare intermittent focusing/compression spikes | `open` | `packet_245/OPEN.md`, `packet_245/EXCHANGE.md` |
| **O-245.3** | 245 | Full quartic tensor certification at finite non-asymptotic $`\alpha`$ away from the implicit small-$`\alpha`$ neighborhood, higher spectral levels, multi-carrier/large-cover sectors, non-inversion perturbations, and strong-wave 3D self-binding | `open` | `packet_245/OPEN.md`, `packet_245/SIGN.md`, `packet_245/CERT.md` |

---

## 7. Archival Provenance, Verification, and Series Links

> [Line omitted in this extract.]
> [Line omitted in this extract.]
> [Line omitted in this extract.]
- **Deterministic Verification:** Run `shasum -a 256 -c SHA256SUMS_PAPER_LXVI.txt` and `PYTHONDONTWRITEBYTECODE=1 python3 -B -O verify_paper_lxvi.py --self-test-tamper` (pure Python stdlib, zero `ast.Assert`, runtime `< 20 s`).
