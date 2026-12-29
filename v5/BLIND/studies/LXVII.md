# Study LXVII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, and Verification Architecture

All dynamical, variational, spectral, and topological results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (metric signature $`-+++`$, $`c = 1`$) with parameter $`\alpha \ge 0`$:

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(1)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha} = \gamma\sqrt{D} + \beta D, \qquad \gamma = \frac{1}{1 + 2\alpha}, \qquad \beta = \frac{\alpha}{1 + 2\alpha},
```

where $`N(t, x, y, z) \in S^2 \subset \mathbb{R}^3`$ and the tangent-plane determinant is

```math
D = \det_{\tan}\bigl(I + N_x N_x^{\mathsf{T}} + N_y N_y^{\mathsf{T}} + N_z N_z^{\mathsf{T}} - N_t N_t^{\mathsf{T}}\bigr) > 0.
```

Two exact geometric settings appear across Packages **246–249**:
- **Triangular-torus column (Sections 2, 3, and 5; Packages 246, 247, 249):** The reference spatial support is the static degree $`+2`$ smooth triangular-torus branch $`m = m_\alpha : X \to S^2`$ on the primitive triangular torus $`X = \mathbb{C}/(\mathbb{Z} + e^{i\pi/3}\mathbb{Z})`$ (area $`\lvert X\rvert = \sqrt{3}/2`$; cross-sectional average $`\langle \cdot \rangle_X`$ per unit area in Sections 2–3, and integrated over $`X`$ or finite covers of $`X`$ in Section 5). In Sections 2–3, $`j = m \cdot (m_x \times m_y)`$, $`G_0 = \langle j^2 \rangle_X`$, $`\langle f \rangle_+ = \langle j^2 f \rangle_X / G_0`$, $`\lambda = \sqrt{4\alpha G_0}`$, $`\tau = \lambda t`$, $`\zeta = \lambda z`$, $`p = \kappa\zeta \bmod 2\pi`$, $`\omega = \sqrt{1 + \kappa^2}`$, and limiting conformal-orbit inertia $`I = 2/3`$.
- **Single-field 3D rotating cubic torus (Section 4; Package 248):** Quiet vacuum reference on the cubic torus $`y = K_0 x \in (\mathbb{R}/2\pi\mathbb{Z})^3`$ ($`b = K_0^2 > 0`$, $`g = \gamma = (1 + 2\alpha)^{-1}`$) with exact rotating scalar profile $`N = (r(y)\cos\Omega t, r(y)\sin\Omega t, \sqrt{1 - r(y)^2})`$, energy density $`E = U^{\mathsf{T}} K U - \mathcal{L}_\alpha`$, momentum density $`P_i = -U^{\mathsf{T}} K B_i`$, and spatial stress tensor $`T_{ij} = \mathcal{L}_\alpha \delta_{ij} + B_i^{\mathsf{T}} K B_j`$ ($`K = 2 D F'_\alpha(D) G^{-1}`$).

Canonical momentum, Noether $`SO(3)`$ charge density, spatial current, and conservation law are everywhere

```math
\Pi = \partial_{N_t}\mathcal{L}_\alpha, \qquad q = N \times \Pi, \qquad j_i = N \times \partial_{N_{x_i}}\mathcal{L}_\alpha, \qquad \partial_t q + \partial_i j_i = 0.
```

Throughout this monograph:
- **Tier I (Continuum Theorems, Theorems 2.1–5.3):** Exact variational bounds, rational interval inequalities, non-resonant normal-form and moving-frame Sobolev PDE lifts, positive-matrix Floquet hyperbolicity proofs, implicit-function rotating-state and Bloch-pencil instability proofs, exact rational sixth-order Fourier convolutions, nonlinear $`H^1 \times L^2`$ orbital stability proofs, conformal-flow and two-plateau pure-root bounds, and canonical symplectic-kernel / Jordan-chain proofs derived strictly from the unmodified action with complete hypotheses and explicit limit orders.
> [Line omitted in this extract.]
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 16):** Every rejected attempt, negative control, and remaining open PDE/variational question across Packages 246–249 is documented explicitly with verified `packet_246..249/` archive paths inside `PAPER_LXVII_PRIMARY_INPUTS.zip`.

---

<a id="p246"></a>
## 2. Single-Branch Internal Exchange Cycle, Amplitude-Independent Cycle Flux, and Sequential Full-PDE Control (Package 246)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Standing-Doublet Quartic Reduction, Forced Third Component, Signed Lower-Cycle Transfer, and Zero-Mean-Current Initial Data).**
*Consider the unmodified determinantal $`S^2`$ action on the primitive degree $`+2`$ triangular-torus column $`X \times S^1_L`$ ($`L = 2\pi/(\lambda\kappa)`$, $`\lambda = \sqrt{4\alpha G_0}`$, $`\tau = \lambda t`$, $`\zeta = \lambda z`$, $`p = \kappa\zeta \bmod 2\pi`$, $`\omega = \sqrt{1 + \kappa^2}`$, $`I = 2/3`$, fixed sufficiently small $`\kappa > 0`$). Restrict initial Cauchy data to the exact symmetry subspace invariant under transverse torus inversion and the two joint half-period shift/target $`\pi`$-turn reflections*

```math
(S_1,\; p \mapsto -p), \qquad (S_2,\; p \mapsto \pi - p),
```

*which are exact symmetries of the full PDE (no in-flight projection or forcing) and enforce exact $`\mathbf{P} = \mathbf{Q} = 0`$ identically (while permitting an axial current along $`e_3`$ and inhomogeneous $`SO(3)`$ rotations).*
1. *(Limiting six-coordinate conformal-orbit reduction and forced third component.) Dividing action density by $`\lambda^2`$ and taking first $`\lambda \to 0`$ on a fixed $`\tau`$-interval gives the exact limiting Lagrangian*

```math
n = R\,\frac{m + b + b(b \cdot m)/(1 + A)}{A + b \cdot m}, \qquad A = \sqrt{1 + \lvert b\rvert^2}, \qquad L = \tfrac{1}{2}\langle \lvert n_\tau\rvert^2 - \lvert n_\zeta\rvert^2\rangle_X - \tfrac{1}{4}\langle (A + b \cdot m)^{-4} - 1\rangle_+.
```

   *For a single-branch standing-doublet leading profile $`b = \delta f + O(\delta^2)`$ on slow time $`s = \delta^2\tau`$,*

```math
f = \frac{2}{\sqrt{I\omega}}\,\mathrm{Re}\!\left[e^{-i\omega\tau}\bigl(u(s)\cos p,\; v(s)\sin p,\; 0\bigr)\right],
```

   *with polarization invariants $`n_0 = \lvert u\rvert^2 + \lvert v\rvert^2`$, $`X = 2\,\mathrm{Re}(\bar{u} v)`$, $`Y = 2\,\mathrm{Im}(\bar{u} v)`$, $`Z = \lvert u\rvert^2 - \lvert v\rvert^2`$ ($`X^2 + Y^2 + Z^2 = n_0^2`$), the quadratic angular divergence vanishes on the first harmonic, whereas the third component $`b_3 = \delta^2 y_3`$ is **strictly forced** by the cubic variation $`F_3 = -2 t_3(f_{1,\tau} f_{2,\tau} - f_{1,\zeta} f_{2,\zeta}) + (4 t_3 + 30 u_3) f_1 f_2 = F_0 + F_2`$ ($`t_3 = \langle m_1 m_2 m_3\rangle_X`$, $`u_3 = \langle m_1 m_2 m_3\rangle_+`$, $`\sin 2 p`$ at frequencies $`0`$ and $`2\omega`$):*

```math
y_3 = \frac{1}{I}\!\left(\frac{F_0}{1 + 4\kappa^2} - \frac{F_2}{3}\right).
```

   *Eliminating $`y_3`$ yields the exact averaged slow Hamiltonian $`i u_s = H_{\bar{u}}`$, $`i v_s = H_{\bar{v}}`$:*

```math
H = \overline{U_4(f) - K_4(f, f_\tau) + K_4(f, f_\zeta)} - \frac{\overline{F_0^2}}{2 I(1 + 4\kappa^2)} + \frac{\overline{F_2^2}}{6 I} = C n_0^2 + A_* Z^2 + B_* Y^2,
```

   *with $`K_4(f, d) = -(\lvert f\rvert^2\lvert d\rvert^2 + (f\cdot d)^2)/12 - \frac{3}{2}\langle (m\cdot f)^2(m\cdot d)^2\rangle_X`$ and $`U_4(f) = (35\langle(m\cdot f)^4\rangle_+ - 7\lvert f\rvert^4)/4`$. As $`\kappa \downarrow 0`$, $`I^2 A_*(0) = a/2 + 7 w/12`$ and $`I^2 B_*(0) = g/2`$ in terms of the certified positive invariants $`(a, g, w) = (A_{\mathrm{tr}}, A_{\mathrm{area}}, A_{\mathrm{diag}})`$ of Paper LXVI, establishing $`A_* > B_* > 0`$ for all sufficiently small $`\kappa`$ (and certified explicitly by outward-rounded rational intervals at $`\kappa \in \{0, 0.05, 0.1, 0.2\}`$ in Table 1).*
2. *(Two exchange regimes and amplitude-independent signed cycle transfer.) Writing $`A = A_*, B = B_*`$, the polarization flow obeys*

```math
X' = 4(B - A) Y Z, \qquad Y' = 4 A X Z, \qquad Z' = -4 B X Y,
```

   *conserving $`n_0`$ and $`h = A Z^2 + B Y^2`$. In the **lower family** $`0 < h < B n_0^2`$, parameterizing $`Y = \sqrt{h/B}\sin\theta`$, $`Z = \sqrt{h/A}\cos\theta`$ gives $`\theta' = 4\sqrt{A B}\,X`$ with constant $`\mathrm{sgn}(X)`$, exact period $`S = \frac{1}{4\sqrt{A B}}\int_0^{2\pi} [n_0^2 - (h/B)\sin^2\theta - (h/A)\cos^2\theta]^{-1/2} d\theta`$, and fast-averaged Noether density and axial current $`\bar{q}_3 = \delta^2 Y\sin(2 p)/(3 I)`$, $`\bar{J}_3 = -\delta^2\kappa X/(3 I\omega)`$. Integrating over one exchange cycle gives the limiting physical charge transferred across every cross-section per unit transverse area:*

```math
\int_{\mathrm{cycle}} J_3^{\mathrm{phys}}\,dt \longrightarrow -\mathrm{sgn}(X)\,\frac{\pi\kappa}{6 I\omega\sqrt{A B}} \qquad (0 < h < B n_0^2).
```

   *Inside the lower family at fixed $`\kappa`$, the cycle transfer is independent of both amplitude $`n_0`$ and exchange depth $`h`$ (doubling $`n_0`$ doubles instantaneous flux and halves the period $`S`$), yet depends continuously on $`\kappa`$ (vanishing as $`\kappa \downarrow 0`$) and therefore does **not** select a universal charge unit or accumulate net local charge inside a cell. In the **upper family** $`B n_0^2 < h < A n_0^2`$, $`Z`$ keeps sign while $`(X, Y) \mapsto (-X, -Y)`$ over each half-period, yielding genuine intensity exchange with **exact zero** net cycle flux. Because all three monomial coefficients in $`H`$ are non-zero, no constant unitary change of basis on $`(u, v)`$ reduces the flow to two independent phases.*
3. *(Negative controls and zero-mean-current launch.) Real $`(u_0, v_0)`$ launch from exact pointwise rest ($`\Pi \equiv 0`$), but carry an oriented spatial ellipse at $`\tau = 0`$ (instantaneous axial current twice the fast average); fixed-polarization equilibria $`X = \sigma n_0`$ ($`h = 0`$) carry constant flux without exchange (subtracting that baseline leaves a depth-dependent residual $`\sigma\frac{\kappa}{3 I\omega}(n_0 S - \frac{\pi}{2\sqrt{A B}})`$). Conversely, rotating both amplitudes by $`i`$ (so $`f(0) = 0`$ and $`f_\tau(0)`$ is maximal) and adding $`\delta^3(e_1\cos p + \xi e_2\sin p)`$ ($`\xi \in [-1, 1]`$) produces initial spatial-mean current $`\langle J_3\rangle_z = -\kappa\delta^6\xi/3 + O_\kappa(\delta^8)`$; lifting to the full PDE at fixed small $`\delta`$ and sufficiently small $`\lambda`$ gives by continuity an exact free launch with **simultaneous exact** $`\mathbf{P} = \mathbf{Q} = 0`$ and $`\int J^{\mathrm{phys}} dz = 0`$ at $`t = 0`$ (orientation encoded purely in velocities) while preserving the limiting cycle transfer (without violating uniqueness: data invariant under $`z \mapsto -z`$ without target action keep zero mean current for all time).*

**Theorem 2.2 (Sequential Full-PDE Cauchy Lifting on $`O(\lambda^{-1}\delta^{-2})`$ Time Windows).**
*Fix $`\kappa`$ satisfying $`0 < \kappa < 1/4`$ and $`\omega/\kappa \notin \mathbb{Z}`$ (e.g., $`\kappa = 1/n`$ for integers $`n \ge 5`$, sufficiently small that $`A_* > B_* > 0`$) and any fixed slow horizon $`S_0 < \infty`$.*
1. *(Six-coordinate axial PDE tracking on $`0 \le \tau \le S_0/\delta^2`$.) In Riemannian normal coordinates $`y`$ of the kinetic metric on $`(R, b)`$, $`y_{\tau\tau} - y_{\zeta\zeta} + D y = B_2(y, y) + O((\lvert y\rvert + \lvert\partial y\rvert)^3)`$ has zero Christoffel symbols at the origin and no spatial zero harmonic in the symmetry subspace. All linear first-order mixing divisors $`\pm\omega \pm \lambda_n \pm \lambda'_{n \pm 1}`$ (with $`r_n = \lvert n\rvert\kappa`$, $`b_n = \sqrt{1 + n^2\kappa^2}`$) are uniformly bounded away from zero across all wavenumbers $`n`$ (angle pairs excluded by $`\omega/\kappa \notin \mathbb{Z}`$; form pairs by sum $`\ge 2`$ and difference $`\le \kappa`$; mixed pairs by strict triangle inequalities). Eliminating both third- and fourth-order non-resonant residuals reduces the approximation defect from $`O(\delta^4)`$ (insufficient for arbitrary $`S_0`$) to $`O(\delta^5)`$, so after the bounded normal-form conjugation $`w = (1 + \delta P) w_1`$ the $`H^{r+1} \times H^r`$ ($`r \ge 3`$) error satisfies $`(E/\delta^3)_s \le C(1 + E/\delta^3 + \delta(E/\delta^3)^2)`$, giving $`E = O_{S_0, \kappa}(\delta^3)`$ on all of $`0 \le \tau \le S_0/\delta^2`$. Adjusting the observation time $`\tau_f = S/\delta^2 + O(1)`$ to match the overall fast phase $`\omega\tau_f \equiv \chi \pmod{2\pi}`$ yields asymptotic return of map and velocity to $`O(\delta^3)`$ and cycle flux accuracy $`O(\delta)`$.*
2. *(Full determinantal PDE lift in the strict sequential limit $`\lambda \to 0`$ first, then $`\delta \to 0`$.) For any smooth solution $`q = (R, b)`$ of the limiting axial model on $`0 \le \tau \le T`$ in a small neighborhood of $`(1, 0)`$, writing $`N = \mathcal{M}(q_*)\exp_m(h_* + w)`$ (without imposing $`P w = 0`$ on the error $`w`$, where $`P`$ projects onto the 6 even holomorphic-orbit tangent modes and $`L_X(q)`$ has exact kernel $`P`$ and uniform spectral gap on $`1 - P`$) and constructing $`(q_*, h_*)`$ recursively to residual $`O(\lambda^D)`$ ($`D \ge 9`$), the moving-frame second-variation energy $`Y`$ ($`r \ge 8`$) and strip-elliptic commutator norm $`W`$ (subtracting the strip-average $`P w_j`$ before applying interior elliptic estimates so $`P w`$ pays no $`\lambda^{-1}`$ loss) satisfy $`Z \le C(W + Y/\lambda)`$, $`W \le C(Y + \lambda W + \lambda^2 Z + Z^2 + \lambda^D)`$, and $`Y' \le C'(\lambda Y + \lambda^D)`$ under $`Z \le \lambda^5`$. Consequently $`N = n(q) + O_T(\lambda^2)`$ and $`(N_t, N_z)/\lambda = (n_\tau, n_\zeta) + O_T(\lambda^2)`$ on $`0 \le t \le T/\lambda`$, lifting the cycle flux with error $`O(\delta) + O_{\delta, S_0}(\lambda^2)`$ and excess ring energy per unit transverse area $`\lambda(2\pi/\kappa)[\delta^2\omega n_0 + O(\delta^3) + O_T(\lambda^2)]`$. (Scope: **first** $`\lambda \to 0`$ at fixed $`\delta`$, **then** $`\delta \to 0`$; neither uniform bounds in $`(\alpha, \delta)`$, infinite-time exact periodicity, nor stability against general symmetry-breaking perturbations is claimed.)*

### Tier II — Primary-JSON Verified Certificates (Tables 1–3)

**Table 1.** Certified Outward-Rounded Rational Intervals for Standing-Doublet Quartic Coefficients $`A_*, B_*`$ (`packet_246/raw/cell.json`, inherited $`128^2`$ integer Fourier-theta sums at $`D = 10^{15}`$, error budget $`\pm 3 \times 10^{-5}`$ per sum; all lower bounds floored and upper bounds ceiled at 6 decimals, certifying $`A_* > B_* > 0`$ at all four wavenumbers).

| $`\kappa`$ | $`A_*`$ Lower | $`A_*`$ Upper | $`B_*`$ Lower | $`B_*`$ Upper |
|---:|---:|---:|---:|---:|
| `0` | `0.485023` | `0.489852` | `0.063457` | `0.067302` |
| `0.05` | `0.483287` | `0.488102` | `0.062773` | `0.066606` |
| `0.1` | `0.478221` | `0.482993` | `0.060830` | `0.064626` |
| `0.2` | `0.459784` | `0.464396` | `0.054434` | `0.058095` |

**Table 2.** Central Double-Quadrature Coefficients, Forced Third-Component Contributions ($`F_0`$, $`F_2`$), and Axial Current $`J_X`$ (`packet_246/raw/cell.json`, $`n \in \{12, 24\}`$, $`\kappa \in \{0, 0.05, 0.1, 0.2\}`$; exact two-grid agreement to $`10^{-10}`$).

| $`n`$ | $`\kappa`$ | $`A_*`$ | $`B_*`$ | $`C`$ | DC $`F_0`$ Term in $`X`$ | 2nd-Harmonic $`F_2`$ Term in $`X`$ | Axial Current $`J_X`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12` | `0` | `0.4874373107` | `0.06537938713` | `0.4902224571` | `-0.0899360925` | `0.007618607672` | `0` |
| `12` | `0.05` | `0.48569485` | `0.06468944003` | `0.4895268635` | `-0.08895111621` | `0.00759960865` | `-0.02496880847` |
| `12` | `0.1` | `0.4806068745` | `0.06272774233` | `0.4873730936` | `-0.08611309418` | `0.007543175913` | `-0.04975185951` |
| `12` | `0.2` | `0.4620895275` | `0.05626460103` | `0.4779679415` | `-0.0762710485` | `0.0073255843` | `-0.09805806757` |
| `24` | `0` | `0.4874373107` | `0.06537938713` | `0.4902224571` | `-0.0899360925` | `0.007618607672` | `0` |
| `24` | `0.05` | `0.48569485` | `0.06468944003` | `0.4895268635` | `-0.08895111621` | `0.00759960865` | `-0.02496880847` |
| `24` | `0.1` | `0.4806068745` | `0.06272774233` | `0.4873730936` | `-0.08611309418` | `0.007543175913` | `-0.04975185951` |
| `24` | `0.2` | `0.4620895275` | `0.05626460103` | `0.4779679415` | `-0.0762710485` | `0.0073255843` | `-0.09805806757` |

**Table 3.** Independent RK4 Exchange-Cycle Integration at $`\kappa = 0.1`$ (`packet_246/raw/orbits.json`, all `32` runs across `lower` and `upper` families, depth ratio $`0.25, 0.75`$, action $`n_0 \in \{1, 2\}`$, $`\mathrm{sgn}(X_0) \in \{+1, -1\}`$, and $`256, 512`$ steps per cycle; lower transfer matches $`\mp\pi(0.1)/(4\sqrt{1.01 A_* B_*}) = \mp 0.4500951951`$ while upper transfer vanishes to RK4 truncation).

| Regime | Ratio | Action $`n_0`$ | $`\mathrm{sgn}(X_0)`$ | Steps | Period $`S`$ | Cycle Transfer | Closure Defect | $`\lvert\mathrm{norm}^2\rvert`$ Drift | $`h`$ Drift |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| lower | `0.25` | `1` | `1` | `256` | `9.792468028` | `-0.4500951947` | `1.239843281e-08` | `1.737615052e-09` | `1.312408862e-11` |
| lower | `0.25` | `1` | `1` | `512` | `9.792468028` | `-0.4500951951` | `7.74790408e-10` | `1.054474286e-10` | `4.671922571e-13` |
| lower | `0.25` | `1` | `-1` | `256` | `9.792468028` | `0.4500951947` | `1.239843281e-08` | `1.737615052e-09` | `1.312408862e-11` |
| lower | `0.25` | `1` | `-1` | `512` | `9.792468028` | `0.4500951951` | `7.74790408e-10` | `1.054474286e-10` | `4.671922571e-13` |
| lower | `0.25` | `2` | `1` | `256` | `4.896234014` | `-0.4500951947` | `2.479686561e-08` | `6.950460207e-09` | `5.249635449e-11` |
| lower | `0.25` | `2` | `1` | `512` | `4.896234014` | `-0.4500951951` | `1.549580816e-09` | `4.217897143e-10` | `1.868769028e-12` |
| lower | `0.25` | `2` | `-1` | `256` | `4.896234014` | `0.4500951947` | `2.479686561e-08` | `6.950460207e-09` | `5.249635449e-11` |
| lower | `0.25` | `2` | `-1` | `512` | `4.896234014` | `0.4500951951` | `1.549580816e-09` | `4.217897143e-10` | `1.868769028e-12` |
| lower | `0.75` | `1` | `1` | `256` | `12.79785338` | `-0.4500951906` | `7.982789109e-08` | `6.945022779e-09` | `2.403190633e-10` |
| lower | `0.75` | `1` | `1` | `512` | `12.79785338` | `-0.4500951948` | `4.976280993e-09` | `3.992518538e-10` | `1.224030599e-11` |
| lower | `0.75` | `1` | `-1` | `256` | `12.79785338` | `0.4500951906` | `7.982789109e-08` | `6.945022779e-09` | `2.403190633e-10` |
| lower | `0.75` | `1` | `-1` | `512` | `12.79785338` | `0.4500951948` | `4.976280993e-09` | `3.992518538e-10` | `1.224030599e-11` |
| lower | `0.75` | `2` | `1` | `256` | `6.398926689` | `-0.4500951906` | `1.596557822e-07` | `2.778009112e-08` | `9.61276253e-10` |
| lower | `0.75` | `2` | `1` | `512` | `6.398926689` | `-0.4500951948` | `9.952561986e-09` | `1.597007415e-09` | `4.896122396e-11` |
| lower | `0.75` | `2` | `-1` | `256` | `6.398926689` | `0.4500951906` | `1.596557822e-07` | `2.778009112e-08` | `9.61276253e-10` |
| lower | `0.75` | `2` | `-1` | `512` | `6.398926689` | `0.4500951948` | `9.952561986e-09` | `1.597007415e-09` | `4.896122396e-11` |
| upper | `0.25` | `1` | `1` | `256` | `4.004357814` | `2.888185064e-10` | `9.872877758e-09` | `3.844169427e-10` | `1.232550728e-10` |
| upper | `0.25` | `1` | `1` | `512` | `4.004357814` | `1.805377687e-11` | `6.171454181e-10` | `1.970457131e-11` | `7.555678305e-12` |
| upper | `0.25` | `1` | `-1` | `256` | `4.004357814` | `-2.888185064e-10` | `9.872877758e-09` | `3.844169427e-10` | `1.232550728e-10` |
| upper | `0.25` | `1` | `-1` | `512` | `4.004357814` | `-1.805377687e-11` | `6.171454181e-10` | `1.970457131e-11` | `7.555678305e-12` |
| upper | `0.25` | `2` | `1` | `256` | `2.002178907` | `2.888185064e-10` | `1.974575552e-08` | `1.537667771e-09` | `4.930202913e-10` |
| upper | `0.25` | `2` | `1` | `512` | `2.002178907` | `1.805377687e-11` | `1.234290836e-09` | `7.881828523e-11` | `3.022271322e-11` |
| upper | `0.25` | `2` | `-1` | `256` | `2.002178907` | `-2.888185064e-10` | `1.974575552e-08` | `1.537667771e-09` | `4.930202913e-10` |
| upper | `0.25` | `2` | `-1` | `512` | `2.002178907` | `-1.805377687e-11` | `1.234290836e-09` | `7.881828523e-11` | `3.022271322e-11` |
| upper | `0.75` | `1` | `1` | `256` | `6.443387323` | `1.033007638e-09` | `2.354312487e-08` | `1.221270307e-09` | `3.722520903e-10` |
| upper | `0.75` | `1` | `1` | `512` | `6.443387323` | `6.454318894e-11` | `1.470995121e-09` | `6.116807061e-11` | `2.267286359e-11` |
| upper | `0.75` | `1` | `-1` | `256` | `6.443387323` | `-1.033007638e-09` | `2.354312487e-08` | `1.221270307e-09` | `3.722520903e-10` |
| upper | `0.75` | `1` | `-1` | `512` | `6.443387323` | `-6.454318894e-11` | `1.470995121e-09` | `6.116807061e-11` | `2.267286359e-11` |
| upper | `0.75` | `2` | `1` | `256` | `3.221693661` | `1.033007638e-09` | `4.708624974e-08` | `4.885081228e-09` | `1.489008361e-09` |
| upper | `0.75` | `2` | `1` | `512` | `3.221693661` | `6.454318894e-11` | `2.941990242e-09` | `2.446722824e-10` | `9.069145435e-11` |
| upper | `0.75` | `2` | `-1` | `256` | `3.221693661` | `-1.033007638e-09` | `4.708624974e-08` | `4.885081228e-09` | `1.489008361e-09` |
| upper | `0.75` | `2` | `-1` | `512` | `3.221693661` | `-6.454318894e-11` | `2.941990242e-09` | `2.446722824e-10` | `9.069145435e-11` |

---

<a id="p247"></a>
## 3. Free-Polarization Instability, Normal-Pair Hyperbolicity, Blind First-Order Current, and Reversing Cycles (Package 247)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Six-Amplitude Free-Rotor Hamiltonian, Tightened Rational Sign Certification, and Universal Normal Hyperbolicity of Lower Exchange Cycles).**
*In the setting of Section 2, retain transverse torus inversion and exact zero total charge $`\mathbf{Q} = 0`$ and axial momentum $`P_z = 0`$, while **removing** both joint axial reflection symmetries $`(S_1, p \mapsto -p)`$ and $`(S_2, p \mapsto \pi - p)`$ and releasing the global rotation $`R(\tau, p) = R_0(\tau)\exp[r]_\times`$ ($`\overline{r} = 0`$).*
1. *(Exact global-rotor elimination and six-amplitude Hamiltonian.) Exact $`\mathbf{Q} = 0`$ forces $`\Omega = \mathrm{ax}(R_0^{-1}\partial_\tau R_0) = -\mathcal{I}^{-1}\mathcal{A}`$ ($`\mathcal{I} = \overline{\langle 1 - n n^{\mathsf{T}}\rangle_X}`$, $`\mathcal{A} = \overline{\langle n \times \partial_\tau n\rangle_X}`$), adding $`-\mathcal{A}^{\mathsf{T}}\mathcal{I}^{-1}\mathcal{A}/2`$ to $`L`$. Writing $`f = \sqrt{2/(I\omega)}\,\mathrm{Re}[(U e^{ip} + V e^{-ip}) e^{-i\omega\tau}]`$ ($`U, V \in \mathbb{C}^3`$, $`\lvert U\rvert^2 = \lvert V\rvert^2 = n/2`$), $`\sigma(U) = \mathrm{Im}(\bar{U} \times U)`$, and $`S_\pm = \sigma(U) \pm \sigma(V)`$ yields*

```math
R_0^{-1}(R_0)_s = -\frac{[S_+]_\times}{3 I^2} + O(\delta), \qquad \langle R_0^{-1} J\rangle_{\mathrm{fast}} = \frac{\delta^2\kappa}{3 I\omega} S_- + O(\delta^3),
```

   *and the exact slow Hamiltonian $`i\partial_s U = H_{\bar{U}}`$, $`i\partial_s V = H_{\bar{V}}`$:*

```math
H = \mathbb{E}\bigl[U_4(f) - K_4(f, f_\tau) + K_4(f, f_\zeta)\bigr] - \sum_{i, j \in \{0, 1\}} \frac{\mathbb{E}\lvert F_{ij}\rvert^2}{2 I(1 + 4 i\kappa^2 - 4 j\omega^2)} + \frac{\lvert S_+\rvert^2}{18 I^3},
```

   *where the recoil term $`+\lvert S_+\rvert^2/(18 I^3)`$ adds exactly $`+3/16`$ to the normalized uniform circular mode ($`\lvert S_+\rvert = 1`$, $`I = 2/3`$) and is absent if global rotation is artificially frozen.*
2. *(Exact four-coordinate invariant subspace and tightened rational sign certification.) By index parity, $`U_3 = V_3 = 0`$ is an exact invariant subspace of $`H`$ (while $`b_3`$ at second order remains active). Defining unit polarization vectors $`l, r \in S^2`$ of $`U, V`$ in the first two coordinates, rotating $`r' = (-r_x, -r_y, r_z)`$, and setting $`W = (l + r')/2`$, $`D = (l - r')/2`$ ($`\lvert W\rvert^2 + \lvert D\rvert^2 = 1`$, $`W \cdot D = 0`$, $`S_- = n W_y e_3`$, $`S_+ = n D_y e_3`$) yields*

```math
\frac{H}{n^2} - H_y^- = W \cdot L W + D \cdot K D, \qquad L = \mathrm{diag}(B, 0, A), \qquad K = \mathrm{diag}(c, d, e),
```

```math
W' = 4 n\bigl(L W \times W + K D \times D\bigr), \qquad D' = 4 n\bigl(L W \times D + K D \times W\bigr),
```

   *where $`(B, A, c, d, e) = (H_x^-, H_z^+, H_x^+, H_y^+, H_z^-) - H_y^-(1, 1, 1, 1, 1)`$ and the Package 246 standing-doublet sphere is the exact invariant submanifold $`D = 0, W = (Y, -X, Z)/n`$. As $`\kappa \downarrow 0`$, $`I^2(A, B, c, d, e) = (a/2 + 7 w/12,\, g/2,\, b/2,\, b/2 + 3 g/2 + 1/12,\, g/2 - w/4)`$ ($`b = a - w/3`$). Using the exact rational truncation bound $`400(2 \times 10^{-8} + 10^{-9}) + 10^{-15} + 2(2.1)^2\binom{27}{7}(0.17)^{20}/(1 - 0.17 \cdot 28/21) < 10^{-5}`$ on the inherited $`128^2`$ integer grid (`form.json`, Table 4), exact rational interval arithmetic certifies the strict sign hierarchy*

```math
A > d > B > 0, \qquad c > 0 > e
```

   *at all four wavenumbers $`\kappa \in \{0, 0.05, 0.1, 0.2\}`$ (and for all sufficiently small $`\kappa > 0`$ by continuity).*
3. *(Strict normal hyperbolicity of every lower exchange cycle.) Along any lower exchange cycle ($`D = 0`$, $`W = (x, y, z)`$, $`h = B x^2 + A z^2 \in (0, B)`$, $`y`$ of constant sign), linearizing in $`D = (u, v, w)`$ with $`v = -(x u + z w)/y`$ yields*

```math
\frac{1}{4 n}\binom{u}{w}' = \frac{1}{y}\begin{pmatrix} (A - d) x z & (A - d) z^2 - e y^2 \\ c y^2 + (d - B) x^2 & (d - B) x z \end{pmatrix}\binom{u}{w}.
```

   *Under the constant sign change $`w \mapsto \mathrm{sgn}(y) w`$, both off-diagonal entries are strictly positive throughout the entire period, while the trace equals $`y'/y`$ (hence unit monodromy determinant). Therefore the period $`S`$ monodromy matrix is entrywise strictly positive with real distinct eigenvalues $`\Lambda_+ > 1 > \Lambda_+^{-1} > 0`$ satisfying the universal analytical lower bound*

```math
\log\Lambda_+ \ge 4 n\int_0^S \frac{\sqrt{\bigl[(A - d) z^2 - e y^2\bigr]\bigl[c y^2 + (d - B) x^2\bigr]}}{\lvert y\rvert}\,ds \ge \frac{2\pi\sqrt{-c e}}{\sqrt{A B}} > 0.
```

   *Because $`U_3 = V_3 = 0`$ is invariant, this linear instability persists in the full six-amplitude system (and is not removed by releasing $`U_3, V_3`$).*

**Theorem 3.2 (Blind First-Order Protection of Angle-Counted Current, Competing Reversing Sphere, Small $`h`$ Reversal Perturbations, and Sequential Full-PDE Lift).**
*Under the sign hierarchy $`A > d > B > 0, c > 0 > e`$ of Theorem 3.1:*
1. *(Blind first-order protection of one-cycle flux.) While $`b_0 = B x^2 + A z^2 > 0`$, the polarization angle $`\theta = \arg(\sqrt{A}\,z + i\sqrt{B}\,x)`$ obeys the exact identity*

```math
\theta' = 4 n\sqrt{A B}\!\left[-y + \frac{z(d - e) D_y D_z - x(c - d) D_x D_y}{b_0}\right].
```

   *Hence across one angle-counted cycle $`\Delta\theta = \pm 2\pi`$, the axial flux along $`e_3`$ is*

```math
\int J_3\,ds = -\frac{\kappa\Delta\theta}{12 I\omega\sqrt{A B}} + \frac{\kappa n}{3 I\omega}\int \frac{z(d - e) D_y D_z - x(c - d) D_x D_y}{b_0}\,ds,
```

   *whose deviation from the Package 246 value is strictly $`O(\sup\lvert D\rvert^2 / h_{\min})`$ — **vanishing at first order** in $`D`$ (and remaining second order even when $`U_3, V_3`$ are opened, since third-component coupling enters the first two equations quadratically and transverse $`R_0`$ rotations affect the $`e_3`$-projection quadratically). Thus the polarization-mismatch norm $`\lvert D\rvert = \sqrt{(1 - l \cdot r')/2}`$ (invariant under phase shifts, axial translations, and global rotations) grows exponentially at first order in the perturbation (rate $`\Lambda_+ > 1`$ per cycle) before the $`O(\lvert D\rvert^2)`$ one-cycle flux moves.*
2. *(Competing reversing sphere, exact heteroclinic, and equal-budget zero-net-flux cycles.) The sphere $`W = (0, y, 0), D = (u, 0, w)`$ ($`y^2 + u^2 + w^2 = 1`$, $`h = c u^2 + e w^2`$) is exactly invariant under $`y' = 4 n(e - c) u w`$, $`u' = -4 n e w y`$, $`w' = 4 n c u y`$. At $`h = 0`$, the explicit heteroclinic*

```math
y = -\tanh\bigl(\nu(s - s_*)\bigr), \qquad u = \sqrt{\frac{-e}{c - e}}\,\mathrm{sech}\bigl(\nu(s - s_*)\bigr), \qquad w = \sqrt{\frac{c}{c - e}}\,\mathrm{sech}\bigl(\nu(s - s_*)\bigr), \qquad \nu = 4 n\sqrt{-c e},
```

   *drives the axial current smoothly through zero to the opposite sign while the global rotation axis stays parallel to $`e_3`$. For every $`0 < h < \min(c, B)`$, the ellipse $`c y^2 + (c - e) w^2 = c - h`$ yields a periodic reversing cycle with identical $`(n, H, \mathbf{P} = 0, \mathbf{Q} = 0)`$ to a lower Package 246 cycle, exact `artanh` flux antiderivative*

```math
\frac{d}{ds}\,\mathrm{artanh}\!\left(\sqrt{\frac{-e}{c}}\,\frac{w}{u}\right) = 4 n\sqrt{-c e}\,y \implies Q_{>0, 3}(s) = \frac{\kappa}{12 I\omega\sqrt{-c e}}\,\mathrm{artanh}\!\left(\sqrt{\frac{-e}{c}}\,\frac{w(s)}{u(s)}\right),
```

   *non-zero quarter-cycle peak (with $`R_{\max} = \sqrt{(-e)(c - h)/[c(h - e)]}`$, matching the half-space charge transfer in an open-strip causal window before edge contact while axial momentum impulse grows monotonically as $`P_{>0}/\lambda = \kappa^2 n s/\omega`$), and **exact zero** net flux over one full period.*
3. *(Arbitrarily close reversing perturbations of small $`h`$ cycles and sequential full-PDE lift.) Parameterizing the period $`S(h)`$ Poincaré map near $`y = 1`$ by $`\sqrt{h}`$, the uniform normal hyperbolicity of Theorem 3.1(3) yields a continuous one-dimensional local unstable curve depending continuously on $`\sqrt{h}`$ down to $`h = 0`$, where it coincides with the explicit heteroclinic reaching $`y < -1/2`$. Hence for every sufficiently small $`h > 0`$, arbitrarily small perturbations (preserving $`H`$) exist in the reduction that eventually reverse current sign through zero. In the sequential limit **first** $`\lambda \to 0`$ at fixed $`\delta`$, **then** $`\delta \to 0`$ on any fixed slow horizon $`0 \le s \le S_0`$ ($`0 < \kappa < 1/4, \omega/\kappa \notin \mathbb{Z}`$), removing the global rotation $`R_0`$ in the zero-mean angular normal-coordinate slice preserves smoothness without derivative loss ($`P(M - B^* \mathcal{I}^{-1} B) P(y_{\tau\tau} - y_{\zeta\zeta}) - P B^* \mathcal{I}^{-1} B y_{\zeta\zeta}`$), non-resonant elimination again achieves $`O(\delta^5)`$ defect, and exact $`\mathbf{P} = \mathbf{Q} = 0`$ (plus equal full energy via $`n`$-tuning) is restored by a $`4 \times 4`$ invertible Gram correction at $`t = 0`$ alone. (Scope: does not establish exact finite $`\alpha`$ Floquet multipliers or uniform reversal across all $`h`$ and arbitrarily many cycles at fixed $`(\alpha, \delta)`$.)*

### Tier II — Primary-JSON Verified Certificates (Tables 4–7)

**Table 4.** Tightened Certified Outward-Rounded Rational Intervals for the Five Free-Polarization Coefficients $`(A, B, c, d, e)`$ (`packet_247/raw/form.json`, inherited $`128^2`$ integer grid with exact rational truncation budget $`< 10^{-5}`$ per sum; all lower endpoints floored and upper endpoints ceiled at 6 decimals, certifying $`A > d > B > 0`$ and $`c > 0 > e`$ at every row).

| $`\kappa`$ | $`A`$ | $`B`$ | $`c`$ | $`d`$ | $`e`$ |
|---:|---|---|---|---|---|
| `0` | `[0.486621, 0.488254]` | `[0.064727, 0.066032]` | `[0.001601, 0.003969]` | `[0.385683, 0.387164]` | `[-0.096946, -0.095397]` |
| `0.05` | `[0.484881, 0.486509]` | `[0.064039, 0.065340]` | `[0.001751, 0.004111]` | `[0.384815, 0.386291]` | `[-0.096550, -0.095007]` |
| `0.1` | `[0.479800, 0.481413]` | `[0.062084, 0.063372]` | `[0.002200, 0.004535]` | `[0.382329, 0.383790]` | `[-0.095371, -0.093847]` |
| `0.2` | `[0.461311, 0.462869]` | `[0.055644, 0.056885]` | `[0.003975, 0.006220]` | `[0.373887, 0.375296]` | `[-0.090781, -0.089325]` |

**Table 5.** Central Double-Quadrature Six-Polarization Coefficients and Analytical Monodromy Lower Bound $`\Lambda_{\min} = \exp(2\pi\sqrt{-c e / (A B)})`$ (`packet_247/raw/form.json`, $`N \in \{12, 24\}`$, $`\kappa \in \{0, 0.05, 0.1, 0.2\}`$).

| $`N`$ | $`\kappa`$ | $`A`$ | $`B`$ | $`c`$ | $`d`$ | $`e`$ | Analytical Lower Bound $`\Lambda_{\min}`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12` | `0` | `0.4874373107` | `0.06537938713` | `0.002785146447` | `0.3864233078` | `-0.09617133428` | `1.778966156` |
| `12` | `0.05` | `0.48569485` | `0.06468944003` | `0.002931011875` | `0.3855531444` | `-0.09577869458` | `1.811065802` |
| `12` | `0.1` | `0.4806068745` | `0.06272774233` | `0.003367629389` | `0.3830595047` | `-0.0946090842` | `1.9077552` |
| `12` | `0.2` | `0.4620895275` | `0.05626460103` | `0.005097508826` | `0.3745917005` | `-0.09005295341` | `2.304551219` |
| `24` | `0` | `0.4874373107` | `0.06537938713` | `0.002785146447` | `0.3864233078` | `-0.09617133428` | `1.778966156` |
| `24` | `0.05` | `0.48569485` | `0.06468944003` | `0.002931011875` | `0.3855531444` | `-0.09577869458` | `1.811065802` |
| `24` | `0.1` | `0.4806068745` | `0.06272774233` | `0.003367629389` | `0.3830595047` | `-0.0946090842` | `1.9077552` |
| `24` | `0.2` | `0.4620895275` | `0.05626460103` | `0.005097508826` | `0.3745917005` | `-0.09005295341` | `2.304551219` |

**Table 6.** Normal-Pair Monodromy Growth Along Lower Exchange Cycles (`packet_247/raw/normal.json`, all `24` runs at $`n = 1`$, $`\kappa \in \{0, 0.1\}`$, $`h/B \in \{0.001, 0.25, 0.75\}`$, $`N \in \{256, 512\}`$; `free` denotes exact zero-charge global-rotor coupling including $`+3/16`$ in $`d`$, while `fixed` is the artificial control removing $`3/16`$).

| $`\kappa`$ | $`h/B`$ | Rotor | Steps $`N`$ | Period $`S`$ | Cycle Flux | Trace $`T`$ | $`\det - 1`$ | Growth Multiplier $`\Lambda_+`$ |
|---:|---:|---|---:|---:|---:|---:|---:|---:|
| `0` | `0.001` | free | `256` | `8.801633014` | `0` | `2.361363281` | `-2.493560913e-13` | `1.808383111` |
| `0` | `0.001` | free | `512` | `8.801633014` | `0` | `2.361363281` | `-9.880984919e-15` | `1.808383111` |
| `0` | `0.25` | free | `256` | `9.526683964` | `0` | `12.63936466` | `-1.600994892e-10` | `12.55974521` |
| `0` | `0.25` | free | `512` | `9.526683964` | `0` | `12.63936466` | `-5.286437954e-12` | `12.55974521` |
| `0` | `0.75` | free | `256` | `12.45832934` | `0` | `576.0631192` | `2.049011528e-06` | `576.0613833` |
| `0` | `0.75` | free | `512` | `12.45832934` | `0` | `576.0632181` | `1.281732693e-07` | `576.0614821` |
| `0` | `0.001` | fixed | `256` | `8.801633014` | `0` | `2.349576502` | `-9.980904991e-14` | `1.791333006` |
| `0` | `0.001` | fixed | `512` | `8.801633014` | `0` | `2.349576502` | `-4.996003611e-15` | `1.791333006` |
| `0` | `0.25` | fixed | `256` | `9.526683964` | `0` | `5.695796813` | `-1.774580483e-10` | `5.514455238` |
| `0` | `0.25` | fixed | `512` | `9.526683964` | `0` | `5.69579681` | `-1.003641614e-11` | `5.514455235` |
| `0` | `0.75` | fixed | `256` | `12.45832934` | `0` | `67.34584117` | `4.621210792e-08` | `67.33098917` |
| `0` | `0.75` | fixed | `512` | `12.45832934` | `0` | `67.34584207` | `3.011336958e-09` | `67.33099007` |
| `0.1` | `0.001` | free | `256` | `9.049359755` | `-0.4500951951` | `2.45326607` | `-2.839950497e-13` | `1.937005192` |
| `0.1` | `0.001` | free | `512` | `9.049359755` | `-0.4500951951` | `2.45326607` | `-1.598721155e-14` | `1.937005192` |
| `0.1` | `0.25` | free | `256` | `9.792468028` | `-0.4500951951` | `13.40892534` | `-1.285940243e-10` | `13.33392869` |
| `0.1` | `0.25` | free | `512` | `9.792468028` | `-0.4500951951` | `13.40892534` | `-2.899014362e-12` | `13.33392869` |
| `0.1` | `0.75` | free | `256` | `12.79785338` | `-0.4500951951` | `641.0193953` | `2.336368198e-06` | `641.0178353` |
| `0.1` | `0.75` | free | `512` | `12.79785338` | `-0.4500951951` | `641.0195135` | `1.459848136e-07` | `641.0179535` |
| `0.1` | `0.001` | fixed | `256` | `9.049359755` | `-0.4500951951` | `2.440846048` | `-1.169064845e-13` | `1.920017448` |
| `0.1` | `0.001` | fixed | `512` | `9.049359755` | `-0.4500951951` | `2.440846048` | `-5.551115123e-15` | `1.920017448` |
| `0.1` | `0.25` | fixed | `256` | `9.792468028` | `-0.4500951951` | `5.969840604` | `-1.869606692e-10` | `5.797347938` |
| `0.1` | `0.25` | fixed | `512` | `9.792468028` | `-0.4500951951` | `5.969840601` | `-1.055333598e-11` | `5.797347935` |
| `0.1` | `0.75` | fixed | `256` | `12.79785338` | `-0.4500951951` | `72.17683912` | `5.171523298e-08` | `72.1629816` |
| `0.1` | `0.75` | fixed | `512` | `12.79785338` | `-0.4500951951` | `72.17684017` | `3.36103767e-09` | `72.16298265` |

**Table 7.** Competing Reversing-Sphere Cycles and Quarter-Cycle Flux Peaks at $`\kappa = 0.1`$ (`packet_247/raw/switch.json`, all `8` runs across $`h/c \in \{0.25, 0.75\}`$, $`n \in \{1, 2\}`$, $`N \in \{256, 512\}`$; quarter-cycle peak agrees with the exact `artanh` antiderivative while half- and full-cycle fluxes vanish to RK4 truncation).

| $`h/c`$ | $`n`$ | Steps $`N`$ | Period $`T`$ | Quarter-Cycle Flux | Half-Cycle Flux | Full-Cycle Flux | Max Drift |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.25` | `1` | `256` | `119.6299416` | `0.9071526829` | `1.621835886e-08` | `-3.218319411e-08` | `5.158065808e-09` |
| `0.25` | `1` | `512` | `119.6299416` | `0.9071526856` | `1.004327838e-09` | `-2.000744324e-09` | `3.138235227e-10` |
| `0.75` | `1` | `256` | `93.01218193` | `0.3767144877` | `3.178012107e-09` | `-6.331564856e-09` | `1.877364042e-09` |
| `0.75` | `1` | `512` | `93.01218193` | `0.376714488` | `1.981847351e-10` | `-3.95605282e-10` | `1.154258911e-10` |
| `0.25` | `2` | `256` | `59.81497081` | `0.9071526829` | `1.621835886e-08` | `-3.218319411e-08` | `5.158065808e-09` |
| `0.25` | `2` | `512` | `59.81497081` | `0.9071526856` | `1.004327838e-09` | `-2.000744324e-09` | `3.138235227e-10` |
| `0.75` | `2` | `256` | `46.50609096` | `0.3767144877` | `3.178012107e-09` | `-6.331564856e-09` | `1.877364042e-09` |
| `0.75` | `2` | `512` | `46.50609096` | `0.376714488` | `1.981847351e-10` | `-3.95605282e-10` | `1.154258911e-10` |

---

<a id="p248"></a>
## 4. Single-Field 3D Isotropic-Stress Rotating Family, Shear and Band Probes, and Complete Large-Cover Instability (Package 248)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Local Isotropy Obstruction, Exact Single-Field 3D Rotating Cubic-Torus Family, Exact Zero-Trace Curve, and Root-Deficit Identity).**
*Consider the unmodified determinantal $`S^2`$ action on flat Minkowski spacetime ($`g = (1 + 2\alpha)^{-1} \in (0, 1]`$, $`\alpha \ge 0`$) with tangent-plane matrices $`G = I + \sum_i B_i B_i^{\mathsf{T}} - U U^{\mathsf{T}}`$, $`D = \det G > 0`$, $`K = 2 D F'_\alpha(D) G^{-1}`$, $`E = U^{\mathsf{T}} K U - \mathcal{L}_\alpha`$, $`P_i = -U^{\mathsf{T}} K B_i`$, $`T_{ij} = \mathcal{L}_\alpha\delta_{ij} + B_i^{\mathsf{T}} K B_j`$, and $`X = \mathrm{tr}(G - I)`$, $`Y = \det(G - I)`$ ($`D = 1 + X + Y`$).*
1. *(Pointwise and fixed-kernel isotropy obstructions, and exact stress-trace identity.) Because $`\mathrm{rank}(B^{\mathsf{T}} K B) \le 2`$ on the two-dimensional tangent plane $`T_N S^2`$, pointwise spatial isotropy $`T_{ij} = p\,\delta_{ij}`$ in three spatial dimensions forces $`B_i \equiv 0`$. More generally, if $`\nabla N`$ shares any fixed spatial kernel direction over the averaging domain, isotropic spatial averaging forces $`\nabla N \equiv 0`$; non-trivial isotropic stress requires a spatially rotating gradient kernel. Pointwise, the stress-energy trace obeys the exact algebraic identity*

```math
\Theta = \sum_{i = 1}^3 T_{ii} - E = 4\mathcal{L}_\alpha + 2 F'_\alpha(D)(X + 2 Y) = g\!\left[4 - 3\sqrt{D} + \frac{Y - 1}{\sqrt{D}} - 2\alpha X\right].
```

2. *(Exact analytical 3D rotating cubic-torus family with isotropic cell-averaged stress and pointwise zero momentum.) Fix any spatial wavenumber $`K_0 > 0`$ ($`b = K_0^2`$, $`y = K_0 x \in (\mathbb{R}/2\pi\mathbb{Z})^3`$) and set*

```math
N(t, x) = \bigl(r(y)\cos\Omega t,\; r(y)\sin\Omega t,\; \sqrt{1 - r(y)^2}\bigr), \qquad m = \Omega^2, \qquad D = (1 - m r^2)\!\left(1 + \frac{b\lvert\nabla r\rvert^2}{1 - r^2}\right).
```

   *In the co-rotating disk coordinates $`v = (r, s)`$, stationary solutions are critical points of the exact reduced static functional $`\mathcal{U}(v) = \langle F_\alpha(D) - F_\alpha(1)\rangle`$ ($`D = 1 - m\rho + b\lvert\nabla v\rvert^2 + [b(1 - m)\lvert v \cdot \nabla v\rvert^2 + b^2\sum_{i < j}(\partial_i r\partial_j s - \partial_j r\partial_i s)^2]/(1 - \rho)`$, $`\rho = \lvert v\rvert^2`$), which is even in $`s`$. On the invariant cubic subspace of reflection/permutation-even functions obeying $`r(y + \pi(1, 1, 1)) = -r(y)`$, $`-b\Delta - m`$ at $`m = b`$ has the simple kernel $`\phi = \cos y_1 + \cos y_2 + \cos y_3`$ ($`n = \langle\phi^2\rangle = 3/2`$). By the implicit function theorem on $`H^j \to H^{j - 2}`$ ($`j \ge 6`$), an exact smooth analytical solution branch $`r = \epsilon\phi + w(\epsilon)`$ ($`w = O(\epsilon^3) \perp \phi`$) exists for all sufficiently small $`\epsilon > 0`$ with*

```math
m = b + \mu\epsilon^2 + O(\epsilon^4), \qquad \mu = \frac{4 C}{n} = \frac{5 b - (5 + 3 g) b^2}{2}, \qquad C = \frac{15 b - (15 + 9 g) b^2}{16}.
```

   *At regular points ($`r\nabla r \neq 0`$), the spacetime map has rank $`2`$ while the spatial map has rank $`1`$ with rotating gradient direction; pointwise momentum vanishes identically ($`P \equiv 0`$), cell-averaged stress is **strictly isotropic** ($`\langle T\rangle = p\,I_3`$) at every instant, the Hopf index and primary fluxes vanish (image inside a polar cap), and the axial internal charge density $`\langle 2 F'_\alpha(D)\Omega r^2(1 + b\lvert\nabla r\rvert^2/(1 - r^2))\rangle`$ is strictly **non-zero**.*
3. *(Exact zero-trace curve and positive root-deficit identity.) Scaling derivatives gives $`\langle E\rangle = b n\epsilon^2 + O(\epsilon^4)`$ and*

```math
3 p - \langle E\rangle = \frac{30 b - (60 + 36 g) b^2}{16}\,\epsilon^4 + O(\epsilon^6), \qquad b_{\mathrm{tr}}(\epsilon) = \frac{5}{10 + 6 g} + O(\epsilon^2),
```

   *realizing positive, zero, and negative average stress trace along one smooth branch. Subtracting $`\Theta`$ from $`-2(\sqrt{D} - 1)`$ yields the exact pointwise identity $`-2(\sqrt{D} - 1) - \Theta = 2 F'_\alpha(D)(\sqrt{G_{11}} - \sqrt{G_{22}})^2 \ge 0`$; on the exact zero-trace curve $`b = b_{\mathrm{tr}}(\epsilon)`$, the cell-averaged root deficit is strictly positive:*

```math
1 - \langle\sqrt{D}\rangle = \frac{3}{2}\,b_{\mathrm{tr}}(0)^2\epsilon^4 + O(\epsilon^6) > 0,
```

   *with regions of both signs of $`D - 1`$ present at every small $`\epsilon > 0`$ (so average $`3 p = \langle E\rangle`$ does not equate local characteristic cones to lightcones).*

**Theorem 4.2 (Edge Acoustic Shear Channels and Area-to-Stress Readout, Complete Large-Cover Spectral Instability Including Exact Double-Degeneracy Sixth-Order Resolution, and Oblique Circular Band Probes).**
*Consider the exact linearized Bloch pencil $`\mathcal{P}(q, \nu) = H(q) - i\nu G(q) - \nu^2 C`$ ($`C = I + O(\epsilon^2) > 0`$, $`G = 2\Omega J + O(\epsilon^2)`$) on the rotating branch of Theorem 4.1 for fixed $`b > 0, \alpha \ge 0, \Omega > 0`$ and sufficiently small $`\epsilon > 0`$.*
1. *(First-shell Schur reduction and edge acoustic shear channels.) Reducing the complement of the first Fourier shell $`\{\cos y_i, \sin y_i\}`$ (spectral gap $`b`$ at $`q = \nu = \epsilon = 0`$) gives leading $`O(\epsilon^2)`$ static Hessian eigenvalues $`0, D_a = b(b - 1), 2\mu`$ in the first component (sines, zero-sum cosines, total cosine) and $`D_s = b[(4 + 2 g) b - 3], D_p = \frac{3}{2} b[(3 + g) b - 2], 0`$ in the second component. Along a cube edge $`q = (q_1, 0, 0)`$, the two odd-transverse shear sectors ($`j = 2, 3`$, shift $`t_j = \sin y_j + O(\epsilon^2)`$) obey $`S q_1^2 - R\nu^2 + O_\epsilon((\lvert q_1\rvert + \lvert\nu\rvert)^4) = 0`$ with $`S = 1 + O(\epsilon^2)`$ and $`R = 4 b/(\epsilon^2 D_s)(1 + O(\epsilon^2))`$. Thus for $`b > b_s = 3/(4 + 2 g)`$, two independent acoustic shear branches propagate at*

```math
\nu = \left(\frac{\epsilon}{2}\sqrt{(4 + 2 g) b - 3} + O(\epsilon^3)\right) q_1 + O_\epsilon(q_1^3),
```

   *carrying orthogonal frame-free cell-averaged stress perturbations $`\delta\langle T_{1 l}\rangle_q = -i q_1\epsilon K_0(\delta_{jl}/2 + O(\epsilon^2)) + o_\epsilon(q_1)`$ ($`l = 2, 3`$) and second-order oriented-area response $`\delta\overline{\mathcal{F}}_{tj} = \frac{\epsilon q_1^2}{4}(1 + O(\epsilon^2)) + o_\epsilon(q_1^2)`$ obeying exact momentum balance and universal $`D_s`$-independent area-to-stress ratio (for $`\Omega > 0`$):*

```math
\nu\,\delta\bar{P}_j = q_1\,\delta\bar{T}_{1 j}, \qquad \lim_{q_1 \to 0}\frac{\delta\overline{\mathcal{F}}_{tj}}{i q_1\,\delta\bar{T}_{1 j}} = \frac{1 + O(\epsilon^2)}{2 K_0}.
```

   *(Reversing background rotation flips the sign of $`\delta\overline{\mathcal{F}}_{tj}`$ while preserving $`\delta\bar{T}_{1 j}`$; along the body diagonal $`q = \lvert q\rvert(1, 1, 1)/\sqrt{3}`$, $`\lim_{\lvert q\rvert \to 0} \nu^2/\lvert q\rvert^2 = -D_s/(3 D_a) + O(\epsilon^2)`$, already turning negative for $`b > 1`$, proving that isotropic mean stress does not imply isotropic wave transport.)*
2. *(Complete large-cover spectral instability obstruction at every fixed $`b > 0, \alpha \ge 0`$.) For every fixed $`b > 0`$ and $`\alpha \ge 0`$, the small $`\epsilon`$ rotating branch is spectrally unstable on sufficiently large periodic covers (compatible with zero first variation of all global conservation laws):*
   - *For $`b < b_s`$ (which strictly contains the exact zero-trace curve $`b_{\mathrm{tr}}(0) = 5/(10 + 6 g) < 3/(4 + 2 g)`$ for all $`g \in (0, 1]`$), $`D_s < 0`$ gives exponential edge-shear growth.*
   - *For $`b > b_s`$ (including $`b = 1`$), $`D_p > 0`$ and the jointly scaled diagonal Bloch mode $`q = \epsilon^2\ell(1, 1, 1)/(2 K_0)`$, $`\nu = \epsilon^2 w`$ reduces in the standard permutation representation to $`H_1 = \bigl(\begin{smallmatrix} D_a & -i\ell \\ i\ell & 0 \end{smallmatrix}\bigr)`$, $`H_2 = \bigl(\begin{smallmatrix} D_p & -i\ell \\ i\ell & D_s \end{smallmatrix}\bigr)`$, where $`4 b w^2`$ equals the eigenvalues of $`H_2 H_1`$; for every $`0 < \ell^2 < D_p D_s`$,*

```math
\det(H_2 H_1) = -\ell^2(D_p D_s - \ell^2) < 0,
```

*giving a simple negative root $`w^2 < 0`$ (growth rate $`O(\epsilon^2)`$) that persists analytically to rational large-cover phases (missed by any scan keeping $`\lvert q\rvert`$ bounded below independently of $`\epsilon`$).*
   - *For $`b = b_s`$ with $`g < 1`$, $`D_a D_p < 0`$ already gives $`\nu^2 = \epsilon^4 D_a D_p/(4 b) + O(\epsilon^6) < 0`$ at $`q = 0`$ in the cosine-difference sector.*
   - *At the double degeneracy $`g = 1, b = 1/2`$ ($`\alpha = 0`$, where $`D_s = D_p = 0`$ simultaneously), eliminating the full complement of the first shell at sixth order ($`W_6 = \langle U_6\rangle - \sum_{\lvert k\rvert^2 \neq 1} d_k \cdot d_{-k}/(\lvert k\rvert^2 - 1)`$, exact rational convolution `special.json`, Table 9) yields*

```math
\mu = \frac{1}{4}, \qquad \lambda_4 = \frac{127}{128}, \qquad D^{(4)}_{\sin} = -\frac{17}{32}, \qquad D^{(4)}_{\cos_1 - \cos_2} = -\frac{9}{16}, \qquad D^{(4)}_\phi = 0,
```

*giving $`\lim_{q_1 \to 0}\nu^2/q_1^2 = -\frac{17}{64}\epsilon^4 + O(\epsilon^6) < 0`$ along the cube edge. (Scope: holds for every fixed $`(b, \alpha)`$ as $`\epsilon \downarrow 0`$; neither uniform behavior along specially tuned curves approaching the double degeneracy nor arbitrary spatial-rank $`2`$ volume fields is ruled out.)*
3. *(Two oblique circular band-probe channels even at exact zero mean trace.) In the opposite limit order — fixing a compact oblique momentum band $`0 < k = \lvert q\rvert < K_0/20`$ bounded away from the six coordinate axes and taking **first** $`\epsilon \to 0`$ — the two simple co-rotating roots $`\nu_s = s\Omega + k`$ ($`s = \pm 1`$) are uniformly separated from all other cell harmonics and continue smoothly as real Bloch waves on every branch (including exact $`3 p = \langle E\rangle`$):*

```math
\omega_s = \nu_s - s\Omega = k + \epsilon^2\!\left(\frac{s K_0 n_0}{2} - \frac{(1 + g) b k}{2}\right) + O(\epsilon^4), \qquad \nabla_q\nu_s = \widehat{q}\!\left(1 - \frac{(1 + g) b\epsilon^2}{2}\right) + O(\epsilon^4).
```

   *Both circular polarizations share the same leading subluminal group speed while splitting in phase; by half-period shift parity $`y \mapsto y + \pi(1, 1, 1)`$, their zero-cell-harmonic linearized stress and oriented-area readouts vanish identically, whereas the transverse internal Noether current $`e_3 \times \partial_t\delta N`$ distinguishes both circular polarizations (with finite-time full-PDE approximation $`O_T(\delta^2)`$ on any fixed interval $`T`$, without claiming infinite-time nonlinear survival).*

### Tier II — Primary-JSON Verified Certificates (Tables 8–11)

**Table 8.** Single-Field 3D Cubic-Torus Branch Quadratures, Residual Controls, Stress Trace, and Hessian Shifts at $`\epsilon = 0.005`$ (`packet_248/raw/cell.json`, `16` rows across $`N \in \{8, 12\}`$, $`\alpha \in \{0, 0.5\}`$, $`b \in \{0.25, 1, 2, b_{\mathrm{tr}}(0)\}`$; `Omitted Control` removes $`g b^2 H_\phi\phi/2`$ from the cubic force and degrades residual by $`> 10^3`$, verifying the $`O(\epsilon^5)`$ corrected residual).

| $`N`$ | $`\alpha`$ | $`b`$ | $`\min D`$ | Initial Residual | Corrected Residual | Omitted Control | $`\Theta/\epsilon^4`$ | $`D_s`$ | $`D_p`$ | Shear Coeff. |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `8` | `0` | `0.25` | `0.99994375` | `8.1903809e-08` | `4.7698762e-12` | `1.288206e-08` | `0.093734731` | `-0.37499145` | `-0.3749937` | `0.50001094` |
| `8` | `0` | `1` | `0.99977501` | `1.0825724e-07` | `1.6337463e-11` | `2.0609704e-07` | `-4.1252122` | `3.0000172` | `3.0000047` | `0.49999688` |
| `8` | `0` | `2` | `0.99955003` | `6.3121698e-07` | `2.0403399e-10` | `8.2440603e-07` | `-20.251395` | `17.999847` | `17.999703` | `0.49997813` |
| `8` | `0` | `0.3125` | `0.99992969` | `9.5848816e-08` | `5.3606759e-12` | `2.0127695e-08` | `-2.0607276e-05` | `-0.35155172` | `-0.3515542` | `0.50000977` |
| `8` | `0.5` | `0.25` | `0.99994375` | `7.9564167e-08` | `4.5041562e-12` | `6.4406082e-09` | `0.16404801` | `-0.43749189` | `-0.42186866` | `0.50001133` |
| `8` | `0.5` | `1` | `0.99977501` | `5.4128111e-08` | `5.6346807e-12` | `1.030507e-07` | `-3.0001778` | `2.0000316` | `2.2500258` | `0.49999844` |
| `8` | `0.5` | `2` | `0.99955001` | `7.0159334e-07` | `2.0235877e-10` | `4.1231079e-07` | `-15.75112` | `14.000019` | `14.999897` | `0.49998125` |
| `8` | `0.5` | `0.38461538` | `0.99991346` | `1.0301424e-07` | `5.4051518e-12` | `1.5243132e-08` | `-2.6775972e-05` | `-0.41418837` | `-0.37720774` | `0.50000901` |
| `12` | `0` | `0.25` | `0.99994375` | `8.1903882e-08` | `4.8140734e-12` | `1.2882074e-08` | `0.093734912` | `-0.37499145` | `-0.3749937` | `0.50001094` |
| `12` | `0` | `1` | `0.99977501` | `1.0825825e-07` | `1.6294074e-11` | `2.0609721e-07` | `-4.125212` | `3.0000172` | `3.0000047` | `0.49999688` |
| `12` | `0` | `2` | `0.99955003` | `6.3121779e-07` | `2.0414534e-10` | `8.2440675e-07` | `-20.251395` | `17.999847` | `17.999703` | `0.49997813` |
| `12` | `0` | `0.3125` | `0.99992969` | `9.5848915e-08` | `5.4072413e-12` | `2.0127714e-08` | `-2.0644394e-05` | `-0.35155172` | `-0.3515542` | `0.50000977` |
| `12` | `0.5` | `0.25` | `0.99994375` | `7.9564223e-08` | `4.5262145e-12` | `6.4406097e-09` | `0.16404798` | `-0.43749189` | `-0.42186866` | `0.50001133` |
| `12` | `0.5` | `1` | `0.99977501` | `5.4128619e-08` | `5.7569683e-12` | `1.0305068e-07` | `-3.0001778` | `2.0000316` | `2.2500258` | `0.49999844` |
| `12` | `0.5` | `2` | `0.99955001` | `7.0159334e-07` | `2.022754e-10` | `4.1231075e-07` | `-15.751121` | `14.000019` | `14.999897` | `0.49998125` |
| `12` | `0.5` | `0.38461538` | `0.99991346` | `1.0301433e-07` | `5.4164757e-12` | `1.5243131e-08` | `-2.6656536e-05` | `-0.41418837` | `-0.37720774` | `0.50000901` |

**Table 9.** Exact Rational Sixth-Order Convolution at the Double Degeneracy $`\alpha = 0, g = 1, b = 1/2`$ (`packet_248/raw/special.json`, all `3` probes; exact zero lift on global `phase` certifies frequency renormalization $`\lambda_4 = 127/128`$, while negative fourth-order lifts prove edge-shear instability $`-17\epsilon^4/64`$).

| Probe | Bilinear Norm | $`\mu`$ | $`\lambda_4`$ | 2nd-Order Lift | 4th-Order Lift |
|---|---:|---:|---:|---:|---:|
| sin | `-1/2` | `1/4` | `127/128` | `0` | `-17/32` |
| difference | `1` | `1/4` | `127/128` | `0` | `-9/16` |
| phase | `3/2` | `1/4` | `127/128` | `0` | `0` |

**Table 10.** Direct Oblique Circular Band-Probe Coupling Coefficients at $`k/K_0 = 1/25`$ (`packet_248/raw/probe.json`, `16` rows at positive background orientation across $`N \in \{8, 12\}`$, $`\alpha \in \{0, 0.5\}`$, $`b \in \{0.25, 1, 2, b_{\mathrm{tr}}(0)\}`$, Richardson-extrapolated from the two smallest amplitudes along $`(1, 1, 1)`$ and $`(1, 2, 3)`$ for $`s = \pm 1`$; exact match to $`(-s\cdot 1.5 b/25 + (1 + g) b^2/625)/2`$).

| $`N`$ | $`\alpha`$ | $`b`$ | $`(1,1,1)`$ $`s = +1`$ | $`(1,1,1)`$ $`s = -1`$ | $`(1,2,3)`$ $`s = +1`$ | $`(1,2,3)`$ $`s = -1`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `8` | `0` | `0.25` | `-0.007399989` | `0.0076000098` | `-0.007399989` | `0.0076000098` |
| `8` | `0` | `1` | `-0.028399988` | `0.031600006` | `-0.028399988` | `0.031600006` |
| `8` | `0` | `2` | `-0.053600084` | `0.066399901` | `-0.053600084` | `0.066399901` |
| `8` | `0` | `0.3125` | `-0.0092187371` | `0.0095312615` | `-0.0092187371` | `0.0095312615` |
| `8` | `0.5` | `0.25` | `-0.0074249889` | `0.00757501` | `-0.0074249889` | `0.00757501` |
| `8` | `0.5` | `1` | `-0.028799984` | `0.031200012` | `-0.028799984` | `0.031200012` |
| `8` | `0.5` | `2` | `-0.055200055` | `0.064799939` | `-0.055200055` | `0.064799939` |
| `8` | `0.5` | `0.38461538` | `-0.011360932` | `0.01171599` | `-0.011360932` | `0.01171599` |
| `12` | `0` | `0.25` | `-0.007399989` | `0.0076000098` | `-0.007399989` | `0.0076000098` |
| `12` | `0` | `1` | `-0.028399988` | `0.031600006` | `-0.028399988` | `0.031600006` |
| `12` | `0` | `2` | `-0.053600084` | `0.066399901` | `-0.053600084` | `0.066399901` |
| `12` | `0` | `0.3125` | `-0.0092187371` | `0.0095312615` | `-0.0092187371` | `0.0095312615` |
| `12` | `0.5` | `0.25` | `-0.0074249889` | `0.00757501` | `-0.0074249889` | `0.00757501` |
| `12` | `0.5` | `1` | `-0.028799984` | `0.031200012` | `-0.028799984` | `0.031200012` |
| `12` | `0.5` | `2` | `-0.055200055` | `0.064799939` | `-0.055200055` | `0.064799939` |
| `12` | `0.5` | `0.38461538` | `-0.011360932` | `0.01171599` | `-0.011360932` | `0.01171599` |

**Table 11.** Root-Deficit and Edge-Shear Area-to-Stress / Momentum Readouts at $`\epsilon = 0.005`$ (`packet_248/raw/readout.json`, `12` rows across $`N \in \{8, 12\}`$, $`\alpha \in \{0, 0.5\}`$, $`b \in \{b_{\mathrm{tr}}(0), 1, 2\}`$; dashes denote $`b = b_{\mathrm{tr}}(0) < b_s`$, outside the stable edge-shear regime).

| $`N`$ | $`\alpha`$ | $`b`$ | Deficit $`(1 - \langle\sqrt{D}\rangle)/\epsilon^4`$ | $`\delta\overline{\mathcal{F}}_{tj}/(\epsilon q_1^2)`$ | $`\delta\overline{\mathcal{F}}_{tj}/(i q_1\delta\bar{T}_{1 j})`$ | $`\nu\delta\bar{P}_j/(q_1\delta\bar{T}_{1 j})`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `8` | `0` | `0.3125` | `0.14647394` | — | — | — |
| `8` | `0` | `1` | `-0.56254688` | `0.25000391` | `0.50001094` | `1.0000313` |
| `8` | `0` | `2` | `-4.1256235` | `0.25000391` | `0.35357438` | `1.0000812` |
| `8` | `0.5` | `0.38461538` | `0.22188458` | — | — | — |
| `8` | `0.5` | `1` | `-1.1729581e-05` | `0.25000391` | `0.50000938` | `1.000025` |
| `8` | `0.5` | `2` | `-1.8753422` | `0.25000391` | `0.35357217` | `1.0000688` |
| `12` | `0` | `0.3125` | `0.14647397` | — | — | — |
| `12` | `0` | `1` | `-0.56254687` | `0.25000391` | `0.50001094` | `1.0000313` |
| `12` | `0` | `2` | `-4.1256235` | `0.25000391` | `0.35357438` | `1.0000812` |
| `12` | `0.5` | `0.38461538` | `0.22188459` | — | — | — |
| `12` | `0.5` | `1` | `-1.1724463e-05` | `0.25000391` | `0.50000938` | `1.000025` |
| `12` | `0.5` | `2` | `-1.8753422` | `0.25000391` | `0.35357217` | `1.0000688` |

---

<a id="p249"></a>
## 5. Sharp Neutral Lightlike Transition, Nonlinear One-Period Orbital Protection, Multi-Copy Curvature, Pure-Root Collapse, and Irrational-Phase Jordan Growth (Package 249)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Exact Lightlike Excess Decomposition, Sharp Neutral-Loop Cost, Partial-Pass Charge Diameter, and Nonlinear One-Period Orbital Stability).**
*Consider the unmodified determinantal $`S^2`$ action on a finite cover $`X`$ of the primitive degree $`+2`$ triangular torus with longitudinal period $`T > 0`$ ($`B = (N_x, N_y)`$, $`C = I + B B^{\mathsf{T}}`$, $`S = \det C`$, $`A = \mathrm{adj}\,C`$, $`U = N_t`$, $`Z = N_z`$, $`V = U + Z`$, $`f(D) = 2 F'_\alpha(D)`$, static transverse energy $`w = \int_X(F_\alpha(S_m) - F_\alpha(1))`$, orbital inertias $`I = \int_X (e \times m)^{\mathsf{T}} K_m (e \times m) > 0`$, $`J = \int_X m_x^{\mathsf{T}} K_m m_x > 0`$).*
1. *(Exact lightlike excess decomposition and exact unidirectional solutions.) Pointwise at every $`D = M - W > 0`$ ($`M = S + Z^{\mathsf{T}} A Z`$, $`W = U^{\mathsf{T}} A U + \lvert U \wedge Z\rvert^2`$):*

```math
E + \gamma + \beta = \frac{\gamma M}{\sqrt{D}} + \beta(M + W), \qquad E - P_z = F_\alpha(S) - F_\alpha(1) + \frac{\gamma(\sqrt{D} - \sqrt{S})^2}{2\sqrt{D}} + \frac{f(D)}{2}\bigl(V^{\mathsf{T}} A V + \lvert U \wedge Z\rvert^2\bigr).
```

   *For every smooth orbit path $`M_u = R(u) m(\cdot + h(u))`$ along $`u = t - z`$, $`N(t, x, y, z) = M_u(x, y)`$ is an **exact** solution of the full PDE with $`D = S \ge 1`$, $`V \equiv 0`$, $`j_z = q`$, $`\int_X q = \int_X j_z = I\Omega`$ ($`\widehat{\Omega} = R' R^{\mathsf{T}}`$), $`\int_X P_\perp = -J h'`$, and $`\int_X P_z = I\lvert\Omega\rvert^2 + J\lvert h'\rvert^2`$ (reversing the signs of $`P_z`$ and $`j_z`$ for $`u = t + z`$; any smooth monotone reparameterization $`u_{\mathrm{new}}(t - z)`$ from $`0`$ to $`T`$ on a finite open-axis strip of length $`L`$ remains an exact compact transition with infimum cost $`12\pi^2 I/L \to 0`$ as $`L \to \infty`$, selecting no intrinsic width).*
2. *(Sharp neutral-loop infimum and $`T`$-independent partial-pass charge diameter.) On the exact lightlike boundary $`\mathsf{E} - \mathsf{P}_z = T w`$, $`\mathsf{Q} = \mathsf{P}_\perp = 0`$ in the odd $`SU(2)`$ lift class ($`d \bmod 2 d`$ for transverse degree $`d`$),*

```math
\mathsf{E} - T w = \mathsf{P}_z \ge \frac{12\pi^2 I}{T},
```

   *three times the free-charge single-axis geodesic cost $`4\pi^2 I/T`$. Equality holds **if and only if** $`h' \equiv 0`$ and*

```math
R(u) = e^{u\widehat{\lambda}} e^{u\widehat{(\Omega_0 - \lambda)}} R(0), \qquad B = \frac{2\pi}{T}, \qquad \lvert\lambda\rvert = B, \qquad \Omega_0 \perp \lambda, \qquad \lvert\Omega_0\rvert = \sqrt{3}\,B,
```

   *(derived from $`\Omega' = \lambda \times \Omega`$ with integers $`k \ge 1 < l`$ of opposite parity giving cost $`(l^2 - k^2)(4\pi^2 I/T)`$, uniquely minimized at $`k = 1, l = 2`$). Along this minimizing family, the time-integrated section current traces a circle of radius $`\sqrt{3}\,I`$ with $`T`$-independent maximum partial-pass charge norm $`2\sqrt{3}\,I`$ and zero net charge over a full period; the local oriented winding vector $`\int_0^T \mathcal{J}(z) \times \partial_z\mathcal{J}(z)\,dz = -\sigma T I^2\lvert\Omega_0\rvert^2\lambda`$ ($`u = t - \sigma z`$) is invariant under $`\Omega_0 \mapsto -\Omega_0`$, so spatial winding orientation does not fix the sign of the current without a shared phase/frame reference.*
3. *(Full nonlinear $`H^1 \times L^2`$ orbital stability on one period at fixed sufficiently small $`\alpha > 0`$.) Let $`\alpha > 0`$ be sufficiently small that the static transverse Hessian on the fixed finite cover $`X`$ has a strict spectral gap outside its five symmetry zero modes. Then on a small $`L^2`$-tubular neighborhood of the orbit $`\mathcal{O}`$ on $`X`$,*

```math
e(n) := \int_X\bigl(F_\alpha(S_n) - F_\alpha(1)\bigr) - w \ge c\bigl(\lVert n - M_*\rVert_{H^1}^2 + \lVert n_x \times n_y - M_{*, x} \times M_{*, y}\rVert_2^2\bigr).
```

   *Consequently, for any family of smooth solutions on **one** longitudinal period $`T`$ entering this tube with odd lift class and satisfying $`\Delta = \mathsf{E} - \mathsf{P}_z - T w \to 0`$, $`\mathsf{P}_z \to 12\pi^2 I/T`$, $`\mathsf{Q} \to 0`$, $`\mathsf{P}_\perp \to 0`$, the full solution remains trapped in the tube and converges **uniformly over the entire smooth existence interval** ($`D > 0`$) to the minimizing family in $`H^1(N) \times L^2(U)`$, with $`L^1`$ convergence of $`E, P, q, j_z`$ (and hence uniform stability of the maximum strip charge norm $`2\sqrt{3}\,I`$), without imposing any symmetry constraints in the PDE. Moreover, in the co-moving frame for this fixed transversely gapped cover $`X`$, the quadratic form of $`\mathsf{E} - \mathsf{P}_z`$ is non-negative across all longitudinal repetitions and all Bloch phases, **unconditionally excluding exponential eigenmodes** (without proving global smoothness, phase locking, or uniform constants in $`(\alpha, T, X)`$).*

**Theorem 5.2 (Multi-Copy Negative Curvature, Equal-Budget Distinct Currents, and Pure-Root $`\alpha = 0`$ Conformal Collapse).**
1. *(Negative neutral curvature on $`r \ge 2`$ longitudinal copies.) On $`r \ge 2`$ identical longitudinal copies of the minimizing loop ($`R_\delta = e^{\delta\widehat{X}} R`$, $`X = e^{u\widehat{\lambda}} Y`$, $`H = \Omega_0 - \lambda`$, $`\lvert H\rvert = 2 B`$), the constrained second variation is $`\mathcal{H}(X) = \int[\lvert Y'\rvert^2 - Y' \cdot (H \times Y)]\,du`$. Rotating unit $`Y \perp H`$ positively at $`\omega = B/r`$ satisfies $`\delta\mathsf{Q} = 0`$ identically (whereas at $`r = 1, \omega = B`$, $`\delta\mathsf{Q} \neq 0`$) and yields strictly negative curvature per unit length:*

```math
\frac{\mathcal{H}(X)}{r T} = \omega(\omega - 2 B) = B^2\!\left(\frac{1}{r^2} - \frac{2}{r}\right) < 0 \qquad (r \ge 2).
```

   *Adding $`\sum c_i(\Omega \times e_i)`$ ($`c = O(\delta^2)`$) restores exact $`\mathsf{Q} = 0`$, and pairing the descended exact lightlike rotation with a transverse translation $`h(u) = s\sin(B u/r) e_x`$ of amplitude $`s^2 = 2 I\int(\lvert\Omega\rvert^2 - \lvert\Omega_\delta\rvert^2)\,du / [J(r T)(B/r)^2]`$ produces arbitrarily close exact lightlike solutions with **identical exact** $`\mathsf{E}, \mathsf{P}, \mathsf{Q}`$ yet strictly altered gauge-invariant current norm $`\int\lvert\int_X j_z\rvert^2 du = I^2\int\lvert\Omega_\delta\rvert^2 du`$ (a static-family budget comparison, not a proof of dynamical decay).*
2. *(Pure-root $`\alpha = 0`$ tetrahedral third-moment descent and zero-infimum dilation collapse on a single period.) At $`\alpha = 0`$, every smooth path of positively oriented degree $`d`$ holomorphic cross-sections is an exact lightlike solution with $`\mathsf{E} - \mathsf{P}_z = 4\pi d T`$. Varying the single-period loop by the conformal flow $`Y = c(u) - (c(u) \cdot N) N`$ yields exact constrained first variation $`2\int \mathcal{C}_u(c, \Omega, \Omega - 2\lambda)\,du`$ where $`\mathcal{C}_u(a, b, c) = \int_X (a \cdot N)(b \cdot N)(c \cdot N)`$. Placing the four branch values at tetrahedral vertices $`v_i = (\pm 1, \pm 1, \pm 1)/\sqrt{3}`$ ($`v_{i,1} v_{i,2} v_{i,3} > 0`$), the sphere area density $`W(n) \propto \prod_i(1 - v_i \cdot n)^{-1/2}`$ satisfies $`n_1 n_2 n_3[W(n) - W(-n)] > 0`$ almost everywhere, giving strictly positive mixed third moment $`\mathcal{C}(e_1, e_2, e_3) > 0`$ (per unit transverse area $`\mathcal{C}(e_1, e_2, e_3)/\lvert X\rvert = 0.04686181324`$ in `edge.json`) and immediate strict local descent on **one** period. Furthermore, allowing the initial cross-section to deform along the stereographic dilation family $`w_u(x, y) = r(u) e^{i\theta(u)} w_m(x, y)`$ ($`r > 0`$) with inertia $`I(r) = \int_X 4 r^2\lvert w_m\rvert^2/(1 + r^2\lvert w_m\rvert^2)^2 \sim C r^2\log(1/r)`$ ($`C > 0`$) and two plateaus $`r = \delta, 2\delta`$ carrying compensating turns $`\Theta_1 = 2\pi I(2\delta)/[I(2\delta) - I(\delta)]`$, $`\Theta_2 = 2\pi - \Theta_1`$ achieves exact $`\mathsf{Q} = 0`$, unchanged odd homotopy class $`d`$, and*

```math
\mathsf{P}_z = O\!\left(\frac{\delta^2\log(1/\delta)}{T}\right) \longrightarrow 0, \qquad \max\lvert\text{partial charge}\rvert = O\bigl(\delta^2\log(1/\delta)\bigr) \longrightarrow 0 \qquad (\delta \downarrow 0),
```

   *(and adding periodic $`h(u)`$ restores any prescribed $`\mathsf{P}_z`$ while keeping the current arbitrarily small — separating loss of measurable current from loss of homotopy class; any $`\beta > 0`$ restores the transverse $`\beta\int j^2`$ barrier).*

**Theorem 5.3 (Symplectic-Kernel Irrational Holonomy, Finite $`r`$ Linear Control, and Exact Open-Cover Jordan Secular Chain at $`\zeta_\pm = \exp(\pm i\pi\sqrt{7})`$ ).**
*Fix sufficiently small $`\alpha > 0`$ and a finite transverse cover $`X`$ as in Theorem 5.1(3).*
1. *(Exact canonical two-form restriction and finite $`r`$ linear $`H^1_u`$ control.) On the exact lightlike orbit manifold ($`M = R(u) m(x + h(u))`$, $`\Pi = K_M M_u`$), the canonical one-form $`\vartheta(X, b) = \int_0^{r T}(I\Omega \cdot X + J h' \cdot b)\,du`$ ($`X = \delta R\,R^{\mathsf{T}}`$, $`b = \delta h`$) has exact exterior derivative*

```math
\sigma\bigl((X, b), (Y, c)\bigr) = \int_0^{r T}\Bigl[I\bigl(2 X' - \Omega \times X\bigr)\cdot Y + 2 J b' \cdot c\Bigr]\,du.
```

   *Its kernel satisfies $`b' = 0`$ and $`X' = \Omega \times X/2`$, i.e. $`Y' = (\Omega_0/2 - \lambda) \times Y`$ for $`X = e^{u\widehat{\lambda}} Y`$. Across $`r`$ copies, the monodromy is a rotation about $`\Omega_0/2 - \lambda`$ by the irrational angle $`\pi r\sqrt{7}`$ (exact trace $`1 + 2\cos(\pi r\sqrt{7})`$, never a multiple of $`2\pi`$ for integer $`r \ge 1`$). Hence on **every fixed finite** $`r`$-copy repeat, the kernel of $`\sigma`$ consists **solely of the three exact isometries** ($`X = \mathrm{const}(\Omega/2 - \lambda)`$ and constant $`b`$), yielding global-in-time linear stability modulo isometries:*

```math
\inf_{\text{3 isometries}}\lVert(X, b)\rVert_{H^1_u} + \lVert v_\perp\rVert_{L^2_u H^1(X)} + \lVert w\rVert_2 \le C_{X, r, T, \alpha}\bigl(\lVert v(0)\rVert_{H^1} + \lVert w(0)\rVert_2\bigr),
```

   *ruling out any non-isometry linear axis drift on every fixed finite $`r`$-copy repeat.*
2. *(Exact irrational-phase Jordan secular chain on the open periodic cover and non-uniformity in $`r`$.) On the open periodic cover ($`u \in \mathbb{R}`$), the canonical kernel admits two non-trivial Bloch solutions $`Z`$ ($`b = 0`$, $`X(u) = e^{u\widehat{\lambda}} e^{u\widehat{(\Omega_0/2 - \lambda)}} X(0)`$, $`X(0)`$ circular perpendicular to $`\Omega_0/2 - \lambda`$) with Floquet multipliers*

```math
\zeta_\pm = \exp\bigl(\pm i\pi\sqrt{7}\bigr).
```

   *Because $`\mathcal{A} Z = 0`$ and $`\sigma_{\mathrm{full}}(Y, Z) = 0`$ on the entire co-phased tangential kernel while remaining bounded on the coercive normal space $`L^2_u H^1(X) \oplus L^2`$, solving $`\mathcal{B}(Y, W) = \sigma_{\mathrm{full}}(Y, Z)`$ uniquely on the normal space produces an **exact** smooth linear Jordan chain of length $`2`$ for the full linearized PDE:*

```math
\mathcal{A} W = Z, \qquad Y(t) = W + t Z, \qquad \delta\mathcal{J}_Z = -\frac{I}{2}\,\Omega \times X \neq 0,
```

   *with no length $`3`$ continuation (since $`\sigma_{\mathrm{full}}(W, Z) = \mathcal{B}(W, W) > 0`$). Its real part rotates the section current direction between adjacent periods ($`\delta\mathcal{J}(u + T) - \delta\mathcal{J}(u)`$ grows linearly in $`t`$ via factor $`\zeta_\pm - 1`$, leaving $`\lvert\mathcal{J}\rvert^2`$ unchanged at first order). Approximating $`\zeta_\pm`$ by $`r`$-th roots of unity and applying finite-time hyperbolic multiplier energy estimates ($`\partial_t + c\partial_z`$, $`0 < 1 - c \ll 1`$) proves that the finite $`r`$ linear constant $`C_{X, r, T, \alpha}`$ cannot be bounded uniformly as $`r \to \infty`$ (while nonlinear fate at finite amplitude remains open).*

### Tier II — Primary-JSON Verified Certificates (Tables 12–15)

**Table 12.** Direct Tangent-Plane Determinant Algebra and Lightlike Excess Decomposition (`packet_249/raw/field.json`, `96` jets total: `32` per $`\alpha \in \{0, 0.003095, 0.5\}`$; algebra witnesses verifying exact $`j_z = \sigma q`$ at $`V = 0`$ and strict positive excess at $`V \neq 0`$, without asserting small $`\alpha`$ spectral-gap membership for $`\alpha = 0.003095`$ or $`0.5`$).

| $`\alpha`$ | Jets | $`\min D`$ | Max $`\lVert j_z - \sigma q\rVert`$ ($`V = 0`$) | Min Excess ($`V \neq 0`$) |
|---:|---:|---:|---:|---:|
| `0` | `32` | `1.426688308` | `1.037033886e-15` | `0.01275870327` |
| `0.003095` | `32` | `1.426688308` | `9.485749681e-16` | `0.01275827972` |
| `0.5` | `32` | `1.426688308` | `1.86107292e-15` | `0.01272427932` |

**Table 13.** Neutral Lightlike Loops, Partial-Pass Charge Diameter, and Multi-Copy Curvature (`packet_249/raw/turn.json`, `6` rows at $`B = 1`$, $`N \in \{64, 128\}`$, $`r \in \{1, 2, 3\}`$; exact $`r = 1`$ row is retained as an uncompensated negative control showing first-order $`Q`$-violation `0.03001599105`, whereas $`r = 2, 3`$ restore exact $`\mathsf{Q} = 0`$ to $`< 5 \times 10^{-15}`$ with exact curvature $`1/r^2 - 2\sigma/r`$).

| $`N`$ | Copies $`r`$ | Lift Sign | Price per Length / $`I`$ | Diameter / $`I`$ | Curvature ($`\sigma = +1`$) | Curvature ($`\sigma = -1`$) | Max Mean $`\lVert Q\rVert / I`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `64` | `1` | `-1` | `3` | `3.464101615` | `-0.9999999999` | `3` | `0.03001599105` |
| `64` | `2` | `1` | `3` | `3.464101615` | `-0.7500000002` | `1.250000001` | `4.734967831e-15` |
| `64` | `3` | `-1` | `3` | `3.464101615` | `-0.5555555557` | `0.7777777782` | `3.577460827e-15` |
| `128` | `1` | `-1` | `3` | `3.464101615` | `-0.9999999999` | `3` | `0.03001599105` |
| `128` | `2` | `1` | `3` | `3.464101615` | `-0.7500000002` | `1.250000001` | `4.690849635e-15` |
| `128` | `3` | `-1` | `3` | `3.464101615` | `-0.5555555557` | `0.7777777782` | `3.563455928e-15` |

**Table 14.** Pure-Root ($`\alpha = 0`$) Tetrahedral Third Moment and Two-Plateau Dilation Cycles (`packet_249/raw/root.json` and `packet_249/raw/edge.json`, `12` rows across $`N \in \{24, 48\}`$, $`\delta \in \{0.1, 0.05, 0.025\}`$ at $`T = 1`$, all moments, inertias, charges, and excess energies reported per unit transverse area; `root` is preserved as the rejected coarse angular quadrature failing the `0.002` partial-charge convergence gate, while `edge` splits each spherical triangle edge at the stereographic pole and passes both charge and energy convergence).

| Series | $`N`$ | $`\delta`$ | Third Moment | $`I(\delta)`$ | $`I(2\delta)`$ | Positive Charge | Negative Charge | Excess Energy $`E`$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| root | `24` | `0.1` | `0.04686181323` | `0.1027498488` | `0.2574650487` | `1.07435141` | `-1.07435141` | `104.0620936` |
| root | `24` | `0.05` | `0.04686181323` | `0.03595764309` | `0.1027498488` | `0.3475573616` | `-0.3475573616` | `30.11807901` |
| root | `24` | `0.025` | `0.04686181323` | `0.01134424666` | `0.03595764309` | `0.1041298398` | `-0.1041298398` | `8.373910695` |
| root | `48` | `0.1` | `0.04686181324` | `0.1026312147` | `0.2574641017` | `1.072291367` | `-1.072291367` | `103.7521991` |
| root | `48` | `0.05` | `0.04686181324` | `0.03549162776` | `0.1026312147` | `0.3408839788` | `-0.3408839788` | `29.27234535` |
| root | `48` | `0.025` | `0.04686181324` | `0.01145483512` | `0.03549162776` | `0.1062718184` | `-0.1062718184` | `8.678956833` |
| edge | `24` | `0.1` | `0.04686181324` | `0.1026310007` | `0.2574641017` | `1.072287649` | `-1.072287649` | `103.7516422` |
| edge | `24` | `0.05` | `0.04686181324` | `0.03545798221` | `0.1026310007` | `0.3403906213` | `-0.3403906213` | `29.20909124` |
| edge | `24` | `0.025` | `0.04686181324` | `0.0113236912` | `0.03545798221` | `0.1045315424` | `-0.1045315424` | `8.475080741` |
| edge | `48` | `0.1` | `0.04686181324` | `0.1026310007` | `0.2574641017` | `1.072287649` | `-1.072287649` | `103.75164` |
| edge | `48` | `0.05` | `0.04686181324` | `0.03545798377` | `0.1026310007` | `0.3403906441` | `-0.3403906441` | `29.20909355` |
| edge | `48` | `0.025` | `0.04686181324` | `0.01132370542` | `0.03545798377` | `0.104531733` | `-0.104531733` | `8.475102876` |

**Table 15.** Symplectic-Kernel Holonomy Monodromy Across $`r = 1, 2, 3`$ Copies (`packet_249/raw/holonomy.json`, `6` rows at $`N \in \{64, 128\}`$ RK4 steps per copy; exact fourth-order convergence $`\approx 16\times`$ error drop to $`\le 5.942 \times 10^{-7}`$ against exact rotation by $`\pi r\sqrt{7}`$).

| $`N`$ per Copy | Copies $`r`$ | RK4 Trace | Exact Trace $`1 + 2\cos(\pi r\sqrt{7})`$ | Frobenius Error vs. Exact |
|---:|---:|---:|---:|---:|
| `64` | `1` | `0.115889138` | `0.1158848623` | `3.186119375e-06` |
| `64` | `2` | `-0.2183466706` | `-0.2183404232` | `6.347793685e-06` |
| `64` | `3` | `2.961263992` | `2.961268349` | `9.50758302e-06` |
| `128` | `1` | `0.1158851221` | `0.1158848623` | `1.990985195e-07` |
| `128` | `2` | `-0.2183408415` | `-0.2183404232` | `3.96686266e-07` |
| `128` | `3` | `2.96126813` | `2.961268349` | `5.94155645e-07` |

---

## 6. Tier III — Consolidated Exclusions and Open-Frontier Ledger

Every negative control, rejected shortcut, and open continuum problem across Packages **246–249** is recorded explicitly below with its verified archive path inside `PAPER_LXVII_PRIMARY_INPUTS.zip`:

**Table 16.** Consolidated Exclusion and `OPEN` Frontier Ledger Across Packages 246–249 (each entry verified against `PAPER_LXVII_PRIMARY_INPUTS.zip`).

| ID | Package | Verified Archive Path | Classification | Exact Scope, Obstruction, or Open Frontier |
|---|---|---|---|---|
| **EX-246-1** | 246 | `packet_246/REJECTED.md` | **Excluded / Negative Control** | Truncating strictly to two components $`(b_1, b_2)`$ violates the $`b_3`$ equation at second order; $`O(\delta^4)`$ residual is insufficient for arbitrary slow horizon $`S_0`$; fixed-polarization $`h = 0`$ flux is not exchange, and $`z \mapsto -z`$ symmetric data keep zero mean current for all time. |
| **OP-246-1** | 246 | `packet_246/OPEN.md` | **OPEN** | Uniform bounds in $`(\alpha, \delta)`$ (or fixed finite $`\alpha > 0`$) over arbitrarily many exchange cycles, residual overall phase drift, close resonances with two angular waves, and realizing a compensating return path on an open spatial axis without periodic identification remain open. |
| **EX-247-1** | 247 | `packet_247/REJECTED.md` | **Excluded / Negative Control** | Imposing the Package 246 symmetry hides the normal hyperbolic growth mode; artificially freezing global rotation or imposing pointwise $`q = 0`$ alters $`d`$ by $`3/16`$ and violates the free zero-charge action; wide $`3 \times 10^{-5}`$ bounds failed to certify $`c > 0`$, requiring the exact $`< 10^{-5}`$ bound in `CERT.md`; circular antiderivative failed RK4 on the hyperbolic $`(u, w)`$ level (resolved by `artanh`). |
| **OP-247-1** | 247 | `packet_247/OPEN.md` | **OPEN** | Stable/unstable manifold intersection between opposite lower saddle cycles at fixed $`0 < h < B`$, existence of any fully stable non-zero-flux cycle in the complete six-amplitude resonant system (or with transverse period/inversion/acoustic freedom), logarithmic exit time at fixed $`(\alpha, \delta)`$, and post-causal-window open-axis fate remain open. |
| **EX-248-1** | 248 | `packet_248/OWN.md` | **Excluded / Negative Control** | Omitting the non-differential $`g b^2 H_\phi\phi/2`$ term leaves an $`O(\epsilon^3)`$ residual (`omitted` control in Table 8); evaluating trace sign at finite $`\epsilon`$ at the limiting $`b_{\mathrm{tr}}(0)`$ does not replace the implicit-function zero; shear and band channels lie in distinct spectral regimes and do not add; truncated series grids are not exact PDE time evolutions. |
| **OP-248-1** | 248 | `packet_248/OWN.md` | **OPEN** | Existence of a mechanically stable isotropic 3D support using spatial rank $`2`$ (or without global rotation), uniform spectral analysis along specially tuned curves near the double degeneracy $`(g = 1, b = 1/2)`$, axial scattering and next-order angular dispersion in the band regime, nonlinear difference-frequency seeding of the unstable diagonal mode, and zero-total-charge isotropic variants remain open. |
| **EX-249-1** | 249 | `packet_249/REJECTED.md` | **Excluded / Negative Control** | On $`r = 1`$ period, attempting $`\omega = B`$ violates $`\mathsf{Q} = 0`$ at first order (`0.03001599105` in Table 13); multi-copy descent changes $`\mathsf{P}_z`$ unless balanced by transverse translation; absence of exponential eigenmodes does not imply uniform finite $`r`$ control; coarse angular quadrature `root.json` failed the `0.002` charge gate and was replaced by edge-split `edge.json`; $`\alpha = 0.003095, 0.5`$ are algebra witnesses only, not certified small $`\alpha`$ gap points. |
| **OP-249-1** | 249 | `packet_249/OPEN.md` | **OPEN** | Nonlinear full-PDE evolution of conjugate modulations near irrational phase $`\pi\sqrt{7} \bmod 2\pi`$ on growing rational covers (saturation vs. new lightlike record vs. drift), nonlinear orbital protection on $`r = 2`$ periods, global transverse minimum on large covers and quantitative smallness radius of $`\alpha`$, fixed-end minimal cost at $`\alpha = 0`$, and pair nucleation or finite-transverse-support localization at $`\mathbf{P} = 0`$ remain open. |

---
