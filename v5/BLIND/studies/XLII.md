# Study XLII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Exact Action, Co-Rotating Background, and Epistemic Separation

We work on flat $`(1+3)`$-dimensional Minkowski spacetime $`(\mathbb{R}^{1+3}, \eta)`$ with signature $`(-, +, +, +)`$ and target sphere $`S^2 \subset \mathbb{R}^3`$. In latitude–longitude coordinates $`N = (\cos l\cos\theta, \cos l\sin\theta, \sin l)`$ ($`l \in [-\pi/2, \pi/2]`$), the determinantal invariant is
```math
D = \frac{\det(\eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N)}{\det(\eta)} = (1 + l_\mu l^\mu)(1 + \cos^2 l\,\theta_\mu\theta^\mu) - \cos^2 l\,(l_\mu\theta^\mu)^2.
```
Relative to the homogeneous equatorial co-rotating background $`\theta_0(t) = at`$ ($`0 \le \lvert a\rvert < 1`$, $`b = 1 - a^2 > 0`$, $`s = \sqrt{b}`$, $`d = 2\alpha`$), the potential-free Lagrangian density is
```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(b)\bigr], \qquad
F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha} \qquad (\alpha \ge 0).
```
Axial symmetry $`\theta \mapsto \theta + \mathrm{const}`$ yields the conserved current $`J^\mu = -2F'_\alpha(D)\cos^2 l\,[(1 + l_\lambda l^\lambda)\theta^\mu - (l_\lambda\theta^\lambda)l^\mu]`$, background charge density $`j(a) = a f_b`$ with $`f_b = (s^{-1} + d)/(1 + d)`$, reduced work $`W = E - aQ`$ (vacuum density subtracted), and variational momentum $`P_i = -\int \pi\cdot\partial_i N\,\mathrm{d}^3x`$.

We maintain a strict three-tier epistemic separation across all three sealed source packages (`archive_147/`, `archive_148/`, `archive_149/`):
- **Tier I (Theorems 2.1–4.3):** Exact continuum PDE, variational, spectral, and causal theorems with explicit hypotheses.
- **Tier II (Tables 1–5):** Primary-JSON verified numerical certificates bound directly to `PAPER_XLII_PRIMARY_INPUTS.zip`.
- **Tier III (Section 5, Table 6):** Honest mathematical exclusions and the complete `OPEN` ledger with verbatim archive provenance.

---

<a id="p147"></a>
## 2. Indefinite Quadratic Wave Memory, Uniform-Jet Recoil Cancellation, Dipole Hessian Influx, and $`SO(2)`$ Splitting Nullity (Package 147)

### Theorem 2.1 (Second-Variation Memory Form, Interval-Certified Indefiniteness at $`s_0 = 0.8`$, and Long-Wave Sign Change)

*Provenance: `archive_147/RESULT.md`, `archive_147/FORM.md`, `archive_147/CERTIFICATE.md`, `archive_147/source table`, `archive_147/measurements.json` (`form`).*

Consider the positive-$`a_0`$ branch of the exact homogeneous Milne background $`\tau^3 j(a(\tau)) = C`$ ($`\alpha = 0.01`$, $`\tau_0 = 1`$, $`s_0 = \sqrt{1 - a(\tau_0)^2}`$), with invariant great-circle second-variation initial conditions
```math
u_1(0) = 0, \qquad u_1'(0) = v, \qquad u_2(0) = u_2'(0) = 0.
```

1. **Retarded decomposition and frequency diagonalization.** For smooth compactly supported radial linear velocity data $`v`$ with quadratic work $`W_2 > 0`$, the late-time second-variation memory coefficient $`C_2 = \lim_{\eta\to\infty} e^{3\eta} u_2(\eta, \chi)/\sinh(3\chi)`$ exists and splits into the bulk-solution contribution plus the outgoing-front source integral. In Fourier–radial representation, this quadratic form diagonalizes with two real frequency multipliers $`m_0(k), m_1(k)`$.
2. **Certified indefinite signature at $`s_0 = 0.8`$ and long-wave zero in $`(0.65, 0.68)`$.** By 34-digit interval arithmetic (`n = 2048` at $`s_0 = 0.8`$ and `n = 4096` at $`s_0 = 0.65, 0.68`$) on the positive-$`a_0`$ branch:
   ```math
   -0.09720761 \le m_1(0)\rvert_{s_0=0.8} \le -0.08756961 < 0 < 0.39897858 \le m_1(+\infty)\rvert_{s_0=0.8} \le 0.40266264,
   ```
   while $`m_1(0)\rvert_{s_0=0.65} \in [0.00798389, 0.02534072]`$ and $`m_1(0)\rvert_{s_0=0.68} \in [-0.01965595, -0.00588470]`$. By continuity of $`s_0 \mapsto m_1(0)`$, the long-wave multiplier has at least one zero in $`(0.65, 0.68)`$, and at $`s_0 = 0.8`$ smooth compact compensated inputs of identical quadratic work realize $`C_2 > 0`$, $`C_2 < 0`$, and $`C_2 = 0`$.

### Theorem 2.2 (Uniform-Jet $`O(T_0^{-5})`$ Recoil Cancellation, Trace-Free Dipole Hessian Influx, Near-Minimizer $`1/18`$ Limit, and $`SO(2)`$ Half-Turn Nullity)

*Provenance: `archive_147/RESULT.md`, `archive_147/CANCELLATION.md`, `archive_147/MODES.md`, `archive_147/source table`, `archive_147/measurements.json` (`form.virial`).*

1. **Exact $`O(T_0^{-5})`$ uniform-jet recoil cancellation.** Let $`N_{\mathrm{core}}`$ be an initially quiet, exact stationary solution carrying combined half-turn symmetry $`(O, S)`$ ($`N_{\mathrm{core}}(OX) = S N_{\mathrm{core}}(X)`$). The leading local uniform jet of the late memory wake consists of a spatial phase slope $`B`$ and a uniform rate increment $`A`$: the half-turn $`(O, S)`$ **preserves the phase slope $`B`$** and **flips the sign of the uniform rate increment $`A`$**. Cancellation of the phase-slope contribution ($`A = 0`$) follows directly from **observable symmetry** under $`(O, S)`$ (making the longitudinal momentum and work-center first moment odd under $`O`$), whereas cancellation of the uniform-rate contribution ($`B = 0`$) follows independently from **a separate explicit solution of the linearized problem**, $`u = A t(e_3 \times N_{\mathrm{core}})`$, whose spatial stress and work-density variations vanish pointwise and whose canonical momentum is imparted at preparation and remains constant thereafter. Because the two contributions **add linearly in the first variation on a fixed observation interval**, the acquired longitudinal impulse and work-center drift at order $`\varepsilon^2 H_\infty^3 C_2 T_0^{-5}`$ vanish identically for both signs of $`C_2`$.
2. **Leading subtracted dipole flux.** For a quiet core possessing a true far-zone axial dipole $`N_2 = d\cdot X/r^3 + O(r^{-3})`$ (with $`O(r^{-4})`$ gradient remainder, normalized by $`2F'(1) = 1`$) in an incident longitude field with symmetric spatial Hessian $`K`$, the instantaneous subtracted momentum flux across a large enclosing sphere of radius $`r`$ is governed at leading order purely by the trace-free part of $`K`$:
   ```math
   \dot P_m = \frac{4\pi}{3}\bigl[3Kd - \mathrm{tr}(K)d\bigr]_m + O(\|K\|/r).
   ```
   For the dominant $`\tau^{-4}\sinh(3\chi)/\sinh\chi`$ late tail evaluated in the intermediate shell $`1 \ll r \ll T_0`$, the leading longitudinal dipole flux at time $`T_0`$ is
   ```math
   \dot P_1 = \frac{64\pi}{3}\sinh^2(\chi)\,d_1\varepsilon^2 H_\infty^3 C_2 T_0^{-6},
   ```
   which flips sign under either dipole reversal $`d_1 \mapsto -d_1`$ or memory sign reversal $`C_2 \mapsto -C_2`$. Transferring this leading-tail formula to the full solution requires controlling the second spatial derivative of the remainder in the intermediate shell $`1 \ll r \ll T_0`$, and as an instantaneous surface-flux identity on a slice it does not by itself establish asymptotic core velocity.
3. **Near-minimizer virial trace limit and $`SO(2)`$ half-turn splitting nullity.** On the quiet background ($`a = 0`$) at fixed nonzero topological degree $`H \neq 0`$, every near-minimizing sequence satisfying $`W - \inf_H W = o(\sqrt{\alpha})`$ as $`\alpha \downarrow 0`$ obeys $`C_s \to 1/18`$ (and $`C_{\mathrm{fast}} \to 0`$ in a single-scale limit). On a quiet axisymmetric core, half-turn symmetry annihilates the linear-in-$`a_\perp`$ frequency splitting of any isolated semisimple Hamiltonian $`m = \pm 1`$ doublet with nondegenerate spectral-pencil derivative.

### Table 1 · Interval-Certified Memory Multipliers, Equal-Work Witnesses $`A, B`$, and Virial $`1/18`$ Limit

*Provenance: `archive_147/measurements.json` (`form.interval`, `form.primary`, `form.witness_forms`, `form.virial`).*

| Subsystem / Quantity | Parameters | Lower / First | Upper / Second | Grid / Method |
|---|---|---:|---:|---|
| Interval $`m_1(0)`$ at $`s_0 = 0.8`$ | $`\alpha = 0.01, n = 2048`$ | `-0.09720761` | `-0.08756961` | 34-digit interval cert. |
| Interval $`m_1(+\infty)`$ at $`s_0 = 0.8`$ | $`\alpha = 0.01, n = 2048`$ | `0.39897858` | `0.40266264` | 34-digit interval cert. |
| Interval $`m_1(0)`$ at $`s_0 = 0.65`$ | $`\alpha = 0.01, n = 4096`$ | `0.00798389` | `0.02534072` | Strictly positive |
| Interval $`m_1(0)`$ at $`s_0 = 0.68`$ | $`\alpha = 0.01, n = 4096`$ | `-0.01965595` | `-0.00588470` | Strictly negative |
| Near-threshold eigenvalues ($`s_0 = s_c/2`$) | $`n = 192, \eta = 9.0`$ | `7343.83` | `16784.58` | `form.primary` (`low`) |
| Near-threshold eigenvalues ($`s_0 = s_c`$) | $`n = 192, \eta = 9.0`$ | `2301.36` | `5259.89` | `form.primary` (`edge`) |
| Near-threshold eigenvalues ($`s_0 = 2s_c`$) | $`n = 192, \eta = 9.0`$ | `717.37` | `1639.67` | `form.primary` (`high`) |
| Equal-work witnesses $`C_2(A), C_2(B)`$ | $`s_0 = 0.8, n = 192`$ | `0.25346356` | `-1.44458303` | Zero root `0.358123` |
| Virial trace $`C_s`$ ($`m = 1, 2`$) | $`\alpha = 0.1, n = 48`$ | `0.05555556` | `0.05525676` | Exact $`1/18 = 0.05555556`$ |

---

<a id="p148"></a>
## 3. Inertial-Worldline Curvature Moments, Causal Inaccessibility, and 3D Flipped-Dipole Non-Convergence (Package 148)

### Theorem 3.1 (Inertial Curvature Moments and Exact Causal-Inaccessibility / Unseen-Sphere Theorem)

*Provenance: `archive_148/RESULT.md`, `archive_148/MOMENTS.md`, `archive_148/UNSEEN.md`, `archive_148/source table`, `archive_148/measurements.json` (`moments`, `arrival`, `dipoles`, `main`).*

1. **Inertial-worldline curvature moments.** Along a radial inertial worldline at hyperbolic radius $`\chi`$, the trace-free longitudinal curvature observable is $`k(\tau) = (\psi_{\chi\chi} - \coth\chi\,\psi_\chi)/\tau^2`$, with integrated impulse and first-moment (displacement) integrals
   ```math
   m_0 = \int_1^{T} k(\tau)\,\mathrm{d}\tau, \qquad
   m_1 = \int_1^{T} (\tau - 1)k(\tau)\,\mathrm{d}\tau.
   ```
   For a constant far-zone dipole $`d_1`$, the dipole flux formula yields longitudinal momentum impulse $`(8\pi/3)d_1 m_0`$ and first-moment weight $`(8\pi/3)d_1 m_1`$. Under the late $`\tau^{-6}`$ tail decay of $`k_2`$, truncation at $`T`$ leaves remainders $`O(T^{-5})`$ and $`O(T^{-4})`$.
2. **Exact causal-inaccessibility / unseen-sphere construction.** For smooth compactly supported compensated data without a uniform support radius, no finite-time observation inside any fixed spatial aperture $`R`$ up to finite time $`\tau = T`$ determines the sign of the asymptotic quadratic memory coefficient $`C_2`$: perturbing the initial Cauchy slice strictly outside the past causal domain of dependence of $`\{r \le R, \tau \le T\}`$ preserves the entire observed receiver evolution identically while flipping the sign of $`C_2`$ at fixed total work. Specifically, for the actual witness $`B`$ at $`\chi = 0.5, R = 1.08, \tau = 40`$, `2.197%` of its initial work resides in wholly causally inaccessible radial shells; modifying only those shells yields radially symmetric, compensated, equal-work Cauchy data with identical receiver histories through $`\tau = 40`$ and opposite second-variation memory $`C_2`$.

### Table 2 · Inertial Curvature Moments ($`\tau \le 10^6`$), Causal Unseen-Work Fractions, and 3D $`120^3 \to 144^3`$ Registered Shifts

*Provenance: `archive_148/measurements.json` (`moments`, `dipoles`, `arrival`, `main.cases`) and `archive_148/source table` (`late_controls`).*

| Subsystem / Quantity | Parameters | Witness $`A`$ (`plus`) | Witness $`B`$ (`minus`) | Grid / Status |
|---|---|---:|---:|---|
| Quadratic moments $`(m_0, m_1)`$ | $`\chi = 0.5, \tau \in [1, 10^6]`$ | `-0.356345` / `0.050953` | `-0.001181` / `0.00002554` | $`n = 192`$, width `4` |
| Dipole flux $`(8\pi/3)d_1 m_0`$ | $`d_1 = 0.0618672`$, $`W = 4\times 10^{-8}`$ | `-3.9021e-05` | `-1.4939e-06` | Same sign (`< 0`) |
| Dipole flux $`(8\pi/3)d_1 m_1`$ | $`d_1 = 0.0618672`$, $`W = 4\times 10^{-8}`$ | `4.5424e-06` | `3.1734e-07` | Same sign (`> 0`) |
| Unseen work fraction outside cone | $`\chi = 0.5, R = 1.08, \tau = 24`$ | `0.0000` | `0.169368` (`16.94%`) | Whole-shell `5.52%` |
| Unseen work fraction outside cone | $`\chi = 0.5, R = 1.08, \tau = 40`$ | `0.0000` | `0.073387` (`7.34%`) | Whole-shell `2.20%` |
| 3D registered shift (`+d`, `fit2`) | $`\tau = 24`$, $`120^3 \to 144^3`$ | `5.9192e-05` / `5.6531e-05` | `2.8065e-06` / `1.9756e-06` | Non-convergent |
| 3D registered shift (`+d`, `fit2`) | $`\tau = 40`$, $`120^3 \to 144^3`$ | `1.7965e-04` / `1.0357e-04` | `1.6424e-05` / `4.0282e-06` | `0/14` plateau, `4/14` drift |

---

<a id="p149"></a>
## 4. Quadrupole Bath Non-Closure, Antiphase $`H = 1 + 1`$ Pair Averaging, and Guided Vortex-Ring Modes (Package 149)

### Theorem 4.1 (Principal Symbol Factorization, Weak-Field Continuous Quadrupole Spectrum, and $`4/147`$ Two-Moment Non-Closure)

*Provenance: `archive_149/RESULT.md`, `archive_149/BATH.md`, `archive_149/MOMENTS.md`, `archive_149/source table`, `archive_149/measurements.json` (`bath`, `single_symmetry`, `rays`, `halo`).*

1. **Exact principal symbol factorization vs. leading weak-field ray splitting.** Set $`h = \eta + \mathrm{d}N^\top\mathrm{d}N`$, $`T^\mu = \partial^\mu N`$, $`A = \mathbf{1} + T^\mu\otimes\partial_\mu N`$ ($`\det A = D`$, $`h^{\mu\nu} = \eta^{\mu\nu} - T^\mu\cdot A^{-1}T^\nu`$), and $`\theta = (1 + 2\alpha\sqrt{D})^{-1}`$. Multiplying the principal symbol of the determinantal $`S^2`$ PDE by an invertible target factor gives $`(h^{\mu\nu}\xi_\mu\xi_\nu)\mathbf{1} + (1 - \theta)(T^\mu\xi_\mu)\otimes(A^{-1}T^\nu\xi_\nu)`$, which factorizes **exactly** into two characteristic quadratic forms:
   ```math
   C_1 = h^{-1}, \qquad C_2 = \theta h^{-1} + (1 - \theta)\eta^{-1}.
   ```
   Separately, in the **leading weak-field ($`O(\lvert v\rvert^2)`$) short-wavelength probe approximation**, phase and longitudinal group speeds along direction $`\ell`$ are $`1 - \frac{1}{2}\theta_p\lvert N_t + \ell_i B_i\rvert^2`$ with $`\theta_1 = 1`$ and $`\theta_2 = (1 + 2\alpha)^{-1}`$; after averaging over counter-propagating ($`\pm\ell`$) directions, the $`x`$–$`y`$ axis-speed difference equals $`-\theta_p Q_+/2`$ for $`Q_+ = \langle\lvert B_x\rvert^2 - \lvert B_y\rvert^2\rangle`$.
2. **Absolutely continuous weak-field frequency spectrum, normalized time-domain response, and exact $`4/147`$ two-moment non-closure.** For regular free packets at $`K \neq 0`$ (first amplitude variation on $`\mathbb{R}^3`$, $`N = e + v + O(\lvert v\rvert^2)`$, $`\Box v = 0`$), the temporal frequency spectrum of the quadratic observable is **absolutely continuous** (no isolated spectral line). In the ray approximation for isotropic free angular transport of pure plus-modulation, the **normalized time-domain response** is
   ```math
   \frac{Q_+(t)}{Q_+(0)} = \frac{15}{16}\int_{-1}^{1}(1 - \mu^2)^2\cos(k_z c t\mu)\,\mathrm{d}\mu = \frac{15 j_2(k_z c t)}{(k_z c t)^2}.
   ```
   With $`d = \hat k_x^2 - \hat k_y^2`$, the $`d^2`$-weighted angular moments of $`\mu = \hat k_z`$ are $`\langle\mu^2\rangle_{d^2} = 1/7`$ and $`\langle\mu^4\rangle_{d^2} = 1/21`$, giving exact variance
   ```math
   \mathrm{Var}_{d^2}(\mu^2) = \frac{1}{21} - \left(\frac{1}{7}\right)^2 = \frac{4}{147}.
   ```
   Perturbing two identical regular angular baths by $`d\bigl[1 \pm \lambda(\mu^2 - 1/7)\bigr]\cos(kz)`$ with a **sufficiently small common modulation amplitude** preserves positivity of the total angular occupancy, total work, zero mean flux, $`Q_+(0)`$, $`\dot Q_+(0) = 0`$, and vanishing scalar/cross traces, while yielding distinct second derivatives $`\Delta\ddot Q_+ / Q_+(0) = -2\lambda(kc)^2(4/147)`$. Hence $`(Q_+, \dot Q_+)`$ cannot close an autonomous quadrupole wave equation in the free weak-field limit.

### Table 3 · Quadrupole Bath Evolution, Symmetry Control, Probe-Ray Splitting, and Radial Halo $`A/r + B`$ Sign Flips

*Provenance: `archive_149/measurements.json` (`bath`, `single_symmetry`, `rays`, `halo`) and `archive_149/source table`.*

| Subsystem / Quantity | Parameters | First / Coarse | Second / Fine | Control / Grid |
|---|---|---:|---:|---|
| Weak bath $`Q_+`$ rms (3 crossings) | $`\rho = 0.01`$, seed `149`, $`96^3`$ | `0.6710` / `0.1642` | `0.1113` | Linear rms diff `0.0658` |
| Weak bath linear rms diff ($`64^3 \to 96^3`$) | $`\rho = 0.01`$, seed `149` | `0.0632` | `0.0658` | $`\min D = 0.8794`$ (`96^3`) |
| Pure-plus symmetry scalar / cross max | $`\rho = 0.01`$, $`96^3`$, $`\varepsilon = +0.05`$ | `7.84e-16` | `2.28e-18` | Scalar `< 1e-15`, cross `< 6e-18` |
| Probe-ray speeds $`(c_1, c_2)`$ | $`\rho = 0.01`$, $`96^3`$, first $`L/32`$ | `0.993286` | `0.993327` | Harmonic `-8.01e-05` / `-7.96e-05` |
| Radial halo $`A`$ ($`L = 8`$, $`1.5 < t/L < 2`$) | $`\rho = 0.4`$, $`96^3`$ (seeds `149` / `311`) | `0.03619` | `-0.00432` | Sign flip by phase |
| Radial halo $`A`$ ($`L = 8`$, $`1.5 < t/L < 2`$) | $`\rho = 0.4`$, seed `149`, $`128^3`$ | `0.00143` | `0.00290` (moving) | Non-convergent vs `0.03619` |
| Radial halo $`A`$ ($`L = 10`$, $`1.5 < t/L < 2`$) | $`\rho = 0.4`$, seed `149`, $`96^3 \to 128^3`$ | `0.03139` | `-0.02153` | Sign flip by grid |
| Radial halo $`A`$ ($`L = 10`$, $`1.5 < t/L < 2`$) | $`\rho = 0.4`$, seed `311`, $`96^3 \to 128^3`$ | `0.03570` | `0.02028` | No radial plateau |

### Theorem 4.2 (Antiphase $`H = 1 + 1`$ Fast-Phase Averaging Barrier and Rotation Threshold)

*Provenance: `archive_149/RESULT.md`, `archive_149/PAIR.md`, `archive_149/source table`, `archive_149/measurements.json` (`dipoles`, `prepared_release`).*

For two interacting cores with dipole potential $`U(R) \propto R^{-3}`$, relative moment of inertia $`I`$, reduced mass $`\mu`$, and fast relative phase rate $`\Omega`$, adiabatic averaging at fixed action generates two strictly positive effective repulsive terms:
```math
V_{\mathrm{eff}}(R) = \frac{U(R)^2}{4I\Omega^2} + \frac{(U'(R))^2}{4\mu\Omega^2},
```
scaling as $`R^{-6}`$ and $`R^{-8}`$ respectively. Validity of this adiabatic averaging requires $`\lvert U\rvert/(I\Omega^2) \ll 1`$, $`\lvert U'\rvert/(\mu\Omega^2 R) \ll 1`$, many phase revolutions prior to any appreciable change in $`R`$, and small radiative losses per revolution. Separately, when starting at the bottom of the phase potential in the reduced pendulum model **at fixed separation $`R`$**, crossing the separatrix into full rotation requires the threshold
```math
\frac{\lvert U\rvert}{I\Delta\Omega^2} < \frac{1}{4}.
```
For the tested $`H = 1 + 1`$ pair preparations ($`\alpha \in \{0.01, 0.003095\}`$, $`\Delta\Omega \in \{0.2, 0.4\}`$), primary dipole and initial-charge measurements give $`\lvert U\rvert/(I\Delta\Omega^2)`$ spanning `1.886` to `9.001` (strictly outward 2-decimal enclosure `[1.88, 9.01]`, well above `0.25`). Independently, as a numerical observation in the free 3D PDE evolutions, no full coherent phase revolution occurs prior to loss of two coherent centers: southern caps join by $`t = 0.3`$ in the $`\alpha = 0.01`$ series, and at first recorded times $`t \approx 0.38943`$ ($`96^3`$) and $`t \approx 0.50069`$ ($`128^3`$) in the two $`\alpha = 0.003095`$ series.

### Table 4 · Antiphase $`H = 1 + 1`$ Pair Preparation Sign Flip and Large-Box Aperture Dependence

*Provenance: `archive_149/source table` (`prepared_pair`) and `archive_149/measurements.json` (`dipoles`, `pair`, `prepared_release`).*

| Subsystem / Quantity | Parameters | Coarse / Inner | Fine / Outer | Status / Control |
|---|---|---:|---:|---|
| Single-core axial dipoles $`d_1`$ | $`\alpha = 0.01`$ / $`\alpha = 0.003095`$ | `0.061867` | `0.012106` | Ratio `1.886`–`9.001` (`[1.88, 9.01]`) vs `0.25` |
| Unprepared pair $`(W_2 - 2W_1)/(2W_1)`$ | $`\alpha = 0.01, t = 0`$, $`96^3 \to 128^3`$ | `0.001515` (`+0.1515%`) | `0.001544` (`+0.1544%`) | Positive initial excess |
| Northern-prepared pair $`(W_2 - 2W_1)/(2W_1)`$ | $`\alpha = 0.01, t = 0.128`$, $`96^3 \to 128^3`$ | `-0.000875` (`-0.0875%`) | `-0.000733` (`-0.0733%`) | Identical southern preimages |
| Large-box aperture deficit ($`L = 7.2, t = 3.2`$) | $`\Delta\Omega = 0.2`$, $`144^3`$, $`r \in \{0.6, 0.9\}`$ | `-0.12629` (`-12.63%`) | `-0.04056` (`-4.06%`) | $`H = 2`$, 1 comp./level |
| Large-box aperture deficit ($`L = 7.2, t = 3.2`$) | $`\Delta\Omega = 0.2`$, $`144^3`$, $`r \in \{1.3, 1.6\}`$ | `-0.01605` (`-1.61%`) | `-0.00887` (`-0.89%`) | Strong aperture drift |
| Large-box aperture deficit ($`L = 7.2, t = 3.2`$) | $`\Delta\Omega = 0.2`$, $`192^3`$, $`r \in \{0.6, 0.9\}`$ | `-0.08749` (`-8.75%`) | `-0.02047` (`-2.05%`) | Differs from `144^3` |
| Large-box aperture deficit ($`L = 7.2, t = 3.2`$) | $`\Delta\Omega = 0.2`$, $`192^3`$, $`r \in \{1.275, 1.575\}`$ | `-0.00293` (`-0.293%`) | `0.00146` (`+0.146%`) | Outer sign flips positive |

### Theorem 4.3 (Straight-Vortex Transfer Scale-Separation Bound, Open Closed-Ring Channels, and $`O(A^2)`$ Mean-Profile Charge Inversion)

*Provenance: `archive_149/RESULT.md`, `archive_149/RING.md`, `archive_149/CHARGE.md`, `archive_149/MEAN.md`, `archive_149/OPEN.md`, `archive_149/source table`, `archive_149/measurements.json` (`guide`, `charges`, `straight_mean`, `inertia`).*

1. **Straight-vortex transfer scale-separation bound vs. open closed-ring channels.** For a bound mode of the **straight vortex filament** with longitudinal wavenumber $`k`$ and subthreshold frequency $`0 < \nu < c_\psi\lvert k\rvert`$, the exterior transverse phase decay rate is $`\varkappa_\psi = \sqrt{k^2 - \nu^2/c_\psi^2}`$. Substituting $`k = \lvert m\rvert / R`$ ($`m \in \mathbb{Z}\setminus\{0\}`$) yields the scale-separation obstruction for transferring that straight-vortex mode onto a circle of radius $`R`$:
   ```math
   R\varkappa_\psi = \lvert m\rvert\sqrt{1 - \frac{\nu^2}{c_\psi^2 k^2}} < \lvert m\rvert,
   ```
   showing that at fixed $`m`$, varying $`R`$ alone cannot separate ring radius $`R`$ from $`\varkappa_\psi^{-1}`$ by an arbitrarily large ratio. By contrast, **on the closed curved ring itself**, the local azimuthal wavenumber $`m/\varrho \to 0`$ as $`\varrho \to \infty`$, so the exterior phase channel is **open for every $`\nu_{\mathrm{phys}} > 0`$ at any fixed $`m`$**, and the latitudinal channel also opens whenever $`\nu_{\mathrm{phys}} > \lvert a\rvert`$ (exceeded by $`m = 3`$ upon closure).
2. **$`O(A^2)`$ mean-profile charge-sign inversion (tested straight-vortex levels $`m = 2, 3`$).** On any differentiable relaxed stationary branch parameterized by $`a`$ at fixed mode action $`I`$ and fixed physical wavenumber $`k_{\mathrm{phys}}`$, $`\partial_a(E - aQ)\rvert_I = -Q`$ yields $`\delta Q/I = -\partial_a\nu_{\mathrm{phys}}\rvert_{k_{\mathrm{phys}}} + o(1)`$. Numerically, the straight-vortex computation establishes **two numerical subthreshold levels converged across three outer radii ($`12, 18, 24`$) and two spatial resolutions** ($`\nu/a = 0.967016`$ at $`m = 2`$ and `1.403523` at $`m = 3`$), whereas **existence of an exact eigenfunction on the infinite domain and spectral completeness are not proved**. For these two tested straight-vortex modes, literal loading without relaxing the $`O(A^2)`$ zero-harmonic mean latitude yields $`\delta Q/I > 0`$ (`+0.06761, +0.15524`), whereas solving the $`O(A^2)`$ zero-harmonic Euler–Lagrange equation inverts $`\delta Q/I`$ to `-0.08632, -0.08925`, matching $`-\partial_a\nu_{\mathrm{phys}}\rvert_{k_{\mathrm{phys}}} = -0.08631, -0.08922`$. The self-consistent mean profile of the closed curved ring itself remains `OPEN`.

### Table 5 · Straight-Vortex Bound Modes, $`O(A^2)`$ Charge Inversion, and Free Curved $`H = 0`$ Ring Recoil

*Provenance: `archive_149/source table` (`straight_mean`, `ring_endpoints`, `initial_core_charge_added`) and `archive_149/measurements.json` (`charges`, `inertia`).*

| Subsystem / Quantity | Parameters | Mode $`m = 2`$ | Mode $`m = 3`$ | Control / Grid |
|---|---|---:|---:|---|
| Subthreshold straight-vortex $`\nu/a`$ | $`a = 0.00784, \alpha = 0.003095, aR = 2`$ | `0.967016` | `1.403523` | `res = 24, end = 24` |
| Literal vs relaxed $`\delta Q/I`$ | $`O(A^2)`$ straight vortex (`res = 24`) | `0.06761` / `-0.08632` | `0.15524` / `-0.08925` | Sign inversion |
| Independent $`-\partial_a\nu_{\mathrm{phys}}`$ | `res = 24, end = 24, step = 0.005` | `-0.08631` | `-0.08922` | Matches relaxed $`\delta Q/I`$ |
| Free curved ring line-loss & turn | Fine grid `16`, amp `0.06` | `2.1` / `-0.4150` | `2.1` / `-0.3320` | $`\min D > 0.9904`$ (`guidemean`) |
| Charge-conserving kick $`\delta P/\delta v`$ | $`m = 2`$, fine grid `16`, 3 windows | `16460` / `18492` | `11963` | Before $`\sigma = 2.1`$ |
| Velocity-shift kick $`\delta P/\delta v`$ | $`m = 2`$, fine grid `16`, 3 windows | `5602` / `-11291` | `23005` | Kick-dependent sign |

---

## 5. Tier III · Honest Mathematical Exclusions and Explicit `OPEN` Ledger

In strict adherence to our three-tier epistemic discipline, every theorem in Sections 2–4 is scoped strictly to its stated PDE hypotheses, and every unresolved wall across sealed source Packages 147, 148, and 149 is recorded below without overclaiming:

1. **Finite-time memory sign non-decidability (Packages 147–148).** Uniform-jet recoil cancels at $`O(T_0^{-5})`$, inertial curvature moments $`(m_0, m_1)`$ share identical signs for opposite-memory equal-work witnesses $`A`$ and $`B`$, unseen radial shells flip $`C_2`$ without altering any observation inside $`R = 1.08`$ through $`\tau = 40`$, and 3D flipped-dipole evolutions ($`120^3 \to 144^3`$) fail plateau (`0/14`) and grid-convergence checks.
2. **Quadrupole bath & halo non-closure (Package 149).** Regular weak-field quadrupole packets at $`K \neq 0`$ have an absolutely continuous frequency spectrum (normalized isotropic free time-domain response $`15 j_2(k_z c t)/(k_z c t)^2`$) with no isolated spectral line and fail two-moment closure ($`\mathrm{Var}_{d^2}(\mu^2) = 4/147`$); finite-density radial halo fits $`A/r + B`$ flip sign across boxes, grids, and phases.
3. **Antiphase $`H = 1 + 1`$ pair barrier & aperture sensitivity (Package 149).** Primary initial ratios $`\lvert U\rvert/(I\Delta\Omega^2)`$ span `1.886`–`9.001` (outward `[1.88, 9.01]`, above the fixed-$`R`$ $`1/4`$ separatrix threshold); in the free 3D runs, southern caps join by $`t = 0.3`$ in the $`\alpha = 0.01`$ series and at $`t \approx 0.38943`$ ($`96^3`$) / $`0.50069`$ ($`128^3`$) in the two $`\alpha = 0.003095`$ series without a full phase revolution, initial relative work flips sign under smooth northern-field preparation at identical southern preimages, and outer aperture work deficits flip sign on $`192^3`$ at $`t = 3.2`$.
4. **Guided curved-ring persistence & inertia (Package 149).** For the straight vortex, two numerical subthreshold levels converge across three outer radii and two resolutions (`0.967016`, `1.403523`), but existence of an exact infinite-domain eigenfunction and spectral completeness are not proved. Transferring straight-vortex bound modes obeys $`R\varkappa_\psi < \lvert m\rvert`$ while the closed curved ring has an open exterior phase channel for all $`\nu_{\mathrm{phys}} > 0`$ (and open latitudinal channel for $`\nu_{\mathrm{phys}} > \lvert a\rvert`$); free curved rings lose their single north-pole preimage line by $`\sigma = 2.1`$ (shorter than one straight-mode period), early $`\delta P/\delta v`$ signs depend on the canonical kick family (`+16460 / +18492 / +11963` vs `+5602 / -11291 / +23005`), and the self-consistent closed-ring mean profile remains `OPEN`.

### Table 6 · Explicit `OPEN` Ledger and Sealed source Archive Provenance

| Open Wall / Problem | Exact Status & Obstruction | Primary Archive Provenance |
|---|---|---|
| Unrestricted near-threshold memory signature & finite-$`\varepsilon`$ asymptotics | Positivity checked on tested spaces at $`s_c/2, s_c, 2s_c`$; uniform finite-$`\varepsilon`$ late asymptotics and open-mode isolation remain open | `archive_147/OPEN.md`, `archive_147/source table` |
| Infinite-time receiver displacement & continuum limit of 3D dipole shift | Unseen radial shells flip $`C_2`$ with identical $`\tau \le 40`$ history; $`120^3 \to 144^3`$ fails plateau (`0/14`) and mesh-phase controls; continuum limit remains open | `archive_148/OPEN.md`, `archive_148/source table` |
| Finite-density quadrupole pole & asymptotic radial halo law | Weak-field spectrum is absolutely continuous with $`4/147`$ moment non-closure; finite-density pole existence and asymptotic $`A/r + B`$ halo sign remain open | `archive_149/OPEN.md`, `archive_149/BATH.md`, `archive_149/source table` |
| Persistent two-center $`H = 1 + 1`$ pair & asymptotic $`H = 2`$ relaxation | Tested pairs span `1.886`–`9.001` (`[1.88, 9.01]`) above the fixed-$`R`$ `1/4` threshold and join caps by $`t = 0.3`$ ($`\alpha = 0.01`$) and at $`t \approx 0.38943 / 0.50069`$ ($`\alpha = 0.003095`$); long-lived two-center minimum and asymptotic torus defect remain open | `archive_149/OPEN.md`, `archive_149/PAIR.md`, `archive_149/source table` |
| Exact infinite-domain straight-vortex eigenfunctions, curved-ring mean profile, quality factor, & late inertia | Straight-vortex subthreshold levels (`0.967016`, `1.403523`) are numerically converged across 3 outer radii and 2 resolutions, but infinite-domain eigenfunction existence and spectral completeness are not proved; free curved rings have open phase channel ($`\nu_{\mathrm{phys}} > 0`$), lose single preimage line at $`\sigma = 2.1`$, and early kick recoil depends on preparation; self-consistent curved-ring mean profile, $`\nu/\Gamma_{\mathrm{rad}}`$, and late inertia remain open | `archive_149/OPEN.md`, `archive_149/RING.md`, `archive_149/source table` |

---
