# Protocol `LAB_05`: Exact `1:1` vs. Comoving-Damping Gauge Rectification (`Package 172.3`) and Non-Perturbative `3` vs. `5/2` High-Temperature Cumulant Jump (`Package 171.3`)

**Author:** Vladimir Zuikov (Independent Researcher, ORCID `0009-0006-5973-0085`)  
**Domain:** Nonreciprocal Wave Transport (Magnonics / Surface Acoustics / Optical Fibers) · Nonlinear Statistical Mechanics

---

## 1. Objective & Core Discriminating Predictions

Provide two sharp, model-agnostic benchtop tests directly grounded in sealed **Packages `171.3` (`856fbc0b36`)** and **`172.3` (`d0a633b160`)**:

1. **Exact Wronskian gauge law — `1:1` laboratory-damping reciprocity vs. frequency-independent comoving rectification (`172.3`):**
   For a smooth subcritical drifting dispersive layer governed by $`-(C u')' + (-2i\omega B + \sigma\gamma A v_s)u' + (-i\omega B' - \omega^2 A - i\gamma\omega A)u = 0`$ ($`C(x) > 0`$), the forward-to-backward power transmission ratio obeys the exact Liouville–Wronskian identity:
   ```math
   \frac{T_+(\omega)}{T_-(\omega)} = \exp\!\left(2\sigma \int_{-\infty}^{\infty} \frac{\gamma A v_s}{C}\,dx\right), \qquad \arg\!\left(\frac{t_+}{t_-}\right) = -2\omega \int_{-\infty}^{\infty} \frac{B}{C}\,dx \pmod{2\pi}.
   ```
   - **Stationary laboratory-frame damping ($`\sigma = 0`$, e.g. static Gilbert/substrate damping):** Power transmission is **strictly reciprocal (`1.00000000 : 1`)** at every frequency $`\omega`$, *even when the transmission phase is strongly nonreciprocal* and backward wave packets experience large transient dwell-time delays inside the layer!
   - **Comoving-frame damping ($`\sigma = 1`$, e.g. viscous/conduction-electron drag comoving with drift velocity $`v_s(x)`$):** Power transmission rectifies by a **strictly frequency-independent** exponential factor (reference benchmark: **`882.69651557 : 1`** in harmonic BVP across $`\omega \in [0.5, 4.0]`$, verified at **`882.697442 : 1`** in `4800`-node time-domain pulses vs. `1.000043 : 1` at $`\sigma = 0`$).
2. **Non-perturbative high-temperature heat-capacity cumulant jump (`3` vs. `5/2`) and interior peak (`171.3`):**
   For a 4D single-mode canonical system with Born–Infeld + quartic determinantal Hamiltonian $`H_\alpha(v, \pi)`$ and exact phase-space Jacobian $`\sqrt{\det A} = \sqrt{1 + \lvert v\rvert^2}`$, the normalized energy-variance cumulant $`C_\alpha(\tau) = \beta^2 \mathrm{Var}_\beta(H_\alpha)`$ ($`\tau = k_B T / E_0`$) jumps discontinuously at infinite temperature:
   - **Pure Born–Infeld ($`\alpha = 0`$):** $`C_0(\tau) = 3 - (1 + 2\tau)^{-2}`$ rises monotonically from `2` to **`3`**.
   - **Any nonzero quartic coupling ($`\alpha > 0`$):** $`\lim_{\tau \to \infty} C_\alpha(\tau) = \mathbf{5/2}`$ holds for every fixed $`\alpha > 0`$. This asymptotic limit alone does **not** prove an interior peak for arbitrary $`\alpha > 0`$; rather, strict overshoot above `5/2` (and hence an interior maximum) is **rigorously certified at the three tested values $`\alpha \in \{0.003095, 0.1, 1.0\}`$**: at $`\alpha = 0.003095`$, peak **`2.940969`** at $`\tau = 3.031959`$ (rigorously enclosed $`C_{\mathrm{lower}} = 2.911852 > 2.90`$ at $`\tau = 3.000`$); at $`\alpha = 0.1`$, peak `2.709055` at $`\tau = 1.352239`$ ($`C_{\mathrm{lower}} = 2.655684 > 2.5`$ at $`\tau = 1.375`$); and at $`\alpha = 1.0`$, peak `2.582956` at $`\tau = 1.639776`$ ($`C_{\mathrm{lower}} = 2.523494 > 2.5`$ at $`\tau = 1.625`$).

---

## 2. Experimental Apparatus & Implementation

1. **Test A (Drifting Spin-Wave / Acoustic Layer):**
   - Implement a subcritical drifting 1D spin-wave (`CoFeB`/`YIG` with spin-transfer drift $`v_s(x)`$) or acoustoelectric (`LiNbO_3`/semiconductor) layer between symmetric ports.
   - Sweep probe frequency across an octave ($`\omega \in [\omega_0, 4\omega_0]`$) and measure both magnitude $`T_+(\omega)/T_-(\omega)`$ and differential phase $`\arg(t_+/t_-)`$ in two regimes: (i) static substrate-dominated loss ($`\sigma \approx 0`$) and (ii) carrier-drift-dominated comoving loss ($`\sigma \approx 1`$).
   - Verify with pulsed time-domain packets at late integration times (`t` long enough that $`< 10^{-4}`$ energy remains trapped in the layer) so transient dwell lag is never misread as steady-state power rectification.
2. **Test B (Analog / Cryogenic Nonlinear Oscillator Cumulant Measurement):**
   - Realize the 2-DOF relativistic/determinantal oscillator (e.g., dual-mode nonlinear kinetic-inductance superconducting circuit or optomechanical membrane with calibrated Born–Infeld saturation and tunable quartic stiffness $`\alpha`$) coupled to a variable-temperature white-noise thermal bath.
   - Sample equilibrium energy fluctuations $`\mathrm{Var}_\beta(H)`$ over $`\tau \in [0.1, 20]`$ and plot $`C(\tau) = \beta^2 \mathrm{Var}_\beta(H)`$ to detect the non-monotonic turnover from the peak (`~2.71–2.94`) down toward `2.50`.

---

## 3. Quantitative Pass / Falsification Table

| Test | Analytical & Sealed Prediction (`171.3` / `172.3`) | Falsification Threshold |
|---|---|---|
| Stationary-damping layer ($`\sigma = 0`$) | $`T_+(\omega)/T_-(\omega) \equiv 1.00000000`$ at all $`\omega`$ while $`\arg(t_+/t_-) \propto \omega`$ | **Falsified** if steady-state $`\lvert T_+/T_- - 1\rvert > 0.05`$ after full pulse exit under verified $`\sigma = 0`$ static loss |
| Comoving-damping layer ($`\sigma = 1`$) | $`T_+(\omega)/T_-(\omega) = \exp(2\int \gamma A v_s/C\,dx)`$ independent of $`\omega`$ (`882.70 : 1` reference) | **Falsified** if $`\ln(T_+/T_-)`$ varies by `> 10%` across a `4×` frequency band in a dispersionless subcritical layer |
| High $`T`$ canonical cumulant ($`\alpha > 0`$) | Asymptotic limit `2.500` for every fixed $`\alpha > 0`$; strict overshoot above `2.5` certified at the three tested values $`\alpha \in \{0.003095, 0.1, 1.0\}`$ (e.g. peak `2.941` at $`\alpha = 0.003095`$, descending to `2.500`) | **Falsified** if $`C(\tau)`$ rises monotonically to `3.0` (pure root) or `2.0` (missing Jacobian) at calibrated $`\alpha > 0`$, or fails to overshoot `2.5` at the certified parameter points $`\alpha \in \{0.003095, 0.1, 1.0\}`$ |

---

## 4. Key Confounders & Epistemic Scope

- **Truncated pulse windows:** In `172.3`, premature readout at early times (`t = 12`) traps `> 50%` of backward pulse energy inside the layer, creating a fake apparent rectification even at $`\sigma = 0`$; always confirm residual core energy `< 10^{-4}`.
- **Subcriticality & pole exclusion:** The exact Wronskian ratio requires finite scattering amplitudes and $`C(x) > 0`$; arbitrary sign-changing $`1 + \sigma B v_s/C`$ can introduce real outgoing poles outside the certified reference regime.
- **Peak existence & uniqueness:** The asymptotic limit $`\lim_{\tau\to\infty} C_\alpha(\tau) = 5/2`$ holds for every fixed $`\alpha > 0`$ but does not by itself prove an interior maximum for all $`\alpha > 0`$; strict exceedance above `5/2` is rigorously certified at the three tested values $`\alpha \in \{0.003095, 0.1, 1.0\}`$ (`2.911852 > 2.90`, `2.655684 > 2.5`, `2.523494 > 2.5`), while universal interior exceedance and global uniqueness of the peak for arbitrary $`\alpha > 0`$ remain open mathematical boundaries (`Package 171.3`).
