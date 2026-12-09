# Protocol `LAB_04`: Phase-Selective 3D Hopfion Triad Crosstalk (`FeGe` / `Ir/Co/Pt`) and Subsonic AFM Magnonic Waveguide Isolation

**Author:** Vladimir Zuikov (Independent Researcher, ORCID `0009-0006-5973-0085`)  
**Domain:** 3D Nanomagnetism · Topological Spintronics · Nonlinear Antiferromagnetic Magnonics

---

## 1. Objective & Core Discriminating Predictions

Test two independent determinantal-exchange spintronic phenomena: (A) phase-selective suppression of three-body crosstalk in 3D magnetic hopfion arrays, and (B) subsonic one-way magnonic isolation in an antiferromagnetic (AFM) or synthetic antiferromagnet (SAF) waveguide.

- **A. Phase-selective `90°` vs. `60°` hopfion triad crosstalk:** For three 3D hopfions at nearest-neighbor spacing $`d/R_H = 2.20`$, the exact quadratic inclusion–exclusion identity yields an irreducible three-body overlap shift $`18 F''_\alpha(1)\epsilon^4`$. Archived 3D Riemannian relaxations show that for in-phase parallel triads ($`\Delta\phi = 0`$), switching from a `60°` equilateral triangle to a `90°` square-lattice L-triad suppresses three-body crosstalk by $`\lvert V_{3\mathrm{B}}(60^\circ)\rvert / \lvert V_{3\mathrm{B}}(90^\circ)\rvert = 5.34\times`$ (`5.3392` on a `48³` grid, corresponding to inverted ratio $`\lvert V_{3\mathrm{B}}(90^\circ)\rvert / \lvert V_{3\mathrm{B}}(60^\circ)\rvert = 0.1873`$; `2.92×` / `0.3428` on `36³`). By contrast, twisting the internal phases by `120°` already cancels most of the `60°` overlap (`-0.283%` of $`E_1`$), so switching `60° -> 90°` slightly increases the weak residual to $`\lvert V_{3\mathrm{B}}(90^\circ)\rvert / \lvert V_{3\mathrm{B}}(60^\circ)\rvert = 1.0966`$ (`1.097×`, i.e., $`\lvert V_{3\mathrm{B}}(60^\circ)\rvert / \lvert V_{3\mathrm{B}}(90^\circ)\rvert = 0.9119`$).
- **B. Subsonic AFM/SAF one-way waveguide horizon:** In a current-driven AFM/SAF waveguide with dimensionless Néel-vector gradient $`g_0`$ and determinantal quartic parameter $`\alpha`$, the one-way horizon threshold obeys the exact cubic $`2\alpha s_{\mathrm{ow}}^3 + s_{\mathrm{ow}}^2 - g_0^2 = 0`$, setting a strictly subsonic threshold
  ```math
  g_0 > \sqrt{1 + 2\alpha} \quad (= 1.003090 \text{ at } \alpha = 0.003095).
  ```
  In the prescribed-coefficient 1D damped scattering BVP ($`\eta = 0.002`$), subsonic operating points ($`g_0 = 1.5, 2.0`$) achieve **`62.21–66.36 dB`** (`62.2–66.4 dB`) forward-to-backward isolation with forward transmission $`\lvert S_{21}\rvert^2 = 0.2455–0.4836`$, while maintaining `~170×` lower third-harmonic distortion than a hardening $`+p^4/8`$ Kerr waveguide ($`g_0 = 0.8, \xi = 0.20, L/\lambda = 0.60`$).

---

## 2. Experimental Platforms & Measurement Procedures

1. **3D Hopfion Triad Array (`FeGe` / `Ir/Co/Pt` Multilayers):**
   - Nucleate individual 3D hopfion rings ($`R_H \approx 40–100\,\mathrm{nm}`$) in patterned chiral `FeGe` nanodisks or `Ir/Co/Pt` multilayers arranged in two lithography masks at fixed $`d/R_H = 2.20`$: equilateral `60°` triads and right-angle `90°` triads.
   - Control internal azimuthal helicity phase (in-phase vs. `120°`-twisted) via localized chiral spin-orbit torque or tilted field initialization, and image the 3D magnetization vector field via soft X-ray laminography / Lorentz TEM while measuring the collective breathing-mode resonance shift $`\Delta f_{123}`$ via broadband FMR/TR-MOKE to isolate the three-body residual $`\Delta E_{123} = E_{123} - \sum E_{ij} + \sum E_i`$.
2. **AFM / SAF Magnonic Waveguide (`NiO`, `α-Fe_2O_3`, or `CoFeB/Ru/CoFeB` SAF):**
   - Pattern a `1D` spin-wave strip with two symmetric inductive CPW antennas (`Port 1` and `Port 2`) separated by a spin-Hall-biased drift region (`Pt` heavy-metal overlayer controlling $`g_0`$).
   - Measure full 2-port scattering parameters $`\lvert S_{21}(\omega)\rvert^2`$ and $`\lvert S_{12}(\omega)\rvert^2`$ across the subsonic threshold $`g_0 = 1.003`$, alongside third-harmonic generation at $`3\omega`$ under high-amplitude RF drive.

---

## 3. Quantitative Pass / Falsification Table

| Test Channel | Quantitative Prediction | Falsification Threshold |
|---|---|---|
| Hopfion triad crosstalk (`60°` vs. `90°`, $`d/R_H = 2.20`$) | In-phase: $`\lvert V_{3\mathrm{B}}(60^\circ)\rvert / \lvert V_{3\mathrm{B}}(90^\circ)\rvert = 5.34`$ (`48³`; `2.92` on `36³`), i.e. $`\lvert V_{3\mathrm{B}}(90^\circ)\rvert / \lvert V_{3\mathrm{B}}(60^\circ)\rvert = 0.1873`$; `120°`-twisted: $`\lvert V_{3\mathrm{B}}(90^\circ)\rvert / \lvert V_{3\mathrm{B}}(60^\circ)\rvert = 1.097`$ ($`\lvert V_{3\mathrm{B}}(60^\circ)\rvert / \lvert V_{3\mathrm{B}}(90^\circ)\rvert = 0.912`$) | **Falsified** if in-phase suppression ratio $`\lvert V_{3\mathrm{B}}(60^\circ)\rvert / \lvert V_{3\mathrm{B}}(90^\circ)\rvert`$ stays within `1.0 ± 0.3` (equivalently $`\lvert V_{3\mathrm{B}}(90^\circ)\rvert / \lvert V_{3\mathrm{B}}(60^\circ)\rvert \approx 1.0`$) for verified in-phase triads, or fails to collapse near `~0.91` ($`\lvert V_{3\mathrm{B}}(90^\circ)\rvert / \lvert V_{3\mathrm{B}}(60^\circ)\rvert \approx 1.10`$) upon `120°` phase twisting |
| AFM/SAF subsonic one-way isolation | **`62.2–66.4 dB`** ($`\lvert S_{21}\rvert^2 = 0.2455–0.4836`$) above $`g_0 > \sqrt{1 + 2\alpha}`$ | **Falsified** if nonreciprocal isolation remains `< 10 dB` across the subsonic horizon regime after subtracting linear Oersted/DMI asymmetry |
| Waveguide harmonic distortion | `~170×` lower $`3\omega`$ harmonic distortion than matched Kerr at $`\xi = 0.20, L/\lambda = 0.60`$ | **Falsified** if steepening matches Kerr shock length ($`L/\lambda \approx 1.29`$) |

---

## 4. Key Confounders & Epistemic Scope

- **Continuum convergence & dipolar fields:** The `5.34×` (`48³`) vs. `2.92×` (`36³`) hopfion ratio reflects finite-grid exchange relaxations; magnetostatic stray fields in `Ir/Co/Pt` must be calibrated out via paired dimer measurements $`E_{ij}`$.
- **Time-domain stability of the AFM plateau:** The `62.2–66.4 dB` isolation is derived from the steady-state prescribed-coefficient 1D BVP; uniform supercritical plateaus exhibit a positive temporal growth rate ($`\mathrm{Re}\,s = +0.01020 > 0`$ at $`g_0 = 1.5, k = 1`$), so experiments must use short pulsed spin-Hall bias or finite-length stabilizing boundaries to avoid self-oscillation.
