# Protocol `LAB_03`: Dynamic-Gap Purcell Qubit Stasis (`F_P(1) = 1`) and MQT-Bounded Critical Kinetic-Inductance Sensing at `20 mK`

**Author:** Vladimir Zuikov (Independent Researcher, ORCID `0009-0006-5973-0085`)  
**Domain:** Circuit QED · Superconducting Qubit Readout Switches · Quantum-Limited Cryogenic Sensing

---

## 1. Objective & Core Discriminating Prediction

Verify two coupled cryogenic circuit-QED laws derived from the bias-tunable constitutive stiffness parameter $`b = 1 - (I_{\mathrm{bias}}/I_c)^2 \in (0, 1]`$ and exact differential kinetic inductance $`L_{\mathrm{diff}}(b; \alpha) = L_0(b^{-3/2} + 2\alpha)/(1 + 2\alpha)`$:

1. **Dynamic-gap Purcell stasis (`F_P(1) = 1` exact normalization):** Coupling a `5.0 GHz` transmon qubit ($`x_q = f_q / f_0 = 0.5`$, $`f_0 = 10.0\,\mathrm{GHz}`$) to a bias-tunable two-mode gapped metamaterial bath normalized to exact unity at zero bias ($`F_P(b = 1) \equiv 1`$) yields a sharp interior radiative relaxation minimum:
   - **3D metamaterial bath:** Exact optimum at $`b_{\mathrm{opt,3D}}^{\mathrm{can}} = 0.5625`$ ($`I_{\mathrm{bias}}/I_c = 0.6614`$; $`0.56261`$ at $`\alpha = 0.003095`$) under coupling to the canonically normalized mode (shifting smoothly to $`b_{\mathrm{opt,3D}}^{\mathrm{bare}} = 0.5000`$ under bare-field $`\vartheta`$ coupling), giving radiative Purcell suppression **`+68.63 dB`** at $`Q_0 = 10^7`$ ($`F_P = 1.370 \times 10^{-7}`$) and **`+78.63 dB`** at $`Q_0 = 10^8`$ ($`F_P = 1.370 \times 10^{-8}`$).
   - **1D dual-mode waveguide:** Under coupling specifically to the **canonically normalized mode**, $`F_{P,\mathrm{1D}}^{\mathrm{can}}(b)`$ attains a unique interior minimum at $`b_{\mathrm{opt,1D}}^{\mathrm{can}} = 0.1875`$ (`0.187684` at $`\alpha = 0.003095`$, $`I_{\mathrm{bias}}/I_c = 0.9013`$), giving **`+74.65 dB`** ($`Q_0 = 10^7`$) to **`+84.65 dB`** ($`Q_0 = 10^8`$). By contrast, coupling to the **bare/original field $`\vartheta`$** in the same 1D calculation cancels the $`b^{-1/2}`$ prefactor via $`Z_\vartheta^{-1}(b)`$ and admits **monotonic decay** of $`F_{P,\mathrm{1D}}^{\mathrm{bare}}(b)`$ toward the lowest phase-slip-safe bias $`b`$.
   - **Honest TLS-audited contrast:** Accounting for intrinsic two-level-system (TLS) relaxation $`T_{1,\mathrm{int}} \in [100, 2000]\,\mu\mathrm{s}`$ on a fast readout port ($`T_{1,\mathrm{rad,open}} = 2.0\,\mu\mathrm{s}`$), total measured $`T_{1,\mathrm{tot}}`$ switches by **`51.0×` to `1001×`** (and up to `9999.6×` on a `0.2 µs` reset port) with `1 ns` Blackman ramp non-adiabatic excitation $`P_{\mathrm{exc}} = 2.23 \times 10^{-10}`$ and `3.94 fW` superconducting Al DC bias heat (avoiding disallowed `87.5 µW` CW `50 Ω` resistive biasing).
2. **MQT/Kramers-bounded critical kinetic-inductance sensing:** Pushing a `2 mA`, `6 GHz` `NbTiN` resonator toward the $`b \to 0`$ stiffness cliff is bounded by macroscopic quantum tunneling (MQT) and thermal activation at $`b_{\mathrm{safe}} = 6.324 \times 10^{-4}`$ (`99%` 1-second survival, $`I_{\mathrm{bias}}/I_c = 0.999684`$), yielding:
   - **SQL magnetometry:** `50.2 aT/√Hz` (baseline) down to **`9.66 aT/√Hz`** (optimized loop), and `0.032 aT/√Hz` narrowband BAE within `0.240 Hz`.
   - **Yoctowatt single-photon counting:** Discrete Poisson Neyman–Pearson threshold ($`k_{\mathrm{th}} = 7`$, $`P_{\mathrm{FA}} = 2.97 \times 10^{-4} \le 10^{-3}`$, $`P_D = 0.90`$, $`\eta_{\mathrm{det}} = 0.70`$) achieves **`0.528 yW`** at `6 GHz` (`0.783 yW` at `10 GHz`, $`k_{\mathrm{th}} = 6`$).

---

## 2. Apparatus & Experimental Sequence (`20 mK`)

1. **Qubit Stasis Chip:** Planar transmon ($`f_q = 5.0\,\mathrm{GHz}`$) coupled to a flux/current-tunable superconducting metamaterial coupler ($`f_0 = 10.0\,\mathrm{GHz}`$, $`Q_0 \ge 10^6`$) biased via a purely superconducting Al DC line (`3.94 fW` dissipation). Measure $`T_1(b)`$ across $`b \in [0.1, 1.0]`$ and extract $`F_P(b) / F_P(1)`$ after subtracting the independently measured TLS baseline $`1/T_{1,\mathrm{int}}`$.
2. **Critical Sensor Chip:** `2 mA` `NbTiN` kinetic-inductance resonator (`6.0 GHz`) inside a dual Cryoperm + superconducting Pb magnetic shield at `20 mK`. First measure the dark switching rate $`\Gamma_{\mathrm{tot}}(b)`$ to locate $`b_{\mathrm{safe}}`$ directly (`99%` 1-s survival), then measure $`\partial f_r / \partial I`$ and calibrated single-photon click statistics vs. known attenuated `6 GHz` microwave tones.

---

## 3. Quantitative Pass / Falsification Table

| Subsystem & Metric | Quantitative Prediction | Falsification Threshold |
|---|---|---|
| Purcell switch normalization & optimum | $`F_P(1) \equiv 1`$; canonical-mode interior minimum at $`b_{\mathrm{opt,3D}}^{\mathrm{can}} = 0.5625`$ (3D; `0.5000` bare-field) or $`b_{\mathrm{opt,1D}}^{\mathrm{can}} = 0.1875`$ (1D **canonically normalized mode**; 1D bare-field $`\vartheta`$ coupling decays monotonically) | **Falsified** if, under verified coupling to the **canonically normalized mode**, $`F_P(b)`$ decreases monotonically without an interior minimum near $`b_{\mathrm{opt}}^{\mathrm{can}}`$ (note: monotonic decay is expected, not a falsification, for 1D bare-field $`\vartheta`$ coupling), or if radiative suppression falls `< 30 dB` at $`Q_0 \ge 10^6`$ |
| Differential inductance scaling $`L_{\mathrm{diff}}(b)`$ | $`L_0(b^{-3/2} + 2\alpha)/(1 + 2\alpha)`$ (distinct from secant $`L_{\mathrm{sec}}`$) | **Falsified** if measured $`\partial f_r / \partial b`$ follows linear Kerr or secant scaling down to $`b = 10^{-3}`$ |
| MQT/Kramers survival cliff (`2 mA` `NbTiN`, `6 GHz`) | $`b_{\mathrm{safe}} = 6.324 \times 10^{-4}`$ (`99%` 1-s survival) | **Falsified** if dark switching rate exceeds `1 Hz` for $`b > 5 \times 10^{-3}`$ in a verified single-mode, vibration-isolated chip |

---

## 4. Key Confounders & Epistemic Scope

- **TLS floor saturation:** When $`T_{1,\mathrm{rad,closed}} \gg T_{1,\mathrm{int}}`$, raw $`T_{1,\mathrm{tot}}`$ saturates at $`T_{1,\mathrm{int}}`$; radiative suppression beyond TLS limits must be verified using an intentionally over-coupled readout port ($`T_{1,\mathrm{rad,open}} = 0.2–2.0\,\mu\mathrm{s}`$).
- **Thermal budget:** Never bias the coupler through a room-temperature-referenced `50 Ω` dissipative load at `20 mK` (`87.5 µW` overwhelms the mixing chamber); use persistent/superconducting Al leads.
- **Scope:** Two-mode Purcell bounds explicitly assume a gapped bath; spurious box modes inside the gap degrade suppression and must be audited via VNA transmission.
