# Protocol `LAB_02`: Shock-Free Propagation and Quadratic Mismatch Scaling in a `20 nm` `NbTiN` Dual Born–Infeld JTWPA

**Author:** Vladimir Zuikov (Independent Researcher, ORCID `0009-0006-5973-0085`)  
**Domain:** Cryogenic Microwave Engineering · Superconducting Traveling-Wave Parametric Amplifiers (TWPAs)

---

## 1. Objective & Core Discriminating Prediction

Test the exact Boillat–Plebański shock-free propagation theorem on a `20 mK` superconducting transmission line pairing a softening nonlinear kinetic inductance $`L(I)`$ with a dual stiffening nonlinear capacitance $`C(V)`$ (`QPS` / dual element) in a `50 Ω` ladder (`L_0 = 0.1 nH`, `C_0 = 40 fF`, Bragg cutoff `159.15 GHz`, pump `8.0 GHz`).

- **Exact zero-harmonic-generation invariant:** When the inductive and capacitive nonlinearities satisfy the dual Born–Infeld matching condition ($`\delta_{\mathrm{mis}} = 0`$, $`\alpha = 0`$), a unidirectional traveling pump wave preserves $`\lambda_+ \equiv 1`$ identically with **zero third-harmonic generation** (`-220.00 dB` numerical floor; steepening ratio `1.000` on `400`- and `800`-cell continuum grids and on the `1000`-cell discrete ladder), versus `-18.05 dB` in a matched Kerr JTWPA (`1.675×` steepening, `L_shock = 3.72 λ_p` in the continuum; `1.552×` steepening, `L_shock = 4.22 λ_p` on the `1000`-cell ladder) and **`-11.55 dB` in the continuum model** (`40.365×` steepening, `L_shock = 1.54 λ_p`) versus **`-10.33 dB` on the discrete `1000`-cell ladder** (`3.849×` steepening, `L_shock = 2.03 λ_p`) for a one-sided `NbTiN` line ($`C = C_0`$) at $`I_p / I_c = 0.50`$.
- **Quadratic mismatch scaling ($`\delta_{\mathrm{mis}}^2`$):** Under fabrication mismatch $`\delta_{\mathrm{mis}} = \lvert C_{\mathrm{nl}}/L_{\mathrm{nl}} - 1\rvert > 0`$, across the three tested continuum mismatch points ($`\delta_{\mathrm{mis}} \in \{1\%, 5\%, 10\%\}`$: `-48.92 dB`, `-34.92 dB`, `-28.88 dB`) third-harmonic power agrees with quadratic $`\delta_{\mathrm{mis}}^2`$ scaling **within `0.02 dB`** (`+14.00 dB` vs `13.98 dB` from `1%` to `5%`, and `+6.03 dB` vs `6.02 dB` from `5%` to `10%`), reaching **`-49.15 dB`** at `1%` mismatch on the discrete `1000`-cell ladder (`31.1 dB` cleaner than Kerr and `38.8 dB` cleaner than the one-sided `1000`-cell ladder).
- **Phase-matched 3WM gain:** Under weak DC bias ($`i_{\mathrm{dc}} = 0.06`$, $`I_p/I_c = 0.75`$, `2000` cells), a separable dual line delivers **`23.65 dB`** co-propagating three-wave-mixing (3WM) gain across a `3.52 GHz` intrinsic $`\Delta k = 0`$ bandwidth (vs. `16.14 dB` 4WM Kerr at $`I_p/I_c = 0.45`$), whereas exact coupled Born–Infeld cancels co-propagating 3WM identically ($`H_{\phi\phi\phi} + 3(H_{\phi\phi}/H_{qq})H_{qq\phi} = 0`$) and isolates gain in the counter-propagating channel ($`-4 i_{\mathrm{dc}} b_{\mathrm{dc}}^2`$).

---

## 2. Fabrication & Cryogenic Measurement Setup

1. **Device Family (On-Chip A/B/C Comparison):** Fabricate three co-located `1000`-cell `50 Ω` coplanar waveguides on the same `20 nm` `NbTiN` wafer:
   - **Line A (Control):** Standard one-sided kinetic-inductance `NbTiN` line with linear `SiN_x` ground capacitance ($`C = C_0`$).
   - **Line B (Dual BI Target):** `NbTiN` kinetic-inductance spine shunted by tuned stiffening capacitive elements targeting $`\delta_{\mathrm{mis}} \in \{1\%, 2\%, 5\%, 10\%\}`$ across sibling chips.
   - **Line C (Calibration Thru):** Linear low-power `50 Ω` CPW for absolute VNA and spectrum-analyzer power calibration at `8 GHz` and `24 GHz`.
2. **Measurement Stage:** `20 mK` dilution refrigerator with cryogenic directional couplers, `-60 dB` input attenuation, `8 GHz` low-phase-noise pump synthesizer, and calibrated `4–28 GHz` HEMT readout chain measuring both $`P_{3\omega}(24\,\mathrm{GHz}) / P_\omega(8\,\mathrm{GHz})`$ and small-signal VNA gain $`S_{21}(f_s)`$ under `0–10%` DC bias.

---

## 3. Quantitative Pass / Falsification Table

| Line Architecture ($`I_p / I_c = 0.50`$, `8 GHz` pump) | Third-Harmonic Ratio $`P_{3\omega}/P_\omega`$ | Wavefront Steepening Ratio | Falsification Threshold |
|---|---|---|---|
| One-sided `NbTiN` control (`C = C_0`) | `-11.55 dB` (continuum, `L_shock = 1.54 λ_p`) / **`-10.33 dB`** (`1000`-cell ladder, `L_shock = 2.03 λ_p`) | `40.365×` (continuum) / `3.849×` (ladder) | Control check: must exhibit strong $`3\omega`$ shock |
| Standard Kerr JTWPA (`C = C_0`) | `-18.05 dB` (continuum `3.72 λ_p` / ladder `4.22 λ_p`) | `1.675×` (continuum) / `1.552×` (ladder) | Baseline benchmark |
| Dual BI JTWPA (`1%` mismatch) | **`-48.92 dB`** (continuum) / **`-49.15 dB`** (`1000`-cell ladder; ideal `-220.00 dB`) | `1.000×` (continuum) / `1.003×` (ladder, shock-free) | **Falsified** if $`P_{3\omega}/P_\omega > -30\,\mathrm{dB}`$ at verified $`\delta_{\mathrm{mis}} \le 1\%`$ or if $`P_{3\omega}`$ departs materially from $`\delta_{\mathrm{mis}}^2`$ scaling across tested `{1%, 5%, 10%}` chips |

---

## 4. Key Confounders & Epistemic Scope

- **Bragg dispersion & impedance ripples:** Keep `3 f_p = 24 GHz << f_Bragg = 159 GHz` and wirebond-matched `50 Ω` ports (`|S_11| < -18 dB`) so Fabry–Pérot standing waves do not mimic $`\delta_{\mathrm{mis}}`$.
- **Microwave losses:** Measure insertion loss at `8` and `24 GHz` directly on Line C and correct $`P_{3\omega}/P_\omega`$ for linear cable/dielectric attenuation.
- **Scope:** Coupled Born–Infeld zero-3WM cancellation vs. separable-dual 3WM gain is an architectural choice tested directly by comparing co- and counter-propagating signal injection.
