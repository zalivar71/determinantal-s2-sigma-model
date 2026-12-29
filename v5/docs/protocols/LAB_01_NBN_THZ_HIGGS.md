# Protocol `LAB_01`: Terahertz Higgs–Schmid Mode Softening and Doppler Splitting in Current-Biased Thin-Film `NbN`

**Author:** Vladimir Zuikov (Independent Researcher, ORCID `0009-0006-5973-0085`)  
**Domain:** Ultrafast Terahertz Spectroscopy · Unconventional & Dirty-Limit Superconductivity

---

## 1. Objective & Core Discriminating Prediction

Distinguish a potential-free determinantal $`S^2`$ effective superconducting response from standard Ginzburg–Landau (GL) and Kerr constitutive laws via the DC-supercurrent softening of the collective Higgs–Schmid amplitude mode $`\omega_H(I)`$ and its nonreciprocal Doppler splitting in thin-film `NbN`.

- **Determinantal softening vs. GL:** Under uniform supercurrent $`I`$ normalized to the Higgs critical scale $`I_c^{\mathrm{Higgs}}`$, the determinantal dispersion predicts a factor-of-two deeper softening than optical GL:
  ```math
  \frac{\omega_H(0.9\,I_c^{\mathrm{Higgs}})}{\omega_H(0)} = 0.4359 \quad \text{(Determinantal)} \qquad \text{vs.} \qquad 0.9070 \quad \text{(Optical GL,\ }-51.9\%\text{ departure)}.
  ```
  For a reference `NbN` film with baseline zero-current normalization $`f_H(0) = 2\Delta_0/h = 1.2000\,\mathrm{THz}`$ (dark in linear THz at $`I = 0`$ by equatorial $`\mathbb{Z}_2`$ parity), the driven 1D BVP numerical absorption peak sits at **`1.1671 THz`** (`1.167 THz`) at $`I / I_c^{\mathrm{Higgs}} = 0.3`$, and shifts down at $`I / I_c^{\mathrm{Higgs}} = 0.9`$ to the homogeneous ($`k = 0`$) **analytical mode frequency `0.5231 THz`** ($`0.4359 \times 1.2000\,\mathrm{THz}`$) versus the **numerical 1D BVP absorption peak `0.5323 THz`** (`+1.8%` upward shift from the finite Gaussian-beam $`k_x`$ spread), evaluated at weak-coupling benchmark $`a = 0.05, j_{\mathrm{THz}} = 0.0450`$ and reconciled with static Meissner screening $`\lambda_{L,\perp}(0.9\,I_c^{\mathrm{BI}})/\lambda_L(0) = 1.4695`$ (`+33.3%` above GL).
- **Nonreciprocal Doppler splitting & subluminal causality:** Counter-propagating finite $`k_x`$ Higgs excitations experience an exact nonreciprocal frequency tilt $`\Delta\omega_D = -2 a j k_x / (1 + j^2)`$ while obeying the exact subluminal-causality identity $`(1 + j^2 - a\lvert j\rvert)^2 - D_0 = (1 + j^2)(a - \lvert j\rvert)^2 \ge 0`$, which is **nonnegative everywhere and vanishes at $`a = 0`$** (as well as at the gap-closing boundary $`\lvert j\rvert = a`$, remaining strictly positive on the sub-critical gapped domain $`0 \le \lvert j\rvert < a < 1`$).

---

## 2. Sample, Cryogenic Bias, and Prescribed Drive Specification

1. **Sample:** Disordered `NbN` microbridge (`10–20 nm` thick, $`T_c \approx 11–14\,\mathrm{K}`$, $`2\Delta_0/h \approx 1.0–1.2\,\mathrm{THz}`$) on low-loss `MgO` or `Si` substrate with wide tapered current leads to suppress edge vortex entry.
2. **Cryogenic Stage:** `4.2 K` (or `< 2 K` pumped He) optical cryostat with low-noise pulsed DC supercurrent bias (`1–10 µs` flat-top pulses synchronized to the THz laser repetition rate to eliminate Joule heating).
3. **Prescribed Moor–Volkov–Efetov (MVE) Drive:** Because exact equatorial $`\mathbb{Z}_2`$ parity forbids direct linear $`\delta\theta\,\delta A_\mu`$ coupling at zero DC bias, the linear THz probe ($`E_0 \parallel I_{\mathrm{DC}}`$, `0.2–2.0 THz` broadband TDS or narrowband multi-cycle THz pulse) couples strictly via the current-activated MVE drive $`\propto x_I E_0`$ ($`x_I = I/I_c^{\mathrm{Higgs}}`$).
4. **Control Checks:** (a) Reverse DC bias polarity ($`I \to -I`$) to separate Doppler shift from symmetric thermal gap suppression; (b) measure orthogonal polarization ($`E_0 \perp I_{\mathrm{DC}}`$) where the MVE linear Higgs channel vanishes; (c) simultaneously monitor the inductive kinetic-inductance shift $`\Delta L_k(I)`$ at GHz probe frequencies (`+15.1%` at `0.5 I_c`, `+63.1%` at `0.8 I_c`).

---

## 3. Quantitative Pass / Falsification Table

| Observable | Determinantal Prediction | Standard Optical GL Baseline | Falsification Threshold |
|---|---|---|---|
| Normalized mode frequency $`\omega_H(0.9\,I_c^{\mathrm{Higgs}})/\omega_H(0)`$ | `0.4359` (`I = 0` baseline `1.2000 THz`; `0.3 I_c` peak `1.1671 THz`; `0.9 I_c` analytic `0.5231 THz` vs. BVP peak `0.5323 THz`) | `0.9070` (`1.088 THz`, `-51.9%` contrast) | Ruled out if $`\omega_H(0.9\,I_c)/\omega_H(0) > 0.70`$ with confirmed uniform supercurrent and $`\Delta T < 0.2\,\mathrm{K}`$ |
| Static transverse penetration depth $`\lambda_{L,\perp}(0.9\,I_c^{\mathrm{BI}})/\lambda_L(0)`$ | `1.4695` (`+33.3%` over GL, `+24.0%` over Kerr) | `1.102` (GL) / `1.185` (Kerr) | Ruled out if $`\lambda_{L,\perp}(0.9\,I_c)/\lambda_L(0) < 1.25`$ |
| Zero-bias linear coupling ($`I = 0`$) | Strictly zero (`Z_2` parity obstruction) | Zero (symmetry-protected) | Nonzero linear $`1\omega`$ Higgs peak at verified $`I = 0`$ indicates extrinsic symmetry breaking |

---

## 4. Key Confounders & Epistemic Scope

- **Quasiparticle heating:** Must be separated via pulse-width variation and $`I \to -I`$ lock-in subtraction.
- **Vortex creep near $`I_c`$:** Constrict bridge width below the Pearl length $`\Lambda_P = 2\lambda_L^2/d`$ to guarantee uniform current density.
- **Scope:** Linear THz spectral response assumes a prescribed MVE drive; nonlinear back-reaction of large-amplitude THz fields on the equilibrium condensate is outside the linear protocol.
