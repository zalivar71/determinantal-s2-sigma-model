# The Determinantal $`S^2`$ Sigma Model

[![Verification](https://github.com/zalivar71/determinantal-s2-sigma-model/actions/workflows/verify.yml/badge.svg)](https://github.com/zalivar71/determinantal-s2-sigma-model/actions/workflows/verify.yml)

**Author:** Vladimir Zuikov (Independent Researcher · ORCID [`0009-0006-5973-0085`](https://orcid.org/0009-0006-5973-0085))  
**Public GitHub Repository:** [`https://github.com/zalivar71/determinantal-s2-sigma-model`](https://github.com/zalivar71/determinantal-s2-sigma-model)  
**Permanent CERN Zenodo Index:** [All 21 Live Records (`creators.orcid:0009-0006-5973-0085`)](https://zenodo.org/search?q=creators.orcid:0009-0006-5973-0085&sort=newest)  
**Journal Submissions:** `RSPA-2026-1338` (*Proc. R. Soc. A*) · `JPhysA-126924` (*J. Phys. A*) · `NON-112071` (*Nonlinearity*)  
**Public Research Log & Popular Essays:** [Substack (`zalivar.substack.com`)](https://zalivar.substack.com) · [Medium (`medium.com/@zalivar`)](https://medium.com/@zalivar)

> **New here? Quick Navigation (No Equations Needed First):**
> - **Talk With Your Own AI (2 min):** [Drop `docs/` into ChatGPT, Claude, Gemini, or DeepSeek + 3 ready prompts](#3-talk-with-your-own-ai-about-this-world-zero-trust--big-picture-guide) · [Full AI Guide (`docs/00_HOW_TO_DISCUSS_WITH_AI.md`)](docs/00_HOW_TO_DISCUSS_WITH_AI.md)
> - **Program Disposition (What Is Covered vs. Open):** [12-Sector Audit Scoreboard](#6-12-sector-internal-audit-scoreboard) · [General Relativity Docking Table](#6b-general-relativity-docking-scoreboard-scoped-results-and-open-questions) · [Proved / Excluded / Open Breakdown](#detailed-status-breakdown-proved-vs-falsified--excluded-vs-open)
> - **Frozen Falsifiable Prediction ($`\dot\mu/\mu > 0`$, Dec 6, 2026):** [Proton-to-Electron Mass-Ratio Drift Capsule (`predictions/`)](predictions/2026-12-06-proton-electron-mass-ratio-drift/FROZEN_PREDICTION_PROTON_ELECTRON_DRIFT_2026_12_06.md) · [Standalone Verifier](predictions/2026-12-06-proton-electron-mass-ratio-drift/verify_frozen_prediction.py) · [Certificate JSON](predictions/2026-12-06-proton-electron-mass-ratio-drift/prediction_certificate.json)
> - **Plain-Language Essays & Lab Logs:** [Substack (`zalivar.substack.com`)](https://zalivar.substack.com) · [Medium (`medium.com/@zalivar`)](https://medium.com/@zalivar)
>   - **Full Cosmic Cycle (Post #12):** [Medium](https://medium.com/@zalivar/no-big-bang-singularity-no-dark-matter-no-eternal-black-holes-the-entire-life-cycle-of-the-22df30852059) · [Substack](https://zalivar.substack.com/p/from-smooth-reopening-to-black-holes)
>   - **Dark Matter / 153 SPARC Galaxies (Post #11):** [Medium](https://medium.com/@zalivar/where-did-dark-matter-go-09f2d9055abe) · [Substack](https://zalivar.substack.com/p/where-did-dark-matter-go-how-a-phase)
>   - **Flat Spacetime & Optical Gravity (Post #7):** [Medium](https://medium.com/@zalivar/our-world-actually-is-flat-and-einsteins-curved-spacetime-might-just-be-an-optical-illusion-318193ff6c93) · [Substack](https://zalivar.substack.com/p/our-world-actually-is-flat-and-einsteins)
> - **Table of Contents:** [1. Overview & Action](#1-scientific-overview) · [2. Verify in 2s (`verify_all.py`)](#2-quick-start-verification) · [3. Talk With Your AI](#3-talk-with-your-own-ai-about-this-world-zero-trust--big-picture-guide) · [4. All 10 Monographs (`docs/`)](#4-core-monographs-in-docs-10-markdown-documents) · [5. Benchmark Data (`data/`)](#5-core-exact-formulas--verified-benchmarks-datajson) · [6. Scoreboards](#6-12-sector-internal-audit-scoreboard) · [7. Contributing & License](#7-contributing-attribution--licensing)

![Determinantal S² Sigma Model — Overview](assets/hero_preview_determinantal_s2.png)

Panel (b) uses the archived spherical-shell measurements for the velocity scheme at radial step 0.0025 and time-step ratio 0.1. Panel (c) shows the analytical cold-limit force. Panel (d) plots the zero-pole meridian equation of state and an illustrative flat matter-plus-Λ curve. For the fitted likelihoods and separate optical-clock assumptions, see [BLIND_07 §2](docs/BLIND_07_LATE_COSMOLOGY.md#2-confrontation-with-late-time-bao-and-type-ia-supernovae).

---

## 1. Scientific Overview

This repository is the canonical public benchmark, documentation, and verification hub for the **potential-free determinantal $`S^2`$ sigma model** on flat $`(3+1)`$-dimensional Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta)`$, $`\eta = \mathrm{diag}(-1, 1, 1, 1)`$:

```math
\mathcal{L}_\alpha = -\bigl[F_\alpha(D) - F_\alpha(b)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha} \quad (\alpha \ge 0), \qquad D = -\det(\eta + dN^\top dN) > 0,
```

for a unit-vector field $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ ($`|N| = 1`$) over a homogeneous equatorial co-rotating background $`N_{\mathrm{bg}}(t) = (\cos(at), \sin(at), 0)`$ with $`0 \le |a| < 1`$ and $`b = s^2 = 1 - a^2`$.

- **Model inputs and results:** The action contains no potential or gauge fields. Its constitutive parameter is $`\alpha`$, and $`a`$ labels the background. The monographs cover numerical localized profiles, characteristic cones, trapped-surface bounds, and wave-memory estimates. The late-time distance fits use a separate optical-clock dictionary and fitted parameters.
- **Strict epistemological separation:** every monograph and benchmark distinguishes **PROVED** continuum theorems, **VERIFIED** multi-grid numerical certificates (`min D > 0`), **FALSIFIED / EXCLUDED** mechanisms, and **OPEN** walls.

---

## 2. Quick-Start Verification

Zero external `pip` dependencies are required — only Python 3 standard library (`math`, `cmath`, `json`, `re`, `ast`, `pathlib`, `tempfile`, `shutil`).

```bash
# Clone the canonical public repository
git clone https://github.com/zalivar71/determinantal-s2-sigma-model.git
cd determinantal-s2-sigma-model

# Check release integrity and selected benchmark identities
python3 -B verify_all.py

# Same under -O plus isolated tamper-detection self-test
python3 -B -O verify_all.py --self-test-tamper
```

`verify_all.py` contains **zero `assert` statements** (enforced by AST self-audit), so its checks remain active under `python3 -B -O`. The tamper tests run in temporary copies. Run `shasum -a 256 -c SHA256SUMS` for a separate byte-level check.

---

## 3. Talk With Your Own AI About This World (Zero-Trust & Big-Picture Guide)

> **Want to explore this yourself in 2 minutes?**  
> **Clone or point your AI agent at this Git repository — or simply drop all 10 Markdown files from [`docs/`](docs/) into ChatGPT, Claude, Gemini, or DeepSeek** — and talk with your AI about the mathematical results and candidate physical interpretations of a single potential-free unit-sphere field.

Try pasting any of these three starter prompts (full guide in [`docs/00_HOW_TO_DISCUSS_WITH_AI.md`](docs/00_HOW_TO_DISCUSS_WITH_AI.md)):
1. **Overview:** *"Explain the characteristic cones, Hopf sectors, classical rotation loops, and wave-memory results. Which assumptions are needed to compare them with particle physics and with late-time distance data?"*
2. **Adversarial Zero-Trust Audit:** *"Act as a skeptical mathematical-physics referee. Audit the PROVED vs. FALSIFIED vs. OPEN separation across `docs/BLIND_00`–`BLIND_08` and `verify_all.py`. Are the proven theorems internally sound, and are any claims overstated?"*
3. **Next Killer Test:** *"Given the exact open walls (a > 0 co-rotating core response vs. PPN γ = 1, dynamic π-sheet scale ℓ, seedless H = 0 ring birth, and ħ / Bell), what is the sharpest falsifiable next test?"*

---

## 4. Core Monographs in `docs/` (10 Markdown Documents)

> [!NOTE]
> The monographs are living research documents. Report discrepancies with an exact passage and reproduction steps through Issues or Pull Requests. The primary proofs and archived runs provide the context for the exported benchmark values.

The `docs/` directory houses the self-contained AI-discussion guide and all nine living monographs (`BLIND_00`–`BLIND_08`, v2.0), each permanently archived on CERN Zenodo under its Concept DOI (which always resolves to the latest version):

| # | File in `docs/` | Topic | CERN Zenodo Concept DOI |
|---|---|---|---|
| — | [`docs/00_HOW_TO_DISCUSS_WITH_AI.md`](docs/00_HOW_TO_DISCUSS_WITH_AI.md) | Blind-Protocol Guide & Adversarial AI Audit Prompts | — |
| 00 | [`docs/BLIND_00_DETERMINANTAL_S2_MODEL.md`](docs/BLIND_00_DETERMINANTAL_S2_MODEL.md) | Manifesto & Complete Map of the Determinantal $`S^2`$ Model | `10.5281/zenodo.24793340` |
| 01 | [`docs/BLIND_01_PROTON.md`](docs/BLIND_01_PROTON.md) | Topological $`H = \pm 1`$ Hopf Solitons | `10.5281/zenodo.24791651` |
| 02 | [`docs/BLIND_02_NEUTRINO.md`](docs/BLIND_02_NEUTRINO.md) | Neutral Chiral Waves & Achromatic $`-I_2`$ Holonomy | `10.5281/zenodo.24792304` |
| 03 | [`docs/BLIND_03_NUCLEAR_BINDING.md`](docs/BLIND_03_NUCLEAR_BINDING.md) | Multi-Hopf Binding ($`E(2) < 2E(1)`$) & Mergers | `10.5281/zenodo.24792423` |
| 04 | [`docs/BLIND_04_LIGHT_AND_CHARGE.md`](docs/BLIND_04_LIGHT_AND_CHARGE.md) | Causal Light Cones, Birefringence & Topological Charge | `10.5281/zenodo.24792542` |
| 05 | [`docs/BLIND_05_SPIN_AND_QUANTUM_PHASE.md`](docs/BLIND_05_SPIN_AND_QUANTUM_PHASE.md) | $`\pi_4(S^2) = \mathbb{Z}_2`$ Spinor Holonomy & Open Quantum Walls | `10.5281/zenodo.24792696` |
| 06 | [`docs/BLIND_06_GRAVITY_AND_OPTICAL_GEOMETRY.md`](docs/BLIND_06_GRAVITY_AND_OPTICAL_GEOMETRY.md) | Optical Metric, Trapped Cones, Light Bending & Open $`1/r`$ Walls | `10.5281/zenodo.24790699` |
| 07 | [`docs/BLIND_07_LATE_COSMOLOGY.md`](docs/BLIND_07_LATE_COSMOLOGY.md) | Late-Time Cosmology ($`\tau^3 j(a) = C`$, 6 BAO/SN Surveys) & Early Horizon | `10.5281/zenodo.24792812` |
| 08 | [`docs/BLIND_08_ELECTRON.md`](docs/BLIND_08_ELECTRON.md) | Traveling $`H = 0`$ Vortex-Ring Sector & Non-Axisymmetric Stability | `10.5281/zenodo.24793087` |

**Complete CERN Zenodo Record Series (21 Live Records through `Paper XL`, `Paper XLI`, `Paper XLII` & `Paper XLIII`):**  
The 9 living monographs above plus 12 pure-PDE & audit records culminating in **`Paper XL` (`10.5281/zenodo.24867801`)**, **`Paper XLI` (`10.5281/zenodo.24872398`, Concept `10.5281/zenodo.24872397`)**, **[`Paper XLII`](https://zenodo.org/records/24889253) (`10.5281/zenodo.24889253`, Concept `10.5281/zenodo.24889252`)**, and **[`Paper XLIII`](https://zenodo.org/records/24906868) (`10.5281/zenodo.24906868`, Concept `10.5281/zenodo.24906867`, Packages `150–153`)** — all indexed at [zenodo.org/search?q=creators.orcid:0009-0006-5973-0085](https://zenodo.org/search?q=creators.orcid:0009-0006-5973-0085&sort=newest).

| Record | Scope / Sealed Packages | Zenodo Version DOI | Concept DOI |
|---|---|---|---|
| `Paper XL` | Hyperboloid Breakdown, Fold Bifurcations, Two-Polarization Budgets & Planar Layers | [`10.5281/zenodo.24867801`](https://zenodo.org/records/24867801) | — |
| `Paper XLI` | Two-Regime $`\pi`$-Sheet Green Operator, Retarded Memory Tower, Rank $`\le 2`$ & `1/18` Limit | [`10.5281/zenodo.24872398`](https://zenodo.org/records/24872398) | `10.5281/zenodo.24872397` |
| `Paper XLII` | $`\pi_4(S^2)`$ Odd Cycles, Optical Black-Hole Reopening, SPARC 5-Fold CV & $`GL(3)`$ Virial | [`10.5281/zenodo.24889253`](https://zenodo.org/records/24889253) | `10.5281/zenodo.24889252` |
| `Paper XLIII` | Open-Space Helical Obstructions, Prepared-Pair Separation & Retarded Balance (`Packages 150–153`) | [`10.5281/zenodo.24906868`](https://zenodo.org/records/24906868) | `10.5281/zenodo.24906867` |

---

## 5. Core Exact Formulas & Verified Benchmarks (`data/*.json`)

The JSON files contain benchmark summaries exported from the cited sources. The verifier checks the release checksums and recomputes selected formulas, bounds, and consistency relationships. The source records and the scope of each export are listed in the JSON summaries. Re-running the PDEs or the observational fits requires the corresponding primary inputs and solvers.

| Benchmark Dataset | Key Exact Formulas & Certified Values |
|---|---|
| [`data/sheet_crossover_and_impedance.json`](data/sheet_crossover_and_impedance.json) | Pure-root central $`\pi`$-sheet impedance $`Z_{\mathrm{imp}} = q^2 \frac{\Gamma(z)\Gamma(w)}{2\Gamma(z+1/2)\Gamma(w+1/2)}`$ matching Riccati ODE to $`10^{-14}`$ and finite differences; static crossover $`1/R^2 \to 1/R`$ at $`R_\times = 1/a`$ ($`\alpha=0, 0 < a < 1`$); exact transverse band edge $`k_* = a\sqrt{1-a^2}`$ ($`\mathrm{sech}^{1-a^2}(z/\ell)`$); zero-fit 44-galaxy SPARC test (`0.102 dex` vs `0.324 dex`); cross-validated blind 5-fold CV SPARC benchmark (`123 / 153` galaxies, `1,146 / 1,283` outer points, 0 per-galaxy params, $`V_{\mathrm{flat}}`$ excluded: `0.2966 dex` baryons vs `0.0408 / 0.0462 dex` at $`\ell \propto \sqrt{M_{\mathrm{bar}}}`$ and `0.0542 / 0.0540 dex` at $`\ell \propto M_{\mathrm{bar}}^{1/3}`$), constant $`Q`$ edge slip (`-1.3194 / -1.2825 / -1.2621`), and exact reciprocity $`\partial_a F_R = \partial_R Q`$ (`4.94e-8`). |
| [`data/stored_momentum_and_one_eighteenth.json`](data/stored_momentum_and_one_eighteenth.json) | Rank $`\le 2`$ stored-momentum cancellation bound $`\frac{1}{3} C_{\mathrm{stat}} \le \bar{C}_{\mathrm{mech}} \le \frac{2}{3} C_{\mathrm{stat}}`$ (`63.8%–66.4%` cancelled on $`H=1,2`$ maps at $`\alpha=0.01`$); Derrick static virial ceiling $`0 \le C_{\mathrm{fast}} \le C_s \le \min\bigl[\tfrac{2}{9}, \tfrac{2(1+2\alpha)}{27}\bigr]`$ (`0.07556` at $`\alpha=0.01`$); single-scale limit $`C_s \to 1/18 = 0.055555\ldots`$ and $`C_f \to 0`$ as $`\alpha \downarrow 0`$ (`0.05555648` for $`H=1`$, `0.05555582` for $`H=2`$ at $`\alpha=10^{-7}`$); verified $`a > 0`$ $`GL(3)`$ tensor virial $`M \succeq W I_3`$, $`C_{\mathrm{mech}} \le (1+2\alpha)/(6s) = 0.1815`$ vs optical target $`0.31264`$ ($`2s^2 > 1 + 2\alpha s`$), and archived 3D FE light-to-body ratios `11.40` ($`H=1`$) and `11.46` ($`H=2`$). |
| [`data/milne_memory_and_crossing_shift.json`](data/milne_memory_and_crossing_shift.json) | Future-cone Milne spherical wave memory: primary $`\tau^{-4}`$ tail via $`{}_2F_1(-2/3, 1/3; 2; e^{-6X})`$ (`1.69409` theory vs `1.69406` PDE at $`\alpha=0.01, \chi=0.5`$); compensated $`K_3 = 0`$ secondary $`\tau^{-7}\sinh(6\chi)/\sinh\chi`$ law with positive prefactor $`80(27d+1)c_1^2/[9(1+d)^2]`$ and $`{}_2F_1(-2/3, 4/3; 3; e^{-6X})`$; nonlinear even $`\varepsilon^2\tau^{-4}`$ memory return plateau (`1.319` at $`\alpha=0`$, `1.287` at $`\alpha=0.01`$); exact Barbashov–Chernikov crossing delay $`\Delta t = \mathcal{F}/(1-a^2)`$ verified at $`a \in \{0, 0.35, 0.75\}`$ (`0.14100533`, `0.15052643`, `0.21318223`). |
| [`data/trapped_cones_and_sech_layers.json`](data/trapped_cones_and_sech_layers.json) | Sharp inward reduced-energy flux lower bound $`c_* = (1-\lvert a\rvert)/(1+2\alpha)`$ across doubly trapped surfaces (ruling out stationary finite-energy closed trapped surfaces); $`\alpha`$-only future-cone phase lead $`\Delta\chi_\infty(1/2) = 0.0486756571`$; crossed-wave quadratic source null $`p_0^2 = 1 + (2\alpha s^3)^{-1}`$ ($`p_0 = 1.5162176669`$ at $`a=0.4, \alpha=0.5`$); exact $`\alpha=0`$ traveling $`\mathrm{sech}`$ phase-jump layer with $`\delta T^{00} = \delta T^{0x} = \delta T^{xx} \equiv 0`$. |

---

## 6. 12-Sector Internal Audit Scoreboard

This table reflects our own strict internal audit as of **December 7, 2026** (through `Paper XL`, `Paper XLI`, `Paper XLII`, `Paper XLIII`, `NON-112071`, `Packages 145–153`, and the independent verification benchmarks). The physical names label candidate comparisons. The results and open conditions apply to the model classes specified in the table and linked monographs.

| # | Physical Sector | Internal Audit Status | What Is Covered (Proved Theorems & Verified 3D Runs) | What Is NOT Covered Yet (`OPEN` Walls) |
|---|---|---|---|---|
| 1 | **Causality & Speed of Light** | **COVERED** | Two nested cones inside $`\mathcal{C}_\eta`$, $`\lvert\mathbf{P}\rvert \le E`$, strict $`\lvert\mathbf{P}\rvert < E`$ for $`H \neq 0`$, exact Barbashov–Chernikov colliding-pulse arrival lag $`\Delta t = \mathcal{F}/(1-a^2)`$ at zero momentum exchange, crossed-wave resonance & exact quadratic null $`p_0^2 = 1 + (2\alpha s^3)^{-1}`$ | — |
| 2 | **Special Relativity** | **COVERED** | Exact Lorentz-invariant action, exact contraction at $`\alpha = 0`$, Legendre identities $`dW = v\,dP - Q\,da`$, $`M_{\mathrm{inert}} = K(0) - a^2 K_{qq}(0)`$, helical Fermi vs. proper-time lag distinction | — |
| 3 | **Hopf sectors $`H=\pm 1`$ (proton and antiproton candidates)** | **MODEL RESULTS** | $`\pi_3(S^2) = \mathbb{Z}`$, map-level $`R_J W \ge 64\alpha\lvert H\rvert/(1+2\alpha)`$, $`Q_1(a)`$ turnover ($`a_* \approx 0.591 / 0.731`$), exact dipole law $`U_{q_i} = -4\pi f_b d_i`$, 1st-moment self-orbit obstruction, universal slow-cone limit $`C_s \to 1/18`$ | Global continuum minimizer existence on $`\mathbb{R}^3`$; complete $`(+1,-1) \to \text{waves}`$ annihilation |
| 4 | **Nuclear Binding ($`H = 2, 3, 4`$)** | **PARTIAL / STRONG BASE** | Barrierless 3D $`1+1 \to 2`$ merger (`128³`/`81³`, $`E(2) < 2E(1)`$); universal $`H=1`$ vs. $`H=2`$ slow-cone convergence $`C_s(1), C_s(2) \to 1/18`$ (`0.05555648` vs. `0.05555582` at $`\alpha = 10^{-7}`$) | Resolving $`\sim 135\times`$ static overbinding relative to the deuteron benchmark $`0.1185\%`$; $`H \ge 3`$ binding spectrum |
| 5 | **Neutral $`C_3`$ sector (neutrino candidate)** | **MODEL RESULTS** | Compact 3-tube packet $`H = 0, \mathbf{Q} = \mathbf{0}`$, exact $`-I_2`$ holonomy ($`< 10^{-15}`$), reproducible 3D chiral scattering contrast on `193³` | Sub-eV mass $`m_\nu < 0.45\,\mathrm{eV}`$, 3-flavor oscillations, weak $`\beta`$-decay emission |
| 6 | **Late-Time Cosmology ($`H(z)`$)** | **CONDITIONAL DISTANCE FIT** | Exact homogeneous law $`\tau^3 j(a)=C`$. Under the optical-clock distance dictionary, the zero-pole meridian profile lowers $`\chi^2`$ and AIC in BAO alone and the five BAO+SN fits | BIC varies by dataset. Dynamical derivation of $`E_{\mathrm{mer}}`$ from a soliton ensemble; early $`r_d \approx 147\,\mathrm{Mpc}`$ match |
| 7 | **Optical Horizons ("BH")** | **PARTIAL / STRONG BASE** | All-tangent 3D trapping of both cones, sharp inward work flux $`\ge (1-\lvert a\rvert)/(1+2\alpha)`$ (no stationary finite-energy trapped surface), $`\alpha = 0`$ breakdown vs. $`\alpha = 0.1`$ smooth reopening ($`D_{\mathrm{center}} = 1`$), $`D \sim \tau^6/(1+2\alpha)^2`$ | Global 3D continuation past the first focus $`D = 0`$ |
| 8 | **Light in Gravity (Lensing & PPN)** | **PARTIAL / PPN WALL** | Radiation-flux eikonal delay $`+I/B`$ & bending $`-I/B^2`$; closed weak optical orbit delay $`\delta T/T_0 = \frac{2}{3}\rho`$; exact rank $`\le 2`$ stored-momentum & Derrick static ceiling $`\chi_{\mathrm{light}}/C_s \ge 9/(1+2\alpha)^2`$ ($`\approx 8.65`$ at $`\alpha=0.01`$; slow-ray ratio $`12`$ in the single-scale limit); verified $`a > 0`$ $`GL(3)`$ tensor virial $`M \succeq W I_3`$ ($`C_{\mathrm{mech}} \le (1+2\alpha)/(6s)`$, archived 3D FE ratios `11.40 / 11.46`) | Exact PPN $`\gamma = 1`$ (ratio $`2`$) beyond stationary $`a \ge 0`$ ray-ensemble & pure-phase classes |
| 9 | **Slow-Body Gravity (`1/R²`, `SPARC`, LIGO)** | **NOT COVERED (MAIN `OPEN` WALL)** | Exact two-regime $`1/R^2 \to 1/R`$ $`\pi`$-sheet Green operator ($`R_\times = 1/a`$, Legendre $`\Gamma`$-impedance, $`C_{++}<0`$, $`k_* = a\sqrt{1-a^2}`$); cross-validated blind 5-fold CV SPARC (`0.0408 / 0.0462 dex` at $`\ell \propto \sqrt{M_{\mathrm{bar}}}`$ vs `0.0542 / 0.0540 dex` at $`\ell \propto M_{\mathrm{bar}}^{1/3}`$), exact reciprocity $`\partial_a F_R = \partial_R Q`$, normal-translation $`j = \partial_Z U = 0`$, and constant $`Q`$ edge slip (`-1.3194 / -1.2825 / -1.2621`); universal $`C_s \to 1/18`$ limit | Autonomous normal load $`j/M`$ on free cores; universal $`G_N`$ & $`1/R^2`$ orbits; dynamic $`\ell \propto \sqrt{M_{\mathrm{bar}}}`$ law & sheet stability; free spin-2 TT waves (LIGO) |
| 10 | **Electron ($`H = 0`$) & Coulomb** | **PARTIAL / `OPEN` SELECTION** | $`P(v)`$ fold cusp, twin $`(P, Q)`$ rings, non-axisymmetric $`m \ge 2`$ Hessian stability (`+0.3795`), stress-free $`\alpha=0`$ $`\mathrm{sech}`$ layer ($`\delta T^{00}=\delta T^{0x}=\delta T^{xx}\equiv 0`$), anisotropic ring inertia ($`P_v < 0`$ vs. $`P/v > 0`$) | Seedless $`H = 0`$ ring birth; discrete $`(P_*, Q_*)`$ & $`m_p/m_e`$; positive longitudinal rest inertia; sign-reversing $`1/r^2`$ Coulomb law |
| 11 | **Quantum Mechanics ($`\hbar`$, Bell)** | **NOT COVERED (`OPEN`)** | Classical rotation-loop parity $`\pi_4(S^2)=\mathbb{Z}_2`$ (`-I₂` in the lifted frame) checked on 3D V100 lift ($`0^\circ \to 360^\circ \to 720^\circ`$, $`D \ge 1`$); adiabatic mode-action law $`F(R,I) - F(R,0) = -\int_0^I \nabla_R\omega\,\mathrm{d}I'`$ | Universal action quantum $`\hbar`$, single-photon discreteness, Born rule, Bell/CHSH violation |
| 12 | **Early Universe (CMB, BBN)** | **PARTIAL (MEMORY) / `OPEN` CMB** | Finite future-cone horizon & $`\alpha`$-only phase lead `0.0486756571`; exact retarded memory tower: linear $`\tau^{-4}`$ ($`{}_2F_1`$), compensated $`\tau^{-7}`$ ($`K_3 = 0`$, 113-bit verified), and nonlinear $`\varepsilon^2\tau^{-4}`$ return (`1.319 / 1.287`) | Shared decoupling epoch $`\tau_{\mathrm{dec}}`$, sound horizon $`r_d \approx 147\,\mathrm{Mpc}`$, CMB acoustic peaks, BBN |

### 6B. General Relativity Docking Scoreboard: Scoped Results and Open Questions

| # | Classical GR Pillar / Empirical Test | Docking Status | Results on Flat Spacetime | Open Comparison |
|---|---|---|---|---|
| 1 | **Curved Light Cones, Gravitational Redshift & Shapiro Delay** | **OPTICAL ANALOGUE** | Woodbury nested optical metrics ($`h^{-1}, k \preceq \eta^{-1}`$), eikonal delay $`\delta t \propto +I/B`$ & bending $`\Delta\vartheta \propto -I/B^2`$, closed optical-clock dilation $`\delta T/T_0 = \frac{2}{3}\rho`$, Barbashov–Chernikov arrival lag $`\Delta t = \mathcal{F}/(1-a^2)`$ | Self-consistent stationary $`1/R`$ field normalization around a free body |
| 2 | **Weak Equivalence Principle** | **NORMALIZED LIMIT** | At $`a=0`$, smooth compact trial profiles with a rank-two region, optimized over one dilation, have $`W_*`$-normalized slow-cone response $`C_s\to1/18`$ as $`\alpha\downarrow0`$ | A physical free-fall law requires dynamical loads and inertial normalization. The single-scale trial calculation leaves both questions open |
| 3 | **Optical Trapping & Local Reopening** | **LOCAL MODEL RESULT** | All-tangent 3D trapping of both cones, sharp inward flux $`\ge (1-\lvert a\rvert)/(1+2\alpha)`$ (no eternal static horizon), for $`\alpha>0`$, smooth local fast-cone reopening on constructed equatorial spherical data ($`D_{\mathrm{center}}=1`$) | Global 3D exterior + interior evolution past the first focus and ringdown spectrum |
| 4 | **Late-Time Distances & Distance Duality** | **CONDITIONAL DISTANCE FIT** | Homogeneous law $`\tau^3j(a)=C`$. The optical-clock distance dictionary gives $`D_L=(1+z)^2D_A`$ under its optical assumptions and lowers $`\chi^2`$ and AIC in six fits (BAO alone and five BAO+SN combinations). BIC varies by dataset | Dynamical derivation of $`H_t(z)`$ from a soliton/wave sea; early-universe $`r_d \approx 147\,\mathrm{Mpc}`$ & CMB peaks |
| 5 | **Newtonian $`1/R^2`$ Law & Active Gravitational Mass ($`G_N`$)** | **OPEN** | Static $`\pi`$-sheet Green operator gives $`1/R^2 \to 1/R`$ ($`R_\times = 1/a`$) for prescribed loads; free pairs on a finite patch acquire finite-time inward impulse | Autonomous sustained $`1/R^2`$ attraction between free cores (static monopole $`j = \partial_Z U = 0`$) and first-principles formula for $`G_N`$ |
| 6 | **Eddington / Cassini Light-Bending Factor $`2`$ ($`\gamma_{\mathrm{PPN}} = 1`$)** | **OPEN** | For stationary quiet cores in the short-wave ray class, the ratio is at least $`9/(1+2\alpha)^2`$ ($`\approx8.65`$ at $`\alpha=0.01`$). The separate rotating virial excludes factor $`2`$ under $`2s^2>1+2\alpha s`$ | Escaping the static ray-bath ceiling via mode-dressed cores, coherent metric geodetics, or tail-reconstructed inertia ($`\lvert\gamma - 1\rvert < 2.3\times 10^{-5}`$) |
| 7 | **Mercury Perihelion ($`\beta_{\mathrm{PPN}} = 1`$) & Frame Dragging (Lense–Thirring)** | **OPEN** | Helical critical cylinder $`r_{\mathrm{cyl}} = c_\psi/\lvert\Omega\rvert`$, Fermi vs. proper-time lag, 1st-moment self-orbit obstruction | Nonlinear $`O((GM/Rc^2)^2)`$ two-body Lagrangian ($`\beta_{\mathrm{PPN}} = 1`$, $`43''/\text{century}`$) and gravitomagnetic spin-orbit coupling |
| 8 | **LIGO/Virgo Quadrupole Waves ($`+, \times`$, $`c_{\mathrm{GW}} = c`$) & Binary Pulsars** | **OPEN** | Strictly causal wave propagation ($`\le 1`$) and birefringence bounds | Emergent spin-2 TT interferometer strain ($`+, \times`$) with $`\lvert c_{\mathrm{GW}}/c - 1\rvert < 10^{-15}`$ and suppression of scalar/dipole radiation ($`\propto v^5/c^5`$) |
| 9 | **Solar-System-to-Galaxy Crossover (`SPARC` $`1/R^2 \to 1/R`$)** | **EMPIRICAL BENCHMARK** | Blind 5-fold CV across 123 / 153 `SPARC` galaxies hits `0.0408 / 0.0462 dex` ($`\sim 10\%`$) at $`\ell \propto \sqrt{M_{\mathrm{bar}}}`$ (`0.0542 / 0.0540 dex` at cold $`\ell \propto M_{\mathrm{bar}}^{1/3}`$) using one shared constant estimated within each training fold | Dynamical stabilization of finite $`\pi`$-patch edges ($`W_{\varepsilon\varepsilon}\rvert_Q < 0`$ in statics) and mode-charge derivation of $`\ell \propto \sqrt{M_{\mathrm{bar}}}`$ |

### Detailed Status Breakdown (`PROVED` vs `FALSIFIED / EXCLUDED` vs `OPEN`)

### PROVED (Exact Continuum Theorems)
- **Double-cone Lorentzian geometry & Woodbury factorization** ($`h^{-1}`$ slow cone, $`k = (1-\theta)\eta^{-1} + \theta h^{-1}`$ fast cone, nested, with distinct speeds on the homogeneous rotor when $`\alpha>0`$ and $`0<|a|<1`$, sharp flux bound $`c_* = (1-|a|)/(1+2\alpha)`$).
- **Spherical blow-up vs smooth reopening:** $`\alpha = 0`$ rules out global smooth $`D>0`$ evolution past $`t_0 + r_0/c`$ once $`\lambda_+ \le -c < 0`$; for each $`\alpha>0`$ there are smooth equatorial spherical data exhibiting local fast-cone reopening with $`D_{\mathrm{center}}=1`$.
- **Exact rank $`\le 2`$ stored-momentum bound** ($`\tfrac{1}{3} \le \bar{C}_{\mathrm{mech}}/C_{\mathrm{stat}} \le \tfrac{2}{3}`$), **Derrick static virial ceiling** $`C_s \le 2(1+2\alpha)/27`$, **universal single-scale limit** $`C_s \to 1/18`$, $`C_f \to 0`$ as $`\alpha \downarrow 0`$, and **verified $`a > 0`$ $`GL(3)`$ tensor virial** $`M \succeq W I_3`$, $`C_{\mathrm{mech}} \le (1+2\alpha)/(6s)`$ (excluding factor $`2`$ whenever $`2s^2 > 1 + 2\alpha s`$; archived 3D FE ratios `11.40 / 11.46`).
- **Exact charge–force reciprocity & normal-translation no-monopole:** $`\partial_a F_R = \partial_R Q`$ (`4.94e-8` relative check) and $`j = \partial_Z U = 0`$ on isolated quasistatic flat-sheet probes (leaving at most $`R^{-3}`$ planar dipole force).
- **Exact Milne spherical wave memory hierarchy:** linear $`\tau^{-4}`$ law, compensated $`K_3 = 0`$ $`\tau^{-7}`$ law, and nonlinear $`\varepsilon^2\tau^{-4}`$ return; exact Barbashov–Chernikov crossing delay $`\Delta t = \mathcal{F}/(1-a^2)`$ at $`\alpha=0`$.
- **Exact pure-root $`\pi`$-sheet Green impedance** $`Z_{\mathrm{imp}}`$ ($`\Gamma`$-function formula), strict monotonicity of $`R|F_R|`$, $`R_\times = 1/a`$ ($`\alpha = 0, 0 < a < 1`$), and exact transverse band edge $`k_* = a\sqrt{1-a^2}`$.
- **Exact $`\alpha=0`$ traveling $`\mathrm{sech}`$ phase-jump layer** with pointwise $`\delta T^{00} = \delta T^{0x} = \delta T^{xx} \equiv 0`$ and $`W_\Sigma = -a Q_\Sigma > 0`$.

### FALSIFIED / EXCLUDED (Ruled Out by Proof or Controlled PDE Runs)
- **Stationary finite-energy closed trapped surfaces:** excluded for all $`\alpha \ge 0`$ by the doubly trapped fixed-surface lifetime ceiling $`t_2 - t_1 \le (1+2\alpha)(W - W_{\mathrm{in}}(t_1))/[(1-|a|)|\Sigma|]`$.
- **Pure-root ($`a=\alpha=0`$) static finite-size localized solitons:** excluded by the Derrick virial identity $`9 W C_s = \alpha(G_4 - G_2) = 0`$ vs $`9 W C_s \ge V > 0`$.
- **Matching the observed light-bending-to-acceleration ratio $`2`$ via stationary $`a \ge 0`$ core shape tuning alone:** excluded at $`a=0`$ in the fully populated ray-gradient class whenever $`9/(1+2\alpha)^2 > 2`$ ($`C_{\mathrm{body}}\le 0.07556`$ and the ratio is bounded below by $`9/(1+2\alpha)^2\approx8.65`$ at $`\alpha=0.01`$) and at $`a > 0`$ whenever $`2s^2 > 1 + 2\alpha s`$ by the $`GL(3)`$ tensor virial (`0.1815` vs `0.31264`; archived 3D FE ratios `11.40 / 11.46`).
- **Stabilization of a free meridional $`\pi`$-patch by total charge $`Q`$ conservation alone:** excluded by the constant $`Q`$ target-slip edge Hessian (`-1.3194 / -1.2825 / -1.2621` at $`R/\ell = 1, 2.4, 6`$).
- **Permanent attraction from single colliding spherical wave bursts:** excluded in free 3D collisions (residual $`\Delta P > 0`$ outward at fourth order in amplitude).
- **Universal stabilization of $`\pi`$-domain sheets by large radius $`L`$ or wall separation $`d`$ alone:** excluded by local hyperbolic convergence to the unstable flat band $`0 < k < k_*`$.

### OPEN (Unresolved Mathematical & Physical Walls)
- **Autonomous universal $`1/R^2`$ gravitational attraction** between free localized solitons (identifying a dynamical source of $`\rho \propto 1/R`$ and reconciling optical bending with mechanical acceleration).
- **Dynamical derivation of the galaxy sheet scale $`\ell`$** (e.g., why $`\ell = R_{\mathrm{eff}}`$ gives `0.102 dex` on SPARC, and whether $`\ell \propto \sqrt{M}`$ emerges dynamically).
- **Long-lived free curved-sheet or double-wall regimes** beyond finite transverse crossing times.
- **Global continuum existence and non-perturbative late-time asymptotics** of multi-soliton bound states, free $`H=0`$ vortex-ring scattering, and arbitrary nonlinear spherical flashes in Milne spacetime.
- **Derivation of Planck's constant $`\hbar`$, Born probabilities, and Bell-inequality violation** from the classical $`\pi_4(S^2) = \mathbb{Z}_2`$ spinor holonomy sector.

---

## 7. Contributing, Attribution & Licensing

- **Governance & Independent Re-Verification:** See [`CONTRIBUTING.md`](CONTRIBUTING.md). Every proposed theorem, benchmark, or falsification must use the unaltered action $`\mathcal{L}_\alpha`$ and is independently re-derived and re-verified from scratch by the author (`Vladimir Zuikov`) before merging.
- **Permanent Contributor Attribution:** See [`CREDITS.md`](CREDITS.md). Every contributor whose theorem, verified benchmark, refinement, or rigorous falsification is accepted retains full named authorship and discovery credit.
- **Citation:** See [`CITATION.cff`](CITATION.cff).
- **Public Research Log & Popular Essays:** Readable lab logs, benchmark walkthroughs, and open-problem essays are published on [Substack (`zalivar.substack.com`)](https://zalivar.substack.com) and [Medium (`medium.com/@zalivar`)](https://medium.com/@zalivar).
- **Licensing.** See [`LICENSE`](LICENSE) for CC BY 4.0 on documentation, figures, and benchmark datasets, and MIT on verification software.
