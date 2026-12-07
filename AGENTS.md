# AI Agent & Adversarial Referee Guide (`AGENTS.md`)

Welcome, external AI agent (`Claude Code`, `Codex`, `Cursor`, `Gemini`, `Grok`, `ChatGPT`, `DeepSeek`) or human referee. This file provides the exact cold-start map for auditing **The Determinantal $`S^2`$ Sigma Model (`v3.0`)** with zero trust.

---

## 1. Run the 2-Second Zero-Dependency Tamper Suite First

Before reading prose, verify cryptographic and algebraic integrity (requires **only** Python 3 standard library — zero `pip` packages, zero `assert` statements so `python3 -O` cannot strip checks):

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B -O verify_all.py --self-test-tamper
```

Expected output:
- `PASS: 44 SHA-256 entries, selected numerical and formula checks for 5 benchmark summaries, zero-assert AST audit, DOI text references, and local links`
- `PASS: All 14/14 tamper-detection probes rejected as expected.`

---

## 2. What Model Is Being Tested? (Zero Ad-Hoc Potentials or Extra Fields)

Every calculation in this repository studies a **single** unit-vector field $`N : M^4 \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) governed by the unmodified Born–Infeld-type determinantal action:

```math
\mathcal{L}_\alpha = -\bigl[F_\alpha(D) - F_\alpha(b)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad D = -\det\bigl(\varepsilon_\eta \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N\bigr) > 0,
```

in two sharply distinguished regimes:
1. **Explicit flat Minkowski background ($`\varepsilon_\eta = 1`$):** exact quasilinear hyperbolic PDE on $`\mathbb{R}^{1,3}`$ (proven in `Paper XLIV` `10.5281/zenodo.24933358` to carry an off-pole rank-20 Hessian obstruction / Yukawa spin-2 mass gap if misidentified as fundamental spin-2 gravity).
2. **Pre-geometric background-free limit ($`\varepsilon_\eta = 0`$):** no pre-existing metric $`\eta_{\mu\nu}`$; the $`4\times 4`$ auxiliary metric condensate $`(H_0, S_0) = (x_*\eta, \sigma_*^2\eta)`$ emerges at rank 4 with unimodular `TDiff` invariance, identically forcing spin-2 mass $`m_g \equiv 0`$, Boulware–Deser scalar pole $`m_{\mathrm{BD}} \equiv 0`$, and transverse Schur residue ratio $`D_{0s}/D_2 = -1/2 \implies \gamma_{\mathrm{PPN}} \equiv 1.000000`$.

---

## 3. Strict 3-Tier Epistemic Separation (Avoid False-Positive "Gotchas")

When auditing claims, distinguish the three explicit tiers enforced across `README.md`, `docs/BLIND_00`–`BLIND_08.md`, and `data/*.json`:

### Tier I — Exact Algebraic & Continuum Identities (Recomputed From Scratch in `verify_all.py`)
These hold identically and can be checked symbolically or in `verify_all.py` line-by-line:
- **`ε_η = 0` vs `ε_η = 1` `20×20` Tensor Schur Dichotomy:** `verify_all.py` constructs the explicit `6`-projector algebra ($`P_2, P_1, P_s, P_w, P_{sw}, P_{ws}`$) and verifies $`m_g = m_{\mathrm{BD}} = 0`$, $`D_{0s}/D_2 = -1/2 \implies \gamma_{\mathrm{PPN}} = 1`$ at $`\varepsilon_\eta = 0`$ versus the massive fold $`1 + 6\alpha x^2 - 4\alpha x^3 = 0`$ at $`\varepsilon_\eta = 1`$ (`Paper XLIV`, `DOI: 10.5281/zenodo.24933358`).
- **Profile-Independent Dirac $`g = 2`$ on Helical $`H = 0`$ Vortex Rings:** minimal $`U(1)`$ phase-gauging gives pointwise current-to-charge ratio $`-m / (\omega\rho)`$, which cancels the cylindrical magnetic-moment lever arm $`\rho \cdot \rho^{-1} \equiv 1`$ identically for **every** 2D ring profile and **every** $`\alpha \ge 0`$, yielding $`g \equiv 2.0000000`$ at virial equipartition ($`-\int \mathcal{L}_\alpha\,d^3x = \omega Q_{\mathrm{ax}}`$).
- **Exact `π`-Sheet Green Impedance, Crossing Memory & Virial Bounds:** closed-form complex Gamma-function sheet impedance $`Z_{\mathrm{imp}}`$ (`< 10⁻¹³` vs Riccati ODE), Barbashov–Chernikov colliding-pulse delay $`\Delta t = \mathcal{F}/(1-a^2)`$, `GL(3)` tensor virial ceiling $`(1+2\alpha)/(6s)`$, slow-cone Derrick limit $`C_s \to 1/18`$, and closed-form relativistic 3-body Sargent–Fermi factor $`f_{\mathrm{Fermi}}(2.53099) = 1.63609794`$.

### Tier II — Exported Multi-Grid Soliton & Observational Benchmark Summaries (`data/*.json`)
`data/*.json` stores compact benchmark summaries exported from the primary 2D/3D PDE and observational solvers (whose full primary archives — 280+ files per quartet — are permanently sealed on CERN Zenodo under `Paper XL`–`Paper XLIV` and `BLIND_00` `v3.0` `10.5281/zenodo.24938236`).
- **Note on Two Explicitly Tracked Soliton Scale Dictionaries in `v3.0`:**
  - *2-scale / 3D WKB baseline* (quoted in historical `v3.0` overview bullets): $`H = +1`$ topological-density proton radius $`0.8402\,\mathrm{fm}`$ (`< 0.85%` PRad fit) and 3D WKB + $`\pi/2`$ neck-pinch neutron lifetime $`\tau_n = 177.2\,\mathrm{s}`$ ($`S = 9.808`$).
  - *1-scale parameter-free closure* (recorded in `data/unified_branch_pregeometry_and_solitons_v3.json`): Coulomb-gauge Whitehead/Hopf charge density $`\rho_H = (4\pi^2)^{-1}\mathbf{A}_{\mathrm{Coul}}\cdot\mathbf{B}`$ + Peierls–Yoccoz + 1-loop $`Z_4`$ running ($`\Xi_p: 7.985 \to 4.274`$, $`R_p^{\mathrm{1sc}} = 0.899\,\mathrm{fm}`$, `0.53%` PRad shape fit), hybrid equatorial-waveguide neutron ($`\Delta m_{np} = +1.472\,\mathrm{MeV}`$), 4D Euclidean neck-pinch bounce ($`\tau_n = 562.2\,\mathrm{s}`$, parameter-free `[248 s, 2880 s]` bracketing `878.4 s`), and neutral 4D monopole loop–antiloop condensate ($`n_{\mathrm{zm}} = 16 \implies \alpha_G = 5.9061\times 10^{-39}`$ at $`c_{\mathrm{geom}} = 0.8060`$, locking present-epoch clock drift inside `+[4.2e-18, 1.9e-17] yr⁻¹`, `DOI: 10.5281/zenodo.24918345`).

### Tier III — Explicitly Declared `OPEN` Frontiers (Do Not Confuse With Hidden Flaws)
The repository explicitly marks the following problems as **`OPEN`**:
1. Nonlinear `1PN` post-Newtonian coefficient $`\beta_{\mathrm{PPN}}`$ (`42.98''/century` Mercury perihelion precession) and Solar-System External Field screening of $`B_{\mathrm{mem}}`$.
2. Closing the remaining `~13%` $`\alpha`$-corridor between the 1-scale proton radius root ($`\alpha \approx 0.0030`$) and the nuclear/neutron triplet ($`\alpha \approx 0.0034`$) via full 1-loop Casimir backreaction and spin-isorotation swelling.
3. Model-free 3D proper-rotation $`D_2`$ short-range deuteron core ($`P_D`$, $`Q_d \to +0.2859\,\mathrm{fm}^2`$).
4. Non-perturbative 3+1D UV path-integral measure for $`\varepsilon_\eta = 0`$, multi-generation lepton excitations ($`\mu, \tau`$), and early-universe BBN / Planck CMB acoustic peaks.

---

## 4. Rules for a Valid Falsification / Bug Report

- **Valid break of a Tier-I theorem:** an explicit algebraic error, wrong sign/factor in `verify_all.py` or `Paper XL`–`XLIV`, or a smooth field/jet satisfying all stated hypotheses that violates the theorem's inequality or identity.
- **Valid break of the physical program:** an experimental measurement (e.g., `²²⁹Th` nuclear clock drift $`\dot\mu/\mu \le 0`$, `ELT/ANDES` quasar drift, or an internal parameter-free `1PN` contradiction) incompatible with the unmodified action $`\mathcal{L}_\alpha`$.
- **Not a valid break:** restating an item already listed under `OPEN` as if it were an undisclosed flaw, or testing $`\varepsilon_\eta = 1`$ flat-background massive spin-2 formulas against `LIGO` when gravity in `v3.0` lives strictly on the $`\varepsilon_\eta = 0`$ pre-geometric branch.

## 5. Key Files to Read Next

1. [`verify_all.py`](verify_all.py) — Executable ground truth for all algebraic identities, bounds, quadratures, and SHA-256 seals.
2. [`README.md`](README.md) — 12-Sector Scoreboard, General Relativity Docking Table, and CERN Zenodo DOI index (`44` live deposits across `24` concept records, including the symplectic Mercury `1PN/1.5PN` & `BepiColombo MORE` verifier capsule [`predictions/2026-12-07-mercury-bepicolombo-1pn/`](predictions/2026-12-07-mercury-bepicolombo-1pn/verify_mercury_1pn.py), `DOI: 10.5281/zenodo.24945848`).
3. [`data/unified_branch_pregeometry_and_solitons_v3.json`](data/unified_branch_pregeometry_and_solitons_v3.json) — Machine-readable `v3.0` unified-branch benchmark certificate.
4. [`docs/00_HOW_TO_DISCUSS_WITH_AI.md`](docs/00_HOW_TO_DISCUSS_WITH_AI.md) & [`docs/BLIND_00_DETERMINANTAL_S2_MODEL.md`](docs/BLIND_00_DETERMINANTAL_S2_MODEL.md) — Full self-contained monographs (byte-identical to CERN Zenodo `Version 3.0`, `DOI: 10.5281/zenodo.24938236`).
