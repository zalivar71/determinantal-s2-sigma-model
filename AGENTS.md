# AI Agent & Adversarial Referee Guide (`AGENTS.md`)

**5.5.0 · [Transit or capture?](v5/transit/README.md)** · [Experiment](v5/transit/index.html) · [Limits](v5/transit/LIMITS.md). Only the second planar case includes a fresh CPU evolution in this chapter.

**5.5.0 · [What comes back?](v5/return/README.md)** · [Three histories](v5/return/index.html) · [Order and response](v5/selection/README.md) · [Status through study 1105](v5/STATUS.md). The 3D records are saved measurements. Run `python3 -IBS -O v5/return/check.py` from the repository root. With mpmath installed, `python3 -IB -O v5/return/replay.py` solves twelve longitudinal cases. For the new independent exercise give only the output of `python3 -IBS -O v5/ask.py recross --blind`.

**5.4 · [Which part remembers?](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/memory/)** The contrast depends on the observable. Run `python3 -IBS -O v5/memory/check.py` at the repository root to audit saved trajectories. For an independent derivation use only the output of `python3 -IBS -O v5/ask.py memory --blind`.

[Version DOIs](README.md#citation) · [Current reviews](v5/HISTORY.md) · [Earlier monographs](docs/README.md). Treat the older claims below as historical until checked against the current review. The family tree groups forms by composition. Only time-ordered records can show a transition.

For this release, distinguish fresh field steps, regenerated starts and audits of existing traces. Begin with [the command guide](v5/reproduction/README.md). No long replay is implied by a successful audit.

For the new internal-motion test give a fresh reader [one question](v5/diversity/question.md) alone. For an audit, run `python3 -IBS -O v5/diversity/check.py`. The curve viewer and reductions do not replay high-resolution evolution.

For this release check [the new replay scopes](v5/encounters/REPLAY.md). Keep the 3D histories distinct. The release table distinguishes each archived version.

This public guide covers the Fifth Edition and the earlier benchmark suite.

---

## Fifth Edition · 5.5.0 based on v5.0.0

For an answer-free attempt send only the output of `python3 -IBS -O v5/ask.py 2.1 --blind` to a fresh reader. See [task selection](v5/ASK.md). The worked collection `v5/BLIND/` contains answers. Record which materials the reader saw. Check the [reproduction level](v5/REPRODUCIBILITY.md) and use one compatible history for a joint claim. Run `python3 -IBS -O v5/verify_all.py` to verify the edition.

## 1. Repository and historical verification

Before reading prose, verify cryptographic and algebraic integrity (requires **only** Python 3 standard library — zero `pip` packages, zero `assert` statements so `python3 -O` cannot strip checks):

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B -O verify_all.py --self-test-tamper
```

Require exit code zero and inspect the manifest, numerical checks and negative controls. Historical tests for DOI consistency do not establish a new release. The following sections describe the fourth-edition material.

## 2. What Model Is Being Tested? (Zero Ad-Hoc Potentials or Extra Fields)

Every calculation in this repository studies a **single** unit-vector field $`N : M^4 \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) governed by the unmodified Born–Infeld-type determinantal action:

```math
\mathcal{L}_\alpha = -\bigl[F_\alpha(D) - F_\alpha(b)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad D = -\det\bigl(\varepsilon_\eta \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N\bigr) > 0,
```

in two sharply distinguished regimes:
1. **Explicit flat Minkowski background ($`\varepsilon_\eta = 1`$):** exact quasilinear hyperbolic PDE on $`\mathbb{R}^{1,3}`$ (proven in `Paper XLIV` `10.5281/zenodo.24933358` to carry an off-pole rank-20 Hessian obstruction / Yukawa spin-2 mass gap if misidentified as fundamental spin-2 gravity).
2. **Pre-geometric background-free limit ($`\varepsilon_\eta = 0`$):** at the bare classical level, the pullback $`h = dN^\top dN`$ of any smooth real map $`N : \mathcal{M}^4 \to S^2`$ is positive semidefinite with $`\mathrm{rank}(h) \le 2`$ and $`D = -\det h \equiv 0`$ identically (and non-negative convex averages remain inside the Euclidean positive-semidefinite cone without analytic continuation or complex contour selection of $`\Sigma^{\mu\nu}`$). The non-degenerate Lorentzian saddle (with unique isotropic saddle scale $`x_*(\alpha, \rho) = \sqrt{(1+2\alpha-\rho)/(2\alpha\rho)}`$ for $`\alpha > 0`$, $`0 < \rho < 1+2\alpha`$ along the unimodular $`\mathrm{SL}(4,\mathbb{R})/\mathrm{SO}(1,3)`$ orbit), massless spin-2 propagation ($`m_g \equiv 0`$), absence of an extra Boulware–Deser scalar ghost/pole ($`m_{\mathrm{BD}} \equiv 0`$), and transverse Schur residue ratio $`D_{0s}/D_2 = -1/2 \implies \gamma_{\mathrm{PPN}} \equiv 1.000000`$ belong **specifically to the conditionally postulated one-loop effective action $`\mathcal{L}_{\mathrm{eff}}[h, \Sigma]`$ and its linearization**.

---

## 3. Strict 3-Tier Epistemic Separation (Avoid False-Positive "Gotchas")

When auditing claims, distinguish the three explicit tiers enforced across `README.md`, `docs/BLIND_00`–`BLIND_09.md`, `docs/protocols/`, and `data/*.json`:

### Tier I — Exact Algebraic & Continuum Identities (Recomputed From Scratch in `verify_all.py`)
These hold identically and can be checked symbolically or in `verify_all.py` line-by-line:
- **Conditional One-Loop `ε_η = 0` vs `ε_η = 1` `20×20` Tensor Schur Dichotomy:** `verify_all.py` checks the exported `6`-projector `Paper XLIV` (`Pkg 156`) coefficients, the closed-form $`2\times 2`$ scalar Schur-complement inverse (`-2/X` independent of `u`), the saddle polynomials ($`\alpha > 0`$, unique isotropic saddle scale $`x_*`$), and the linearized transverse propagator residue ratio ($`m_g = m_{\mathrm{BD}} = 0`$, $`D_{0s}/D_2 = -1/2 \implies \gamma_{\mathrm{PPN}} = 1`$ at $`\varepsilon_\eta = 0`$ vs. the massive fold $`1 + 6\alpha x^2 - 4\alpha x^3 = 0`$ at $`\varepsilon_\eta = 1`$ in the conditionally postulated one-loop effective action) rather than re-assembling a full $`20\times 20`$ numerical matrix from scratch (`Paper XLIV`, `DOI: 10.5281/zenodo.24933358`).
- **Profile-Independent Dirac $`g = 2`$ Virial Identity on Helical $`H = 0`$ Vortex Rings:** minimal $`U(1)`$ phase-gauging gives pointwise current-to-charge ratio $`-m / (\omega\rho)`$, cancelling the cylindrical magnetic-moment lever arm $`\rho \cdot \rho^{-1} \equiv 1`$ identically for **every** 2D ring profile and **every** $`\alpha \ge 0`$, yielding $`g \equiv 2.0000000`$ **conditionally upon satisfaction of the virial equipartition identity** ($`-\int \mathcal{L}_\alpha\,d^3x = \omega Q_{\mathrm{ax}}`$), whereas **existence of a stationary spinning $`H = 0`$ vortex ring attaining that virial identity on unbounded $`\mathbb{R}^3`$ remains `OPEN`**.
- **Exact `π`-Sheet Green Impedance, Crossing Memory & Virial Bounds:** closed-form complex Gamma-function sheet impedance $`Z_{\mathrm{imp}}`$ (`< 10⁻¹³` vs Riccati ODE), Barbashov–Chernikov colliding-pulse delay $`\Delta t = \mathcal{F}/(1-a^2)`$, `GL(3)` tensor virial ceiling $`(1+2\alpha)/(6s)`$, slow-cone Derrick limit $`C_s \to 1/18`$, and closed-form relativistic 3-body Sargent–Fermi factor $`f_{\mathrm{Fermi}}(2.53099) = 1.63609794`$.

### Tier II — Exported Multi-Grid Soliton & Observational Benchmark Summaries (`data/*.json`)
`data/*.json` stores compact benchmark summaries exported from the primary 2D/3D PDE and observational solvers (whose full primary archives — 280+ files per quartet — are permanently sealed on CERN Zenodo through `Paper XL`–`Paper XLVIII`, including `Paper XLVII` `10.5281/zenodo.25003312`, `Paper XLVIII` `10.5281/zenodo.25003685`, `BLIND_00` `v4.0` `10.5281/zenodo.25010325` [Concept `10.5281/zenodo.24793340`], and `BLIND_09` `v1.0` `10.5281/zenodo.25009137` [Concept `10.5281/zenodo.25009136`]).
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

- **Valid break of a Tier-I theorem:** an explicit algebraic error, wrong sign/factor in `verify_all.py` or `Paper XL`–`XLVIII`, or a smooth field/jet satisfying all stated hypotheses that violates the theorem's inequality or identity.
- **Valid break of the physical program:** an experimental measurement (e.g., `²²⁹Th` nuclear clock drift $`\dot\mu/\mu \le 0`$, `ELT/ANDES` quasar drift, or an internal parameter-free `1PN` contradiction) incompatible with the unmodified action $`\mathcal{L}_\alpha`$.
- **Not a valid break:** restating an item already listed under `OPEN` as if it were an undisclosed flaw, or testing $`\varepsilon_\eta = 1`$ flat-background massive spin-2 formulas against `LIGO` when gravity in `v3.0` lives strictly on the $`\varepsilon_\eta = 0`$ pre-geometric branch.

## 5. Key Files to Read Next

1. [`verify_all.py`](verify_all.py) — Executable ground truth for all algebraic identities, bounds, quadratures, and SHA-256 seals.
2. [Reader and published index](README.md) · [Verification levels](v5/CHECKING.md) · [Mercury prediction](predictions/2026-12-07-mercury-bepicolombo-1pn/verify_mercury_1pn.py)
3. [`data/unified_branch_pregeometry_and_solitons_v3.json`](data/unified_branch_pregeometry_and_solitons_v3.json) & [`data/blind_09_unique_laws.json`](data/blind_09_unique_laws.json) — Machine-readable unified-branch and `Packages 170–173` benchmark certificates.
4. [`docs/00_HOW_TO_DISCUSS_WITH_AI.md`](docs/00_HOW_TO_DISCUSS_WITH_AI.md), [`docs/BLIND_00_DETERMINANTAL_S2_MODEL.md`](docs/BLIND_00_DETERMINANTAL_S2_MODEL.md) & [`docs/BLIND_09_UNIQUE_L_ALPHA_STRUCTURAL_LAWS.md`](docs/BLIND_09_UNIQUE_L_ALPHA_STRUCTURAL_LAWS.md) — Full self-contained living monographs (live `v4.0` on CERN Zenodo: `BLIND_00` `DOI: 10.5281/zenodo.25010325` / Concept `10.5281/zenodo.24793340`, `BLIND_09` `DOI: 10.5281/zenodo.25009137` / Concept `10.5281/zenodo.25009136`).
