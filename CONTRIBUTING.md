# Contributing & Scientific Governance

**5.5.0 · [What comes back?](v5/return/README.md)** · [Three histories](v5/return/index.html) · [Order and response](v5/selection/README.md) · [Status through study 1105](v5/STATUS.md). The 3D records are saved measurements.

This repository is an open, falsifiable mathematical-physics research program built on the **potential-free determinantal $`S^2`$ sigma model**. Contributions — new exact theorems, sharper analytical bounds, independent numerical benchmarks, and rigorous falsifications — are warmly welcomed under the four non-negotiable governance rules below.

---

## Reports on the fifth edition

Include the exact section, branch, initial and boundary data, command, expected result and earliest discrepancy. Distinguish an independent derivation from a rerun with the original code. Keep empirical targets outside the mathematical archive. Follow [the checking instructions](v5/CHECKING.md) and run the repository checks below.

## 1. The Unaltered Action Rule

All proposed theorems, analytical bounds, numerical benchmarks, or falsifications **must be derived strictly from the unaltered potential-free action**:

```math
\mathcal{L}_\alpha = -\bigl[F_\alpha(D) - F_\alpha(b)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha} \quad (\alpha \ge 0), \qquad D = -\det(\eta + dN^\top dN) > 0,
```

with unit-sphere target $`N : \mathbb{R}^{1,3} \to S^2`$ ($`|N| = 1`$) and homogeneous co-rotating background $`N_{\mathrm{bg}}(t) = (\cos(at), \sin(at), 0)`$, $`0 \le |a| < 1`$, $`b = 1 - a^2`$.

- **Zero free parameters added:** no added potential $`V(N)`$, no auxiliary gauge fields, no phenomenological fit constants, and no ad-hoc modifications to $`F_\alpha(D)`$.
- Any comparison against external observational catalogs (e.g., SPARC, BAO/SN) must explicitly declare every external input and report zero-fit residuals alongside any conditional scaling assumptions.

---

## 2. Mandatory Independent Re-Verification Rule

Every proposed law, analytical derivation, numerical benchmark, or falsification submitted via Pull Request or Issue is **independently re-derived and re-verified from scratch by the author (Vladimir Zuikov, ORCID `0009-0006-5973-0085`)** before being accepted into the canonical repository.

- **Nothing is merged on trust alone** — regardless of whether a submission originates from a human researcher, a collaborative group, or an AI-assisted workflow.
- Submissions that pass independent re-verification are merged with full attribution and a verification record (commit hash and/or CERN Zenodo DOI).
- Submissions that fail independent re-verification or uncover a genuine flaw in an existing claim are documented transparently (with credit to the contributor who found the counterexample or obstruction).

---

## 3. Reproducibility & Technical Requirements

To be eligible for independent re-verification, every Pull Request or Issue proposing a quantitative or analytical result must include:

1. **Exact Formulas & Hypotheses:** Full statement of assumptions (e.g., $`\alpha = 0`$ vs $`\alpha > 0`$, quiet vs rotating background $`a`$, regularity domain $`D > 0`$, boundary conditions, and exact normalization conventions).
2. **Minimal Standalone Data (`data/*.json` or `.csv`):** Machine-readable primary numbers extracted directly from the solver or quadrature — never hand-rounded estimates without primary values.
3. **Deterministic Verification Script:**
   - Must run cleanly under `PYTHONDONTWRITEBYTECODE=1 python3 -B -O`.
   - **Zero `assert` statements (`ast.Assert`):** all invariant checks must use explicit `if ...: raise RuntimeError(...)` so that `-O` optimization can never silently disable checks.
   - Prefer Python standard library only (`math`, `cmath`, `json`, `pathlib`, etc.) for verification scripts.
4. **PDE Convergence & Regularity Certificates (for numerical runs):**
   - At least **two spatial/temporal resolutions** (two-grid convergence check) or two independent numerical methods.
   - Explicit reporting of **`min D > 0`** across the entire run domain and conservation drift (e.g., relative energy/work drift and flux balance).
   - For multi-body or perturbation runs, explicit subtraction of single-object and empty-background controls on identical grids.
5. **Honest Scope & Boundaries:**
   - Explicitly classify every claim into **PROVED**, **VERIFIED**, **FALSIFIED / EXCLUDED**, or **OPEN**.
   - State what the result does *not* prove and list all remaining `OPEN` obstructions.
6. **Privacy & Metadata Hygiene:**
   - **Zero email addresses** anywhere in repository files. Identify contributors by name, affiliation (or `Independent Researcher`), GitHub handle, and/or permanent ORCID.

---

After an intentional change to the checked release files, regenerate `SHA256SUMS` and run the offline verifier. Preserve the source references when updating benchmark summaries.

```sh
python3 -B - <<'PYTHON'
from hashlib import sha256
from pathlib import Path
from verify_all import RELEASE_FILES

rows = [f"{sha256(Path(name).read_bytes()).hexdigest()}  {name}\n"
        for name in sorted(RELEASE_FILES)]
Path("SHA256SUMS").write_text("".join(rows), encoding="utf-8")
PYTHON
python3 -B -O verify_all.py --self-test-tamper
```

---

## 4. Preservation of Authorship & Discovery Credit

Authorship and scientific priority are strictly preserved. Every contributor who discovers an additional theorem, verified benchmark, analytical refinement, or rigorous falsification retains **full named authorship and discovery credit** in [`CREDITS.md`](CREDITS.md), as well as in the relevant `docs/` monograph and subsequent CERN Zenodo version releases.
