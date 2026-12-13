# Zenodo Metadata Card — Unified $`S^2`$ Pattern & Colour-Fibre Language (Edition 1.0)

## Core Bibliographic Metadata

- **Title:** Unified S² Pattern & Colour-Fibre Language (Edition 1.0): Operational Notation Standard, Exact Kinematic–Causal Identities, and Canonical Reference Cards for the Potential-Free Determinantal S² Sigma Model
- **Resource type:** `Publication / Technical note`
- **Creator:** `Zuikov, Vladimir`
- **Affiliation:** `Independent Researcher`
- **ORCID:** `0009-0006-5973-0085`
- **Version:** `1.0`
- **Publication date:** `2026-12-13`
- **Language:** `English`
- **License:** `CC-BY-4.0` (Creative Commons Attribution 4.0 International)
- **Keywords:** `determinantal S2 sigma model`, `colour-fibre calculus`, `characteristic lightcone`, `Noether current transport`, `Hopf invariant`, `pattern classification`, `mathematical physics`, `notation standard`, `reproducible verification`

## Abstract / Description

This technical specification establishes **Edition 1.0** of the **Unified S² Pattern & Colour-Fibre Language** for the unmodified potential-free determinantal $`S^2`$ sigma model

```math
\mathcal{L}_\alpha = -\bigl[F_\alpha(D) - F_\alpha(1)\bigr], \qquad
F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad
D = -\det(\eta + dN^{\mathsf{T}} dN) > 0, \qquad \alpha \ge 0.
```

The document provides a self-contained notation standard, a canonical seven-field pattern record schema, exact rank-hierarchy rules separating local differential ranks from global Gram-kernel dimensions, complete colour-fibre calculus ($`F = N^*\Omega_{S^2}`$, transverse colour velocity $`U = (B \times E)/\lvert B \rvert^2`$, dual vector $`h_e = (\nabla(e \cdot N) \times B)/\lvert B \rvert^2`$, pointwise transport identities $`q_e = -S \cdot h_e = U \cdot j_e`$, $`S \cdot U = \Pi \cdot u`$, $`S \cdot B = j_e \cdot B = 0`$, and the exact tube-side relative flux formula), the **Universal Colour-Sheet Causality Theorem** ($`g(V, V) = G_2(V, V) = \eta(V, V) = \lvert U \rvert^2 - 1`$ on $`V = (1, U) \in \ker(dN)`$ plus $`+s^2`$ along the fibre tangent for all $`\alpha \ge 0`$ and $`D > 0`$), open-domain null-ray and axisymmetric cylinder obstructions, exact topological reflection parities, symbol disambiguation rules, and **8 canonical reference pattern cards**.

All theorems and numerical tables are accompanied by a clean deterministic dataset (`s2_pattern_language_data.json`) and a pure Python standard-library verifier (`verify_s2_pattern_language.py`, zero `assert` statements) that independently recomputes **192 deterministic regular jets** across $`\alpha \in \{0, 0.003095, 0.5\}`$ (max residual `1.78e-15`), explicit sign-check and $`B = 0`$ helical slices, **16 signed-isometry rules** (`4/16` opposite-pair allowed), and **16 Gauss–Legendre travelling-wave quadrature profiles** (`n = 16, 32`, agreement $`< 10^{-8}`$), together with a full `--self-test-tamper` harness.

**Scope notice:** This release fixes operational notation, measurement definitions, and exact kinematic/causal identities inside unmodified $`\mathcal{L}_\alpha`$; physical particle/field identifications and dynamical stability or signal-excitation proofs remain independent PDE problems outside this specification.

## Related Identifiers

- **IsSupplementedBy:** `https://github.com/zalivar71/determinantal-s2-sigma-model` (URL)
- **References (Sealed Pure-PDE Monographs):**
  - `10.5281/zenodo.25157359` — Paper LXVII (DOI)
  - `10.5281/zenodo.25157633` — Paper LXVIII (Version DOI; Concept DOI `10.5281/zenodo.25157632`)
- **References (Living Monograph Series Concept DOIs, BLIND_00–BLIND_08):**
  - `10.5281/zenodo.24793340` — `BLIND_00` (Master Overview & Verified Program Hub)
  - `10.5281/zenodo.24791651` — `BLIND_01`
  - `10.5281/zenodo.24792304` — `BLIND_02`
  - `10.5281/zenodo.24792423` — `BLIND_03`
  - `10.5281/zenodo.24792542` — `BLIND_04`
  - `10.5281/zenodo.24792696` — `BLIND_05`
  - `10.5281/zenodo.24790699` — `BLIND_06`
  - `10.5281/zenodo.24792812` — `BLIND_07`
  - `10.5281/zenodo.24793087` — `BLIND_08`

## Release Inventory (6 Files)

1. `S2_PATTERN_AND_COLOUR_FIBRE_LANGUAGE_EDITION_1.md` — Complete standalone technical specification, worked proofs, benchmark tables, and 8 canonical reference cards.
2. `s2_pattern_language_data.json` — Deterministic machine-readable benchmark dataset (192 jets, explicit sign/helical/ring benchmarks, 16 signed-isometry rules, 16 travelling-wave quadratures, 8 canonical cards).
3. `verify_s2_pattern_language.py` — Pure standard-library zero-`assert` independent verifier with `--self-test-tamper`.
4. `ZENODO_CARD_S2_PATTERN_LANGUAGE.md` — This archival metadata card.
5. `README_S2_PATTERN_LANGUAGE.md` — Concise bundle overview and one-command verification guide.
6. `SHA256SUMS_S2_PATTERN_LANGUAGE.txt` — Exact SHA-256 digest manifest of the 5 payload files.
