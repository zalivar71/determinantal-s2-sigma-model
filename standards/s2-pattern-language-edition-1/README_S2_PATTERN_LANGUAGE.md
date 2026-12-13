# Unified $`S^2`$ Pattern & Colour-Fibre Language — Edition 1.0 Bundle

This archival deposit fixes **Edition 1.0** of the **Unified $`S^2`$ Pattern & Colour-Fibre Language** for the unmodified potential-free determinantal $`S^2`$ sigma model ($`\mathcal{L}_\alpha = -[F_\alpha(D) - F_\alpha(1)]`$, $`F_\alpha(D) = (\sqrt{D} + \alpha D)/(1 + 2\alpha)`$, $`D = -\det(\eta + dN^{\mathsf{T}} dN) > 0`$, $`\alpha \ge 0`$).

- **Author:** Vladimir Zuikov (`Zuikov, Vladimir`), Independent Researcher (ORCID `0009-0006-5973-0085`)
- **Date / Version:** `2026-12-13` · Edition `1.0`
- **License:** `CC-BY-4.0`
- **Companion Hub & Recent Monographs:** `https://github.com/zalivar71/determinantal-s2-sigma-model` · Paper LXVII (`10.5281/zenodo.25157359`) · Paper LXVIII (`10.5281/zenodo.25157633`, Concept `10.5281/zenodo.25157632`)

## Bundle Contents (6 Files)

| File | Purpose |
|---|---|
| `S2_PATTERN_AND_COLOUR_FIBRE_LANGUAGE_EDITION_1.md` | Full standalone specification: 7-field record schema, rank hierarchy, colour-fibre calculus, Universal Colour-Sheet Causality Theorem, current-transport theorems & obstructions, symmetry/topology rules, symbol disambiguation, and 8 canonical reference cards. |
| `s2_pattern_language_data.json` | Deterministic machine-readable JSON encoding all 8 reference cards, 192 jet verification residuals across $`\alpha \in \{0, 0.003095, 0.5\}`$, explicit sign/helical/ring benchmarks, 16 signed-isometry rules, and 16 travelling-wave Gauss–Legendre quadratures. |
| `verify_s2_pattern_language.py` | Self-contained pure Python standard-library verifier (`0` `ast.Assert`, runs under `-O`) that independently recomputes all 192 jets and 16 quadratures from scratch, binds 100% of table numbers, checks GFM math & privacy hygiene, verifies SHA-256 checksums, and runs `--self-test-tamper`. |
| `ZENODO_CARD_S2_PATTERN_LANGUAGE.md` | Complete CERN Zenodo deposit metadata card and related DOI references. |
| `README_S2_PATTERN_LANGUAGE.md` | This overview and one-command verification guide. |
| `SHA256SUMS_S2_PATTERN_LANGUAGE.txt` | SHA-256 manifest of the five release files above. |

## One-Command Verification

Requires Python 3.9+ standard library only (zero third-party dependencies):

```bash
shasum -a 256 -c SHA256SUMS_S2_PATTERN_LANGUAGE.txt
PYTHONDONTWRITEBYTECODE=1 python3 -B -O verify_s2_pattern_language.py --self-test-tamper
```

A clean run independently recomputes all **192 regular jets**, **16 Gauss–Legendre travelling-wave profiles**, **16 signed-isometry rules**, explicit sign-check / helical / ring benchmarks, 100% of numeric table tokens and semantic anchors across the specification and Zenodo card, GFM math & privacy hygiene, disk SHA-256 digests, and an adversarial tamper test suite verifying that table mutations, sign flips, anchor corruptions, JSON tampering, and disk tampering are all deterministically rejected.
