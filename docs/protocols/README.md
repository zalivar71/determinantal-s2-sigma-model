# Sterile Benchtop Falsification Protocols (`docs/protocols/`)

**Author:** Vladimir Zuikov (Independent Researcher, ORCID `0009-0006-5973-0085`)  
**Scope:** Strictly domain-isolated condensed-matter, cryogenic microwave, 3D spintronic, and nonlinear-wave laboratory tests of effective determinantal $`S^2`$ / Born–Infeld constitutive laws. Each protocol is self-contained on one page with explicit hardware parameters, control benchmarks, confounders, and a sharp quantitative falsification threshold.

| Protocol | Target Physical Platform | Core Discriminating Signature | Primary Falsification Criterion |
|---|---|---|---|
| [`LAB_01_NBN_THZ_HIGGS.md`](LAB_01_NBN_THZ_HIGGS.md) | Current-biased thin-film `NbN` under THz pump–probe spectroscopy | Higgs–Schmid mode softening to `0.4359` vs. `0.9070` GL at $`0.9\,I_c^{\mathrm{Higgs}}`$, plus nonreciprocal Doppler splitting | Measured $`\omega_H(0.9\,I_c^{\mathrm{Higgs}})/\omega_H(0) > 0.70`$ under verified uniform sub-depairing DC bias |
| [`LAB_02_NBTIN_BI_JTWPA.md`](LAB_02_NBTIN_BI_JTWPA.md) | `20 nm` `NbTiN` dual Born–Infeld superconducting JTWPA at `20 mK` | Shock-free propagation (`-220.00 dB` ideal; `-48.92 dB` continuum / `-49.15 dB` `1000`-cell ladder at `1%` mismatch vs. `-18.05 dB` Kerr and `-11.55 dB` continuum / `-10.33 dB` ladder one-sided) & $`\delta_{\mathrm{mis}}^2`$ scaling within `0.02 dB` across tested points | Third-harmonic power departs materially from $`\delta_{\mathrm{mis}}^2`$ scaling or stays above `-30 dB` at $`\delta_{\mathrm{mis}} \le 1\%`$ |
| [`LAB_03_QET_PURCELL_STASIS.md`](LAB_03_QET_PURCELL_STASIS.md) | Superconducting transmon dynamic-gap Purcell switch & critical kinetic-inductance sensor (`20 mK`) | Exact normalized Purcell suppression $`F_P(1) = 1 \to 1.37 \times 10^{-8}`$ (`+68.6` to `+84.6 dB` radiative; TLS-audited) + `9.66 aT/√Hz` SQL magnetometry & `0.528 yW` single-photon counting | Absence of interior radiative $`T_1`$ optimum near $`b_{\mathrm{opt}}^{\mathrm{can}} = 0.5625`$ (3D) / `0.1875` (1D **canonically normalized mode**; bare-field 1D decays monotonically), or MQT/Kramers floor violating `b_safe` |
| [`LAB_04_FEGE_3D_HOPFIONS.md`](LAB_04_FEGE_3D_HOPFIONS.md) | 3D magnetic hopfion triads (`FeGe` / `Ir/Co/Pt`) & subsonic AFM/SAF magnonic waveguides | Phase-selective triad crosstalk ($`\lvert V_{3\mathrm{B}}(60^\circ)\rvert / \lvert V_{3\mathrm{B}}(90^\circ)\rvert = 5.34`$ in-phase, i.e. $`\lvert V_{3\mathrm{B}}(90^\circ)\rvert / \lvert V_{3\mathrm{B}}(60^\circ)\rvert = 0.1873`$, vs. $`\lvert V_{3\mathrm{B}}(90^\circ)\rvert / \lvert V_{3\mathrm{B}}(60^\circ)\rvert = 1.097`$ for `120°`-twisted at $`d/R_H = 2.20`$) + `62.2–66.4 dB` one-way isolation | In-phase $`\lvert V_{3\mathrm{B}}(60^\circ)\rvert / \lvert V_{3\mathrm{B}}(90^\circ)\rvert \approx 1`$, or breakdown of subsonic horizon threshold $`g_0 > \sqrt{1 + 2\alpha}`$ |
| [`LAB_05_COMOVING_AFM_AND_CUMULANT_JUMP.md`](LAB_05_COMOVING_AFM_AND_CUMULANT_JUMP.md) | Drifting dissipative spin-wave/acoustic layers & strongly nonlinear determinantal oscillators | Exact `1:1` lab-damping power reciprocity vs. frequency-independent $`\exp(2\int \gamma A v_s/C\,dx)`$ comoving rectification (`882.70:1`) + non-perturbative `3` vs. `5/2` high $`T`$ cumulant jump (overshoot certified at $`\alpha \in \{0.003095, 0.1, 1.0\}`$) | Frequency-dependent power ratio under pure comoving drag, or monotonic approach of high $`T`$ heat-capacity cumulant to `3` at calibrated $`\alpha > 0`$ |

---

## Independent Verification

All protocol hygiene gates (including zero out-of-scope terminology and zero email strings) and underlying pure-PDE benchmarks are verified locally via:

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B -O verify_all.py --self-test-tamper
```

- **Repository:** https://github.com/zalivar71/determinantal-s2-sigma-model
- **Archive Index:** https://zenodo.org/search?q=creators.orcid:0009-0006-5973-0085&sort=newest
