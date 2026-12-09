# Frozen Experimental Prediction Capsules (`predictions/`)

**Author:** Vladimir Zuikov (Independent Researcher, ORCID `0009-0006-5973-0085`)  
**Canonical Repository:** https://github.com/zalivar71/determinantal-s2-sigma-model  
**Permanent CERN Zenodo Series Index:** https://zenodo.org/search?q=creators.orcid:0009-0006-5973-0085&sort=newest

This directory preserves two immutable, timestamped CERN Zenodo experimental prediction capsules **byte-for-byte identically** to their published CERN Zenodo deposits.

---

## 1. Positive Present-Epoch Drift of the Proton-to-Electron Mass Ratio (`2026-12-06`)

- **CERN Zenodo Version DOI:** [`10.5281/zenodo.24918345`](https://zenodo.org/records/24918345) (Concept DOI: `10.5281/zenodo.24918344`)
- **Immutability & Navigation Note:** To preserve cryptographic bit-identity with the live Zenodo deposit (`SHA-256` of `FROZEN_PREDICTION_PROTON_ELECTRON_DRIFT_2026_12_06.md`: `0214d3d43a695160ceae631e0fd76d7a130875832759e3c75706c273d6039b01`), the frozen Markdown file is **never edited**. The two archived local `file://` staging-path references on lines 7 and 93 of that immutable file correspond directly to the working relative repository paths below:
  - **Capsule directory:** [`2026-12-06-proton-electron-mass-ratio-drift/`](2026-12-06-proton-electron-mass-ratio-drift/)
  - **Frozen prediction document (immutable):** [`FROZEN_PREDICTION_PROTON_ELECTRON_DRIFT_2026_12_06.md`](2026-12-06-proton-electron-mass-ratio-drift/FROZEN_PREDICTION_PROTON_ELECTRON_DRIFT_2026_12_06.md)
  - **Standalone verifier:** [`verify_frozen_prediction.py`](2026-12-06-proton-electron-mass-ratio-drift/verify_frozen_prediction.py)
  - **Machine certificate JSON:** [`prediction_certificate.json`](2026-12-06-proton-electron-mass-ratio-drift/prediction_certificate.json)
  - **Capsule SHA-256 manifest:** [`SHA256SUMS_PREDICTION.txt`](2026-12-06-proton-electron-mass-ratio-drift/SHA256SUMS_PREDICTION.txt)

Run standalone verification:
```bash
cd 2026-12-06-proton-electron-mass-ratio-drift
shasum -a 256 -c SHA256SUMS_PREDICTION.txt
PYTHONDONTWRITEBYTECODE=1 python3 -B -O verify_frozen_prediction.py
```

---

## 2. Effective Unimodular Metric Test on Mercury's Perihelion (`MESSENGER` / `BepiColombo MORE`) and External-Field Quadrupole $`Q_2`$ Benchmarks (`Cassini`) (`2026-12-07`, `v1.1`)

- **CERN Zenodo Version DOI:** [`10.5281/zenodo.24945848`](https://zenodo.org/records/24945848) (Concept DOI: `10.5281/zenodo.24945607`)
- **Capsule files (immutable `v1.1`):**
  - **Capsule directory:** [`2026-12-07-mercury-bepicolombo-1pn/`](2026-12-07-mercury-bepicolombo-1pn/)
  - **Frozen capsule document:** [`FROZEN_PREDICTION_MERCURY_1PN_BEPICOLOMBO_2026_12_07.md`](2026-12-07-mercury-bepicolombo-1pn/FROZEN_PREDICTION_MERCURY_1PN_BEPICOLOMBO_2026_12_07.md)
  - **Figure:** [`MERCURY_1PN_BEPICOLOMBO_CASSINI_Q2_FIG1.png`](2026-12-07-mercury-bepicolombo-1pn/MERCURY_1PN_BEPICOLOMBO_CASSINI_Q2_FIG1.png)
  - **Standalone verifier:** [`verify_mercury_1pn.py`](2026-12-07-mercury-bepicolombo-1pn/verify_mercury_1pn.py)
  - **Machine certificate JSON:** [`mercury_prediction_certificate.json`](2026-12-07-mercury-bepicolombo-1pn/mercury_prediction_certificate.json)
  - **Capsule SHA-256 manifest:** [`SHA256SUMS_MERCURY.txt`](2026-12-07-mercury-bepicolombo-1pn/SHA256SUMS_MERCURY.txt)

Run standalone verification:
```bash
cd 2026-12-07-mercury-bepicolombo-1pn
shasum -a 256 -c SHA256SUMS_MERCURY.txt
PYTHONDONTWRITEBYTECODE=1 python3 -B -O verify_mercury_1pn.py --self-test-tamper
```
