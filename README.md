# S² — The Determinantal S² Sigma Model

**One field. One action. How much of physics follows?**

**[Current release · 5.2.0](https://github.com/zalivar71/determinantal-s2-sigma-model/releases/tag/v5.2.0)** · [Results through study 871](v5/STATUS.md) · [Interactive lab](https://zalivar71.github.io/determinantal-s2-sigma-model/) · [Cite this version](#citation)

Imagine a unit arrow at every point in space. One equation governs how the arrows move together. Can a pulse form a ring? If the ring disappears and returns, what would tell us it is the same object?

We start with a single field taking values on the unit sphere S², the determinantal action at α = 0 and flat spacetime. We specify the initial disturbance and the surrounding field. **No observed particle has been identified.** [All seven physics goals remain open.](v5/JOINT.md)

## Choose a route

| I want to… | Start here | Then try |
|---|---|---|
| See how the field moves | [The arrows in pictures](guide/README.md) | [Try an experiment](guide/experiments.md) or [explore 27 forms](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/lineage/) |
| Check the physics | [Field equation](guide/equation.md) and [assumptions](v5/ASSUMPTIONS.md) | [Compare the claims](guide/map.md) with [measurements](v5/BENCHMARKS.md) |
| Repeat a calculation | [Check one number](guide/verify.md) | [Run a field experiment](v5/reproduction/README.md) or [attempt a derivation independently](v5/ASK.md) |

## What survives when a ring disappears?

**Exact result.** A planar wave can propagate unchanged. The example extends across an infinite plane, so it has infinite total energy. [Derivation](v5/BLIND/02-waves.md#s2.1)

**Numerical result.** A smooth pulse starts without a ring in a rotating field. On each of two grids a ring is visible in four separate intervals. A moving ball of radius 14 contains at least **78%** of the initial total work at every recorded time, including the gaps. Work here is measured relative to the rotating surroundings.

**Limit.** Work can cross the moving boundary. Four sightings do not establish that one object survived continuously. The calculation imposed axial symmetry. [Read the measurement protocol](v5/lineage/METHOD.md) · [Inspect the samples](v5/lineage/observations.json)

From the repository root with Python 3.10+ and the standard library, run

```sh
python3 -IBS -O v5/lineage/check.py
```

Look for `PASS reduced observations. No new time evolution.` This checks the recorded samples. [See which runs you can regenerate](v5/reproduction/EVIDENCE.md) and [how to verify the whole release](guide/verify.md).

## Where to look

- **Introduction** · [Guide](guide/README.md) · [Lab](lab/README.md) · [Flight of a prepared ring](guide/flight.svg) · [Using AI](guide/ai.md)
- **Results** · [16 experiment records](v5/lineage/README.md) · [Reproduction](v5/reproduction/README.md) · [Interactive reader](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/reader.html). The tree groups forms by composition. Adjacent branches imply no ancestry.
- **Mathematics** · [Worked derivations](v5/BLIND/README.md) include answers. For a blind attempt, start with [a question alone](v5/ASK.md).
- **Physical interpretations** · [Current reviews of ten topics](v5/HISTORY.md) in `v5/docs/`. [Earlier monographs](docs/README.md) in `docs/` retain their historical claims.

<a id="erratum-for-the-frozen-prediction-of-6-december-2026"></a>
<a id="fourth-edition--historical-index-and-published-sources"></a>
<a id="1-scientific-overview"></a>
<a id="2-quick-start-verification"></a>
<a id="3-talk-with-your-own-ai-about-this-world-zero-trust--big-picture-guide"></a>
<a id="4-core-monographs-in-docs-11-markdown-documents--sterile-lab-protocols-docsprotocols"></a>
<a id="5-core-exact-formulas--verified-benchmarks-datajson"></a>
<a id="6-12-sector-internal-audit-scoreboard"></a>
<a id="6b-general-relativity-docking-scoreboard-scoped-results-and-open-questions"></a>
<a id="detailed-status-breakdown-proved-vs-falsified--excluded-vs-open"></a>
<a id="proved-exact-continuum--algebraic-theorems"></a>
<a id="falsified--excluded-ruled-out-by-proof-or-controlled-pde-runs"></a>
<a id="open-unresolved-mathematical--physical-walls-in-v30"></a>
<a id="7-contributing-attribution--licensing"></a>
<a id="choose-your-starting-point"></a>
<a id="where-the-research-stands"></a>
<a id="run-the-checks"></a>
<a id="cite-and-explore-earlier-work"></a>
<a id="what-travels-with-a-ring"></a>
<a id="reproduce-an-experiment"></a>
<a id="51--diversity-and-internal-structure"></a>
<a id="520--what-stays-with-a-ring"></a>

## Citation

Vladimir Zuikov, *S² — The Determinantal S² Sigma Model*. Cite the version you used. [Citation metadata](CITATION.cff) · [All fifth-edition versions](https://doi.org/10.5281/zenodo.25755030)

| Release | Date | Coverage | Version DOI |
|---|---|---|---|
| [5.2.0](https://github.com/zalivar71/determinantal-s2-sigma-model/releases/tag/v5.2.0) | 2026-12-31 | Through 871 | [10.5281/zenodo.25825886](https://doi.org/10.5281/zenodo.25825886) |
| [5.1.0](https://github.com/zalivar71/determinantal-s2-sigma-model/releases/tag/v5.1.0) | 2026-12-30 | Through 798 | [10.5281/zenodo.25807327](https://doi.org/10.5281/zenodo.25807327) |
| [5.0.0](https://github.com/zalivar71/determinantal-s2-sigma-model/releases/tag/v5.0.0) | 2026-12-29 | Through 724 | [10.5281/zenodo.25755031](https://doi.org/10.5281/zenodo.25755031) |

[Fourth edition and earlier sources](archive/v4/V4_INDEX.md#1-scientific-overview) · [Archived predictions](predictions/README.md) · [ORCID](https://orcid.org/0009-0006-5973-0085) · [Publications](https://zenodo.org/search?q=creators.orcid:0009-0006-5973-0085&sort=newest) · [Report a discrepancy](CONTRIBUTING.md) · [Credits](CREDITS.md) · [License](LICENSE)
