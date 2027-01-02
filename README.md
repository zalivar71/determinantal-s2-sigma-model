# S² — The Determinantal S² Sigma Model

**One field. One action. How much of physics follows?**

**[Release 5.5.0](https://github.com/zalivar71/determinantal-s2-sigma-model/releases/tag/v5.5.0) · What Stays Behind?** · [Evidence through study 1105](v5/STATUS.md) · [Results and limits](v5/transit/LIMITS.md)

[Explore the memory test](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/memory/) · [Run the response test](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/response/) · [Compare environments](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/environment/) · [Interactive lab](https://zalivar71.github.io/determinantal-s2-sigma-model/) · [Cite this version](#citation)

Imagine a unit arrow at every point in space. One equation governs how the arrows move together. Can a pulse form a ring? If the ring disappears and returns, what would tell us it is the same object?

We start with a single field taking values on the unit sphere S², the determinantal action at α = 0 and flat spacetime. We specify the initial disturbance and the surrounding field. **No observed particle has been identified.** [All seven physics goals remain open.](v5/JOINT.md)

**Did the wave stay?** At time 18 the central work contrast is about 68%. By time 40 it is about 1–2%. In a separate experiment three centres start at a common rate and a faster region forms between them. [Move through time](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/transit/) · [Rebuild the second experiment](v5/transit/README.md)

**Can a wave pass on a trace of an earlier meeting?** Two predictions distinguish a change of direction that a comparison of lengths largely misses. [Test the predictions](v5/return/RELAY.md)

**Does the same work come back twice?** Some marked work does. Even a prescribed moving pattern can give a larger return. [Compare three histories](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/return/) · [See the controls](v5/return/EVIDENCE.md)

**What travels with a ring?** Change the inside of a moving ring and its response can reverse. Change only the surroundings and it can keep its sign. A second experiment starts with a smooth pulse and shows how much the result depends on where we draw the boundary. [Try both tests](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/response/) · [See the numbers and limits](v5/memory/README.md).

[Compare four tubes](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/selection/) · [Full archive, pocket kit, 5.4 update and 23 independent problems](https://github.com/zalivar71/determinantal-s2-sigma-model/releases/tag/v5.5.0)

## Choose a route

| I want to… | Start here | Then try |
|---|---|---|
| See how the field moves | [The arrows in pictures](guide/README.md) | [Try an experiment](guide/experiments.md) or [explore 27 forms](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/lineage/) |
| Check the physics | [Field equation](guide/equation.md) and [assumptions](v5/ASSUMPTIONS.md) | [Compare the claims](guide/map.md) with [measurements](v5/BENCHMARKS.md) |
| Repeat a calculation | [Check one number](guide/verify.md) | [Run a field experiment](v5/reproduction/README.md) or [attempt a derivation independently](v5/ASK.md) |

## What can the same totals hide?

Four linked tubes start with the same total index. With one polarity order all six links remain at the last comparison. With another order no pair links remain. Starting with the opposite background rotation swaps these outcomes. This was measured over a finite time. [Inspect both orders](v5/selection/README.md) or [derive the five classes](v5/BLIND/order.md).

The new atlas has [25 experiment records](v5/lineage/README.md) and 27 starting forms. A separate test finds an initial momentum response ratio near 3451 when the work ratio is tuned to 1836. One number cannot substitute for the other. Run `python3 -IBS -O v5/selection/check.py` from this folder.

## Previous release 5.4

**A shape can be easier to recover than a current.** Send a pulse through two bands. Reverse their order. In three dimensions the measured radius at the last observation changes by 31% and 29% on two grids. Which part carries the difference?

In a separate test with axial symmetry, transferring the core and its surrounding layer together reproduces the radius contrast at four positions within 3% on each mesh. The same transfer misses a current and work contrast by about 28%. The full radius signals themselves differ by 11.16% across meshes. [Try the comparison](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/memory/) or [check the numbers](v5/memory/README.md).

That edition contained **27 forms and 17 experiment records**. We have stronger tests for distinguishing histories. A continuously surviving, independently identified particle remains open.

## Earlier results from 5.3

**How much stayed?** For R, under the causal transport assumptions, at least 54.33% of the work stays inside a moving radius of 28 throughout times 24–144. At radius 48 the bound is 51.74% throughout 0–288. At radius 14 the full interval 0–288 remains uncertified. [Recompute the bound](v5/environment/EVIDENCE.md).

Two equally costly preparations leave different return histories. The order of the second appearances was predicted on a finer grid. In a separate experiment five prepared rings leave one contour on two grids. The reversal control fails right at that transition. [Compare the evidence](v5/environment/EVIDENCE.md) or recompute it with `python3 -IBS -O v5/environment/measure.py`.

[Return](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/environment/#E) · [Five rings](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/environment/#O5) · [Two sign tests](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/environment/#sign) · [91 histories](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/environment/#survey)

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
- **Results** · [25 experiment records](v5/lineage/README.md) · [Reproduction](v5/reproduction/README.md) · [Interactive reader](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/reader.html). The tree groups forms by composition. Adjacent branches imply no ancestry.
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

For 5.5.0 cite the tagged GitHub release. Earlier DOIs refer to their respective versions.

Vladimir Zuikov, *S² — The Determinantal S² Sigma Model*. Cite the version you used. [Citation metadata](CITATION.cff) · [All fifth-edition versions](https://doi.org/10.5281/zenodo.25755030)

| Release | Date | Coverage | Version DOI |
|---|---|---|---|
| [5.5.0](https://github.com/zalivar71/determinantal-s2-sigma-model/releases/tag/v5.5.0) | 2027-01-02 | Through 1105 | GitHub tag |
| [5.4.0](https://github.com/zalivar71/determinantal-s2-sigma-model/releases/tag/v5.4.0) | 2027-01-01 | Through 975 | GitHub tag |
| [5.3.0](https://github.com/zalivar71/determinantal-s2-sigma-model/releases/tag/v5.3.0) | 2026-12-31 | Through 946 | GitHub tag |
| [5.2.0](https://github.com/zalivar71/determinantal-s2-sigma-model/releases/tag/v5.2.0) | 2026-12-31 | Through 871 | [10.5281/zenodo.25825886](https://doi.org/10.5281/zenodo.25825886) |
| [5.1.0](https://github.com/zalivar71/determinantal-s2-sigma-model/releases/tag/v5.1.0) | 2026-12-30 | Through 798 | [10.5281/zenodo.25807327](https://doi.org/10.5281/zenodo.25807327) |
| [5.0.0](https://github.com/zalivar71/determinantal-s2-sigma-model/releases/tag/v5.0.0) | 2026-12-29 | Through 724 | [10.5281/zenodo.25755031](https://doi.org/10.5281/zenodo.25755031) |

[Fourth edition and earlier sources](archive/v4/V4_INDEX.md#1-scientific-overview) · [Archived predictions](predictions/README.md) · [ORCID](https://orcid.org/0009-0006-5973-0085) · [Publications](https://zenodo.org/search?q=creators.orcid:0009-0006-5973-0085&sort=newest) · [Report a discrepancy](CONTRIBUTING.md) · [Credits](CREDITS.md) · [License](LICENSE)
