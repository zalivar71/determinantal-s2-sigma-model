# S² — The Determinantal S² Sigma Model

**One field. One action. How much of physics follows?**

Imagine a tiny arrow at every point in space. It can turn in any direction, but its length stays fixed. Give the arrows one rule for how they change together. Can a disturbance travel, keep its shape, collide with another and form something that lasts?

This project asks how far that single rule can take us toward a common account of matter, interactions and cosmology. We specify the field, its rule and flat spacetime at the start. **Whether the resulting structures describe anything in nature remains open.**

**[Release 5.2.0](https://github.com/zalivar71/determinantal-s2-sigma-model/releases/tag/v5.2.0)** · [Coverage through 871](v5/STATUS.md) · [Ten topic reviews](v5/HISTORY.md) · [Independent questions](v5/ASK.md) · [Passports](v5/lineage/README.md)

## 5.2.0 · What stays with a ring?

[Explore the family tree](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/lineage/) · [Read the 16 passports](v5/lineage/README.md) · [How the evidence was checked](v5/lineage/METHOD.md)

A smooth pulse develops a visible ring four times on two grids. Most of the work keeps moving even between sightings. Does the same ring survive? The measurements leave that open. The tree groups **27 forms** by composition. The passports follow particular trials, including unresolved ones.

### Reproduce an experiment

**Can you get the result from the field equation?** [Start with the laboratory](v5/reproduction/README.md). Try a wave with a known answer, then build two states whose arrows and local densities match. Change only the part of the momentum the picture misses. [Which conclusions survive?](v5/reproduction/EVIDENCE.md)

[Rebuild two opposite currents](v5/lineage/METHOD.md) on the same initial map. Compare the result on five meshes. [See how a moving aperture can change a conclusion](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/lineage/#V). The new short runs include actual field evolution. Long collision histories remain archived evidence.

## 5.1 · Diversity and internal structure

**Can the same field picture have two futures?** In two simulations the arrows start in the same directions, with matching work and axial charge densities. At the comparison time one history has four lines and the other has two. Both have total linking two. The difference is in the initial motion.

[Open the interactive atlas](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/diversity/) · [Read the evidence](v5/diversity/README.md) · [Compare the two histories](v5/diversity/README.md#matched) · [Derive the missing variable](v5/diversity/DERIVATION.md) · [Check the numbers](v5/diversity/check.py)

[![Field atlas grouped by composition. The five branches distinguish side-by-side, linked, knotted, nested and combined structures.](v5/diversity/atlas.png)](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/diversity/)

For offline use, extract the release and open `v5/diversity/index.html` to rotate the recorded curves and explore the measurements. The atlas includes prepared forms, transient products and resolution limits. The number of entries does not measure the number of particle species.

**[Release 5.1.0](https://github.com/zalivar71/determinantal-s2-sigma-model/releases/tag/v5.1.0)** · [Follow four rings through two meetings](v5/encounters/README.md) · [Inspect both grids](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/encounters/viewer.html) · [Recompute 147 examples](v5/encounters/REPLAY.md)

[Start with the arrows](guide/README.md) · [Open the interactive lab](https://zalivar71.github.io/determinantal-s2-sigma-model/) · [Explore the physics questions](guide/map.md) · [Check a result](guide/verify.md) · [Explore with AI](guide/ai.md)

## What travels with a ring?

![Twenty-one recorded positions of a prepared ring moving right. Work in a moving window rises by 0.525 percent while the mean radius falls by 3.73 percent.](guide/flight.svg)

We prepared a ring in a rotating field and let it move freely. Think of following it with a measuring window. Inside, we track **work**, a quantity measured relative to the rotating surroundings. We also measure how far the ring spreads from its axis.

In this 128³ simulation the window held almost the same amount of work at the end as at the start. **The ring got narrower.** A pattern can carry work while its shape changes.

The drawing shows circles at the measured centres and mean radii, with all 21 samples through model time 39.99. Each plot uses its own vertical scale. The simulation starts with the ring already present. How it forms, whether it recovers after a disturbance and how long it lasts are separate questions.

**Try it yourself.** [Open the lab](https://zalivar71.github.io/determinantal-s2-sigma-model/) and select **Pair**. Move the time slider to 80. Change the window radius from 8 to 14. How much work do you see now? Did the ring move when you changed the radius?

[Guide to the four experiments](lab/README.md) · [Download the lab for offline use](https://github.com/zalivar71/determinantal-s2-sigma-model/raw/refs/heads/main/lab/index.html)

[Read the experiment](guide/experiments.md) · [Inspect the measurements](v5/BLIND/survival/ring.md) · [See the limits](v5/PASSPORT.md)

## Choose your starting point

| Depth | Try one question |
|---|---|
| 1 · [Imagine](guide/README.md) | How can a wave travel if each arrow stays put? |
| 2 · [Explore](guide/experiments.md) | When two rings become one loop, what survives? |
| 3 · [Understand](guide/equation.md) | Why does an exact travelling wave satisfy the rule? |
| 4 · [Derive](v5/BLIND/README.md) | Can I recover the mathematics without a proposed physical identity? |
| 5 · [Verify](guide/verify.md) | Can I reproduce the numbers or find the first discrepancy? |

**Want to derive a result yourself?** [Pick one problem without its solution](v5/ASK.md). For a worked reconstruction use [the mathematical collection](v5/BLIND/README.md). Check [which calculations you can repeat](v5/REPRODUCIBILITY.md) before interpreting a pass.

## Where the research stands

[**Fifth research edition**](v5/README.md) · 5.2.0 · Baseline through 724 plus numerical studies 725–871 · [Previous GitHub release](https://github.com/zalivar71/determinantal-s2-sigma-model/releases/tag/v5.1.0) · [Release notes](v5/RELEASE_NOTES.md)

- **Exact result.** A wave with a suitable planar profile can travel unchanged. Its total energy over the infinite plane diverges. [Derivation](v5/BLIND/02-waves.md#s2.1)
- **Numerical observation.** Two tilted rings produce one bent loop for six shared samples in three runs. [Encounter and cutoff](v5/BLIND/survival/flight/README.md#varying-the-exterior-and-releasing-two-tilted-inputs)
- **Hypothesis.** A persistent field structure could behave like a body. [Tests of persistence](v5/QUESTIONS.md#Q03)
- **Open question.** Can the same solution explain multiple measured properties? [All seven joint goals remain open](v5/JOINT.md).

Explore [16 areas of physics](guide/map.md), [the assumptions behind each claim](v5/ASSUMPTIONS.md) and [external measurements](v5/BENCHMARKS.md). To challenge a result, [report the earliest disagreement](CONTRIBUTING.md).

## Run the checks

From a local copy, with Python 3.10 or later and the standard library, run

```sh
python3 -IBS -O v5/verify_all.py
python3 -IBS -O verify_all.py --self-test-tamper
```

The first command checks the fifth edition. The second checks the repository and tries to detect deliberately damaged copies. A full 3D simulation is a separate calculation. [Start with one number](guide/verify.md) or [run the solver](v5/BLIND/survival/flight/README.md).

[Open the interactive reader](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/reader.html) or [download the 5.2.0 ZIP](https://github.com/zalivar71/determinantal-s2-sigma-model/archive/refs/tags/v5.2.0.zip), extract it and open `v5/reader.html` in a browser. It works offline.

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

## Cite and explore earlier work

For the current release cite Vladimir Zuikov, *S² — The Determinantal S² Sigma Model*, [version 5.2.0](https://github.com/zalivar71/determinantal-s2-sigma-model/releases/tag/v5.2.0), 31 December 2026.

For the atlas and studies 725–798 cite Vladimir Zuikov, *S² — The Determinantal S² Sigma Model*, [version 5.1.0](https://github.com/zalivar71/determinantal-s2-sigma-model/releases/tag/v5.1.0), 30 December 2026. The Zenodo DOI for 5.0.0 identifies the preceding edition.

Vladimir Zuikov · [ORCID](https://orcid.org/0009-0006-5973-0085) · [5.0.0 DOI](https://doi.org/10.5281/zenodo.25755031) · [Version family](https://doi.org/10.5281/zenodo.25755030) · [Publications](https://zenodo.org/search?q=creators.orcid:0009-0006-5973-0085&sort=newest) · [License](LICENSE)

The fifth edition starts at α = 0. Earlier investigations also considered different actions and backgrounds. Read the [current review of the ten historical topics](v5/HISTORY.md) before citing an older interpretation.

[Fourth edition and earlier sources](V4_INDEX.md#1-scientific-overview) · [Archived predictions](predictions/README.md) · [Correction to the mass-ratio links](V4_INDEX.md#erratum-for-the-frozen-prediction-of-6-december-2026) · [Credits](CREDITS.md)
