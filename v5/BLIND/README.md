# S² — The Determinantal S² Sigma Model

**Late concentrations.** [Distinguish one from several](concentration.md).

**Repeated passages.** [Derive the bound](recross.md).

**Four cyclic positions.** [Derive the orbits and the cross sum](order.md).

**New derivation.** [Remove single-label effects and test regional additivity](memory.md). The mathematics is distinct from the numerical transfer records.

**5.5.0** · [Joint origin and continuous residence](origin.md). The new test is conditional on the specified initial data.

**Local supplement.** [Can a local sign distinguish two histories?](transfer/README.md) · [How does an exterior change?](variation/README.md) The additional notes are separate from the numbered survey.

**Reading through 1105.** The opening notes update the eleven volumes. The original numbered sections and extracts retain their earlier scope. These are worked texts. A first independent attempt requires a question alone.

### From one map to its observable consequences

Vladimir Zuikov · Fifth Edition · 5.5.0. This collection contains worked answers and historical terminology. Use it for reconstruction after recording an independent attempt. Begin with [the input and its consequences](base/CORE.md). The starting point is conditional. The metric, dimension, target, regular branch and zero correction are specified. The answer may be known in advance. Use it for comparison only. An independent proof with the same hypotheses is admissible.

[Read each volume as one file with its prerequisites and selected studies](books/README.md)

- [00 · The map and its equation](00-field.md)
- [01 · Reference states and changes of frame](01-medium.md)
- [02 · Waves, fronts and packets](02-waves.md)
- [03 · Periodic cells and exchange](03-cells.md)
- [04 · Transitions, layers and local returns](04-layers.md)
- [05 · Regular fibres, tubes and columns](05-tubes.md)
- [06 · Rings and closed currents](06-rings.md)
- [07 · A unit link and its internal states](07-hopf.md)
- [08 · Composite maps and binding tests](08-assemblies.md)
- [09 · Encounters, release and memory](09-encounters.md)
- [10 · Tests of sign, transport and persistence](10-tests.md)


## From a winding to work in a connected cell

[Reconstruct the work path](circulation/README.md) and distinguish [survival of a count](10-tests.md#s10.23), [transport of a single coordinate](09-encounters.md#s9.21) and [full circulation](09-encounters.md#s9.22). Test [the missing axial contribution](09-encounters.md#s9.23) before reading [the connected construction](09-encounters.md#s9.24). Its integral balance allows transmission through the faces.

## From a smooth section to two integers

[Rebuild the observation](limits/README.md) from initial data and compare a cap integral with the signed counts at both poles. The [disk construction](10-tests.md#s10.22) explains why zero winding can coexist with full coverage. Check the separate [residence bounds](10-tests.md#s10.20) before assigning persistence. The finite interval, chosen exterior, aperture and preparation are part of each statement.

## Memory, return and motion

[Observe the wall](10-tests.md#s10.13) · [Read a record](09-encounters.md#s9.11) · [Recover work and angular momentum](09-encounters.md#s9.13) · [Test an identical interior](08-assemblies.md#s8.10) · [Check the resolution limit](10-tests.md#s10.14)

The [worked sequence](feedback/README.md) includes five calculations from analytic inputs and separate readings of numerical histories.

## Transport through changing contours

The [moving-window experiment](06-rings.md#s6.10) follows work through two losses and recoveries of a polar contour. [Translation and internal motion](08-assemblies.md#s8.9) separates a rigid profile from a recurring one. [Endpoint variation](10-tests.md#s10.12) tests which measurements resolve a sign. [Linear response at rest](01-medium.md#s1.7) gives a conditional identity and its tail limitation. See the [calculation guide](motion/README.md) for the numerical paths.

## One preparation, four checks

Start at [6.9](06-rings.md#s6.9). Reconstruct the initial velocity and compare [six free continuations](axis/README.md). Read [4.9](04-layers.md#s4.9) on exchange, [9.10](09-encounters.md#s9.10) on transmission and [10.11](10-tests.md#s10.11) on the obstruction to an exact return of compact data. Each has a different domain. The [calculation guide](rebuild/README.md) lists the separate numerical examples.


## From a local field to a measurable ratio

Read [1.6](01-medium.md#s1.6) for the distinction between derived fields and averages, [2.6](02-waves.md#s2.6) for duration and cost, [9.9](09-encounters.md#s9.9) for directional ratios and [10.10](10-tests.md#s10.10) for two exterior readings. See [the measurement protocol](FIELDS.md). The [calculation](field_check.py) uses only the standard library and [the included measurements](field_samples.json).


[Derive the kernel from the action](DERIVE.md) · [Rebuild examples 604–622](rebuild/README.md) · [Compute without stored answers](from_root.py)

## Three tests on a single map

Start with [the entire state](04-layers.md#s4.8), then [the induced response](09-encounters.md#s9.8) and [the status of a detected curve](06-rings.md#s6.8). The first test compares an optimized return with a linear limit. The second differentiates a kernel. The last separates recorded topology from an interpretation of a moving feature.

Run `python -IBS -O return_check.py` on [the selected records](returns.json) and [initial spectral moments](modes.json). The program checks sampled quantities and the kernel independently of any external archive. Field evolution and extraction of curves from the mesh are upstream computations. Their input hashes identify the source records but cannot reconstruct them.

## Four questions for one candidate

1. **Identity.** [Can the next probe distinguish equal totals?](09-encounters.md#s9.7)
2. **Recovery.** [An indefinitely alternating slope on a line](04-layers.md#s4.6) and [loss of a projection](04-layers.md#s4.7).
3. **Composition.** [Subset contrasts](08-assemblies.md#s8.7) and [the cost of an enclosure](08-assemblies.md#s8.8).
4. **Persistence.** [Early exclusion](10-tests.md#s10.8) and [false returns](10-tests.md#s10.9).

Run `python3 -IBS -O outcomes.py` with [the selected records](intervals.json). The script starts from supplied root brackets, sampled components and balances. It performs a separate transverse quadrature, checks margins, sign changes and flux balances. It does not reconstruct the original fields. The line, the quiet exterior and the rotating finite boxes remain separate regimes.


## From the map to a moving contour

Read [the local construction](06-rings.md#s6.6), [the common winding criterion](05-tubes.md#s5.5), [the cost of duration](07-hopf.md#s7.5) and [the matched momentum comparison](06-rings.md#s6.7). The duration bound uses a quiet exterior. Do not apply it to the rotating comparison. The [transmission calculation](02-waves.md#s2.5) has a separate planar hypothesis.

Run `python3 -IBS -O survey.py` to recompute the finite-window comparisons from [sampled records](observations.json). The latter contain source digests, campaign admission flags, selected columns and a separately recorded coarse series. Fine oriented speed is a supplied summary. The field grids, oriented vertex lists and integrator are outside this subset. Record numbers denote calculations, independently of the study numbering. A summary is insufficient to regenerate the field or prove a statement between samples.

## How to read the evidence

Read A–C once. Follow the letters in each question back to [their definitions](base/CORE.md). N1–N3 refer to [three worked calculations](base/NUMERICS.md). The paths in paths.json give prerequisites and further reading. The volumes develop one argument each. See the [dependency order](DEPENDENCIES.md), then the [supporting studies](studies.md) for additional results and their assumptions. They are not a formal dependency proof for each lemma. Record the first unsupported implication even when the final value agrees.

On the principal branch use only the pure square root. A nonzero correction, an assigned amplitude law, a prescribed period, a restricted ansatz, a particular exterior or a measurement rule is an explicit additional hypothesis. Study numbering is for retrieval. Shared notation may change locally. In particular do not equate total energy with a subtracted work or a transported label with a preimage. A counterexample on a torus can refute a universal assertion but cannot provide an open-space survivor.

## Reproduction

Run python3 -IBS verify_all.py from this directory. The base calculations, shape inversion and exchange tests use the standard library only. Run base/derive.py alone for a prediction without reference data. To verify the exchange period independently solve the initial-value equations in 550, find the next two reversals, then compare with quadrature. Accuracy here is numerical. The archive test covers integrity and selected mathematical steps. Other numerical evidence still needs the input bundles of the studies. In particular this edition alone cannot regenerate all original runs.

Adapted from mathematical work by Vladimir Zuikov, CC BY 4.0. Study identifiers retain the original series numerals. Introductory metadata, references and nonmathematical sections have been removed. Some terminology has been neutralized. Omitted lines within selected sections are marked. The companion bibliography is outside this directory to preserve independent reading.

## Independent shape check

Run python3 -IBS replay.py without any table. In 5.4 set P=3/2 and Q=3. For each of three angular ratios recover the two shape parameters by elliptic inversion. Then integrate the original densities on the plane using t=r²/(λ+r²), twice as many equally spaced midpoint angles as radial panels and midpoint extrapolation (4 fine − coarse)/3 on 64, 128 and 256 panels. This checks the derivation by a different integral. The numerical tolerance applies to these examples only. The inverse uses x = asinh(b/λ) in [0,100] and the arithmetic-geometric mean with complementary modulus sech x. The forward test uses y = log tan θ, independent of this iteration. For a = cosh x and t = exp y the weight is t/(1+t²), and the root is hypot(1,t/a)/hypot(1,t). Multiply by that root for E and divide for K. The tails outside [−40, log a + 40] cost at most 2 exp(−40) in each integral. Discretization error is tested numerically. If 1−m is too small to subtract from unity the returned m is null and one_minus_m carries the complement. The ratio 1.01 tests that regime. Refuse 1.001 outside this computational interval.

## From constant initial values to separate indices

[Construct the initial velocity](survival/README.md#construction) · [Read opposite links on a grid](survival/README.md) · [Check the stronger size test](08-assemblies.md#s8.18) · [Test the exterior](09-encounters.md#s9.33). The preparations differ. A marked region with a stationary centre can still expand.

## A moving window and a visible return

[Compare the ring preparations](survival/ring.md) · [Distinguish a decaying return](recent.md#p706) · [Check the open channel](recent.md#p712). The baseline readings through study 724 include the main numerical tables and their calculation procedures.

[Start from a numerical map](survival/flight/README.md) · [Test an outgoing harmonic](recent.md#p713) · [Recover an internal curve](recent.md#p716)
