# When one contour vanishes, where does the work go?

**5.4 · [Where does the memory reside?](memory/README.md)** Change the core, layer and exterior separately. [Compare the errors](memory/index.html) · [Derive the test](BLIND/memory.md). The new measurements extend R. No species or external calibration has been added.

**5.4.0** · [Explore the family tree](lineage/index.html) · [Read the 17 passports](lineage/README.md) · [How the evidence was checked](lineage/METHOD.md)

**5.1 · Diversity and internal structure.** [New evidence](diversity/README.md) · [Independent task](diversity/question.md) · [Verification scope](diversity/README.md#contrast). The historical inventory below keeps its original scope.

[Interactive record](reader.html) · [Derivation](BLIND/06-rings.md#s6.10) · [Measurements](BLIND/motion/jr-recross.json) · [Solver and controls](BLIND/motion/README.md)

A polar contour is a locus of field values. Work is an integral over a region. This test tracks both after release. It uses axial symmetry, a rotating exterior at $`a=0.6`$, a frame translating at $`v=0.72425`$ and a perturbation of magnitude 0.045. The earlier [single-input experiment](BLIND/06-rings.md#s6.9) used a different preparation.

|Recorded time|0|1|4|8|12|18|
|---|---:|---:|---:|---:|---:|---:|
|Count at spacing 0.10|0|2|1|2|1|2|
|Count at spacing 0.08|0|2|1|2|1|2|

The earliest two crossing estimates lie within one integration step. At time 16 the smaller feature has radius below two mesh intervals. At 18 both radii exceed four intervals on both grids. Each local meridional winding reads +1. A three-dimensional linking certificate would need more information.

## Two different error scales

For each record use `states[t].balls["6"][0]`. This integrates relative work with unit weight out to radius 5.4 and a smooth decrease to zero by radius 6.6 in the moving frame. Compute $`100(W_t/W_0-1)`$ separately on each grid.

|Spacing|Change at 18|Maximum absolute change at saved integer times through 18|Rear radius at 18|
|---|---:|---:|---:|
|0.10|+0.099%|0.333%|0.50624|
|0.08|+0.113%|0.336%|0.55962|

The work centre advances about 12.99 units. The final radius differs by 10.5% relative to the coarse reading. Small variation of the integrated quantity gives no such precision for the shape. Two meshes give a sensitivity check, not a continuum error bound.

For the continuum speed bound the required support radius at 18 is $`6.6+(1+0.72425)18=37.6365`$. Both preparation cutoffs, 39 and 49, exceed that value. We stop the shared comparison there even though the files contain later records. Numerical dispersion still requires a grid check.

## What survives this test?

A moving region retains nearly the same work through several contour changes. The test does not identify a persistent material line or establish stability. On a separate branch the tested perturbation grows by a factor 1.29059 by time 8, compared with 1.28992 from the linear mode. Keep the two branches separate.

The next discriminating test is to allow non-axisymmetric perturbations, track boundary flux and compare translated maps and momenta after release. The [rigid-motion restriction](BLIND/08-assemblies.md#s8.9) and [conditional rest identity](BLIND/01-medium.md#s1.7) do not construct such a solution.

## Separate three-dimensional evidence

[Series 73](BLIND/survival/README.md) changes the preparation and the observable. Its 96³ and 128³ tracks cannot be appended to the time axis above. A different [closed tube construction](BLIND/08-assemblies.md#s8.18) returns four moments without returning the full field.

## The slower preparation

[Candidate record 01](PASSPORT.md) uses nominal speed 0.56 and a different spatial preparation. Its long axial trajectory cannot extend the faster run above.
