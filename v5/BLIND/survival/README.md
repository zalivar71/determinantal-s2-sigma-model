# What survives a free release?

[One input and the balances](../base/CORE.md) · [Study index](../studies.md) · [Measurements](tracks.json) · [Numerical controls](repeat.py)

A centre, a shape, a linking number and an amount of work are different measurements. This chapter uses a single map into the unit sphere and the pure determinant action. We subtract the uniform rotating reference when present. Time and length retain the input normalization.

## A reproducible test of localization

Run `python3 -IBS -O observe.py` here. It selects the contiguous prefix before the first reported violation, checks the recorded lower bound on D and upper bound on the edge angle, and rejects five altered records. The order of the last three percentages in the output is **moving 14, moving 12, prescribed 14**. At a saved time divide the work in the sphere by the work in the entire cube at that time. The moving centre uses the fourth power of the third map component. The prescribed path is z = 0.39t. Read the centre along a periodic direction by unwrapping its first circular harmonic. A small global work error cannot certify a small flux through the moving boundary.

|Series|Completed within the reported limits|What the missing intervals mean|
|---|---:|---|
|72|2 of 4|Both three-strand variants at initial rotation 0.18 cross the angle limit at 13.56. The last earlier saved time is 12.06.|
|73|4 of 10|All six other ring trials reach the determinant cutoff from 7.38 to 13.65.|
|74|6 of 7|The low-pass 1.80 variant with changed amplitude stops qualifying at 34.776.|

These are counts of grid records, including controls and repeated preparations. They do not measure a formation probability. The records beyond a stop in the [data](tracks.json) are retained for audit only. Thresholds used here are D at least 0.05, neighbouring angle at most 45 degrees and relative work drift at most 0.005 with the supplied per-interval status. The three series use different preparations.

### Translation and loss in one moving window

Series 73 uses a periodic cube of side 36, a = 0.60, nominal radius 10 and initial axial rate 0.25 for the four B runs. The measured position at 48 is that of the polar weight. The deformation is the difference of the mean radii in front of and behind this position.

|Grid and input|Position at 48|Deformation|Moving 14, initial → final (%)|Moving 12, final (%)|Prescribed 14, final (%)|
|---|---:|---:|---:|---:|---:|
|96³ reference|22.0815|+0.0172|88.769 → 80.737|68.948|78.926|
|128³ reference|21.9906|−1.0952|88.777 → 79.819|68.355|78.227|
|96³ perturbed|22.0616|+0.3689|88.829 → 80.333|68.432|78.470|
|128³ perturbed|22.0017|−0.8535|88.837 → 79.224|67.527|77.530|

All four records end with substantial local work, with less than at release. The least sampled spectral linking estimate is 0.99408. This is a diagnostic on a periodic grid. It does not certify topology between times. The control displacements agree to about 0.41% relative to the coarse reading. The deformation even changes sign between grids. The perturbations were sampled separately on each grid. No equality of the initial fine structure is assumed. The interval exceeds the box crossing time at unit speed. An enlarged-box control for this same B release and a resolved energy flux would be needed to separate escape from re-entry. No decay rate or lower bound for an isolated lifetime follows.

### Test the origin of a moment change

Read the two successful rows of series 72 separately. At a = 0.40, axial impulse changes from 2740.478 to 2662.986 and the recorded axial angular moment changes from 1489.365 to 321.451. At a = 0.60 the corresponding impulse is 3704.642 to 3693.486. A second implementation of this latter grid scheme recomputed the angular moment with two different cuts through the same periodic box. At time 24 the two readings are −57.3 and +121.4. Translating the coordinate discontinuity changes the integral of the moment arm times momentum density. An intrinsic loss cannot be inferred by subtracting these box readings. This control does not explain the entire impulse drift or transfer automatically to a = 0.40. The fine unperturbed B track in series 73 repeats the latter geometry at a = 0.60 and is not an independent replication.

### One external turn

The separate axial preparation has initial absolute link three in the smooth construction, reference rate 0.4, radius 80 and duration 15.708. At 96³ the outside fraction is 0.00000749. The terminal map and momentum differences normalized by their initial deviations from the reference are 0.47252 and 0.39560. At 80³ they are 0.47240 and 0.39531 with either 160 or 320 steps to the displayed precision. A large radius and a symmetry-fixed centre make the small outside fraction a weak test. This is one turn of the exterior and gives no internal period.

## What changes on a dividing surface?

At fixed time cap a ball through a direction missed by its boundary map. The target minus that point is contractible. The local index can be calculated by linking regular inverse images with orientations. One may change missed directions on a common slice when both are available. An integer change requires a time at which the boundary covers the sphere. The integer can then be unavailable even on a perfectly resolved field. See [the cut test](../recent.md#p659).

The volume replay of **series 74, variant 7** starts from a reversed outgoing field filtered once at 2.20. The previous encounter supplies correlations. The preparation is distinct from [study 685](#construction). Grid 128³, period 60, step 0.036, rotation 0.25. For the normalized affine interpolation the initial node maximum of the absolute third component is 0.47250. Divide by the cosine of 1.5 times the maximum edge angle 17.516 degrees to bound the interpolated magnitude strictly below one. This follows by placing the four vertices within 1.5 edge angles of the midpoint of the middle edge of a three-edge chain.

|Elapsed time in the second release|Local indices on two sides|
|---|---|
|0 through 31.752, selected slices|0 and 0|
|33.264 and 34.776|Boundary coverage prevents this reading|
|36.288|Opposite units in the larger windows only|
|37.800 through 43.848|+1 and −1 for both sizes and both triangulations|
|46.872, 49.896, 52.920|No missed direction on these walls. The local reading is unavailable.|

For each of 168 successive steps the recorded separating test excludes a direction on each of four walls. A separating plane that keeps all eight vertices of a space-time face on one side also keeps their convex interpolants there. A common open hemisphere for the interpolated cell is ensured here by the spatial and temporal angular bounds. The minimum reported margin is greater than 0.035. This extends the local readings over 6.048 units on the interpolant. The five stored joint samples give negative internal excess in both windows despite opposite linking. Matching state digests identify those samples in the flux records. This does not fix a material trajectory of any one line.

**Evidence boundary.** The detailed wall checks come from a second implementation using the same spatial discretization. The GPU sequence ends at 42.012. The later samples belong to the continuation. The portable check reads margin, direction, state digest, local integer and current summaries. It does not reconstruct the full volumes, recompute the face separations or replace floating-point signs by exact arithmetic. Neither an independent continuum limit nor survival through subsequent complete coverage follows.

<a id="construction"></a>
## Making opposite integers without reversing a previous release

This is an analytical construction in open space. Choose 0 < a < 1 and set b² = 1 − a². Prescribe N = e₁ and initial velocity a times the unit vector with components (0, cos f, sin f), where f is a smooth compactly supported real angle. Spatial area vanishes initially. The initial reference-subtracted work density is a²(1 − cos f)/b. The choice of direction therefore has a cost.

1. Choose a smooth axis n on a transverse disk, constant e₃ near its rim, of degree −k. Rotate e₁ about n through θ from zero to 2π and undo the reference rotation. The lifted path is the product of the inverse reference half-angle rotation with (cos(θ/2), n sin(θ/2)). Its ends and rim are constant. The suspension degree with the chosen orientation gives k on the dividing history.
2. The comparison rotation has variable speed. In a moving frame use body angular velocities (c n₁, −sin F, cos F). Their action on e₁ has speed one. Approximate n by a cycle average. At J equally spaced angles with J odd greater than M, put ζ = n₃ − i n₂. Use weights
```math
d_j=J^{-1}\left[1+2\mathrm{Re}\sum_{l=1}^{M-1}(1-l/M)\zeta^l e^{-il\alpha_j}\right].
```
   The boundary values are nonnegative by the squared geometric sum. Harmonic extension preserves this on the disk. Roots of unity give total one and first moment (1 − 1/M)ζ. Smooth ramps of total fraction η and a taper to the exterior permit a flat join. Averaging over K cycles bounds the error at the cycle ends by 2π times the mean velocity error plus a term of order 1/K. Choose M, η, K and the taper so that the closed comparison stays within a hemisphere. This preserves the integer after capping.
3. At each transverse coordinate solve the auxiliary characteristic equation with the resulting trace q at ξ = 0 and zero normal derivative,
```math
u_{\xi\xi}-u_{tt}=(\lvert u_t\rvert^2-\lvert u_\xi\rvert^2)u,\qquad \xi=z/b .
```
   The two characteristic norms stay equal to a. Reflection fixes the constant map at t = 0. The tangent velocity never vanishes, so its angle lifts smoothly and can be cut off outside the required domain of dependence. The induced determinant is b² times the square of 1 + the squared z derivative norm. This recovers the original longitudinal equation.
4. Dilate the transverse coordinates by L. With all other choices fixed, the local data differ from the frozen transverse solutions by order 1/L on each fixed dependence cone. Smooth finite-time continuous dependence with positive determinant margin preserves the gap to the antipode for sufficiently large L. The two sides have reversed boundary orientations. After 2π/a the readings are k and −k with total zero. The symmetric preparation has zero normal work flux at the cut. Nearby data preserve the readings without necessarily preserving the flux symmetry.

This construction uses encoded directions, a broad support and a specified observation time. No probability of occurrence, universal size or subsequent binding is implied. [Compute the wall and pulse examples](s685.py). The finite tables test ingredients of the construction and do not evolve this existence proof in three dimensions.

## Recalculation

Use `python3 -IB -O repeat.py` with NumPy, SciPy and SymPy to regenerate the main tables 651 through 724 in order. A number after the command selects a study. The budget calculation 671 reads the supplied 670 table. The full sequence checks 670 first. The comparison uses a relative tolerance of 0.000002 and absolute tolerance of 0.000000002 for floats and exact keys and counts. First trials and supplementary files are retained where supplied and are outside this command. The first 659 implementation is inlined for its helper functions. The residual test in 684 remains active under optimization. The numbered extracts are derivation guides with selected calculations. Full analytic proofs of all existence and continuation estimates remain outside this edition.

## Companion record

[Separate work, shape, response and background](ring.md). For studies 692–724 run the same table script with the desired study number. Individual observations can be recomputed with `python3 -IBS -O profile.py`.

[Run the free flight](flight/README.md) from the supplied map. Study 713 uses the exact algebra check. The first reflection trial in 716 reversed only one of two required inputs. Its recorded table is a control. The main table applies a common reflection to both.

[One contour with less work, no contour with more](windows.md) compares two windows and two meshes in a different family.
