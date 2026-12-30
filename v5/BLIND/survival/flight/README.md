# Replay a three-dimensional release

[Setup and measurements](../ring.md) · [Initial coefficients](start.json) · [Scenarios](cases.json) · [Driver](run.py) · [Operator](operator_s2.py) · [Evolution](evolve.py)

The input is one numerical meridional map. It is an initial condition. Repeating this experiment tests motion after release. It does not derive the map from incoming waves or regenerate the finite-element optimization.

## Minimal run

Use Python 3.10 or later with NumPy. Run from this directory. The portable check uses the standard library. The second command advances two actual steps at 40³ using a shorter taper and time step. A short test checks the computation, never the long flight.

```sh
python3 -IBS -O check.py
python3 -IB -O run.py smoke
```

## Full flight

Choose a case from the table. Use a fresh output directory outside this distribution. With a matching CUDA installation and CuPy, set OUT to a writable parent directory and run

```sh
python3 -IB -O run.py CORE128_CTRL_128 --backend cupy --out "${OUT:?}/control" --compare
python3 -IB -O run.py CORE128_M2_05_128 --backend cupy --out "${OUT:?}/mode2" --compare
python3 -IB -O run.py CORE128_NOISE3D_015_128 --backend cupy --out "${OUT:?}/noise" --compare
```

The NumPy backend uses the same operator and can be very slow. Evolution is in double precision. The driver reads the map and the case before evolution. The optional comparison reads [recorded diagnostics](../profiles.json) only after writing the new trajectory. Leave off the comparison switch for a blind run. Regenerate all examples individually using the exact case keys below.

|Case|Shape|h|dt|Admitted through|ΔW8 (%)|Δ mean radius (%)|
|---|---|---:|---:|---:|---:|---:|
|`COLLAR128_CLEAN_128`|128 × 128 × 128|0.375|0.03|39.99|-0.011|-7.116|
|`CORE128_CTRL_128`|128 × 128 × 128|0.375|0.03|39.99|+0.525|-3.729|
|`CORE128_M2_05_128`|128 × 128 × 128|0.375|0.03|39.99|+0.239|-3.955|
|`CORE128_NOISE3D_015_128`|128 × 128 × 128|0.375|0.03|39.99|+0.546|-5.428|
|`CORE96_CTRL_96`|96 × 96 × 96|0.5|0.04|26.0|-1.127|-20.175|
|`CORE96_M2_05_96`|96 × 96 × 96|0.5|0.04|26.0|-1.449|-20.223|
|`INERTIA128_MINUS_128`|128 × 128 × 128|0.375|0.03|36.0|+0.783|—|
|`INERTIA128_PLUS_128`|128 × 128 × 128|0.375|0.03|36.0|+0.783|—|
|`LONG128_CTRL_112x160`|112 × 112 × 160|0.375|0.03|39.99|+0.197|-4.478|
|`LONG96_CTRL_96x144`|96 × 96 × 144|0.5|0.04|26.0|-1.139|-20.077|

## What the initial map specifies

The meridional coefficient array has shape 73 × 49 × 2. Interpolate the finite-element map, taper and normalize. The starting velocity is the target rotation less 0.56 times the eighth-order periodic axial derivative, with the specified change of data for the two disturbances. The noise is a seeded change at release with squared Fourier index from 1 to 16. The set of physical wavelengths changes with box size. There is no continuing random drive. The four signed triples in T+ select lattice directions for geodesic differences. At each site invert the velocity relation for the canonical momentum and reject residuals at or above 1e−8. Evolve by constrained RK4. Read the co-rotating work W as the Hamiltonian minus 0.60 times the third target charge minus the reference density 0.80 integrated over the same volume.

## Decisions and limits

Stop interpreting a trace at the first failed guard even if the output contains later times. The recorded determinant and edge extrema cover full steps between samples. These checks give no continuum certificate inside a numerical step. A new run must reproduce the time grid and first failed step. For each admitted sample the comparison checks W, W8, W10, mean radius, axial width, unwrapped position, determinant and edge extrema. It allows a relative error of 2e−6 or one printed unit plus 10 percent in absolute error, and absolute 1.1e−6 for the eight normalized mode amplitudes. A changed failure time is a discrepancy. Report device, package versions and the first mismatch. Trajectories are never extrapolated beyond a stop.

The auxiliary echo times written by the original operator are geometric estimates. Use the actual support bound in [the methods](../ring.md) when testing possible periodic return. The numerical interval and the interval protected from external copies are distinct. Neither test establishes a limiting shape.

## Matched samples

Run `python3 -IBS -O controls.py` to reconstruct [paired readings](controls.json) from [the same trajectories](../profiles.json). For azimuthal amplitude A₂ we use the normalized field mode, with the same cylindrical grid at every time. On 96³ the ratio to its starting amplitude is 1.0240 at t = 16. The 128³ record brackets this time at 14.07 and 16.08, giving ratios 1.2168 and 1.0959. There is no exact matched reading at 16. At their own last admitted samples the ratios are 0.7221 and 1.1614. Different endpoints cannot establish convergence.

## Two separated polar episodes

Run `python3 -IBS -O episodes.py` on [twelve traces](episodes.json). The same incident packet is placed in four environments in a periodic cube of side 40. Two mixed environments also have packet-free controls. The inner and outer initial rotations are 0.82 or 0.58. Each measurement must pass the work, determinant, angle and constraint checks before comparison at identical sample times on 48³ and 64³.

At an admitted sample compare two triangulations. Require closed lines with zero periods, no ambiguity and length at least eight mesh steps. Match pole and projected orientation, then check their signed sum against the axial phase index relative to the outside. During the gap require no crossing edges, no lines under either triangulation and a peak absolute third component below 0.8. The entries count samples, not time units.

|Inner, outer|Early before 4|Gap from 4 to 7|Late after 7|Last shared time|
|---|---:|---:|---:|---:|
|0.82, 0.58|6|10|17|12.6|
|0.58, 0.82|9|8|12|10.65|
|0.58, 0.58|7|9|0|12.0|
|0.82, 0.82|5|7|unobserved|5.4|

Both mixed starts have northern lines early and southern lines later. Neither mixed background alone has a polar signal. The lower uniform run has no late two-grid match through 12.0. The higher uniform run fails before that test starts. The evidence supports sensitivity to the initial environment. Necessity of a gradient and identity across the gap remain open. The counts come from sampled crossings. They do not measure a linking number or implement the broad data limit in [study 717](../../recent.md#p717).

At t = 2.7 both mixed preparations have two northern lines with opposite projected orientations on both grids. At t = 8.7 the higher inner rate yields two southern lines, whereas the lower inner rate yields one. Only six of the seventeen late matches in the first case contain two southern lines, from 8.25 through 9.0. The comparison need not preserve individual lines. For the 42 × 42 × 60 flight box the nominal axial and stationary transverse bounds for the W8 support are 21.60 and 15.7. Neither covers time 39.99.

## A second spatial variation reaches 200 on two grids

Recompute [the recorded paths](passages.json) with `python3 -IBS -O passages.py`. The time grid and vetoes of the earlier axial test remain in force. Instead of differencing the expanded equations, this operator differentiates a discrete Hamiltonian. For each spatial direction average the two quadratic forms of reflected one-sided gradients, projected onto the tangent plane. In the radial direction use adjacent faces. Along the axis the weights on offsets −1 to 2 are (−2, −3, 6, −1)/(6h), paired with their negative reflection. This retains a contribution at the alternating lattice frequency. The earlier central scheme remains in the comparison with its original stops.

In a cylinder of radius 120 and axial period 360, initial rotation 0.60 and profile speed 0.56, one polar line is resolved at every one of 101 samples on both meshes. The tracked coordinate is its axial zero in the moving frame plus 0.56t. Its radius is measured at that zero, distinct from the height-weighted mean radius.

|Spacing|Step|Min D|Maximum velocity indicator for N₃|Travel|Fitted speed|Final line radius|W8 retained|W14 retained|
|---|---|---:|---:|---:|---:|---:|---:|---:|
|0.25|0.04|0.25500|0.000595 or less|112.0164|0.55982|3.86268|99.813%|99.696%|
|0.20|1/30|0.25132|0.000345 or less|112.0545|0.56001|3.86016|99.792%|99.695%|

Relative total work drift stays below 8.3 × 10⁻⁷. The initial profile is shared with the earlier experiment. The evidence extends finite axial persistence to 200 under a second spatial treatment. It does not extend the unrestricted three-dimensional series past its last recorded time.

## Two incoming rings

The same command checks sixteen traces. For each mesh and initial environment there are two relative polarities, one single release and an empty reference. All are axially symmetric in a cylinder of radius 60 and period 168. Centres start at axial positions ±20. The varying background starts at 0.60 inside and 0.35 far away and evolves freely. Compare the work in a fixed central ball of radius 14 with the empty reference subtracted. Twice the similarly subtracted single result gives the comparator by reflection.

|Initial environment|Poles|Last common sample at 0.375|Last common sample at 0.25|
|---|---|---:|---:|
|Uniform 0.60|Equal|19.6|32.8|
|Uniform 0.60|Opposite|19.6|32.8|
|Varying|Equal|60|60|
|Varying|Opposite|28.4|32.0|

With varying background and equal poles, two lines are resolved at 30.4. At 32 the peak absolute height has fallen to 0.845 and 0.858 and both lines are absent. The central excess work is still 653.62 and 653.59. At 60 the peaks are 0.118 and 0.106. A line remains in each single control. The central excess is now 1.063 and 0.637, or 0.169% and 0.101% of the respective initial **whole-domain** excesses of 629.44 and 630.11. The percentages would be 2.413% and 1.446% relative to the initial central excess alone. The small final residues differ appreciably. These data bound local retention. They cannot fix a precise time of line loss or the flux at infinity.

## The third ring and the joint sign test

Run `python3 -IBS -O response.py` on [the sixteen signed records](response.json). This is a separate axial experiment at spacings 0.3125 and 0.25. Three prepared rings start at 40, 0 and −40 in the axial coordinate. The ambient rotation is 0.60. Change the signs of the first two independently, keep the third positive and take the difference between incident amplitudes +0.020 and −0.020 divided by 0.040. Call that reading U. The signed projection (U₊₊ − U₊₋ − U₋₊ + U₋₋)/4 cancels additive contributions from the first two signs. For observables odd under simultaneous polar reflection it selects the three-sign component. Radius and position are derived observables. The linear N₃ reading provides the direct field test.

Fractions are norms of that component over the joint norm of all four sign components. They are neither work fractions nor relative changes of radius. Require a peak over ten times the early floor on each mesh, a difference norm below one third of the fine norm and correlation above 0.9.

|Reading|Time|Coarse fraction|Fine fraction|Relative difference|Correlation|Decision|
|---|---|---:|---:|---:|---:|---|
|Third radius|70–110|1.940%|1.967%|0.245|0.970|pass|
|Third position|70–110|1.917%|1.906%|0.197|0.981|pass|
|N₃ within 8 of third|70–110|0.718%|0.725%|0.055|0.998|pass|
|Full section 18 behind|90–118|1.147%|1.157%|0.231|0.973|pass|
|Full section 24 behind|90–118|1.031%|1.016%|0.310|0.953|pass|
|Outer part 24 behind|90–118|0.151%|0.127%|0.365|0.963|fail|
|Full section 30 behind|90–118|0.639%|0.544%|0.658|0.831|fail|

Ending at 110 instead reverses the outcomes for the full sections 24 and 30 behind. Both windows are retained. The coarse common record ends at 122. The signal does not identify a unique path through the third ring, persistent storage, or a limiting interaction law. The portable tests recompute these statistics from recorded samples. The unrestricted flight driver does not generate these axial records.

## Reusing the outgoing field

Run `python3 -IBS -O returns.py` on [twenty recorded histories](returns.json). Two source runs and two background runs supply controls. The other starts are deliberately reconstructed from the outgoing state at time 44 in the varying-background, equal-pole collision. Reverse time and reflect the second component to preserve the sense of rotation. The following times start again at zero. This procedure tests the possible uses of outgoing data. It cannot demonstrate spontaneous recurrence in the original history.

|New preparation|Common resolved line readings on spacings 0.375 and 0.25|Last admitted samples|
|---|---|---|
|Full reversal|Two from 13.6 through 44|44 and 44|
|Remove the evolving reference, restore a uniform exterior|Two from 15.2 through 21.6|22 and 21.6|
|Additionally cut out the central layer, leaving two inputs|Two from 15.6 through 20.4, four from 20.8 through 21.6|22.4 and 22|
|Reflect the third component on the right input|None through 16.4|16.4 and 17.6|
|Left input alone|Two at 18.8, one from 19.2 through 34|34 and 34.4|

For the last three preparations repeat with a weighted tangent momentum correction to suppress both integrated transverse target components below 10⁻⁷. The paired launches with and without reflection agree at release in work, axial impulse, third target charge, Hamiltonian and peak absolute height within 10⁻⁸. At 16 both meshes resolve two opposite local windings at the same pole for the unreflected pair and no line in either control. At 15.6 one of the two meshes is ambiguous. With the correction both meshes give six lines at the single sample 20.4 and four from 20.8 through 22. These later samples exceed the common window with the reflected control. A single six-line sample cannot establish persistence.

Here H in the initial budgets denotes the Hamiltonian. Individual line counts do not give a global Hopf index. The test rechecks integral matching, the numerical cutoffs and local winding data from the supplied reductions. Verifying the original pointwise matching would require the original full spatial maps.

## Varying the exterior and releasing two tilted inputs

Run `python3 -IBS -O geometry.py` on [the reduced histories](geometry.json). Two independent experiments test different questions.

In the axial test the same two extracted signals are superposed on freely evolving environments with opposite transport. The empty controls have equal total work. The completed initial data do not. At spacing 0.25 the inward and outward cases start at 2573.16 and 2633.79. This 60.63 difference limits attribution to transport direction alone. Each direction has an empty and a single-input control on both meshes. The empty controls have no polar lines.

|Initial transport|First common pair|Last consecutive common pair|Last accepted times on 0.375 and 0.25|
|---|---:|---:|---|
|Inward|14.0|33.6|33.6 and 44|
|Outward|15.2|20.4|24 and 22|

The outward runs show four lines at 21.2 and then two again. The inward runs retain one on each side until the coarse velocity indicator exceeds its bound. The common inward interval ends at 33.6. No conclusion about a final state follows.

The oblique test releases two rings centred at x = ±9, each with speed 0.56 in directions (∓0.6, 0, 0.8), on a uniform rotation of 0.60. For equal poles all three unrestricted runs resolve two lines through 12.80. At 13.44 only the 120³ run resolves two. The 96³ and 128³ counts are uncertain. All three resolve one bent loop for six samples from 14.08 to 17.28. See the [stage codes](geometry.json).

|Mesh|Side|Spacing|Time step|First and last common loop lengths|Axial speed of curve centre|
|---|---:|---:|---:|---|---:|
|96³|48|0.50|0.080|49.237 to 43.360|0.54693|
|120³|48|0.40|0.064|48.891 to 43.309|0.54686|
|128³|64|0.50|0.080|49.237 to 43.360|0.54693|

The speed is a linear fit to the length-weighted centre of the line. It cannot be used as the speed of the energy distribution. At the finer spacing the last radius-eight differences from the sum of two single runs are −2.12 in relative work, +41.80 in the third target component and +22.96 in energy. They obey ΔE = ΔW + 0.60 ΔQ₃. All three histories hit the determinant cutoff at 17.92. The check refits geometry and tests subtractions from recorded line summaries. A resolved later fate and a separate impulse for that loop are open.

## A shallower approach

Run `python3 -IBS -O inclination.py` on [the second angle](inclination.json). Set the direction cosines of the two releases to (∓12/37, 0, 35/37), keeping speed 0.56. These data are distinct from the steeper three-grid encounter. Require agreement of the two line reconstructions, zero winding across the periodic faces, and length of at least eight mesh steps. Stop on failure of the determinant, neighbour angle, constraint or work checks.

In the 160³ run of side 64 two lines give way to a single resolved loop at 18.56. It remains in all fourteen samples through 26.88. Its length falls from 50.754 to 41.978 and the fitted axial speed of its centre is 0.50213. The minimum of 0.8 times the magnitude of the total momentum minus the total relative work is +18.183. This quantity is evaluated for the entire field. It cannot be assigned to the loop alone. The axial momentum changes by as much as 7.72 in magnitude from about 736.65. On 144³ of side 72 the record is ambiguous at 17.92, gives a single loop at 18.56 and fails the angle test at 19.2. The longer duration is therefore a single-grid result for this comparison.

## A pair beyond the earlier reversal interval

Run `python3 -IBS -O later.py` on [five reduced traces](later.json). In a larger axial domain of radius 90 and period 264, two separated inputs extracted from the earlier output and a converging background start with peak absolute height below 0.35. At spacing 0.25 two opposite local windings at one pole occur at all 166 samples from 14 to 80. The empty control reaches 80 without a line. The one-input control passes only through 43.6. Late differences therefore use only the empty control.

On the positive side use a ball centred at z = 20 + 0.56(t − 44). Between 44 and 80 the excess over the empty control changes from 273.37 to 275.45 at radius 14 and from 261.13 to 249.49 at radius 12. At radius 8 it drops from 258.51 to 26.35. The tracked line leaves that smaller moving ball at 76.4. Loss from a moving window cannot by itself diagnose loss of the line. The extension to 80 has one mesh and enforces axial symmetry.

## Where two tests change the interpretation

Run `python3 -IBS -O limits.py` to re-evaluate the [chronological samples](limits.json) from two separate experiments. The independent axial discretization samples every two time units. In addition to map, work, contour and determinant checks, each fourth-difference indicator must stay below 0.01. The denominator for this proxy is the sum of squared signal values times (2 sin(3π/8))⁸. It is a grid diagnostic. The velocity indicator hfv3 fails first at 102 and 154 for spacings 0.25 and 0.20. The last accepted times are 100 and 152. Their respective W8 fractions are 99.88357% and 99.71515%. The common interval ends at 100. This calculation gives no independent support at 200 and detects no physical break at either cutoff.

The other test starts from different data. Compare local rotation with its environment, using the ratio of summed N₁ ∂tN₂ − N₂ ∂tN₁ to summed N₁² + N₂² inside a cylinder of radius and half-height 2.5. The reference annulus spans radii 7.5 to 11.5 and half-height 3. The second sign comes from the third target charge above the environmental mean in a cylinder of radius 5.5 and half-height 4.5. Require both readings positive in the same recorded frame as a nonzero polar crossing count. Both signs were previously negative with crossings present.

|Preparation|Mesh|Last accepted time|Last polar reading|First simultaneous positive signs|Positive signs with crossings|
|---|---|---|---|---|---|
|Local pocket|48³|36|10.5|10.5|10.5|
|Local pocket|64³|36|11.2125|10.725|10.725, 11.2125|
|Prescribed expansion|48³|18.5|4|12|none|
|Prescribed expansion|64³|36|3.9|12.1875|none|

The last coarse expansion sample precedes a stop at 18.7. Crossing counts cannot identify a persistent loop. Temporal overlap is consistent with a transient reversal. The imposed expansion supplies an external history and gives a negative timing control. Neither experiment tracks the identity of the prepared 128³ ring.

## Same spacing in a different volume

At spacing 0.375 the control changes from a cube of side 48 to sides 42, 42, 60. The two traces share 21 recorded times through 39.99. The transverse directions shrink as the axial direction grows. The comparison tests sensitivity to this joint change. It cannot isolate a single boundary or remove periodic images.

|Quantity|Maximum absolute difference|Time of maximum|Final difference, elongated minus cubic|
|---|---:|---:|---:|
|W8_cm|0.8556|39.99|-0.8556|
|W10_cm|0.6266|38.19|-0.623|
|r_mean|0.0305|39.99|-0.0305|
|sig_z|0.0055|38.19|-0.0051|
|r_pk_est|0.0316|39.99|-0.0316|
|z_unwrapped|0.01984|39.99|-0.01984|

## Exterior reset on the finer mesh

At time 12 the exterior is reset, with a transition between 8.5 and 13.5. Total work changes from 280.9711 to 279.0014. The intervention removes 1.9697 (0.701%). The conservation reference restarts immediately afterwards. The maximum change in the inner map at the cut is 2.22e-16. The W8 weight extends to 8.8 and overlaps the changed layer.

At the last shared sample, t = 39.99, the reset minus control differences are -1.3994 for W8, -1.21 for W10, -0.1379 for mean radius and -0.0313 for width. See the [common times and requested brackets](controls.json). There is no exact control at the instant of the cut. This is a finite perturbation experiment. It does not remove all exterior support or prove a closed flux budget.

## Transverse response at fixed preparation

Give the two releases opposite transverse velocity changes ±0.03. Take the half difference of their initial transverse impulses (2.66527) divided by the fitted slope of the half difference of each pair of positions. The comparison along the axis divides the mean initial axial impulse by the slope of the mean axial position. Fit with a free intercept. The longitudinal quotient is not a derivative. [Every time, chord comparison and fitted slope](controls.json) is supplied.

|Requested times|Actual samples, first to last|All positive work|Local work|Polar centre|Axial ratio|
|---|---|---:|---:|---:|---:|
|0-16|0.0 to 15.0|757.209|798.237|1308.721|699.799|
|2-16|3.0 to 15.0|752.766|795.023|1998.220|696.822|
|5-16|6.0 to 15.0|716.017|789.092|1245.329|692.925|
|6-16|6.0 to 15.0|716.017|789.092|1245.329|692.925|
|7-16|7.5 to 15.0|727.765|803.622|1452.652|690.872|
|8-16|9.0 to 15.0|752.915|807.658|2629.855|689.304|
|6-16.5|6.0 to 16.5|713.784|752.910|1141.668|694.100|
|16.5-36|16.5 to 36.0|662.823|650.241|688.889|684.186|
|16-26|16.5 to 25.5|665.256|651.632|715.902|690.283|
|26-36|27.0 to 36.0|662.928|660.242|613.021|678.775|

Window dependence tests the sensitivity of the quotient to transients. The local work and polar centres can move relative to the total distribution. A single pair of kicks cannot establish a zero-amplitude response or an isotropic inertial parameter.

## Matching the two sampling conventions

The nominal 6–16 fit ends at the recorded time 15. Including the next sample at 16.5 changes the polar quotient from 1245.33 to 1141.67. The windows 6–16.5 and 16.5–36 overlap by one sample. On the latter window, dividing the initial full impulse by the fitted velocity gives 662.82 for all positive work, 650.24 for local work and 688.89 for the polar centre. In the final subinterval 27–36 the polar quotient falls to 613.02. The full-field longitudinal quotient of 704.56 uses the prescribed speed 0.56. The same impulse divided by the fitted late axial velocity gives 684.19.

For each sample subtract the negative kick from the positive kick and divide by two. The initial total transverse difference in this convention is 2.66527. The time mean inside radius eight is 1.63020 over 6–16.5 and 2.19616 over 16.5–36. Substituting these means for the full initial impulse gives 460.51 and 535.79 on the local work track. These are different observables. The latter window is also outside the nominal image-free budget. Neither agreement at a single time nor a choice of centre defines a limiting scalar inertia.
