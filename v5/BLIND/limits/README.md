# How many closed lines does a signal count?

A signed integral over half a cube can be nonzero even when no pole lies inside. The boundary of the region can cut the cap used in the integral. The following three observations give a direct test of the distinction.

|Input on 64³|Time|Left cap reading|Right cap reading|Closed lines in two subdivisions|Degrees on the two sides|
|---|---:|---:|---:|---:|---|
|SUB|6|+0.5195|−0.5195|0|none|
|GENTLE|9|−0.3464|+0.3464|2|−1 and +1|
|A28|4.5|+0.5894|−0.5894|4|−1,+1 and +1,−1|

For a smooth normalized cap weight F rising from zero to one near the north pole and a domain avoiding the south pole, put $`u=N_3`$, $`\varphi=\arg(N_1+iN_2)`$. The one-form $`(1-F)d\varphi`$ extends across the north pole. Stokes gives

```math
\frac1{2\pi}\int_D F'(u)\,N\cdot(N_\rho\times N_z)\,d\rho\,dz
=k-\frac1{2\pi}\oint_{\partial D} F\,d\varphi .
```

Here k is the ordinary winding on a rim missing both poles. The second term need not be small. The numerical count concerns the interpolants. Every reported line in the table visits the same pole. The signs record opposite orientations. The [two-pole construction](../10-tests.md#s10.22) instead concerns a different smooth preparation, signed degrees on a disk and a finite time. Neither test measures the linking of two separated three-dimensional maps.

## Rebuild a crossing

Start in this folder. Use Python 3.10 or later. The first command uses the standard library. The next two require NumPy. The last also compiles a local shared library with a C++17 compiler and runs one CPU process. Run the default case before trying larger cubes.

```sh
python3 -IBS -O check.py
python3 -IB -O repeat.py
python3 -IB -O evolve.py GENTLE-64-0-1
```

[Evolution](evolve.py) builds the map and its momentum from [parameters](launch.json), [local inversion](inverse.py) and the [spatial operator](step.cpp). The reference history is used for comparison after the run. All six keys in [crossings](crossings.json) can be passed as arguments. The domain has side 52, exterior rotation 0.4 and two synchronized inputs except for the single control. The radial function has an axial cusp in the original prescription. The 1.625 variant replaces the inner radial part with an even polynomial matched through second derivatives.

|Grid|Time step|First opposite windings|First return to zero|
|---|---:|---:|---:|
|64³|0.075|8.625|10.500|
|64³|0.0375|8.625|10.4625|
|80³|0.060|8.640|10.440|
|96³|0.050|8.650|10.450|

Read each time as the upper end of a one-step bracket. A row is time followed by two perpendicular readings on each half. Each event gives time, side, section and a list of edge, sample and signed increment. All recorded changes occur on edge 3, the axis. Canceling substep changes are unresolved. The single 80³ input gives zero through time 12. Its total work differs. This control alone does not isolate a contribution due to synchrony. At higher amplitude a single wave can already generate lines.

## Test a mechanical interpretation

From [reduced records](windows.json), compute the change from 0 to 3.2 in the right-minus-left positions and half the right-minus-left momentum. Subtract the equal-sign change from the opposite-sign change. PP, PM and MM refer to the two signs of the preparation. CN has opposite azimuthal windings, CO equal windings. Side 34, initial separation 13.2, exterior rotation 0.4. Use only samples before each first failed step.

|Grid and preparation|Fourth-power latitude centres|Work centres|Relative impulse|
|---|---:|---:|---:|
|64³ CN|+0.59134|−0.000769|−7.70634|
|72³ CN|+0.58816|−0.001022|−7.76232|
|72³ CN half step|+0.58816|−0.001022|−7.76228|
|80³ CN|+0.58646|−0.001238|−8.29221|
|80³ CO|+0.26278|+0.000795|+0.95657|

The two positions use $`N_3^4`$ and the local work respectively. Reversing both signs yields the same changes where recorded. Changing the azimuthal preparation reverses the impulse contrast at 80³. No distance exponent follows from one separation. In separate records an outward shift of the work marker coexists with a decreasing position response from 1.6 to 4.8. The ratios of shift to angle at time 12 range from 0.932 to 0.938 for the map and 0.664 to 0.666 for work. In a moving window the angular increment is positive while the average work change minus the unturned control is negative. Absolute work can rise in all three runs. These differences prevent a common rigid-motion interpretation.

## Scope of verification

[Check](check.py) recomputes these contrasts, compares the two triangulations as recorded and checks every boundary increment. It does not reconstruct the tetrahedra from the original cubes. Full three-dimensional replay here covers the six boundary histories only. The optional [series](repeat.py) rebuilds the numerical examples for [628–643](../recent.md#p628) from individual computation files in temporary directories, tests altered outputs and compares against their stored arrays. The printed arguments are condensed. Numerical agreement does not certify the estimates for all smooth solutions.

## Independent check on the section itself

[Raw unit vectors](disks.json) give nine meridional sections. Use the fixed positive radial half of the central plane and split at the axial midpoint. The checks integrate oriented spherical triangles with the opposite diagonal, verify a common hemisphere on each cell and a positive rim margin, and close to the opposite pole separately for each count. They repeat after reversing the disk and after reflecting latitude. Samples use time 4.5 for A28, 6 for SUB, 9 for GENTLE and 7.5 for SUB_SGL. SGL selects one input. At 4.5 the A28 left disk has area divided by two pi of 0.583724 and boundary term −0.583724. Its two local signs cancel. SUB gives zero with no local lines. GENTLE gives opposite northern degrees at resolutions 64, 80 and 96.

For an independent geometric control use $`(\cos t,\sin t\cos u,\sin t\sin u)`$ on $`0\le t\le\pi`$, $`-p\pi\le u\le p\pi`$. Oriented area divided by two pi is 2p. Both degrees jump from zero to one across p equal to one half while the rim winding stays zero on either side. The seven sampled spans avoid the transition. This checks the instrument on a constructed disk. It supplies no time evolution.

## Keep the sign convention fixed

The first table of contrasts always subtracts PP from PM, where the letters denote the two reflections σ. A different question assigns each input the label $`\nu=m\sigma`$ using its azimuthal winding m. In that convention the same-label minus opposite-label contrast equals $`m_A m_B`$(PP minus PM). At time 4 the 80³ relative impulse contrasts are **−24.7573 for CN and −1.4132 for CO**. The fourth-power separation contrasts are +0.8849 and −0.6163, respectively. Reversing the raw comparison when changing the winding can therefore produce an apparent sign reversal. This is a label on initial data. Its conservation along each line has not been established. The half-cube momentum also includes the waves.

## Does changing the window change the answer?

A separate [prepared structure](apertures.json) on 80³ is probed with opposite increments. Take the first nonnegative y plane, centre the x,z window at (11.5, 0.5t) and compare half-widths 7 and 5.5. At thirteen samples from 0 to 4.8 both kicks give degrees (2,−1) in the wider window. The narrower window ends at (0,−1). This conditional result concerns two specified sequences of disks. It gives no conserved pair of degrees on arbitrary windows. A change of sampled degree does not determine the fate of a line outside the window.

A separate [resolution screen](cutoffs.json) records the first failure of ten preparations on 64³ including five with zero initial dipole reading on the sampled outer shell. Three fail the angle test at launch. All ten fail by 3.35, before the intended time 16. The radial55 repeat halves the step and reaches the same first cutoff. Zero initial shell reading and failure of spatial resolution settle neither screening nor stability. Only this stage of the screen is reported.
