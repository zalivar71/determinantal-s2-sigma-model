# A travelling ring in a rotating exterior

[Evolve the supplied map](flight/README.md) · [Starting equations](../base/CORE.md) · [Measurements](profiles.json) · [Derived readings](readings.json) · [Recompute](profile.py) · [Active exterior control](#background)

**Finite time, with an imposed exterior.** The same ring family has been sampled in full space and under axial symmetry. No trial here proves a limiting shape, indefinite persistence or assembly from generic initial data. The large linked preparation in series 75 is separate.

## Quantities and preparation

Take the unit map with the square-root action, α = 0. Write the far value as (cos at, sin at, 0), b = √(1 − a²). The measured work is the integral of the Hamiltonian density including its vacuum constant, less a times the third target moment density and less b. Start with the meridional map at a = 0.6 and v = 0.7 b = 0.56. Its initial velocity is the target rotation minus v times the axial derivative. In series 76 the perturbation tapers to zero between radii 14 and 17.5. Free evolution follows the preparation. The unperturbed profile factors through the meridional half-plane. With constant boundary, its extension factors through a contractible disk and has zero Hopf class. This argument supplies no evolving link certificate on the grid.

The numerical profile has relative work 276.5266, corrected longitudinal impulse 393.0518 and a common zero of the first two components near radius 3.865. The resulting impulse-to-speed ratio is 701.88. The infinite-domain boundary subtraction matters. The tapered periodic initial data have different integrals. Follow three separate markers.

* The pole line uses the common zero on a meridian.
* The mean radius uses cylindrical radius weighted by the fourth power of the positive part of the third component around its periodic centroid. The slab reading additionally restricts the axial distance to at most one.
* W8 and W10 use smooth moving windows. For radius R the weight is one through 0.9 R and vanishes by 1.1 R. A central marker, a material boundary and a window integral answer different questions.

## Full space and axial restriction

|Preparation|Mesh|Last accepted sample|W8 at start and last sample|Mean radius at start and last sample|First guard failure|
|---|---:|---:|---:|---:|---:|
|Cube 96³|0.5|26|260.9645 → 258.0235|4.0709 → 3.2496|27.56|
|Long 96 × 96 × 144|0.5|26|260.9645 → 257.9925|4.0709 → 3.2536|27.60|
|Cube 96³, mode 2|0.5|26|261.8241 → 258.0312|4.0711 → 3.2478|27.56|
|Cube 128³|0.375|39.99|261.3339 → 262.7056|4.0709 → 3.9191|None recorded|
|Elongated 112 × 112 × 160|0.375|39.99|261.3339 → 261.8500|4.0709 → 3.8886|None recorded|
|Cube 128³, mode 2|0.375|39.99|262.1885 → 262.8149|4.0711 → 3.9101|None recorded|
|Cube 128³, seeded noise|0.375|39.99|258.2982 → 259.7077|4.0419 → 3.8225|None recorded|
|Axial 120 × 360 domain|0.375|184.92|261.4101 → 202.3859|4.0709 → 2.1127|186.78|
|Axial 120 × 360 domain|0.25|200|261.6322 → 261.1830|4.0709 → 4.0505|None recorded|

The elongated coarse box changes the maximum observed W8 by at most 0.0718 in absolute difference at common times through 26, with mean-radius differences up to 0.0040. Refinement changes the outcome much more. At times 20 and 20.10 respectively the two cubic mean radii are 3.6020 and 3.9452. In the finer cube the lowest saved mean radius is 3.9061 at 30.15. The subsequent increase of 0.0130 is small. A return to the initial radius has not been measured. Time step also changes with mesh spacing.

In the 128³ perturbation, the normalized m = 2 amplitude drops from 0.034948 at 4.02 to 0.016615 at 24.12, then rises to 0.020643 at 39.99. The initial reading was 0.017774. D stays above 0.277 and the angle below 30.69 degrees. The late increase cannot establish either recovery or asymptotic instability. The unperturbed angular reading remains of order a few parts per million.

In the noisy preparation the initial perturbation has amplitude 0.015 and seed 20261229. The unwrapped centre advances by 23.03255. The least recorded determinant is 0.28075 and the largest neighbour angle is 31.101 degrees. The endpoint change is +0.546% for W8 and +0.082% for W10. The mean radius and axial width shrink by 5.43% and 12.54%. One initial random field cannot test sustained support or define a distribution of lifetimes.

**Admission and boundaries are independent.** For a moving window, a sufficient continuum bound excluding a nearest axial image is s + Rout + (1 + V) T below the axial period, where s bounds initial support and V bounds centre speed. With s = 17.5, Rout = 8.8 and nominal V = 0.56, the nominal axial budgets are only 13.91 and 29.29 for periods 48 and 72. At transverse period 48 the corresponding stationary budget is 21.7. Check the actual displacement and numerical stencil before using this bound. Failure of the bound says that independence is unproved. It does not show contamination. A complete guard interval is not a guaranteed image-free interval.

The independent meridian records keep a single detected pole at each of 161 samples per mesh through 64. Its initial radii are 3.8648 and 3.8650 at spacings 0.375 and 0.25. Both minima occur at 23.2. The last radii are 3.8745 and 3.8785. This solver uses different boundaries and enforces axial symmetry. In the much longer axial comparison at time 200, the fine window retains 99.828% of its initial work. The coarse trajectory already differs at time 160.8 and fails before 200. No lifetime extrapolation follows.

## Reset and transverse response

In a separate cube of side 32 at time 10 replace the exterior by the uniform rotation with a cosine transition between 8.5 and 13.5. This removes 2.8602 from total work. The common comparison ends at 21. The reset run first fails at 21.50 and the untouched one at 25.85. Relative to their respective values at 10, W8 changes by +0.50% and −0.19%, W10 by −0.70% and −0.44%, and the slab radius by −13.27% and −12.29%. W8 overlaps a small part of the transition. A narrower transition can add work. The reset is an intervention.

For opposite transverse velocity changes ±0.03 take the half difference of the two positions and of the initial impulse. Divide the latter by the least-squares slope with free intercept. On times 6 through 16 the estimates are 698.86 for all work, 757.87 for local work and 803.77 for the polar centre. Both time steps agree to the displayed precision. The polar endpoint chord on 0 through 16 instead yields 688.23. A common rotation of a travelling solution gives the directional derivative Pz/vz. The periodic reference 693.95 uses the measured longitudinal speed from 2 through 16. The kick changes velocity at fixed initial shape. It can excite other modes.

<a id="background"></a>
## Dependence on the surrounding state

In series 101, subtract the work in the background-only control evaluated along the perturbed trajectory. Then subtract the unperturbed ring reading at the same time. At a = 0.40 and t = 26 this gives 289.3357 − 2.6580 − 286.3574 = 0.3203. This small residual includes interaction and deformation. The common last admissible times for a = 0.40, 0.50, 0.58, 0.66 and 0.75 are 26, 22, 12, 6 and 0. These times cannot be read as a survival curve. Profiles change with rotation. The separate zero-rotation trial leaves 3.6824 of 199.254 inside the window at 26. The circular mean jumps to the transverse edges. In an independent replay at time 26 the same field yields **1.85%** with that centroid, **32.18%** on the original axis at the same axial coordinate, **30.90%** along a continuous track and **37.84%** at the best sampled centre. The window choice explains much of the apparent abrupt loss. None of these readings can separate organized work from outgoing waves or give a universal threshold. A stationary supply from a naturally selected medium remains open.

## A distinct linked preparation

For series 75, inside radius 14 the reference goes from 2049.519 to 1830.320 by 54.016. That is 89.30% of its initial window work and 79.53% of total initial work. A perturbed run first crosses the angle guard at 9.536. These records cannot extend the linked-pair history in series 74.

## Reproduction boundary

Run `python3 -IBS -O profile.py`. The loader stops before each first failed step. It checks recorded inter-sample determinant and angle extrema, relative work error, and constraint defect where available, including the producer's admission flag. Thresholds are 0.05, 45 degrees, 0.005 and 0.00002 respectively. Minimum local work is part of the producer check. The independent meridional controls use their own solver and saved pole readings. The three rejection probes exercise frame admission, angle and determinant. The files replay reduced measurements. The separate driver advances the map. This verifier does not rerun it or regenerate the finite-element start.

[Counterexample on different starts](windows.md). Survival of a contour and retention of local work can rank two preparations in opposite orders.

The [independent axial test and two sign controls](flight/README.md) use separate trajectories. Only the axial test compares duration. The earlier centred scheme has a common interval through 100. A new discrete Hamiltonian preserves one resolved line on both grids through 200 with the same initial profile. The two-grid W8 retentions differ by 0.022 percentage points.

[Matched volume readings and polar episodes](flight/README.md) separate sensitivity to box shape from a distinct test of the initial environment.
