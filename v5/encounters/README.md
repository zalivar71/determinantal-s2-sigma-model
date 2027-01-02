# What does one meeting pass to the next?

**5.5.0 · [What comes back?](../return/README.md)** · [Three histories](../return/index.html) · [Order and response](../selection/README.md) · [Status through study 1105](../STATUS.md). The 3D records are saved measurements.

**5.4 · [Region transfers](../memory/README.md)** · [Viewer](../memory/index.html). Use `python3 -IBS -O v5/memory/check.py` from the repository root to reproduce the measurements from saved records. This does not repeat the field evolution.

**Earlier measurements** · [Compare E and O5](../environment/index.html) · [Limits and replay](../environment/EVIDENCE.md) · [Current status](../STATUS.md)

[5.1 field atlas](../diversity/README.md) · [What can the fifth input inherit?](../diversity/README.md#five)

Four rings were present at the start. In one continuous field evolution, each pair produced a loop that could be matched to the result of running that pair alone. Later, the two grids both showed one forward loop. The closest preparation gave 15 consecutive matching samples. During that interval the work in a moving ball fell by 11.56% and 12.15%. The shape, the work inside the ball and the history of the incoming work are three different measurements.

[Inspect the measured lines online](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/encounters/viewer.html) · [Offline viewer](viewer.html) · [Derive the tests](DERIVATION.md) · [Studies 725–917](INDEX.md) · [Reproduce the evidence](REPLAY.md) · [Edition](../README.md)

## Read the history before naming the result

O counts how many rings were prepared. Depth counts successive meetings on the longest path. Neither number is a Hopf index. The histories below start from truncated profiles in the same zero-regulator action. Both field and momentum evolve freely after preparation. In particular, no intermediate loop is cut out and reinserted.

| History | Depth reached | Grids | One line on both grids | Samples | End of evidence |
|---|---:|---|---|---:|---|
| O2, A + B | 1 | 200³, 240³ | 18.56–38.40 | 32 | Angle cutoff on the coarse grid at 39.04 |
| O3, (AB) + C | 2 | 240³, 288³ | 37.76–38.40 | 2 | Same cutoff at 39.04 |
| O4, (AB) + (CD) | 2 | 240³, 288³ | 36.48–39.04 | 5 | Determinant cutoff behind the line at 39.68 |
| O4, changed exterior | 2 | 240³, 288³ | 37.76–42.24 | 8 | Record ends |
| O4, closer pairs | 2 | 240³, 288³ | 33.28–42.24 | 15 | Record ends |
| ((AB)C)D attempt | Third step open | 240³ | None accepted | 0 | Determinant cutoff at 33.92 |

The time between readings is 0.64. Fifteen readings span 8.96 time units. No topology is assigned between samples by interpolation. The original O4 also had a backward loop. Its last stages disagree between grids. A single forward trace does not show where every earlier line went.

**Why depth three is open.** Three consecutive comparisons with ABC and D were required before the last meeting. Two passed at 31.36 and 32.00. A short ambiguous trace interrupted the sequence at 32.64. One further match at 33.28 cannot bridge that gap. The next interval reached D = 0.03813. Changing the approach geometry also changes the initial data, so this is not a controlled comparison of grouping alone.

## What changes when the surroundings change?

The reference O4 starts in an equatorial rotation of rate 0.60. Keep the four inputs fixed and lower the initial exterior rate to 0.35 beyond absolute x = 29, joining smoothly from absolute x = 24. At time 38.40 the radius from vector area changes from **7.685 / 7.710 to 9.889 / 9.922**. The increase is about 29% on either grid. Signals from the altered exterior reach the meeting. This comparison measures sensitivity to initial surroundings. It does not isolate a static material constant. For that run a raw charge subtraction lacked precision. No uniform-background work comparison is made across these two settings.

### The ordering of local phase rates can reverse

Let K be the infinitesimal third-axis rotation of N. In each region take the integral of the scalar product of K with the derivative following the line centre, divided by the integral of the squared norm of K. This weights down points near the poles. Use the same velocity and region in an empty reference evolution. The new [layer records](layers.json) give these rates in the changed exterior.

| Time | Central ball of radius 2 | Shell from 8 to 12 | Centre minus empty run |
|---|---:|---:|---:|
| 38.40 | 0.537–0.543 | 0.494 | +0.187 to +0.192 |
| 39.68 | 0.452–0.453 | 0.481–0.482 | +0.102 to +0.103 |
| 40.96 | 0.315–0.318 | 0.467 | −0.035 to −0.032 |
| 42.24 | 0.167–0.168 | 0.449–0.450 | −0.183 to −0.182 |

The first velocity uses the preceding 0.64 and later velocities use 1.28. On both grids the centre first falls below the shell, then below the empty control. It still rotates in the same internal direction. No inference about rigid spatial rotation follows.

For the close preparation both initial positions and directions change. Over the fifteen readings the area radius grows from about 7.76 to 8.30 on the coarse grid and 7.82 to 8.38 on the fine grid. A fixed shape template would miss part of this family. The sign of the global initial quantity `b‖P‖ − W` is positive here and negative in reference O4. Both have a forward loop. That sign alone cannot classify this outcome.

## What can a weak pulse read?

Launch opposite small perturbations at 37.76. At 38.40 measure the centroid of the squared central difference in the map, summing over two tangent directions. In reference O4 the axial shift spans 0.1477–0.1529. The homogeneous control gives less than 0.00001. The local field affects a probe in the opening. The accompanying waves are still present.

For O3 a separate smaller spot gives a positive transverse shift at the original axis, halfway to the line centre and at the centre itself. In the last location a half-turn of the sampled field reverses the sign. The measured range at the centre is 0.0465–0.0616. This is a local orientation test. A force on a remote object remains open.

**Same impulse, different readings.** In close O4 two spatial profiles impart the same first-order axial impulse. One gives a larger line displacement, the other a larger change in the first work moment per unit time. With 19 constraints and fourth-order differentiation the latter difference changes from 0.3640 to 0.1172 on refinement. Both versions of the grid test fail. A constant inertial mass cannot be inferred. See [the balance and rejection test](DERIVATION.md).

## Separate evidence for persistence and response

A different preparation contains two intertwined lines from the start. A preliminary pinned relaxation prepares a (1,3) configuration. Its subsequent periodic evolution uses a cube of side 48. A 128³ record tracks opposite polarities, with linking near −3 at 21 samples through time 100. The moving ball retains **84.74%** of its initial work. Two additional FP64 histories start from the same saved profile, with spectral resampling and projection for the finer grid.

| Grid | Step in time | Readings | Minimum D | Largest edge angle | Peak relative work drift | Final Whitehead estimate |
|---|---:|---:|---:|---:|---:|---:|
| 128³ | 0.040 | 21 | 0.28920 | 36.344° | 1.43 × 10⁻⁵ | 3.00003 |
| 160³ | 0.032 | 22 | 0.28366 | 28.468° | 4.77 × 10⁻⁶ | 3.00001 |

These two records give a numerical integral. Direct two-line tracking belongs to the separate 128³ record. The signs use different conventions for the ordered fibres and the integral. The observed agreement concerns the magnitude. The grids share the prepared profile, time and space steps both change, and the final times agree despite different intermediate cadences. Axial momentum changes by −0.96% and −0.41%. The periodic boundary permits returning waves before 100. Stability in open space, recovery, spontaneous production from the four rings and quantized spin are all open. A separate 192³ trefoil attempt ran out of device memory.

A further (1,3) preparation in a cube of side 52 has nearly zero total initial momentum by construction. At 80³ through time 8, axial impulses give positive displacement with all four tracking rules. For the transverse impulse the work centre moves +0.002070 and the polar core −0.001090. The third axis and sustained common drift are missing. Combining those short responses with the long translating record would assign two different preparations to one object.

**Negative controls.** In the separate 128³ unit-index control the last sample before loss of admissibility is at 152.00. The numerical gate fails at 152.56. Data at 168 are excluded. In an opposite-sign 160³ pair the cutoff is 51.168. Neither failure proves decay. The [control records](limits.json) include the excluded tails for audit.

## A reversal that fails two tests

An exploratory trial on 80³ at separation 24 and angle 65.78° changes the relative phase between two prepared disturbances. Subtract the two single runs from each change of right-side momentum. Average two phase choices within each group. Fit a straight line through the resulting samples ending at 36. For the [saved series](phase-trials.json) the fitted slopes depend on the fitting interval.

| Start | First phase group | Second phase group |
|---|---:|---:|
| 20.00 | −0.003591 | +0.001118 |
| 20.96 | −0.008436 | +0.000127 |
| 22.00 | −0.010362 | −0.001621 |

The difference between early and late cycle averages has the same positive sign in both groups. The four individual runs reach edge angles of 65.59°–66.72°, above the 45° limit. These fits are a diagnostic of sensitivity outside the accepted range. They establish no reversal of a universal force. A separate mode-concentration test with an initial travelling wave also exceeded the angle limit in four 64³ runs and both finer 80³ wave controls. A narrow fitted harmonic alone would not demonstrate discrete action even within the limit.

## What would change the conclusion?

A stronger test would follow one admissible history from separated inputs through a further encounter after the outgoing disturbance has left. It would measure flux through nested moving surfaces, repeat on larger boxes and refine space and time separately. The current record supports repeated assembly and a measurable response in a specified environment. It leaves autonomous persistence and transfer of the same work through every meeting open.
