# What travels with a ring?

**5.5.0 · [What comes back?](../return/README.md)** · [Three histories](../return/index.html) · [Order and response](../selection/README.md) · [Status through study 1105](../STATUS.md). The 3D records are saved measurements.

**5.4 · [Region transfers](../memory/README.md)** · [Viewer](../memory/index.html). Use `python3 -IBS -O v5/memory/check.py` from the repository root to reproduce the measurements from saved records. This does not repeat the field evolution.

[Explore the records offline](index.html) · [Results](result.json) · [Code](check.py) · [Passports](../lineage/README.md) · [Earlier controls](../environment/EVIDENCE.md)

Two tests exchange part of the state at a fixed time. One starts with an oriented ring, the other with a smooth pulse. They use different backgrounds, interventions and observables. Keep their answers separate.

## A prepared sign · SR

In a periodic cube of side 68 at rate 0.60, step 0.425, time step 0.05, compare twelve 160³ histories. At time 24 after the first band (amplitude 0.035), reflect the third components of the field and its canonical momentum inside a sphere or in its complement. Blend with a quintic step across the interval from radius r−1 to r+1. Normalize the field and project momentum onto its tangent plane. Repeat the second probe with opposite polar tilts of magnitude 0.06, offset +18 and axial width 3.8.

Read y = Pz8(+) − Pz8(−) in a tapered window (radii 7 to 9, reference position −16 + 0.56t). Compare to the sham restart y₀. The last column uses all 25 integer samples from time 24 to 48. It is a post hoc comparison.

| Cut radius | Inside reflected, y(48) | Exterior reflected, y(48) | Norm of inside + sham divided by sham norm |
|---|---:|---:|---:|
| 8 | +1.21281 | −1.21281 | 3.6123% |
| 12 | +1.20899 | −1.20899 | 0.6806% |

The sham gives −1.19545. The two cuts at the same radius are exact reflection partners on these records. Count them once. The result localizes sensitivity to a prepared sign, including the collar. It cannot say the first band wrote the sign. Even the empty control has window work rising from about 0.350 to 0.740 over times 40–48. The probe has yet to clear the window. A weighted third field component is not a conserved charge. Resolution convergence remains open.

## A smooth pulse · R

At rate 0.25 take the difference between states with and without the first strip at time 84. Transfer that difference in both field and momentum to the reference state, in full or multiplied by f or 1−f. Here f is a clamped quintic step of (cut radius − distance)/width. The last row multiplies f by the step of the reference third component divided by 0.5. Restore the unit and tangent constraints.

The input contains eight parent traces and 88 restarts. On each step 0.12 and 0.15 read work and the integral of the squared third component at radii 10, 14 and 18. Each of the 12 combinations gives 37 samples at times 134.4 to 148.8 spaced by 0.4. The columns in axial.json alternate the two readings for each radius. For the sign order (++ , −+ , +− , −−), use weights (1,−1,−1,1)/4 for the mixed signal C and (1,−1,1,−1)/4 for the direct signal A.

Write P, F, I and E for parent, full restart, inside and exterior. Require matching signs of the means of P, F and I. The following four Euclidean norm ratios must each be at most one third.

    ‖F−P‖/‖P‖    ‖I−F‖/‖F‖    ‖E‖/‖F‖    ‖I+E−F‖/‖F‖

| Cut | Width | C passes / 12 | A passes / 12 |
|---|---:|---:|---:|
| 10 | 2 | 0 | 0 |
| 14 | 2 | 12 | 0 |
| 18 | 2 | 12 | 9 |
| 14 | 4 | 5 | 0 |
| 14 with component mask | 2 | 2 | 0 |

A radius of 14 with width 2 separates the two signals in this test. The windows are correlated. The amplitude of C still depends on resolution and the score depends on the transfer rule. This test tracks the origin of a later response. Continuity of the same work through the entire history remains open.

## Three controls

* **Two prepared inputs.** At rate 0.60 compare the change in right impulse for PP minus PM from 0 to 24 for co-moving inputs at separations 18, 20 and 22. In the same cube of side 68 use 160³ and 192³ with time steps 0.05 and 0.04. All six differences are negative. At 22 they are −0.0540994 and −0.0545884. The integrated difference across the two planes accounts for about 65.55% and 76.10%. The balance is incomplete. A static force law cannot be inferred.
* **A turn of transported work.** A separate prepared record at 0.60 uses 120 × 120 × 384 cells of step 0.425. Sum signed meridional angle increments of each of 256 tracers at integer times 0–56, retaining paths within radius 12. About the point (4.2,0), 15 paths complete one net turn, carrying 22.710% of initial seed weight. Moving the centre to 3.8, 4.0 or 4.4 gives 10.832%, 12.698% or 22.121%. No retained path completes two turns. The last admissible half step is 56.5. D reaches the cutoff at 57. This gives no decay time.
* **Reversal of input five.** At step 0.4375 in both 256³ and 272³ cubes the reversed record is admissible through 49.77. At 50.40 the angular diagnostic exceeds 45 degrees. Changing the box alone does not resolve the transition.

## Repeat the measurements

From the repository root run `python3 -IBS -O v5/response/check.py`. Five reductions, five deliberate corruptions and the embedded viewer data are checked. The trace screens use the available stage minima and maxima. The axial table contains the sampled integrals only. [Input hashes](inputs.json) cover the portable extracts and the list of [source digests](source-digests.json). Full field histories and a new 3D solve are outside this check.
