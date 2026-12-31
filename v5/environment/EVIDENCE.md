# What survives a change of surroundings?

**Follow-up.** The new evidence separates reflection of a prepared sign from transfer of a smooth disturbance. Two box sizes still lose the reversed fifth input at 50.40. [Explore](../response/index.html) · [Methods and controls](../response/README.md)

[Compare the histories offline](index.html) · [Passports](../lineage/README.md) · [Derivation](../BLIND/origin.md) · [Numbers](result.json) · [Reduced records](records/origins.json)

**5.4.0** · Release. All times and lengths use the original model units. All tests below use one field on S² with α = 0. The exterior rate and preparation are inputs. Do not combine different exteriors into one physical history.

## Two grids, five supplied inputs

The earlier direct approach remains in [O5](../lineage/README.md). In a different preparation four rings meet a grazing fifth ring in a periodic cube of side 112 at exterior rate 0.60. FULL is the combined run, BASE the four-ring group, SOLO the fifth input and FLIP the reversal control. The identifier O5 counts supplied inputs. It gives no Hopf index.

| FP32 grid | Step in time | First recorded counts 5 → 3 → 2 → 1 | Single contour in summaries | Single contour with edges |
|---|---:|---|---|---|
| 256³ | 0.070 | 0 / 18.90 / 32.76 / 50.40 | 17 through 60.48 | 13 through 57.96 |
| 272³ | 0.065 | 0 / 18.85 / 33.15 / 50.70 | 16 through 60.45 | 12 through 57.85 |

Each oriented record gives an integer vertex, axis, sign and pole. From vertex minus one axis step to vertex, reverse for negative sign. Require one successor and one predecessor at every vertex, constant pole, no seam and agreement with the cycle inventory. Close each polygon before summing half the cross products of consecutive vertices in spatial units. Translation adds zero by telescoping. This test operates on saved edges and cannot certify continuous paths between recordings.

The distance of the first single area vector from the sum one sample earlier is 2.88% and 1.12% of the output magnitude. From the closest single predecessor it is 27.43% and 27.27%. Separately compare the combined area with BASE and SOLO **at the same time** on all 25 late edge frames. Error against the sum is at most 11.05%, against either alone at least 21.9%. Simple local reconnection can give near-additivity. An energy split or common permanent carrier does not follow.

The FULL stage summaries give minimum D of 0.0867 and 0.0705, maximum angle 40.30° and 36.72°, and maximum relative work error 0.0074% and 0.0050%. Momentum is less accurate. The in-plane momentum vector drifts by about 4% and 3%. At 50.40 and 50.70 respectively FLIP exceeds the 45° limit, with **zero** common valid single-contour frames. Resolve that control first. The spacings and time steps change together. Larger boxes, independent time refinement and longer retention remain open.

## R · Can all the work have been replaced?

**A conditional bound.** In the original four-appearance experiment R with a uniform rotating exterior, one common moving ball of radius 28 contains at least 54.33% of the total work continuously from time 24 to 144. Radius 48 gives at least 51.74% from 0 to 288. These lower bounds hold separately on each grid for positive causal transport consistent with the recorded lower readings. They do not identify individual field features. Radius 14 has a large instantaneous fraction but no positive continuous certificate from this test. Never apply this argument to the signed difference of two runs.

[Recorded hits](records/residence.json) include 721 samples per grid at spacing 0.4. Each row gives time, axial centre, total work, then three nonnegative masked integrals supported inside radii 10, 14 and 18. Divide by the largest recorded total on that grid. Choose a straight track through zero with speed 0.885466 from the average final displacement. This comparison was designed after looking at the tracks. Increase each inner radius by the worse mismatch of the two centres from that line, take the lower of the two measured fractions, subtract 0.01 per selected hit, and reserve one unit of the outer radius. The allowances are sensitivity tests. They are not certified numerical error bounds on the continuum field.

For two hits with enlarged radii u and v, time gap T and centre displacement d, the squared distance to the straight path at fractional time s is at most

```math
(1-s)u^2+sv^2+s(1-s)\big[2(u+v)T+T^2-d^2\big].
```

This follows by expanding the weighted sum of squared distances to the two endpoints, each bounded by the initial radius plus available travel. Check the maximum of this quadratic and the one-sided end segments. Subtract the sum of missed fractions from one. The portable check verifies the supplied positive chains. It does not optimize the choice of chain or establish equality for the PDE. [Path assumptions](../BLIND/origin.md).

## A prediction about the second appearance

In the axial experiment E, swap the order of two short strips of equal total preparation work. The exterior far away has rate 0.25. Require radius above three spatial steps, local winding checks and at least five consecutive samples 0.4 apart. [Earlier comparison](COMPARISON.md) covers a shorter interval.

| Step | First peak DOWN / UP | Second onset DOWN / UP | Second peak DOWN / UP |
|---|---|---|---|
| 0.15 | 2.143 / 2.353 | 108.0 / 115.6 | 1.531 / 1.181 |
| 0.12 | 2.135 / 2.586 | 103.6 / 110.4 | 1.739 / 1.394 |

The first peaks were known. The coarser history predicted a later, smaller second peak sequence for UP before the second fine-grid episode was inspected. The ordering survives. This is a within-model holdout. The undisturbed reference also has two episodes. It rules out a claim that the strips are necessary for the return. Report onset and peak separately. Absolute return time changes with resolution.

In a post-hoc check, subtract UP from DOWN in the local reading Q₃ − 4W/15. At radii 6, 8, 10, 12, 16, 20 and 24, with edge width 2, this difference is positive from 64 through 96 at each common 0.4 sample, then changes sign once per radius before 148. In a separate [probe selection](records/probe.json) all 56 readings are positive, including 30 without a detected contour. A signal in a moving window can be sustained by through-flow.

## Two sign tests with different inputs

**Compact shells.** On a 128³ grid of side 64 with a = 0.25, the same core receives opposite axial excess in a shell. Total initial work differs by less than one part in a million across the four pairs. At each time subtract both single histories from the pair and restore the empty reference in the same moving right window. At time 36 the resulting transverse momenta in order ++, −−, +−, −+ are

| Separation | ++ | −− | +− | −+ |
|---:|---:|---:|---:|---:|
| 20 | −0.124 | −0.282 | +0.093 | +0.091 |
| 26 | −0.069 | −0.033 | +0.130 | +0.053 |

At 20 the ++ reading had been positive at time 32.4. At 26 all final work-centre displacements relative to the right single run are negative. The single-run axial readings change from +164.54 to −5.84 and from −125.80 to +14.40 inside the moving window. The sign of preparation need not stay with a localized core.

**Extended windings.** A separate FP64 experiment uses columns uniform along the third axis, with compensating images displaced by half a period. Side 64, rates 0 and 0.25, separations 10, 14 and 18 at 128³, with 96³ repeats at 14. Four signs per configuration. Subtract the initial right-window momentum in each history. For all 32 histories this change is positive for equal windings and negative for opposite windings at every saved time from 0.5 through 6.5. This common interval was determined after inspection. At zero rate and separation 14 the 128³ opposite-sign change goes from about −61 at time 3 to +35 at 10. Its 96³ repeat goes from −61 to +33. At the finer setting initial work is about 4668 versus 2591 for like versus opposite signs. The columns, images, unequal budgets and later reversals prevent an inference of a universal force law. A window impulse is not an instantaneous force.

## What the archive checks

Run from the repository root with Python 3.10+ and its standard library.

```sh
python3 -IBS -O v5/environment/measure.py
python3 -IBS -O v5/environment/measure.py --json
```

[measure.py](measure.py) reads local records. The eight O5 files preserve all supplied oriented edges and stage summaries for the chosen runs. The six E extracts preserve winding inputs, diagnostics and the seven integrated readings at the chosen cadence. Reduction of those integrals from field arrays requires the larger source records. The probe table holds time, radius and the selected scalar. The shell and column tables hold recorded windows. In the output, axial pair rows give time, four-run momentum, work-centre shift and the probe value. The column rows give initial momentum and its changes. Origin digests identify the parent records. A digest alone does not provide missing fields.

The [survey](records/survey.json) has 17 editorial passports, 39 records in 26 designs including one revision, and 91 histories. The five questions cover appearance, retention, change of medium, return and calibration. These lists overlap. At the three-step threshold 34 histories register a feature, 29 do not and 28 remain indeterminate. At radius 12 the five-sample test after local reference recovery gives 5 positive, 5 negative and 81 indeterminate or inapplicable. The reader recomputes these counts and checks the ten usable windows against their intervals. These fractions do not estimate occurrence probabilities.

**Open tests.** Resolve the reversal control after the fifth input joins. Bound two-way flux around the returning feature after the outgoing front leaves. Compare two freely surviving outputs in a matched-work encounter. These are separate from physical identification and from the [seven longer-term questions](../JOINT.md).

## Does separation predict the early response?

For each column use the cylindrical window of radius 0.45 times separation centred at x = d/2 + h/4, y = 0. It spans the full third direction. Fit the change of right momentum through the origin at the five times 0, 0.5, 1, 1.5, 2. Denote the four slopes by A, B, C, D in the order above. Compare their signed mean (A+B−C−D)/4 with three shapes, each given **one fitted amplitude** per background. For the square torus with the compensating row, put z = πd/64, q = exp(−π), and T equal to the logarithmic derivative of Jacobi θ₁ with nome q. The comparison shape is the derivative of the negative logarithmic interaction, with the force sign reversed from the potential gradient,

```math
f(d)=\frac{\pi}{64}\,\mathrm{Re}\big[T(z)-T(z+i\pi/2)\big].
```

| Rate | Signed means at 10 / 14 / 18 | Fitted scale | Torus | 1/d | 1/d² | Grid change at 14 |
|---|---|---:|---:|---:|---:|---:|
| 0 | 32.342 / 20.238 / 12.776 | 385.22 | 2.12% | 28.86% | 16.93% | 0.51% |
| 0.25 | 32.492 / 20.312 / 12.849 | 386.95 | 2.25% | 28.70% | 17.04% | 0.77% |

Errors are the maximum absolute relative residual over three separations after least squares in the original slope units. The last column is the largest relative change of an individual slope against the finer grid. Scaling the torus shape at 14 alone gives at most 2.54% error at the other distances. This extra comparison is retrospective. The shape agrees within this geometry. The normalization is fitted, the sampled distances are few and the window size changes with distance.

One further confounder matters. For rate zero, the initial height uses the same pole for both winding signs. For nonzero rate, the pole follows the winding. The right integral of N · (Nₓ × Nᵧ) divided by 2π and averaged over the third direction keeps its initial sign on all saved samples. It can become very small, and on the rotating branch positive and negative windings can both have positive integral. A winding label, a local area integral and an axial current are distinct. These two data sets cannot isolate the effect of rotation.

## Further check on continuous residence

[Study 918](../encounters/studies/s918.py) includes an exact rational implementation for straight motion. Compare its [finite examples](../encounters/studies/s918.json) with the [geometric argument](../BLIND/origin.md). The certificate requires measured lower fractions, a speed bound and the stated geometry. Its examples do not identify a resident fraction in E or O5.

## Earlier excluded controls

A follow-up trial modulates the background along the third axis with zero net initial axial component. We apply the same diagnostic work tolerance of 0.5% to the recorded W. Twelve of sixteen histories fail by time 1, all by 1.5. The interval through 2 used for the uniform examples is unavailable. Two further textured starts already exceed 45° at time zero. Their smooth comparisons show more than 10% drift during the record. These [diagnostics](records/diagnostic.json) flag the reported samples for investigation. They do not establish an instability of the underlying equations.

## Follow-up records with separate source hashes

A later archive has the same source filename and different contents. Both reductions are retained. The corrected modulated-background runs have absolute initial right momentum below 10⁻¹⁰ and relative work drift below 3 × 10⁻⁹ on all 16 saved histories. The raw right-momentum slope over 0–2 and the signed centre displacement at time 2 have the same ordering for all 16. At separation 14 the 128³ slopes are +20.52 for either equal winding and −20.20 for either opposite winding. On 96³ these are +20.47 and −20.09. This removes the initial transverse offset in the supplied preparation. It still uses extended sources and a periodic image row.

The later cell comparison also changed preparation. Use the same D > 0.05, angle below 45° and relative work error below 0.5% screen as a diagnostic across studies. In the moderate textured series the first excluded time is 13.5. In the strong textured and strong wave series it is 3.25 and 5.25 respectively. The moderate wave control lasts to 14. Full-interval comparisons of effective pressure are withheld under this screen.

A separate position check of E uses the final axial position common to all six recorded histories. The extract retains the two bracketing samples of each history, then its actual last sample. Interpolate each reading linearly in position. The final DOWN minus UP value remains negative at radii 6–20 for both grids and both edge widths. At radius 24 it is negative on 0.12 and positive on 0.15. At common time 148 it is negative on both. The outermost conclusion therefore depends on the stopping rule. This checks endpoint signs only.
