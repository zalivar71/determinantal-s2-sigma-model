# Where does the memory reside?

**5.5.0 · [What comes back?](../return/README.md)** · [Three histories](../return/index.html) · [Order and response](../selection/README.md) · [Status through study 1105](../STATUS.md). The 3D records are saved measurements.

[Interactive comparison](index.html) · [Study index](../encounters/INDEX.md) · [Atlas](../lineage/README.md) · [Scope](../STATUS.md)

**Supplement to R, the smooth start.** This is a new test of a preparation, not a new species. Replace parts of the field at the same time and ask which later readings can be recovered. The answer depends on the reading. The exterior matters even when the shape looks right.

## 1 · Does the order matter in three dimensions?

In the unmodified α = 0 action, set the background rate a = 1/4. The smooth launch has maximum N₃ = sin(0.95) at the initial samples. A pair of bands at absolute axial distances 34–40 and 44–50 reverses its order between DU and UD. In the positive half DU places the slower band first. The launch also has an azimuthally perturbed variant with m = 2. Compare equal initial work within each order pair. The periodic box measures 68 × 68 × 160. Neither calculation imposes axial symmetry.

| Cartesian grid | Pulse histories | Lowest count from sample 4 | Final radius DU relative to UD | Change of Rₓ/Rᵧ for m = 2 |
|---|---:|---:|---:|---:|
| 136 × 136 × 400 | 6 | 60 | +30.995% | +0.04766 |
| 144 × 144 × 432 | 5 | 68 | +28.874% | +0.04732 |

The count is the number of north-pole face detections. No pulse history has a detection at launch. All 11 have detections at each of the last 23 samples, beginning at t = 8 or 8.064. Steps between outputs are 2 and 2.016, shortened at the last fine output to reach t = 52. Radius here is the recorded loop radius for the base pair. The shape contrast subtracts the two ratios of transverse work widths on the perturbed pair. Two band-only controls on the first grid show no late detections. Their central window is fixed at the origin and does not follow a loop.

**Scope.** These sampled crossings cannot certify connectivity, Hopf index, identity between samples or asymptotic survival. A previous axial test at later times with bands farther away gave the opposite sign of the radius difference. Timing, phase and geometry were changed together. There is no universal ordering law.

## 2 · Which part predicts a second reading?

A separate preparation uses bands at 24–30 and 34–40. At t = 32 use the same launch without the order change as reference. Transfer regions near z = 22.5, normalize the map and project momentum onto its tangent plane. The two transition shells in the axial calculation are 9–11 and 15–17. Add a signed probe of amplitude 0.035 near z = 47.5. Let W, Pz and Q₃ be the work, longitudinal momentum and rotation current integrals in a moving window with a smooth edge near radius 10.

For any scalar reading X use C(X) = [X(DU,+) − X(DU,−) − X(UD,+) + X(UD,−)] / 4. Set U = Q₃ − 4W/15. Divide the Euclidean norm of the difference from the full contrast by the norm of that contrast on the **same grid**. No fit or time shift is used. A 10% tolerance is an analysis choice.

| Experiment | Core | Core and layer | Sum of all three separate signals |
|---|---:|---:|---:|
| Axial radius at equal positions, h = 0.20 | 32.26% | 2.26% joint | 28.24% |
| Axial radius at equal positions, h = 0.15 | 18.86% | 2.49% joint | 15.09% |
| Axial U, h = 0.20 | 100.42% | 27.86% joint | 8.00% |
| Axial U, h = 0.15 | 100.88% | 27.64% joint | 8.17% |
| Full 3D U, one grid | 64.06% | 25.62% sum | 4.89% |
| Full 3D radius at equal times, one grid | 182.55% | 169.69% sum | 187.22% |

For the axial test the cylindrical radius is 72 and the longitudinal period is 216. On each mesh all seven nonempty sets are actual transfers. Bits 1, 2 and 4 select core, layer and exterior. The three separate responses are added **after** evolution. The full 3D test on 136 × 136 × 400 has no joint two-region transfers. Its sums cannot establish a joint result.

Time comparisons use all saved times from 44 through 56, every unit in the axial series and every two in 3D. For the axial radius first interpolate each branch separately along its monotone path from t = 50 to 56 at z = 37, 38, 39, 40. Only then take the four-way contrast. Decimating to every other sample increases the worst joint error to 3.25%. The full radius contrasts differ by **11.16%** relative to the coarse one. This exceeds 10%. The within-grid finding survives a change of mesh but absolute radius agreement at that tolerance remains open. For axial U, W, Pz and Q₃ no proper subset passes on both grids.

## 3 · Reproduce the comparison

From the repository root run `python3 -IBS -O v5/memory/check.py`. The pocket command is `python3 -IBS -O reproduce.py memory`. Both use the standard library. The verifier recalculates the contrasts, tests altered inputs and checks the interactive data. It does not integrate a new space-time volume.

* [Order](order.json) and [probe](probe.json) are the original 13 and 22 time-series exports with grid metadata. The latter uses 16 histories for the main comparisons. The other six are ancillary.
* [Axial observations](axial.json) contain 76 branches including half-probe and shifted-edge controls. Keys encode edge shift, mask, order and signed amplitude in units of 0.0001. Columns are time, W, Pz, Q₃, two root counts or signs, radius and z. Limits give the minimum determinant and minimum edge dot product. The reduction uses the nominal seven transfers for its ranking. Source compressed archive SHA-256 `84f26ab6e09ca24326ea13eb2fd84994652804b8e875a1eadfc811c901c72317`.
* [Full table](summary.json) uses fractions. R1 and R2 select the two sampling strides. [Code](check.py) recomputes all entries. No external mass or length scale is used.

**Next discriminating test.** Repeat the seven actual transfers without axial symmetry on two grids, compare both fixed time and fixed position, and vary the seam before interpreting the exterior contribution as intrinsic.
