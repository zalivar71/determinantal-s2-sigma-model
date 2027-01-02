# What changed after study 798?

**5.4 · [Region transfers](../memory/README.md)** · [Viewer](../memory/index.html). Use `python3 -IBS -O v5/memory/check.py` from the repository root to reproduce the measurements from saved records. This does not repeat the field evolution.

**5.5.0** · [Explore the family tree](../lineage/index.html) · [Read the 25 passports](../lineage/README.md) · [How the evidence was checked](../lineage/METHOD.md)

[Laboratory](README.md) · [Study programs](../encounters/INDEX.md) · [Field atlas](../diversity/README.md)

## 1. Initial motion can be reconstructed

Take the [matched-densities problem](../diversity/question.md). At each site split Π along the axial tangent K and its perpendicular N × K. The axial constraint fixes the first projection. For each of the four spatial stencils the remaining energy is a square root of a positive quadratic in the transverse coordinate. Strict convexity gives a unique midpoint for equal energies at a prescribed nonzero half-width. Rationalizing the difference of the two square roots gives the iteration in [twins.py](twins.py). The map, support, excess −40 and half-width profile are inputs. The rates follow from the canonical velocities with the same fixed weight.

| Mesh | Changed sites | Rate up | Rate down | Largest difference in work density |
|---|---:|---:|---:|---:|
| 200³ | 300626 | +56.65270730 | −56.65275074 | 1.34 × 10⁻¹⁵ or less |
| 240³ | 519226 | +56.66402929 | −56.66406035 | 1.34 × 10⁻¹⁵ or less |

[New measurements](preparations.json) and [earlier measurements](../diversity/matched.json) match in all six array hashes. This comparison shares formulas with the original preparation. In the archived evolutions at t = 3.024 the up branch has one pair linked twice, while the down branch still has two unit links, on both grids. That last sentence is an archive result. A new complete time history would test the next link in the argument.

## 2. What can force concentration?

The following statements summarize conditional arguments on smooth solutions. The five [programs](../encounters/INDEX.md) exercise examples and algebraic steps. Formal verification of the full theorems remains open here.

* **799.** For odd total linking, uniform height resolution and an exclusion of three odd groups can let one follow a continuous region through successive cuts. The parity hypothesis does not transfer to the matched pair of total linking two.
* **800.** Let I(p) be the infimum of relative work at momentum magnitude p over smooth compact disturbances of a fixed rotating exterior in open space. Neither axial excess nor linking is fixed in that infimum. For zero linking, I(P) < W < 2I(P/2) is a sufficient condition for some ball of fixed size to contain more than half the work on each smooth slice. The ball can move. The statement gives no minimum lifetime or global regularity.
* **801.** In the small equatorial mirror family, changing the clean gap can reverse the net transfer of momentum through the plane. Both sides can still disperse. A change of impulse sign alone gives no binding criterion.
* **802.** For zero linking with 2I(P/2) ≤ W < bP, a long enough sequence of slices forces repeated observation of some previously seen work under the transport hypotheses. Continuous localization needs an extra test. Repeated visibility allows intervals of absence.
* **803.** On an open spacetime patch, constant nonzero axial density together with zero spatial current forces spatial homogeneity and great-circle motion. Matching spherical one-point distributions can miss angular derivatives of velocity. Constant total charge alone does not impose this local obstruction.

### A falsifiable application of 800

Use a = 1/4 and b = √15/4 throughout this comparison. These numbers do not describe the a = 0.6 ring runs. At fixed momentum the variational input is that I(p)/p is nonincreasing. A transverse stretch by λ ≥ 1 multiplies axial momentum by λ² while decreasing the transverse derivative cost per unit area. Apply this to competitors whose momentum points along z. For the axially symmetric trial the transverse momenta vanish. Smooth Gaussian tails can be cut off with vanishing errors in work and momentum, using continuity of I.

The [competitor](trial.cpp) has momentum p less than half that of the [pulse](pulse.cpp). Therefore

```math
\frac{2I(P/2)}{P}\leq\frac{I(p)}{p}\leq\frac{W_{\rm trial}}{p}
\leq 0.95103604 < 0.96729953 \leq \frac{W}{P}< b .
```

The strict gap exceeds 0.01626. The sufficient majority test fails on this pulse even though bP − W is positive. Dispersal does not follow. This places its totals in the range of 802, subject to the hypotheses there. The interval comparison uses the [stored enclosures](enclosures.json) as inputs, with exact rational comparisons of their printed endpoints. The [fresh quadratures](split.py) use 112 and 164 Gauss nodes per axis, complex-step differentiation and a finite rectangle. Agreement is a check on the trial integrals. It does not certify interval rounding or infinite tails.

To rebuild the interval calculations separately, run from this directory on IEEE binary64 with gradual underflow. The archived runs used Clang, no fast math or reassociation. The code includes the residual and tail estimates. Inspect the returned intervals, determinant lower bounds and source hashes. These two expensive interval sweeps have not been repeated for this release.

```sh
clang++ -O3 -std=c++17 -ffp-contract=off -fno-fast-math trial.cpp -o /tmp/s2-trial
/tmp/s2-trial .01
clang++ -O3 -std=c++17 -ffp-contract=off -fno-fast-math pulse.cpp -o /tmp/s2-pulse
/tmp/s2-pulse .01
```

## 3. Does reversing one sign reverse the interaction?

[Eight traces](response.json) · [Five fitted windows](windows.json) · [Recompute](audit.py) · [Earlier, different comparison](../diversity/README.md#contrast)

In this separate experiment the side is 64, mesh 160³, spacing 0.4, step 0.04, separation 23.2 and a = 0.6. Four pair preparations combine signs of axial excess ±55. Four single runs control for each side and sign. All eight records report admission through t = 44. Each measurement uses the central-difference density −Π · ∂ₓN. One region is x < 0. The other follows the nominal centre (−11.6,0,0.56t) using periodic distance, full weight to 7, a cosine taper to 9, then zero. The moving region is prescribed. It can exchange momentum with the exterior.

For each window estimate F as minus the least-squares slope of that regional momentum with an intercept. Subtract the matching left-only and right-only slopes from each pair result using the same sign convention. Form B = (F₊₊ − F₊₋ − F₋₊ + F₋₋)/4 from the corrected values. Here are the last nine samples fitted over 28–44.

| Region | ++ | +− | −+ | −− | B |
|---|---:|---:|---:|---:|---:|
| Left half | −0.032958 | −0.019313 | −0.018976 | −0.008133 | −0.00070055 |
| Moving ball | −0.120678 | −0.102116 | −0.112916 | −0.093557 | +0.00019931 |

All forty corrected values have negative sign. The sign contrast B depends on the region. The windows overlap and are not independent replicates. The stored field named `loops` counts occupied halves with at least 16 cells above absolute third component 0.75. An entry −1 denotes a skipped reading. This supplies no linking certificate. One distance and one mesh cannot determine an asymptotic law. No direct identification with an observed force follows.
