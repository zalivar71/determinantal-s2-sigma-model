# Two exteriors with the same initial work

[Input and conventions](../00-field.md) · [Earlier calculation](../variation/README.md) · [Reduced samples](runs.json) · [Readout](windows.json) · [Executable](check.py)

The worked calculation below is independent of any proposed interpretation. The analytical results at the end are a scope guide to selected later studies. Only the elementary reductions and recorded observations are checked here.

## An exchange that preserves the cost

Take the fixed-rate exterior a and b = √(1 − a²). With no spatial derivative, a tangent momentum along increasing longitude has signed coefficient q. The determinant gives H = √(1 + q²) and W density H − a q − b. Setting H − a q = F and squaring gives

```math
(1-a^2)q^2-2aFq+1-F^2=0,\qquad q_++q_-=2aF/(1-a^2).
```

The cost is strictly convex, with its minimum at q = a/b. For F > b both roots satisfy F + a q > 0. Start with one smooth rate, convert to q, form its partner by the sum of roots, then recover the second rate q/√(1 + q²). At a = 1/4 and the first rate 1/20 the second is 0.43072289. Swap the two equal-volume reflected profiles. Their summed moment and energy agree, relative work agrees pointwise on the strips and spatial momentum there vanishes. An asymmetric background or overlap with the central input needs a new check. The sampled central input has small tails. The archived equality of strip integrals refers to the reference histories per unit transverse area.

## Check the finite histories

The central preparation follows the smooth pulse in [volume 06](../06-rings.md), with axial symmetry. Use an outer radius of 84, longitudinal period 312, Δt = h/6. With u the clipped value of min(abs(z) − 72, 80 + gap − abs(z))/4 in [0,1], the lower rate is 0.25 − 0.20 u³(10 − 15u + 6u²). Down means the lower rate is ahead. Up exchanges the two strips. Still omits both strips and hence has a different total cost. No rate is prescribed during evolution.

Run `python3 -IBS -O check.py` here. Each row gives t, detected lines [radius, z, third component, winding in turns, maximum phase increment in radians], excess axial integrals at radii 8, 12, 16, 20, full excess, minimum and maximum reference rates and maximum absolute axial phase gradient within 12, work and the largest normalized auxiliary guard reading. A line requires a winding of magnitude one. Keep radius strictly above 2h. These numbers come from cylindrical histories sampled every 0.4. The archive retains scalar checks and source digests, without the underlying maps or all intermediate stages.

| Step | Last detection down, gap 10 | Up | Still |
|---|---|---|---|
| 0.20 | 42.8 | 41.6 censored | 54.4 |
| 0.15 | 44.8 | 54.8 | 54.8 |
| 0.12 | 45.2 | 54.8 | 55.6 |

Both coarse up trials failed the monitor at 42. Their paired interval ends at 41.6. A zero-radius threshold and 3h are included separately. On the two finer grids the gap-10 shift exceeds nine time units at both 2h and 3h. Reducing the gap to zero gives at most 0.8 units at 2h. Two preparations differ in duration as well as total work across gap choices.

For each radius independently subtract the companion without the central input. For both orientations on both finer grids find the longest suffix ending at 64 where the reference rate differs from 0.25 by less than 0.00005 and the absolute gradient is below the same tolerance within 12. Intersect this condition with opposite signs in the two histories at the chosen radius. This secondary test was specified after seeing the endpoints.

| Gap | Reference only | Opposite signs at 8 | At 12, 16, 20 |
|---|---|---|---|
| 10 | 57.6 to 64 | 17 samples, 57.6 to 64 | No shared suffix |
| 0 | 51.2 to 64 | No shared suffix | No shared suffix |

At gap 10 and tolerances 0.0001 and 0.001 the joint suffix at 8 starts at 57.2. Only the reference control has been checked for return. For an axial current j in a moving ball with boundary velocity v, the integral changes by the surface integral of (q v − j) dotted with the outward normal. Apply that identity to each history before subtraction. An outward pulse alone could carry the difference. The data do not establish an isolated invariant, an uninterrupted curve or the infinite-time limit.

## What stronger statements require

* **879–885, placement.** A constraint on a single slice cannot guarantee evolution into that state. On a homogeneous rotor the sum of energy density and mean pressure is q²/√(1 + q²). Changing an additive constant in the action leaves that sum unchanged. Uniform dilution, an exterior phase slope and transport across a boundary require separate balances.
* **886–889, retention on a line.** The exact constructions distinguish a change of orientation from a change of clock. In 888 the paired transfer determinant has the form u² + ε₁ε₂ exp(−kg)v², with u bounded away from zero for isolated inputs. Equal signs exclude a root. Opposite signs permit one only with sufficient amplitude and appropriate matching. In 889 the root construction gives a positive lower bound in a bounded interval for the symmetric pair. Another compact preparation with the same initial map, pointwise mechanics and matching integrated work and internal vector per input clears every fixed interval. The local axial density can differ. The positive bound tracks ranks of a conserved current. It does not label material paths. This is work per transverse area. The planar construction has no finite total work in open three-space.
* **890, directional test.** On a rotating exterior in open three-space, integrate the positive gradient tensor GᵀΛG over a fixed ball and average over long times before taking its least eigenvalue. Pointwise the rank is at most two. If the least eigenvalue tends to zero in every fixed ball and the high-density work tails are uniformly integrable, positive mean local retention is excluded. Concentration remains a separate alternative. A positive eigenvalue is only necessary under these conditions.
* **891–893, counting.** In the expanding flat slicing of 891, with compact differences and initial homogeneous momentum p, the number n of disjoint regions meeting the angular and proper-volume test is bounded as below. R is the equivalent radius of the minimum volume, δ the required angular contrast above each boundary, χ₀ the initial support bound and τ₀ the initial slice. The budget includes possible inflow. Letting δ or R vanish removes this count bound.

```math
 n\pi\min(\delta R^2,\delta^2 R)\le
 \sqrt{(\Delta E+\pi\tau_0^3p^2e^{3\chi_0}/12)^2-\lVert\Delta P\rVert^2}.
```

Study 892 allows different proper durations for decompositions of the very same current if splitting is allowed. Study 893 gives at least four distinct outgoing work bands at sufficiently late times from a single smooth radial input with a monotone slope. For fixed large width L and sufficiently small amplitude ε their selected work is of order ε⁴ against total order ε²L³. The bands travel outward. Counting bands cannot establish four localized persistent bodies. The long-time arguments in these studies are reported here without full independent proofs.
