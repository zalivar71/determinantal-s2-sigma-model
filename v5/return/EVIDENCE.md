# How far does the evidence go?

[Return measurements](README.md) · [Study index](../encounters/INDEX.md) · [Four-tube comparison](../selection/README.md)

## A response appears after one meeting

Two identical prepared longitudinal paths each have zero first response. Their two outgoing paths agree by symmetry. Compare each measured vector d with g from the shortest arc joining its actual endpoints. At radius 0.30, the norm of d is about 0.0000666 and the residual norm about 0.0000314. The table in comparisons.json lists resolution, radius, case, method, before and after angles, d and g in two coordinates each, three numerical diagnostics and the shortest-arc turn. For d, d − g, the angle change and its excess over the reference, require magnitude above both 0.0000001 and ten times the largest omission, reversal, method or mesh difference. Compare 512 and 1024. Only 0.30 passes all four among 0.15, 0.20, 0.25 and 0.30. This is a detection rule.

### Why 7/15?

The two small circles and the rotated reverse are specified in [weak.py](weak.py). Use a common parallel frame. On the return arc the angle is π/2 + π + s cos r with s decreasing from 2π to zero. The end tangent is already accounted for by the inverse transport. Including its rotation again changes finite-radius values. This edition includes that correction.

For a formal weight z write f = z³ − z. Let P be the incoming ordered rotation and B the outgoing one. In generators X, Y, Z the leading axial and transverse parts of log P for the half-turned pair are −π²r⁶ f² X and −π³r⁹ f³ (Y − Z)/2. The transverse terms of the two halves cancel at order three. The first mixed commutator is at order fifteen. Characteristic compatibility and identical inputs give

```math
P(z)B(1/z)=P(1/z)B(z).
```

At each order in r the individual logarithms have only positive powers of their own argument. Through order fourteen the two logarithms agree since earlier brackets vanish. At order fifteen take the positive powers of the bracket between the incoming logarithms at z and 1/z. The two half-brackets combine once. With f(1/z) = −f(z)/z⁴ the scalar factor reduces to

```math
[-(z^2-1)^5(z^{-7}+z^{-3})]_{>0}=15z-11z^3+5z^5-z^7.
```

The linear coefficient is 15. Evaluation at one gives 8. The incoming first coefficient vanishes and P(1) is the identity. With K = π⁵r¹⁵/2 this gives d = 15K(1, −1) and g = 8K(1, −1) to errors of order r¹⁷. The ratio of residual to full norm tends to 7/15 for this family. The twelve small-radius runs give 0.46712–0.46758. This ratio measures a signal, with no energy fraction or universal coupling implied.

## Two 3D checks with different observables

**Eight tubes.** The word ++--++-- at rate 0.4 on grids 288 and 320 has eight components and all 28 pairwise absolute unit links on two triangulations at 0 and 1.2. The evolution checks pass through 2.0. Minimum D falls below 0.05 in the next interval through 2.4. Extending the four-tube result to eight through 7.2 is unsupported.

**Opposite layer.** Integrate squared tilt ψ² in a ball of radius 15. Average the eleven samples from 100 through 150. Normalize by the initial integral inside the ball or over the whole periodic cube. The latter is recomputed by midpoint summation using the prescribed radial profiles in check.py. For u = radius/7.5 the two main starts are 0.55 exp(−u²) and that value minus 0.3025 exp(−((u−2)/0.65)²).

| Start at rate 0.5 | Initial ball | Initial cube | Late ball | Relative to ball | Relative to cube |
|---|---:|---:|---:|---:|---:|
| Single, 1 | 250.952 | 251.240 | 5.802 | 2.312% | 2.309% |
| Layer, 5 | 666.541 | 1656.179 | 166.994 | 25.054% | 10.083% |

The enhancement falls from 10.84 to 4.37. The layer places 59.75% of the initial squared tilt outside the measurement ball. This diagnostic is not conserved work. Periodic returns, different constant modes and the supplied exterior remain possible explanations.

For the additional controls the same local normalization gives 12.69% at zero rate (8A), 20.06% when changing both side and mesh from 64 and 96³ to 80 and 112³ (8B), 17.24% with three layers (8C) and 43.15% at rate 0.75 (8D). Smooth phase controls 7A–C yield 1.82–1.83%. The original 7 has a phase seam. These exploratory data do not establish convergence or a survival window.

A separate radius 8.5 sweep reaches the 45° resolution limit at times 8, 8.4, 8.9, 9.2, 9.5, 9.5, 7.75, 6.6 and 4.4 as the rate increases from 0 to 0.72. Exclude the failing sample. The zero-rate angle at 8 is already 45.28°. At 0.25 even an earlier angular pass can coexist with two lattice defects. The radius 12.5 preparation clips the domain. No extremum here measures a lifetime.

## Research crosswalk

The executable reductions cover 301, 305, 308, 313 and 315 in part. Other entries below give context. They carry no independent field replay in this chapter.

| Series | Conclusion and boundary |
|---|---|
| 301 | Eight supplied tubes pass only the short test above. |
| 302–305 | Both directions cross the boundary. The original late history had only one quiet final window. |
| 306–307 | Grafting changes total momentum. Equal totals allow different local responses, including a response in an empty control. |
| 308–310 | Trimming leaves two late quiet windows. The layer is not unique. An incoming ring reads a difference before separation. |
| 311 | A smoother middle improves a local gradient by a factor around 3.5–3.8 while another region stops earlier. |
| 312–313 | A conditional first return and two excursions use different denominators. |
| 314–315 | A zero first response can hide a later one. Identical longitudinal inputs give the restricted coefficient above. |
| 1035–1046 | Separating preparations, regional budgets, substitutions and probes. A probe can lose a distinction. |
| 1047–1050 | Forced radial return at sixth order for the specified outgoing input. A second departure can draw on a reserve. Translation agreement alone does not determine identity. |
| 1051–1054 | Finite probes can miss an interface. Prepared 3D pulses have opposite leading integrated internal excesses in an open geometry. No identification of a free carrier follows. |

In additional tracking controls a response estimate 44.69 versus 28.02 depends on the window. Moving its lower edge to 4.8, 5.2 and 5.6 gives 39.64, 45.66 and 54.91 for the second tracker. Agreement at one edge cannot establish equal inertia. Adding initial rotation extends one angular cutoff from 5.90 to 7.55. A biaxial sweep spans 5.85–7.25. These are preparation and resolution tests. Reconstructions with imposed trajectories or additional fields cannot count as consequences of the single-field evolution.
