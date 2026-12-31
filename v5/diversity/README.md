# Diversity and internal structure

**5.4 · [Region transfers](../memory/README.md)** · [Viewer](../memory/index.html). Use `python3 -IBS -O v5/memory/check.py` from the repository root to reproduce the measurements from saved records. This does not repeat the field evolution.

**5.4.0** · [Compare E and O5](../environment/index.html) · [Limits and replay](../environment/EVIDENCE.md) · [Current status](../STATUS.md)

**5.4.0** · [Rebuild the two starts](../reproduction/README.md) · [Compare the response in two regions](../reproduction/EVIDENCE.md). The original tree retains its 5.1 evidence labels.

[Explore the family tree](../lineage/index.html) · [Read the 17 passports](../lineage/README.md) · [How the evidence was checked](../lineage/METHOD.md)

[Open the field atlas](index.html) · [One question to give a fresh reader](question.md) · [Derivation](DERIVATION.md) · [Numerical studies](../encounters/INDEX.md) · [Edition](../README.md)

**What would you have to know to predict the next shape?** A picture of the field can miss part of its motion. Even a picture annotated with two local densities can miss it. In a paired test, four lines became two in one run and remained four through the comparison time in the other.

![Field atlas showing five branches of configurations](atlas.png)

[Explore the tree online](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/diversity/) or extract the release and open `v5/diversity/index.html` in a browser. All figures and six comparisons work offline. On a code hosting site the HTML link may show source. The table below and the image above remain readable there.

## How to read the tree

At a fixed time, collect the points where a unit arrow N points in a chosen direction. A regular direction usually picks out curves in three dimensions. Two opposite directions give two sets of curves. A linking number counts how one winds around another. A curve can also be knotted by itself. A ring, a pair, a knot and a surrounding current answer different questions about the same field.

The 27 entries are ways to inspect configurations, including prepared inputs and failed trials. A branch groups drawings by composition. A history needs observations from one uninterrupted run. Colour identifies curves within a drawing only. The count filter uses known component counts. A diffuse coat does not add a measured line.

| Branch | What to look for | How far the evidence goes |
|---|---|---|
| Side by side | Compare two, three and four incoming rings | [Earlier encounters](../encounters/README.md) include two successive meetings. The compact four-ring run has 15 common samples of one forward loop. |
| Linked | Two links can be carried by one pair or two pairs | [Matched histories](matched.json) test this distinction at the same time on two grids. |
| Knotted | In T3 a prepared triple gives way to a knot and a loop, then three loops again | Counts at five times are 3, 2, 2, 2, 3. Count alone cannot establish recovery of the original link. K6 is a separate prepared pair of trefoils. |
| Nested | One large ring with up to six small rings in projection | The first four counts were prepared. The five- and six-interior trials encounter early resolution limits, which give no bound on capacity. |
| Combinations | Two groups, a linked core with a current coat, or a changing outer contour | Tracking a common outline does not identify which incoming work remains in it. |

[Recorded curves](paths.json) are rounded drawing coordinates. T3 uses 160³ and times 0, 29, 32, 37, 48. K6 uses 128³ and 0, 20.025, 40.005 with a cutoff at 42.48. For O2 the grid is 240³, for O3 and the three O4 variants 288³. Their display times are 0, 37.76, 38.40. Select a frame, then drag or use the arrow keys. Display checks count curves and check closure gaps. They do not certify knot types. [Other endpoints](limits.json) include a (2,5) test with 17 index samples but no late contour, a (3,4) test with first failure at 0.4, and a side-by-side trial going from four lines to three.

## Six comparisons

Unless specified otherwise these are periodic numerical trials at zero regulator on a prescribed rotating exterior of rate 0.60. All times and lengths use model units. Distinguish total linking H, the axial excess Q₃ relative to the exterior, and work W in the rotating frame. The signs of pole labels are a fourth quantity. Read the [common conventions](DERIVATION.md) first for calculations.

<a id="matched"></a>
### 1. One map, two momenta

The map, the work density and the axial density agree initially within each grid. The transverse part of the momentum differs. Each pair starts with four lines and two unit links, total excess −40 and vanishing total spatial momentum and angular momentum up to rounding. These are two different initial states.

| Grid | Initial direction of change | Lines at 3.024 | Nonzero links | Maximum edge angle at that sample |
|---|---|---|---|---|
| 200³ | Up | 2 | 2 | 28.12° |
| 200³ | Down | 4 | 1 + 1 | 42.89° |
| 240³ | Up | 2 | 2 | 23.04° |
| 240³ | Down | 4 | 1 + 1 | 38.29° |

The box length is 48. Spatial steps are 0.24 and 0.20, time steps 0.0216 and 0.018. Preparation and curve extraction use double precision, evolution uses single precision. The initial density comparison in preparation is within 1.34 × 10⁻¹⁵ for work and 4.45 × 10⁻¹⁶ for axial density. Device readback is less precise, within 3.58 × 10⁻⁷ and 2.39 × 10⁻⁷ respectively. Both extractions agree at the target. On the up branch the change is bracketed by 2.160 and 2.592. On the down branch the next sample at 3.456 fails on both grids. [Measurements](matched.json) give an observation interval, with no conclusion about later reunion. [Study 797](../encounters/studies/s797.py) illustrates a related mathematical construction with different linking totals.

<a id="order"></a>
### 2. Permute a square

Read the four small rings around the large one in order +x, +y, −x, −y. X denotes alternating pole signs starting positive, Y starts negative. Two groups begin 44 apart in a cube of side 108. In the [recorded runs](order.json), XX, XY and YY leave respectively six, five and four short lines alongside a single long one at time 40 on 216³ and 240³. Four negative lines remain in each. The endpoint lengths separate clearly, about 31–33 versus 306–368. Initial totals differ slightly between designs. This comparison alone cannot isolate every cause.

<a id="five"></a>
### 3. Five inputs, one observation

In the [280³ trial](five.json) the fifth input approaches two pairs. The box length is 112. The sample interval is 0.64. FULL has two lines at 40.96 and one at 41.60. The next interval violates the determinant bound at 42.24. FLIP fails the angle bound at 41.60. The four-input and isolated fifth controls run to 53.76. The fifth already differs from its isolated history before the intended encounter. Eight reconstructions of the same sampled history connect the incoming lines to a common outgoing curve, with extra treatment of the final time layer. This geometric finding is reported separately from the executable count audit. The archive omits the four-dimensional cell records required to reconstruct those paths. One valid single-line frame cannot demonstrate a persistent five-input product.

<a id="birth"></a>
### 4. Does the encounter make a difference?

[Axisymmetric experiments](birth.json) use a prepared rotating pocket (0.62 inside, 0.40 outside), a surrounding shell and two smooth packets. At spatial steps 0.25 and 0.20, the left packet alone also gives rings near times 22 and 23. At the samples near 34, 35, 36 and 41 the joint launch alone has rings among the four matched controls. Sample times differ by at most 0.02 in this comparison. The extra unrotating control is available only on the coarse grid. At 100 none of these runs shows a ring. The sample at 33 on the coarser grid has a one-cell radius and no finer match. The local excess difference includes the response of the environment. This is a finite symmetry-restricted result.

<a id="coats"></a>
### 5. Does reversing an added current reverse the response?

[Two preparations](coats.json) compare a bare core with opposite surrounding currents. In A the initial shifts in the dipole diagnostic μ are +30.29 and −39.38. The shifts in g are both negative. In B the shifts in μ are +29.16 and −59.68 and the shifts in g are +2.73 and −0.99. Only the shifts reverse in B. The initial excess is matched within each triple. Work is higher with the added coat. These are model diagnostics with no external calibration.

Follow-up records for the light B positive-current input and a different heavier input pass to 40 on 160³. Their 128³ cutoffs are 30.88 and 10.32. The respective last common samples are 28 and 8. The global index estimates near 0.94 at 40 are insufficient to locate the coat. No matched late comparison of both current directions with the bare core is available. The moment estimators in the follow-ups differ from the original start diagnostics.

<a id="contrast"></a>
### 6. Can both boundaries see the same interaction?

[Four pairs and four controls](contrast.json) on 200³ last to 44. Right controls are periodic translations of left ones. The isolated preparations have the same integrated work and momentum to rounding. Their excesses are ±45. They differ in spatial orientation and internal motion. The initial mixed pair has excess +2.818131. In a period of 80, separation 43.2 leaves only 36.8 across the other side. The two support radii total 43. Splicing the two half boxes cuts through the supports. This also explains why an estimate on a half box is not automatically an integer belonging to an isolated body. At 44 the two half estimates for the mixed pair are +0.995 and −0.995.

An [independent splice check](planes.json) uses another pair of 128³ profiles with the same step. Add the retained axial plane integrals after changing only the period or the placement. In period 80 the mixed excess is +2.838127 on either arc ordering. With period 96 and separation 43.2 it falls below 0.000001 in magnitude. This checks the mechanism on different profiles. It is not a correction applied to the original trajectory.

In the last fit window, 28–44, the sign contrast is −0.015831 on the left half and +0.043735 on the moving ball of radius 10. The direction pattern required of all four pairs fails in every displayed window for both regions. A universal signed force has not been established. A repeat needs disjoint supports on both periodic arcs and a second resolution.

## Reproduction boundary

Run `python3 -IBS -O v5/diversity/check.py` from the repository root. [The program](check.py) constructs a local example directly, checks the reduced tables, recalculates contrasts, verifies the embedded reader copies and rejects six altered inputs. [Digests](provenance.json) identify upstream snapshots as supplied to this extraction. They cannot reconstruct missing fields. The release manifest covers the included extracts.

This section does not regenerate the 3D fields, the knot assignments, the original detector or the full analytical proofs. The earlier [field replay](../BLIND/survival/flight/README.md) covers a separate single-ring problem. See [computational studies](../encounters/REPLAY.md) for what can be regenerated independently.

Three research questions remain open. Can a five-input product be reproduced and followed for long enough? Does a current shift survive after radiation leaves? Can an interaction distinguish internal states robustly under changes of resolution and measurement boundary?

The [residence test](../environment/EVIDENCE.md) concerns the original four-appearance history R. The later strip comparison E uses a different exterior history.
