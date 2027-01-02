# What returns to a ring?

**5.5.0** · [Two forecasts](RELAY.md) · [Three histories](index.html) · [Evidence and controls](EVIDENCE.md) · [Derivation](../BLIND/recross.md) · [Edition status](../STATUS.md)

Some work passes the near boundary repeatedly. A share of the initial marks travels out, back, out and back again under the specified flow. A translated copy of the initial flow produces an even larger share. **The crossings alone cannot establish that the ring regulates its own supply.**

## Keep the clocks separate

A and B start from a smooth map with different velocity data. Ring detection occurs at 6.4 and 7.2 respectively. The transport audit starts much later. Both grid spacings 0.24 and 0.30 are included.

| Record | Preparation | What is measured |
|---|---|---|
| Original | Unmodified, mark at t = 160 | By t = 200 no return through 11 then 9. By 240 about one quarter of those that exited have returned. Late exits had less time to return. |
| R2 | Restart from 160. Keep the inner 30 and taper to a uniform exterior at 40 | Track for 208 elapsed units. Of **all marks** inside 9 initially, 6.24–6.32% for A and 3.65–3.77% for B return twice via 11. No double return via 14 in this sample. |
| RT | Separate restart from 200. Preserve through 10 and taper to 20 | At elapsed 264 the work inside 24 is 94.69% and 95.57% of the respective initial totals on the finer grid. The ring radii are 7.079 and 6.469. |

Each intervention supplies different data. Adding elapsed times would create a fictitious trajectory. The probes of local work use moving, smoothed boundaries. Sharp levels 9 and 11 apply to marks.

### What follows from the budget?

Split outgoing and incoming relative flux before spatial integration. On the finer A restart the total is 493.287 at entry. The separate near-boundary integrals are 502.721 and 502.699. Interior work changes from 333.341 to 333.32. For any conserved path representation reproducing both one-sided flows, at least 9.43 units of outward crossings are repeats on this grid, subject to quadrature error. The corresponding B totals are 465.124, 375.257 and 369.853. The budget alone forces no such conclusion there. Across both grids and both boundaries the absolute balance residual stays below 0.067. This residual does not bound all discretization errors.

### What depends on tracking?

Use the current divided by work density to assign paths. Sample pitches 0.18 and 0.26 and steps 0.2 and 0.4. Cumulative fractions use the original weight, including any subsequently lost marks. Their ranges describe sensitivity across choices. They are not confidence intervals. The prescribed translated flow has double-return fractions 13.76–14.12% and 6.11–6.42%. It is a kinematic control. No field equation is solved by that translation.

In RT the relative range (maximum minus minimum over mean) of work between 10 and 24 exceeds 5% in both earlier windows 72–112 and 112–152. It falls to 0.49% and 0.30% for A, 0.96% and 0.43% for B, in 184–224 and 224–264 on the finer grid. Two quiet windows give a finite observation, with no measured natural period.

## Reproduce

Run from this directory. The first command needs only Python 3.11 or later. The second requires mpmath. The third uses NumPy for the next encounter.

```sh
python3 -IBS -O check.py
python3 -IB -O replay.py
python3 -IB -O relay.py
```

The check integrates saved fluxes, measures late ranges, checks nested event counts and both triangulations, changes the denominator of a 3D comparison and tests collision signals against numerical controls. It compares the result with the offline viewer and rejects two corrupted event sequences. The second command solves twelve longitudinal examples anew. No command reruns a 3D cube or reintegrates individual marker paths.

- [windows.json](windows.json) stores rows every 0.8. Original columns are time, work inside 10, 18, 21 and 24, radius and height. Both restarts start with elapsed time, total and the four stocks. R2 adds outward and inward rates at 10 and 24, D, minimum cosine and high-frequency diagnostic. RT adds outward and inward rates at 24, radius and height. Separately integrated stocks may differ by up to 0.000001 at the outer edge.
- [paths.json](paths.json) contains cumulative weighted event counts every 4 units. Each row orders exit, return, second exit, second return. The final outer rows use levels 12, 14 and 18 instead of 11. Each record includes marker count and loss fraction.
- [comparisons.json](comparisons.json) holds link lists, stopping diagnostics, tilt records and longitudinal responses. [summary.json](summary.json) is derived. [sources.json](sources.json) gives digests of the full inputs used in reduction. A digest identifies an input but cannot replace its contents.
