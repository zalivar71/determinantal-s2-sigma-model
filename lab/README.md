# S² field laboratory

**5.5.0 · [What comes back?](../v5/return/README.md)** · [Three histories](../v5/return/index.html) · [Order and response](../v5/selection/README.md) · [Status through study 1105](../v5/STATUS.md). The 3D records are saved measurements.

**5.4 · [Which part remembers?](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/memory/)** The contrast depends on the observable. Run `python3 -IBS -O v5/memory/check.py` at the repository root to audit saved trajectories. For an independent derivation use only the output of `python3 -IBS -O v5/ask.py memory --blind`.

[Explore the atlas](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/diversity/) · [Open the lab](https://zalivar71.github.io/determinantal-s2-sigma-model/) · [Download the standalone HTML](https://github.com/zalivar71/determinantal-s2-sigma-model/raw/refs/heads/main/lab/index.html) · [Introduction](../guide/README.md) · [Research edition](../v5/README.md)

Open the lab in a browser with JavaScript enabled. To work offline, save `index.html` and open the saved file. If GitHub shows the source, use **Download raw file** on [the file page](index.html). Playback runs locally without an account or installation. The reference links open the public source files online.

## Try changing just one thing

1. **Wave.** Change the amplitude. The white column marks a fixed site. Compare when the tilt reaches its maximum. The page evaluates [an exact planar solution](../guide/equation.md) directly.
2. **Ring.** Move the time slider to the end and switch between three initial conditions. Which changes more, the work inside the moving window or the mean radius? The drawing uses circles to summarize [the recorded centre and radius](../v5/BLIND/survival/ring.md), so it cannot show surface texture or deformation.
3. **Pair.** At time 80 compare radii 8 and 14. The right ring lies outside one window and inside the other. The [axial calculation](../v5/BLIND/survival/flight/README.md#a-pair-beyond-the-earlier-reversal-interval) supplies both readings. The data do not establish formation in unrestricted 3D.
4. **Encounter.** Stop at 13.44 and compare the rows. The [recorded stage codes](../v5/BLIND/survival/flight/geometry.json) show an uncertain count on two grids. All three agree on one loop for six samples from 14.08 through 17.28. The numerical cutoff at 17.92 leaves the later outcome open.

The last three experiments replay observations. Selecting an input chooses a recorded run. Playback speed is for reading. A missing measurement is shown as a dash and exported as an empty cell. The curves between plotted data points are visual guides. You can step through samples using the arrow buttons or the slider.

## Reproduce the display

From the repository root, with Python 3.10 or later, run

```sh
python3 -IBS -O lab/build.py
```

This checks admission rules and data reductions, rebuilds the page in memory and compares the bytes. To regenerate it after a change, run the same command with `--write`. [The builder](build.py) inserts measurements into [the template](template.html). To run a new field evolution see [the solver](../v5/BLIND/survival/flight/README.md).

GitHub Pages serves a copy of the verified `lab/index.html` from the root of the `gh-pages` branch. Changes to `main` do not update this copy automatically. After publishing a new copy, compare the live page with your verified checkout from the repository root.

```sh
curl -fsSL https://zalivar71.github.io/determinantal-s2-sigma-model/ | cmp lab/index.html -
```

An exit status of zero means the files match byte for byte. The same test applies to the six HTML files under v5 on Pages. Preserve the paths when copying them. The hosted pages link to the tagged sources for text and data. Local copies keep their relative links.

## CSV columns

- **Wave** exports time and the angle in radians at the white column. The filename identifies the peak angle in tenths of a radian.
- **Ring** exports time, unwrapped axial position, mean radius, two moving-window work measurements and axial width. The filename is the case key.
- **Pair** exports time, radius and position for each resolved line, and positive-side excess work over the empty control for all three radii from time 44.
- **Encounter** exports time, count code, loop length and available determinant reading for each grid. NN means two, N means one, ? means uncertain and stop marks the first failed guard. Length is available only in the common six-sample interval.
