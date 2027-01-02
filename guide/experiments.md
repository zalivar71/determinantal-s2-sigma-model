# 2 · What travels, and what lasts?

**5.5.0 · [What comes back?](../v5/return/README.md)** · [Three histories](../v5/return/index.html) · [Order and response](../v5/selection/README.md) · [Status through study 1105](../v5/STATUS.md). The 3D records are saved measurements.

**5.4 · [Which part remembers?](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/memory/)** The contrast depends on the observable. Run `python3 -IBS -O v5/memory/check.py` at the repository root to audit saved trajectories. For an independent derivation use only the output of `python3 -IBS -O v5/ask.py memory --blind`.

**Field atlas** · [Explore five families](../v5/diversity/README.md) · [Try one question without the solution](../v5/diversity/question.md) · [Test the measurements](../v5/diversity/check.py)

[New experiment](../v5/encounters/README.md) · [Inspect two grids offline](../v5/encounters/viewer.html). Follow the forward line and compare the work that stays near it.

[Home](../README.md) · [Previous · Arrows](README.md) · [Next · Equation](equation.md)

## Follow the ring

Imagine tracking a storm. You can measure the path of its centre, the size of the storm and the energy in a region moving with it. These measurements can change independently. We use a similar distinction here.

![Twenty-one ring measurements. The centre moves along z. Work inside the moving window finishes slightly higher while the mean radius decreases.](flight.svg)

**Numerical observation.** The field outside the prepared ring turns at rate 0.60. After release the field evolves freely in a periodic cube. The simulation samples 128 positions on each of three axes. Times and lengths below use the units of the model.

| Measurement | Start | Time 39.99 |
|---|---:|---:|
| Centre along the direction of travel | 0 | 22.84545 |
| Mean radius | 4.0709 | 3.9191 |
| Work in the moving window | 261.3339 | 262.7056 |

**How to read the drawing.** Each ellipse represents a circle viewed at an angle. Its position and size use the recorded centre and mean radius. Only those two measurements determine its geometry. A deformed ring can give the same drawing. The animation steps through 21 samples once. The full trail and both plots remain visible with motion disabled.

- **Work** measures the field relative to the rotating surroundings, accounting for the internal rotation. [Exact definition](../v5/BLIND/survival/ring.md#quantities-and-preparation).
- **Window** means a moving ball with a soft edge. Everything within 7.2 units counts fully. The weight falls to zero by 8.8. Work can cross this edge.
- **Mean radius** gives more weight to points where the arrow points strongly north. The exact north-pole line is a separate measurement.

In this periodic box a conservative estimate of protection against a returning axial copy ends near time 13.91. Beyond that point independence from copies is unproved. [Check the assumptions](../v5/BLIND/survival/ring.md#full-space-and-axial-restriction).

The moving window finishes within one percent of its starting reading, yet the radius falls by 3.73%. Could a passing wave give a similar result? In [another experiment](../v5/BLIND/survival/windows.md) the window holding 88.35% of its initial work had lost the detected line. A window holding 52.07% still contained a line. One number cannot settle survival.

[Recalculate the percentages](verify.md) · [Inspect the control, deformation and noise runs](../v5/PASSPORT.md)

## When two rings meet

**Numerical observation.** In a separate experiment the researchers aimed two prepared rings partly toward each other. Three runs used two grid spacings and two box sizes.

| Model time | What the three runs agree on |
|---|---|
| Through 12.80 | Two lines |
| 13.44 | Only 120³ resolves two lines. Both other counts are uncertain. |
| 14.08–17.28 | One bent loop at six shared samples |
| 17.92 | All three reach a numerical safety limit |

The [stage codes](../v5/BLIND/survival/flight/geometry.json) explain the uncertainty at 13.44. The [interactive lab](../lab/README.md) shows all three rows side by side. The last row means the calculation can no longer resolve the outcome reliably. We cannot infer a breakup at 17.92 or claim a permanently bound state. [Read the measurements and the stopping rule](../v5/BLIND/survival/flight/README.md#varying-the-exterior-and-releasing-two-tilted-inputs).

## Could a field pattern behave like a body?

**Hypothesis.** A pattern might carry work, resist a small push and recover its shape in a particular environment. A convincing test would measure these properties on the same freely evolving preparation, check incoming and outgoing work, increase the volume and refine the grid. A repeated signal from a periodic copy could otherwise imitate recovery.

**Open question.** Can we also obtain that preparation from independent incoming waves? The long flight under enforced axial symmetry, the full 3D flight and the two-ring encounter answer different questions. [See which requirements hold together](../v5/JOINT.md).

**[Next · Derive the travelling wave from the action →](equation.md)**
