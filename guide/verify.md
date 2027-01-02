# 5 · Check one claim, then the whole edition

**5.5.0 · [Transit or capture?](../v5/transit/README.md)** · [Experiment](../v5/transit/index.html) · [Limits](../v5/transit/LIMITS.md). Only the second planar case includes a fresh CPU evolution in this chapter.

**5.5.0 · [What comes back?](../v5/return/README.md)** · [Three histories](../v5/return/index.html) · [Order and response](../v5/selection/README.md) · [Status through study 1105](../v5/STATUS.md). The 3D records are saved measurements. Run `python3 -IBS -O v5/return/check.py` from the repository root. With mpmath installed, `python3 -IB -O v5/return/replay.py` solves twelve longitudinal cases. For the new independent exercise give only the output of `python3 -IBS -O v5/ask.py recross --blind`.

**5.4 · [Which part remembers?](https://zalivar71.github.io/determinantal-s2-sigma-model/v5/memory/)** The contrast depends on the observable. Run `python3 -IBS -O v5/memory/check.py` at the repository root to audit saved trajectories. For an independent derivation use only the output of `python3 -IBS -O v5/ask.py memory --blind`.

From the repository root run `python3 -IBS -O v5/response/check.py` to recompute [five measurements](../v5/response/README.md) from saved traces. [Change the radius](../v5/response/index.html) and compare the signs. The numerical evolution that generated the traces is a separate task.

**Field atlas** · [Explore five families](../v5/diversity/README.md) · [Try one question without the solution](../v5/diversity/question.md) · [Test the measurements](../v5/diversity/check.py)

[Home](../README.md) · [Mathematical collection](../v5/BLIND/README.md) · [What the checks cover](../v5/CHECKING.md)

## With a calculator

Open the [ring measurements](../v5/BLIND/survival/ring.md#full-space-and-axial-restriction). Find **Cube 128³**, spacing 0.375. Use the first and last work readings.

```text
100 × (262.7056 / 261.3339 − 1) = +0.525%   (rounded)
100 × (3.9191 / 4.0709 − 1)    = −3.73%    (rounded)
```

The first number is the percentage change in work inside the moving window. The second is the change in mean radius. Neither gives the fraction of the original material that survived. A window can gain work from its surroundings.

## With Python, no extra packages

[Download and extract the ZIP](https://github.com/zalivar71/determinantal-s2-sigma-model/archive/refs/heads/main.zip) or use Git. For an exact snapshot record the commit you tested. These examples use a terminal at the repository root and Python 3.10 or later.

```sh
git clone https://github.com/zalivar71/determinantal-s2-sigma-model.git
cd determinantal-s2-sigma-model
git rev-parse HEAD
```

If you used the ZIP, just open a terminal in the extracted folder. Read the control samples directly in Python.

```python
import json
from pathlib import Path

data = json.loads(Path("v5/BLIND/survival/profiles.json").read_text())
run = data["series"]["CORE128_CTRL_128"]
if run["first_fail_t"] is not None:
    raise ValueError("Check the first failed step before using the endpoint")
frames = run["frames"]
print(len(frames), frames[-1]["t"])
for key in ("W8_cm", "r_mean"):
    print(key, round(100 * (frames[-1][key] / frames[0][key] - 1), 3))
```

Expect 21 samples through 39.99, then 0.525 and −3.729. The following commands check both illustrations against their sources, test the saved flight records and repeat the three-run comparison of bent loops.

```sh
python3 -IBS -O guide/figures.py
python3 -IBS -O v5/BLIND/survival/flight/check.py
python3 -IBS -O v5/BLIND/survival/flight/geometry.py
```

The [drawing code](figures.py) uses the accepted samples of [profiles.json](../v5/BLIND/survival/profiles.json) and the [analytical pulse](equation.md). Add `--write` to the first command only to regenerate the two SVGs. Open `v5/reader.html` in your local browser to explore other cases.

**Scope of the record.** The stored flags include the decision on the minimum local work density. The per-interval value `seg_w_min` itself is absent from the reduced control record. To check that decision independently one must measure it during a new evolution. [Inspect the guard](../v5/BLIND/survival/flight/evolve.py). The [interactive lab](../lab/README.md) replays recorded values with those limitations.

## Run the field equation

For a short evolution from the supplied initial map you need NumPy in the interpreter used for the run. Isolated mode ignores user packages. To set up an environment outside the repository on macOS or Linux, run

```sh
python3 -m venv ~/s2-venv
. ~/s2-venv/bin/activate
python3 -m pip install numpy
python3 -IB -c "import numpy; print(numpy.__version__)"
```

With the environment active, run

```sh
python3 -IB -O v5/BLIND/survival/flight/run.py smoke
```

This advances two steps on a 40³ grid. The [full procedure](../v5/BLIND/survival/flight/README.md#full-flight) uses different settings and can use CUDA and CuPy. For a blind run, save the new trajectory before consulting the reference. The supplied profile remains an input.

## Audit the distribution

```sh
python3 -IBS -O v5/verify_all.py
python3 -IBS -O verify_all.py --self-test-tamper
```

Require exit status zero. The first command checks the edition and selected calculations. The second verifies the repository inventory, earlier benchmarks, links and rejection of altered copies. Neither proves every theorem or reruns a long GPU trajectory.

If a result differs, [report](../CONTRIBUTING.md) the commit, command, environment, case, first differing time and quantity, expected and actual readings, and the first failed tolerance. A changed stopping time is itself a discrepancy.

## Release checks

From the repository root, use `python3 -IBS -O v5/environment/measure.py` for the edges and window comparisons. Use `python3 -IBS -O v5/encounters/replay.py 916 917` to recompute two small examples. Neither command starts a 3D solve. The separate v5 verification includes the first command.
