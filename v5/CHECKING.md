# How to audit S²

**5.1 · Diversity and internal structure.** [New evidence](diversity/README.md) · [Independent task](diversity/question.md) · [Verification scope](diversity/README.md#contrast). The historical inventory below keeps its original scope.

Choose one question and record its assumptions before comparing numbers. A known answer can be a final check. Keep it out of the premises.

1. For a fresh attempt, send only one [standalone problem](ASK.md). For reconstruction, begin with a single section via `python3 -IBS -O ask.py 2.5`. The [worked input](BLIND/base/CORE.md), [graph](BLIND/paths.json) and [derivation](BLIND/DERIVE.md) contain answers. Use [the evidence register](REPRODUCIBILITY.md) to identify what the selected check can establish.
2. Report the first implication that cannot be reconstructed. Name the missing premise, boundary term, estimate or data. Distinguish an algebraic identity, an existence theorem, a finite numerical test and a conjecture. Preserve sign, units, domain and clock. A winding, a count of turns and an action integral are different quantities.
3. For a physical question use [routes.json](routes.json) after the derivation. Its scope is the boundary of the linked mathematical step. The physical answer may require more. Match the definition of the measured observable and check the same solution against all prerequisites in [joint.json](joint.json). An OPEN result is an acceptable answer.
4. To challenge a result give the edition, section, inputs, a reproducible calculation, the earliest disagreement and an alternative explanation if one is available. Report negative controls and unresolved error separately.

## Test the cell

The standard verifier includes [radial integration](BLIND/circulation/turn.py), [independent quadrature of the connected cell](BLIND/circulation/cell.py) and [wave controls](BLIND/circulation/observer.py). Run `python3 -IB -O BLIND/circulation/repeat.py` with NumPy and SciPy to regenerate seven sets of records. For the smooth strips run `python3 -IBS -O BLIND/circulation/strips.py` with C++17. See the [recipe and boundaries](BLIND/circulation/README.md) and the [interactive profile](CELL.html). The stress test and neighbour probe refer to related but distinct limits.

## Start with a claim you could overturn

From the full reader root, run `python3 -IBS -O check_programme.py` to check the sixteen routes into the graph. Use `python3 -IBS -O BLIND/limits/check.py` to recompute the two degrees, sign conventions and boundary changes. Rebuild the examples in 628–643 with `python3 -IB -O BLIND/limits/repeat.py` and NumPy. For a fresh 64³ release run `python3 -IB -O BLIND/limits/evolve.py` with NumPy and C++17. See the [limits and larger grids](BLIND/limits/README.md). These optional runs operate locally. The standard verifier does not compile code.

For an attempt without answers, isolate the chosen task before opening this reader. Write down any additional premises and predicted outputs before viewing the supplied records. The package permits reconstruction with known answers. Isolation does not establish that a previous investigator worked without access to the targets. A full theorem audit still requires checking the estimates and their domains separately.

## Check the returns and the resolution cutoff

Run `python3 -IBS -O BLIND/feedback/read.py` for the reduced records and `python3 -IB -O BLIND/feedback/repeat.py` with NumPy for 623–627. The latter computes in five isolated working directories before comparison. The [scope](BLIND/feedback/README.md) details the initial failed tolerance in 626 and the excluded late pulse. All five programs test calculations. None verifies an existence proof automatically. The periodic and meridional histories require original fields for a new evolution.

## Try this without a fitted parameter

Begin at [step 6.10](BLIND/06-rings.md#s6.10). Predict what a pure contour count would imply about the amount of work. Independently compute the fractional change of the first column of the radius-six window. Perturb one winding or replace the support radius. Explain why the two tests respond differently. Then compare with [the record](RINGS.md).

## Levels of verification

|Level|Command from the root of this edition|Scope|
|---|---|---|
|Portable|`python3 -IBS -O verify_all.py`|Integrity, local links, dependencies, selected identities and record checks. No external lookup.|
|From formulas|`cd BLIND && python3 -IBS -O from_root.py`|Directional predictions from the derived representation, without stored output.|
|Independent of reference tables at generation|`cd BLIND && python3 -IB -O rebuild/rebuild.py --isolated`|Generate the nineteen examples 604–622 and nine directional tests before reading targets. Requires NumPy and SciPy.|
|Perturb inputs|`cd BLIND && python3 -IB -O rebuild/rebuild.py`|Check the nineteen comparisons and their negative controls.|
|One launch family|`cd BLIND/axis && python3 -IB -O isolated.py`|Six fresh histories, C++17 and scientific Python. See [settings](BLIND/axis/README.md).|
|New motion families|`cd BLIND/motion && python3 -IB -O regenerate.py recross` and separately `python3 -IB -O regenerate.py oscillation` from that directory|Optional large solves. See [resource notes](BLIND/motion/README.md). The default check uses saved measurements.|

Each row starts in the root. The optional solvers may require substantial memory, disk and time. Inspect source and prerequisites before running them. Generating results with the same implementation tests reproducibility. Independent implementation remains a stronger test.

## External originals

For a separately obtained original file run `python3 -IBS -O verify_all.py --legacy 01 /path/to/original.md` with the appropriate two-digit ID. To check a matching set of original files run `python3 -IBS -O verify_all.py --source XL /path/to/directory`. Neither command executes third-party code. The external files are optional and their scope is recorded in [the history](HISTORY.md).

## What a successful check leaves open

The reader contains indexed excerpts and measurements. It does not contain every raw field, every external dataset or a formal proof of each text. The graph records dependencies and contrasts. The graph and the number of passed tests are not measures of empirical agreement. An archive hash detects changes relative to a trusted copy of the manifest. It cannot authenticate the author.

## Study 651 through 691

Read the [procedures and scope](BLIND/survival/README.md). The default verifier remeasures the summaries. The first 41 tables belong to this group. The command below includes them. Grid evolution and full analytic proof checking are outside these tests.

## Studies 692 through 724 and the ring

The [reader record](PASSPORT.md) separates axial and unrestricted calculations. From this directory use `python3 -IBS -O BLIND/survival/profile.py` to reduce the supplied measurements. The default verifier also runs this check. Use `python3 -IB -O BLIND/survival/repeat.py` with NumPy, SciPy and SymPy to recompute the 74 principal tables for 651–724. Earlier failed controls are retained as separate records. The optional table command checks results against the final main tables. Neither command repeats the large field integrations.

## Starting the field instead of replaying the measurements

For the three-dimensional ring, the [driver](BLIND/survival/flight/README.md) builds the data from a supplied profile and evolves the field. The short smoke run checks the numerical path on a smaller grid. Full integrations are optional and expensive. The standard verification command checks stored trajectories and the arithmetic of the comparison. The profile optimization and the choice of exterior remain inputs.

## Release checks

From the repository root, use `python3 -IBS -O v5/environment/measure.py` for the edges and window comparisons. Use `python3 -IBS -O v5/encounters/replay.py 916 917` to recompute two small examples. Neither command starts a 3D solve. The separate v5 verification includes the first command.
