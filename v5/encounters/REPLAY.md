# Reproduce this chapter

**5.5.0** · [Run the new laboratory](../reproduction/README.md). The short experiments and optional independent FP64 attempts are separate from the archive audit below.

The [field atlas checks](../diversity/README.md) are included in the edition audit. Use the optional numerical replay below for all 381 studies from 725 to 1105.

[Results](README.md) · [Reasoning](DERIVATION.md) · [Study index](INDEX.md)

From the repository root, run the integrity and diagnostic audit using Python 3.10 or later.

```sh
python3 -IBS -O v5/verify_all.py
python3 -IBS -O v5/encounters/check.py
```

The second command prints the measurements in this chapter. The first includes it, checks the file inventory and runs the previous edition checks. The repository-level `verify_all.py` covers the repository manifest and historical material. Run both levels. The [exercise](question.md) may be copied alone to a reader before opening any output. Record an independent derivation first.

## Compute again

The following commands require NumPy, SciPy, mpmath and SymPy. The tested set was Python 3.13.0 with versions 2.3.5, 1.18.0, 1.3.0 and 1.14.0 respectively. Use a disposable environment. Isolated mode ignores user site packages.

```sh
python3 -IB -O v5/encounters/replay.py 756 758 767
python3 -IB -O v5/encounters/replay.py --all
```

Each case computes and encodes a fresh output in a separate process, then compares it byte for byte with the numerical reference. Even benign differences in arithmetic or serialization can fail this strict test. Compare the first differing quantity before interpreting a mismatch. The Python modules are portable extracts with direct file-writing entry points removed and executable guards replacing optimization-sensitive assertions. Studies 774 and 776 use the shared geometry module. Study 777 also reads 776, and 797 reads 796. Use the complete ordered replay to check the referenced outputs first. Study 754 uses `bounds.py`. Study 763 also reads the archived 762 output. Replay 762 first. The [index](studies/index.json) records original program, reference and study manifest digests. The assembled files have their own digests. These programs evaluate examples and consistency checks. They do not prove existence, uniqueness or asymptotic error estimates by themselves.

## Audit a saved volume history

The files `O2-*.json` through `O4-*.json`, `compact-*.json`, `medium-*.json` and `depth-240.json` preserve selected fields of the diagnostic rows, including edge bounds, two contour extractions, decimated vertex paths where stored and totals ordered W, Px, Py, Pz, Q₃ followed by an auxiliary reading. The exterior change uses the raw run only for geometry. `reference-*.json` and `control-*.json` are the upper-pair controls for standard and close O4. [Source digests](origins.json) refer to the unmodified measurement files before selection. Keep the distinction between identifying an input by hash and possessing that input.

1. For the meeting runs the periodic side is 80 for O2 and 96 otherwise. Mesh steps are 0.4 and 1/3, with time steps 0.064 and 0.05333… . The sequential trial has only the coarse step. The field evolution used FP32 on Metal and contour analysis used FP64. Reject the first interval with D below 0.05, edge angle above 45°, unit or tangent error at least 0.00002, or relative work drift above 0.005. A geometry record every 0.64 cannot test every intermediate topology.
2. Require two cuts agreeing on pole count and sign, zero period vectors and no ambiguity or nearby-target substitution. Reject lengths below eight grid steps. Radius is the square root of the norm of the stored vector area divided by π. For one forward line require centre distance below 1, relative length and radius differences below 10%, and area cosine above 0.95 across grids.
3. For the two-parent test compare the upper loop with a separate run and the lower with its half-turn about z. Require unique assignment with centre, length and cosine bounds and disjointness after subtracting both arc guards. Each guard bounds distance to the nearest saved vertex by half the longest chord plus half the aggregate arc deficit and rounding allowance. Require five consecutive common parent matches before three matching single-line readings. This gate applies to the two O4 preparations with controls. The deeper trial uses archived assignments for ABC and D and counts consecutive matches again.
4. For O2 the input centres are at x = ±9, with axial component 35/37 and inward transverse component 12/37 at speed 0.56. O3 adds a ring at y = 24 with direction (0,−3,4)/5. O4 uses two copies of the pair at y = ±15, tilted toward one another by sine 20/29. Close O4 uses ±10 and sine 20/101. For the changed exterior see the [comparison](README.md). The reference speed 0.56 is an input.
5. `pulse29.json` contains signed-probe summaries. `placement.json` retains the smaller spot trials, including rotations, both grids, amplitudes and receiver radii. `release29.json` contains the two first-moment readings and line contrasts per condition. The audit checks signs and the grid veto, using these as measurements. `kick.json` supplies the separate short response series. `line-link.json` records direct linking estimates. `linked-*.json` contain the integral series. `limits.json` includes earlier starts and failed intervals. Neither tracking nor the Whitehead integral is recomputed from full maps here.

The full initial profiles, 3D space-time maps, GPU implementations and all intermediate stage arrays for these new runs are outside this archive. There is no independent replication of these histories from initial data here. An earlier [single-ring evolution](../BLIND/survival/flight/README.md) has a different scope. The viewer connects recorded vertices and omits failed samples. It does not simulate between frames or identify a line by colour.

The [digest index](studies/index.json) separates the original source hashes in source from the standalone scripts in portable. The historical source keys label their corresponding examples. The portable files omit original export routines. In 918 the two source modules are combined. Reference is the required output digest. The edition audit verifies portable files and reference bytes. Regenerating the numbers is a separate command.
