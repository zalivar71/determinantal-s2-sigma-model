# What did the reader actually repeat?

**5.5.0 · [Transit or capture?](transit/README.md)** · [Experiment](transit/index.html) · [Limits](transit/LIMITS.md). Only the second planar case includes a fresh CPU evolution in this chapter.

**5.5.0 · [What comes back?](return/README.md)** · [Three histories](return/index.html) · [Order and response](selection/README.md) · [Status through study 1105](STATUS.md). The 3D records are saved measurements. Run `python3 -IBS -O v5/return/check.py` from the repository root. With mpmath installed, `python3 -IB -O v5/return/replay.py` solves twelve longitudinal cases. For the new independent exercise give only the output of `python3 -IBS -O v5/ask.py recross --blind`.

[Earlier regional tests](memory/index.html) · [Derive the contrast](BLIND/memory.md) · [Second grid](selection/README.md)

**From the repository root** run `python3 -IBS -O v5/response/check.py` to check five reductions on archived traces. No new long field evolution runs. [Explore](response/index.html) · [Methods and controls](response/README.md)

**5.5.0** · [Coverage through 1105](STATUS.md) · [Ten topic reviews](HISTORY.md) · [Independent questions](ASK.md) · [Passports](lineage/README.md)

**5.5.0** · [Explore the family tree](lineage/index.html) · [Read the 25 passports](lineage/README.md) · [How the evidence was checked](lineage/METHOD.md)

**5.2.0.** [New laboratory](reproduction/README.md). R2 covers regenerated matched inputs on both historical meshes, the trial integral and the eight-trace comparison. R3 covers only the short fields actually advanced here. Long O4 and matched histories remain R2 as archived measurements. The table below describes evidence levels, not a score for the whole edition.

**5.1 · Diversity and internal structure.** [New evidence](diversity/README.md) · [Independent task](diversity/question.md) · [Verification scope](diversity/README.md#contrast). The historical inventory below keeps its original scope.

**5.1 supplement.** [Replay guide](encounters/REPLAY.md). The new studies and computations on exported diagnostic rows reach R2. Field evolution for these new volume runs remains external. The original catalogue below retains its own counts.

Assign a level to a specific operation and record the command, inputs, runtime, grid, interval, first failed guard and comparison rule. An available recipe and a completed run are separate facts. The level measures what can be repeated. It says nothing about truth of a theorem or physical identification.

| Level | Evidence needed for a run |
|---|---|
| R0 | Read the claim and identify the assumptions. Record any proof audit separately. |
| R1 | Check the supplied record against a manifest or specified format. |
| R2 | Recompute a measured quantity, a formula or a reduced problem from specified inputs. |
| R3 | Evolve the field anew from a supplied initial state. Give the actual mesh and interval. |
| R4 | Derive the preparation and regenerate the claimed evolution and diagnostics from the declared foundation. Account for all additional choices. |
| R5 | Reproduce the same result independently by another method and compare errors. Name the underlying R0–R4 scope. |

## Selected calculations

Run from the directory containing [ask.py](ask.py). [The register](reproduction.json) indexes every mathematical section and the ring example. It gives the scope of each available command. All section files receive an R1 integrity check. For 16 sections the register also specifies an R2 calculation, including all eight sections classified as numerical. The remaining entries have a reading task and file check only in this register. This is a conservative index. Analytical proofs require argument-by-argument review even when the arithmetic passes.

| Target | Level and inputs | What remains to check |
|---|---|---|
| Entire worked archive | R1 manifest step in [verify_all.py](BLIND/verify_all.py) | The same command also performs separate numerical checks. The manifest alone establishes file identity. |
| §0.2 and §2.5 | R2 [tangent data](BLIND/base/test_algebra.py) and [rational substitutions](BLIND/base/profile_check.py) | Check the general identities and domains by hand. |
| §3.1, §6.5 and §9.2 | R2 [fresh auxiliary calculations](BLIND/base/derive.py) with [refinement tests](BLIND/base/test.py) | In §9.2 the focusing cubic envelope and one-level rule are additional inputs. The spatial Zakharov–Shabat system is integrated for a fixed profile. Neither the time evolution of the cubic equation nor a full 3D field is computed here. |
| §6.7 and §10.7 | R2 [survey](BLIND/survey.py) using cuts and observations | The saved series cannot provide the omitted fields. |
| Four window comparisons | R2 [window counts](BLIND/survival/windows.py) using [recorded samples](BLIND/survival/windows.json) | A change of measurement window is separate from loss of a line. |
| Oblique encounter | R2 [three grids](BLIND/survival/flight/geometry.py) | Only the middle grid resolves two lines at 13.44. The later cutoff does not establish decay. |
| Ring in the reader | R2 [profile comparison](BLIND/survival/flight/check.py) from sampled frames | The stored admission flags omit the interval minimum `seg_w_min`. |
| Short release | R3 [two steps](BLIND/survival/flight/run.py) on 40³ to 0.02 with NumPy | A different taper and mesh prevent extrapolation to 39.99. |
| Control flight | R3 [128³ recipe](BLIND/survival/flight/README.md) to 39.99, available separately | This release does not claim a new full flight. The supplied meridional map and the rotating exterior are inputs. |
| Separate 64³ crossing | R3 [source and launch instructions](BLIND/limits/README.md), NumPy and C++17 | A separate experiment. It cannot fill the missing initial history of the 128³ profile. |

## A reproducible report for the ring

```sh
python3 -IBS -O ask.py ring
python3 -IBS -O BLIND/survival/flight/check.py
python3 -IB -O BLIND/survival/flight/run.py smoke
```

To repeat the long run, follow [the full recipe](BLIND/survival/flight/README.md) with a new output directory outside this tree. The driver reads the reference series only in the optional comparison after writing the trajectory. Save the independently computed trace first. Report the first inadmissible step even if later frames look smooth.

**R4 and R5 remain open for the full origin-to-flight claim.** First supply an independently reproducible construction of the initial map and the exterior. Then test the same trajectory, flux and resolution guards by a second method. Recomputing a ratio from the same stored endpoints does not establish either step.
