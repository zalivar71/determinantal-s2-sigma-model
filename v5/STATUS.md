# S² · What changed and where to test it

**New test.** At radius 12 the reflected interior reverses the prepared differential response with 0.6806% relative trace error. In the separate smooth start a cut at 14 passes 12/12 mixed tests and 0/12 direct tests. Doubling the transition width reduces the first count to 5/12. [Explore](response/index.html) · [Methods and controls](response/README.md)

**Three open tests.** The fifth input joins in two resolved histories, but reversing it loses numerical validity at the transition. A second ring appearance depends on the earlier surroundings. The same work has yet to be tracked continuously. An early sign effect in extended columns still requires a matched test with two surviving compact outputs. [See the numerical comparison](environment/EVIDENCE.md) · [Recompute studies 725–946](encounters/INDEX.md).

**5.3.0 · Matter and its environment** · [Status through study 946](environment/EVIDENCE.md) · [Compare the records](environment/index.html) · [Independent question 19](ASK.md)

**How much stayed?** For R, under the causal transport assumptions, at least 54.33% of the work stays inside a moving radius of 28 throughout times 24–144. At radius 48 the bound is 51.74% throughout 0–288. At radius 14 the full interval 0–288 remains uncertified. [Recompute the bound](environment/EVIDENCE.md).

**5.3.0 · 31 December 2026 · through study 946.** One unit field, zero regulator, specified flat spacetime. The exterior and preparation are inputs. A named topic is a question about a candidate. No physical species has been identified.

[Start simply](README.md) · [Family tree](lineage/index.html) · [Passport audit](lineage/METHOD.md) · [Field experiments](reproduction/README.md) · [Independent attempts](ASK.md)

### Choose one route

Read the review for the physical question. For the mathematics alone start with a short volume or [its longer reading](BLIND/books/README.md). For an independent attempt select the question first. The answer collection discloses results. The historical texts at the bottom of the reviews and the root docs retain their original scope, terminology and DOI. Use the dated section at the top of each review for the current assessment.

| Series | Current review | Mathematical reading | Record | Open test | Change |
|---|---|---|---|---|---|
| 00 | [The field and its measurable state](docs/BLIND_00_DETERMINANTAL_S2_MODEL.md) | [00-field.md](BLIND/00-field.md) | [R](lineage/index.html#R) | [P01](OPEN_PROBLEMS.md#P01) | New comparison |
| 01 | [Proton and neutron](docs/BLIND_01_PROTON.md) | [07-hopf.md](BLIND/07-hopf.md) | [W](lineage/index.html#W) | [P05](OPEN_PROBLEMS.md#P05) | New control |
| 02 | [Neutrino candidates](docs/BLIND_02_NEUTRINO.md) | [02-waves.md](BLIND/02-waves.md) | [S](lineage/index.html#S) | [P07](OPEN_PROBLEMS.md#P07) | No identification |
| 03 | [Nuclear binding](docs/BLIND_03_NUCLEAR_BINDING.md) | [08-assemblies.md](BLIND/08-assemblies.md) | [J](lineage/index.html#J) | [P10](OPEN_PROBLEMS.md#P10) | New negative control |
| 04 | [Light and charge](docs/BLIND_04_LIGHT_AND_CHARGE.md) | [04-layers.md](BLIND/04-layers.md) | [M](lineage/index.html#M) | [P08](OPEN_PROBLEMS.md#P08) | New transport test |
| 05 | [Spin and quantum phase](docs/BLIND_05_SPIN_AND_QUANTUM_PHASE.md) | [06-rings.md](BLIND/06-rings.md) | [B](lineage/index.html#B) | [P11](OPEN_PROBLEMS.md#P11) | New constraint |
| 06 | [Gravity and optical geometry](docs/BLIND_06_GRAVITY_AND_OPTICAL_GEOMETRY.md) | [02-waves.md](BLIND/02-waves.md) | [S](lineage/index.html#S) | [P13](OPEN_PROBLEMS.md#P13) | New negative control |
| 07 | [Late cosmology and optical clocks](docs/BLIND_07_LATE_COSMOLOGY.md) | [01-medium.md](BLIND/01-medium.md) | [M](lineage/index.html#M) | [P15](OPEN_PROBLEMS.md#P15) | Scope unchanged |
| 08 | [Electron and positron](docs/BLIND_08_ELECTRON.md) | [07-hopf.md](BLIND/07-hopf.md) | [W](lineage/index.html#W) | [P06](OPEN_PROBLEMS.md#P06) | New discrimination |
| 09 | [Structural laws](docs/BLIND_09_UNIQUE_L_ALPHA_STRUCTURAL_LAWS.md) | [10-tests.md](BLIND/10-tests.md) | [F](lineage/index.html#F) | [P03](OPEN_PROBLEMS.md#P03) | New mathematical tests |

### A joint test for unequal carriers

The [atomic-scale question](OPEN_PROBLEMS.md#P09) depends on the [two-carrier test](BLIND/08-assemblies.md), the [source law](OPEN_PROBLEMS.md#P08) and the [action scale](OPEN_PROBLEMS.md#P11). No bound-state spectrum is supplied. Compute the threshold before looking up a target line. Use the same exterior, normalization and preparation throughout.

### Previous checks through 871

[The four new records](lineage/METHOD.md) separate an initial sign, exchange across a sphere, a change of viewing window and an effect of periodic boundaries. Begin with [the sign test](lineage/prepare.py). It has a constructive answer. Whether the sign persists after free release is a separate open problem.

[Studies 853–871](encounters/INDEX.md) distinguish angular travel from angular momentum. They also show why fitted boundaries, time selection and the grouping of inputs matter. The replay checks small examples. It does not certify continuum arguments.

### What the comparisons support

* **O5.** First failures occur at 42.24 and 41.60. Last common sample 40.96. Neither a reproducible fifth capture nor a capacity bound follows.
* **Layer.** The sign of a total can change with the exterior variation while the inner signs agree. A moving aperture exchanges axial excess, with a sign change on two box sizes. One spatial spacing and two time steps cannot establish long-lived retention after isolation.
* **Interaction.** Differing motion at equal initial mechanical readings is established for specific weak families. In 851 the receiver spreads. In 852 an internally generated phase contributes to the response. The conclusion does not extend to an arbitrary pair of persistent objects.
* **Observations.** All [seven joint goals](JOINT.md) remain open. The [33 benchmarks](BENCHMARKS.md) retain their inputs. No new observational fit or scale assignment is included.

### Numerical scope

Run from the v5 directory with the [specified dependencies](encounters/REPLAY.md). The first two commands use the standard library. The last compares 147 small numerical examples. The [historical matrix](JOINT.md) keeps the 39 earlier intersections separate. The new notes and three new exercises are outside its counts. Long field evolutions are reduced records.

~~~sh
python3 -IBS -O verify_all.py
python3 -IBS -O lineage/check.py
python3 -IB -O encounters/replay.py --all
~~~

[Edition register](edition.json) · [Coverage checks](check_edition.py) · [Source examples](encounters/INDEX.md) · [Earlier versions](HISTORY.md)

**Additional controls.** In 16 extended-source histories with alternating background momentum, the early signs persist with zero initial offset. A shared-position endpoint weakens the outermost E comparison. [Follow-up and cutoffs](environment/EVIDENCE.md).
