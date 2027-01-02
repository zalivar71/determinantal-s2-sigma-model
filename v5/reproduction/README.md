# Reproduction laboratory · 5.5.0

**5.5.0 · [Transit or capture?](../transit/README.md)** · [Experiment](../transit/index.html) · [Limits](../transit/LIMITS.md). Only the second planar case includes a fresh CPU evolution in this chapter.

**5.5.0 · [What comes back?](../return/README.md)** · [Three histories](../return/index.html) · [Order and response](../selection/README.md) · [Status through study 1105](../STATUS.md). The 3D records are saved measurements.

**5.4 · [Region transfers](../memory/README.md)** · [Viewer](../memory/index.html). Use `python3 -IBS -O v5/memory/check.py` from the repository root to reproduce the measurements from saved records. This does not repeat the field evolution.

**Earlier measurements** · [Compare E and O5](../environment/index.html) · [Limits and replay](../environment/EVIDENCE.md) · [Current status](../STATUS.md)

**5.5.0** · [Explore the family tree](../lineage/index.html) · [Read the 25 passports](../lineage/README.md) · [How the evidence was checked](../lineage/METHOD.md)

[Edition](../README.md) · [Evidence and limits](EVIDENCE.md) · [Reproduction levels](../REPRODUCIBILITY.md) · [Executable](../reproduce.py)

**Can two arrows at every site agree in direction, work and axial density and still start moving in different ways?** The clearest experiment is `matched`. It builds one map twice with different conjugate momenta. Start with the [independent question](../diversity/question.md) if you want to work out the construction before seeing the results.

## First ten minutes

Use Python 3.10 or later. From the repository root, choose a new output directory outside this tree for every command. There are no downloads in the programs. NumPy and SciPy are required for new fields. The standard library suffices for the archive audit.

```sh
python3 -IBS -O reproduce.py audit
python3 -m venv ../s2-env
../s2-env/bin/python -m pip install numpy scipy
../s2-env/bin/python -IB -O reproduce.py wave --out ../wave
../s2-env/bin/python -IB -O reproduce.py matched --out ../first
../s2-env/bin/python -IB -O reproduce.py matched --branch down --out ../second
```

Use the environment interpreter for the remaining numerical commands. The first test audits existing numbers. The wave test starts from an exact solution. Both matched commands compute both initial momenta, then advance only the selected branch. Inspect `preparation.json`, `result.json`, the saved arrays and the images. A guard refusal is a result. Report it with the first failed step. Do not silently drop it or raise the threshold.

| Command after `python3 -IB -O reproduce.py` | What runs | Scope |
|---|---|---|
| `wave` | Exact null wave, 16 and 32 points along x, three identical cells in each transverse direction | Fresh solution test at t = 0.04 |
| `ring` | Interpolate the [supplied meridian](../BLIND/survival/flight/start.json), invert the prescribed velocity for Π and step | 40³, short flight |
| `linked-pair` | Compact Hopf map with an imposed initial momentum | 40³, link control |
| `trefoil` | Algebraic knot as a polar line | 56³, single-line control |
| `matched` | Matched densities with one of two local velocities | 60³, shortened side 30 |
| `collision-o4` | Four tilted rings in one cube | 64³, compact initial geometry only |
| `split` | Two independent quadrature orders on one trial map | Numerical comparison with intervals |
| `atlas` | Recheck two archives, copy a navigable offline edition | Diagnostic reductions and existing drawings |
| `audit` | Match stored preparation hashes, test inequalities and recompute slopes | No time integration |

### What the short runs look like

Initial excess work integrated along z. Each image has its own logarithmic scale. A bright region need not be a polar line. The pictures are produced directly by [engine.py](engine.py).

| One ring | Linked preimages | Algebraic knot |
|---|---|---|
| ![Ring](ring.png) | ![Linked](linked-pair.png) | ![Trefoil](trefoil.png) |
| One positive line | Opposite polarities, link +1 | One positive line |

| Matched initial map | Four incoming rings |
|---|---|
| ![Two possible motions](matched.png) | ![Four ring start](collision-o4.png) |
| Two links of +1 | Four positive lines |

The five short 3D geometries advance two steps of 0.01. This tests the path through the solver and detector. It cannot resolve a merger or give a survival time. See [measured rows](small.json). The short controls are new. Their mesh and support were chosen during development. Three earlier settings exceeded 45° at the start. The trefoil at 48³ reached 48.68°, the matched field at 64³ on side 48 reached 57.26°, and the strongly tapered four-ring input at 60³ on side 24 reached 57.11°. These are resolution failures. The historical research configurations remain fixed.

## From the action to the arrays

Use [the conditional field law](../BLIND/base/CORE.md) at zero regulator on flat spacetime. The local state consists of a unit vector N and a tangent canonical momentum Π. For each of four signed spatial triples form the three geodesic differences, with sign chosen to approximate the positive derivative. If G has those three columns, let M = 1 + GGᵀ and C = det M. Each triple contributes H = √(C + ΠᵀMΠ), velocity MΠ/H and D = (C/H)². Use the mean Hamiltonian and velocity, and the least D. The constrained derivatives and projected RK4 are in the [flight operator](../BLIND/survival/flight/operator_s2.py). Stored lab-frame vectors have shape (3,n,n,n) in binary64, with periodic axes x,y,z.

For the volume tests the prescribed exterior rotates about axis 3 with a = 0.6, b = 0.8. Integrate w = mean H − a(N × Π)₃ − b and excess (N × Π)₃ − a/b using volume h³. A single time step in the continuum need not conserve their discretizations. The short and cross-solver paths check every completed step, including step zero. Require D ≥ 0.05, nearest-neighbour angle ≤ 45°, relative work drift ≤ 0.005, and projected norm and tangency errors below 0.00002. Preprojection defect is recorded separately. No bound between samples or inside the RK stages follows. The original ring comparator has its own [admission contract](../BLIND/survival/flight/README.md).

For the null wave the exterior is quiet. Set f = 0.23 sin(x − t), N = (cos f, sin f, 0), Π = ∂ₜN. The derivatives are collinear and their spacetime contraction vanishes. D = 1 in the continuum and the field solves the wave equation. The code compares both N and Π to this translated solution. The observed coarse to fine maximum error ratio is about 3.99.

The two geometric controls use a compact stereographic lift (p,q,r,s) into the unit three-sphere. One uses its Hopf map. The other sets f = (p + iq)² + (s + ir)³ and uses inverse stereographic projection. At f = 0 the phases satisfy twice the first angle minus three times the second equal to π modulo 2π. Both moduli are fixed by their unit sum of squares and the equal powers. The coprime windings define the (2,3) curve at preparation. The detector measures polar components and mutual links. It cannot infer knot type from a component count. These controls do not reproduce the archived relaxed configurations with similar drawings.

[Line extraction](lines.py) uses six tetrahedra per cube and two choices of diagonal. It tests opposite polarities against three projections and requires equal signed links. The comparison uses sorted signs and the multiset of links, including zeros. Coincidences use a closed-face fallback. A seam, failed projection or disagreement gives OPEN. This numerical test gives neither an exact rational certificate nor continuity in spacetime. Component identity through a reconnection requires additional evidence.

## Reference preparations and costly evolutions

```sh
python3 -IB -O reproduce.py matched --scale reference --prepare-only --out ../start200
python3 -IB -O reproduce.py matched --scale reference --fine --prepare-only --out ../start240
```

[Preparation code](twins.py) uses support slabs and the recorded global iteration counts of five and four, with convergence tested. The SHA-256 comparison covers the compact support samples in C order, little-endian binary64. The exterior is uniform. Both meshes reproduced all three hashes here. A different math library may affect low bits. Check the three hash flags independently of the tolerance on the signed rates. An exact array claim requires all three. See [preparations](preparations.json) and [original summaries](../diversity/matched.json).

Full runs require explicit opt-in. The examples below require a compatible CuPy installation. NumPy is also supported. Budget host and device memory for multiple full fields, stages and diagnostics. One uncompressed six-component 288³ state alone uses about 1.07 GiB. No device capacity or runtime is certified. Start one job at a time.

```sh
python3 -IB -O reproduce.py ring --scale reference --large-run --backend cupy --out ../flight128
python3 -IB -O reproduce.py matched --scale reference --branch up --large-run --backend cupy --out ../up200
python3 -IB -O reproduce.py matched --scale reference --branch down --large-run --backend cupy --out ../down200
python3 -IB -O reproduce.py collision-o4 --scale reference --large-run --backend cupy --out ../four240
```

Add `--fine` to the last three commands with fresh destinations for 240³ matched and 288³ O4. For O4 a preparation-only test still allocates a large cube. Use `--save-fields` with the new reference evolutions for initial and final NPZ files. The ring command delegates to [the existing comparison](../BLIND/survival/flight/run.py), with its own trace format.

The original matched and O4 records used single-precision evolution. The new lab-frame FP64 path is an independent attempt. The preparation uses the [profile interpolator](meridian.py) and a local velocity inversion with one-plane halos. Matched samples are 0.432 apart, to 3.024 for down and 3.456 for up. O4 uses the archived angles and side 96 with samples 0.64 apart through 39.04. Stop before the archived rejected samples. An earlier failure ends a run immediately. Short O4 instead uses side 32, centres at x = ±7.5 and y = ±8, radial taper 4 to 7.4 and inner face taper 3.75 to 6.75.

Report signed differences in work, axial excess, D and angle, plus component and link agreement on common samples. O4 has no link comparator. Its historical length, assignment, period and proximity filters remain separate [archive tests](../encounters/REPLAY.md). A successful process exit has no implication of historical equivalence. **Neither long independent evolution has been validated in this release.** There is no new GPU result. The atlas retains its earlier status.

[Source fingerprints](source-hashes.json) identify antecedents of the ports. The edition manifests cover the actual distributed code. No external research checkout is needed.

The [residence test](../environment/EVIDENCE.md) concerns the original four-appearance history R. The later strip comparison E uses a different exterior history.
