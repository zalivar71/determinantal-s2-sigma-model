# Which structures could persist in the present environment?

**5.5.0 · [What comes back?](../return/README.md)** · [Three histories](../return/index.html) · [Order and response](../selection/README.md) · [Status through study 1105](../STATUS.md). The 3D records are saved measurements.

**5.4 · [Region transfers](../memory/README.md)** · [Viewer](../memory/index.html). Use `python3 -IBS -O v5/memory/check.py` from the repository root to reproduce the measurements from saved records. This does not repeat the field evolution.

**Next experiment.** Hold the later probe fixed and change the cut through the earlier preparation. [Explore](../response/index.html) · [Methods and controls](../response/README.md)

**Earlier measurements** · [Compare E and O5](../environment/index.html) · [Limits and replay](../environment/EVIDENCE.md) · [Current status](../STATUS.md)

**Earlier comparison.** [New comparison and controls](COMPARISON.md) · [Record E](../lineage/index.html#E). The [mathematical calculation](../BLIND/variation/README.md) ends before physical identification. The experiments discussed here specify a rate or a history. None selects today's laboratory rate. A uniform rotor can have low noise at any allowed rate. A small rate, low temperature, low noise and a late epoch are four different hypotheses.

## A passport needs an environment

Record the initial and final local rates, distant rate, direction, spatial variation, fluctuation spectrum, clock and quench or transport mechanism. Keep unknown fields unknown. A single preparation is one point in parameter space. Even a set of stationary solutions need not be a sequence traversed in time.

| Test | Comparison | Evidence still needed |
|---|---|---|
| Formation | Independent smooth inputs at each rate | Repeated production and local topology on resolved grids |
| Transfer | One history through a changing region versus direct preparation at its final rate | Same moving region, matched background and accounting for boundary transport |
| Retention | After the flash, at fixed radii and radii tied to the work distribution | A persistent internal property under resolution, box and clock changes |
| Recognition | Compare different candidates in the same independently constrained surroundings | Dimensionless observables, laboratory response and an unused prediction |

**Different windows.** For two stationary branches at the same axial momentum 600, the refined meridional calculation places one visible line between rates 0.05731 and 0.84010 and two lines between 0.12326 and 0.59567. The coarser discretization gives the same nesting. These are geometric thresholds on particular branches. A line can vanish while its underlying profile continues. [Endpoint data and scope](../BLIND/variation/README.md).

**Current limit.** The local comparisons at a = 0.60 and 0.05 are separate starts. In the [25-row record](../BLIND/variation/samples.json) all ten linked preparations fail a numerical monitor before the proposed late comparison. No claim that decreasing a destroys knots, preserves them or selects a particle family is warranted. For smooth inputs the detector empties even in linear propagation. In particular 0.000680 and 0.859643 at time 20 are normalized to the respective initial works at radii 9 and 24. They do not measure a decay probability. An additional nonlinear axisymmetric check at step 0.20 gives 0.000752 and 0.86023 for the same pair of radii. Its rate is held fixed during each trial. Compare [the actual diagnostic](../BLIND/variation/README.md).

## Changing a clock changes the inferred shift

For the uniform branch, prescribing a(t) inside a fixed box and evolving only the perturbation supplies a source q′, q = a/b, b² = 1−a². For an adiabatic gapless probe at fixed coordinate k its instantaneous angular frequency is bk. If a positive a falls, that frequency rises. The observed ratio also uses the emitter and receiver. If a local reference has rate F, the same comoving mode on a supplied expanding geometry gives

```math
1+z_{\mathrm{obs}}=y\frac{b_e}{b_0}\frac{F_0}{F_e},\qquad y=A_0/A_e .
```

This assumes emission on the reference line, conserved comoving wave number, and negligible conversion or dispersion. At y = 1 and F proportional to b to power p, the factor is (b₀/bₑ)^(p−1). From a = 0.60 to zero it gives z = 0, 0.25 or 0.953125 for p = 1, 2 or 4. No atomic law picks p here. Likewise a common rescaling of two masses cancels from their ratio, but does not establish either mass.

## A length hierarchy faces a drift test

The reciprocal split scale is ℓ = b/|a|. Setting it to 1836.152673426 in the chosen length unit fixes a by inversion. This is a diagnostic input. A family of prescribed three-dimensional shapes with size proportional to ℓ can have work proportional to 1/|a| as a tends to zero. The gradient term scales as size and the quadratic height term as a² times volume. Their coefficients depend on shape. Existence, stability, inertia and a second finite-size branch have not followed from this scaling.

Suppose A³q is conserved, local and distant q agree, y = 1 + z observed, the spectroscopic dictionary is unchanged and the proton to electron mass ratio μ scales as ℓⁿ. Then μₑ/μ₀ = y^(−3n). At z ≈ 0.89, n = 1 gives about 0.148. The [methanol measurement by Muller et al.](https://doi.org/10.1051/0004-6361/202140531) quotes a conservative three-sigma limit 3.6 × 10⁻⁷. The weaker side gives |n| below approximately 1.89 × 10⁻⁷. This excludes the joint assignment under those assumptions. It leaves common scaling, a distinct local environment and a different clock law to be tested separately.

## Check the same history against distances

Four fixed distance curves are external diagnostics. M1 uses flat ΛCDM with Ωₘ = 0.315 and H₀ = 67.4. M2 is flat matter plus radiation. M3a and M3b add distinct effective evolution laws with coefficients in [the input file](data/inputs194.json). Their rates and normalization were selected before this comparison, including matching an angular scale of the reference. Matching that target is not an independent CMB likelihood. The original 28-point magnitude residual measured distance between model curves. The original twelve squared pulls dropped off-diagonal covariance.

The [full covariance replay](data/sky194.json) uses the [BAO files](https://github.com/CobayaSampler/bao_data/tree/bb0c1c9009dc76d1391300e169e8df38fd1096db) and [supernova data](https://github.com/PantheonPlusSH0ES/DataRelease/tree/82af1443540fa9e046c317545c9b93cbbad573f8/Pantheon%2B_Data/4_DISTANCES_AND_COVAR). The rows below are χ². For each BAO sample the first number fixes the input scale with r_d = 147.09 Mpc and the second profiles one multiplicative scale. The supernova column profiles one intercept with zHD above 0.01 and no Cepheid substitution. Counts refer to entries, not independent degrees of freedom.

| Curve | DR1, 12 | DR2, 13 | Pantheon+, 1590 |
|---|---:|---:|---:|
| M1 | 20.678 / 14.741 | 28.694 / 14.308 | 1403.754 |
| M2 | 3427.025 / 495.303 | 9889.028 / 1420.712 | 2101.239 |
| M3a | 18.373 / 13.798 | 23.066 / 12.312 | 1404.105 |
| M3b | 12.735 / 11.700 | 11.836 / 9.935 | 1403.747 |

**Sensitivity.** The [separate shape calculation](data/shape.json) lets flat ΛCDM vary Ωₘ from 0.05 to 0.60 with H₀ and radiation fixed. Its DR2 score falls to 10.284 at 0.29714. M3b minus that reference is −0.349. Omitting all entries at z = 0.706 or, separately, 0.934 and refitting gives +0.347 or +0.281. For DR2 plus Pantheon+ with block independence and one shared Ωₘ the reference reaches 1416.184 at 0.30392. The differences are +0.233 for M3a and −2.502 for M3b. DR1 and DR2 are alternatives. Selection costs of the supplied histories are unknown. This is neither model selection nor a joint CMB, BAO and supernova prediction.

## Can one rate serve both roles?

M3a uses an extra density u, matter m and radiation r. Set N = log(A/A₀) in this subsection only. Write m = M exp(−3N), r = R exp(−4N), and use the initial condition u = 0 at N = −log(1+10⁹).

```math
u'=\kappa\frac{\gamma m-(1-4\gamma)u}{m+r+u},\qquad
x=q^2,\quad J=e^{-x}-xE_1(x),\quad \gamma=\frac{xE_1(x)}{1+J}.
```

Here E₁ is the exponential integral from x to infinity of exp(−t)/t. The table freezes γ = 0.213229 from q = 0.75. Now test the different hypothesis that the same q as in the length comparison dilutes as q₀ exp(−3N), q₀ = 1/1836.152673426. Keep any constant κ ≥ 0. Then u ≥ 0 and γ = (log(1+J))′/6, so the integral of γ is bounded by B = log(2)/6. Also 4γ < 1. Indeed 1 + exp(−x) − 5xE₁(x) has its minimum where exp(x)E₁(x) = 4/5. This function on the left of the equality decreases by its integral representation. The root is below 0.75. There the minimum exceeds 1 − 2 exp(−0.75) > 0. Thus the gain before the final unit of N is at most κB.

On that last unit γ ≤ g = 0.001011578 by the small-x alternating series bound x(−γ_E − log x + x). Put C = M + eR. If u ends above U and (1−4g)U/(U+Ce³) > g, it must have stayed above U throughout this unit, since the derivative at U is negative for κ > 0. Integrating the loss gives the necessary inequality

```math
\frac{1-4g}{3}\log\frac{U+C}{U e^{-3}+C}-g < B .
```

Use the input H₀ of M3a to compute M and R as in [the checker](check.py). The limiting U is about **0.14131**, below the required **0.68789**. This rules out that one-rate reading of M3a, even with arbitrary constant κ. The reference fit with frozen γ cannot be imported into it. No such inequality has been established here for M3b, a variable κ or the underlying field alone. Allowing κ to vary would need its own mechanism. Reaching the target from zero requires at least sup κ ≥ 0.68789/B ≈ 5.95, from the gain bound alone.

## Reproduction

From this directory, the first command checks saved results and rederives the bounds. The other two recalculate scores with Python 3.11+, NumPy and SciPy. Use a fresh output directory. Network retrieval of the six pinned data files is optional when the files are already available. Every input digest is checked. Keep the catalogue files outside the edition.

~~~sh
python3 -IBS -O check.py
python3 -IB distances.py /path/to/data /path/to/new-results.json --fetch
python3 -IB shape.py /path/to/data
~~~

Compare output with [the first replay](data/sky194.json) and [the sensitivity table](data/shape.json). Numerical integration can vary in its final digits. The [mathematical checks](../BLIND/variation/check.py) and [linear replay](../BLIND/variation/radial.py) need no catalogues.
