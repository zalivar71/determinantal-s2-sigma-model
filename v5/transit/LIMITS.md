# What the measurements allow

[Current status](../STATUS.md) · [Planar controls](README.md) · [Study index](../encounters/INDEX.md) · [Replay instructions](../encounters/REPLAY.md)

## A concentration, a carrier and a response

The working assumptions are a smooth sphere-valued field, α = 0, D positive and specified exterior data. A ring, a marked centre and a localized integral are different observations. [1084](../encounters/studies/s1084.py) separates centre readings, [1089](../encounters/studies/s1089.py) tests return bounds and [1105](../encounters/studies/s1105.py) illustrates ambiguity of origin in finite windows. Sign changes in a subtracted record need no negative local energy. A positive return bound requires a specified transport rule.

Draw pairs and triples from the normalized work. For a single limiting concentration with weight m and a dispersing exterior the two proximity readings approach m² and m³, taking late time before large radius. [Derive the finite-group criterion](../BLIND/concentration.md) and [recompute examples](../encounters/studies/s1093.py). The archived histories have finite duration. Neither a persistent limiting concentration nor its full life cycle follows from the present data.

## Which changes are allowed?

A rigid patch with a different constant rate does not explain the rise in the central disk. Under the smooth open-interface hypotheses of [1100](../encounters/studies/s1100.py), two distinct rigid rates with a common twice differentiable continuation leave only a stationary common fixed vector at the interface. An evolving layer is a different case.

For a three-dimensional radius R ball initially filled with the background at rate a, consider an exact final minimum of work at fixed nonzero excess moment Q. With V the volume, the uniform final rate c and time bound in [1103](../encounters/studies/s1103.py) are
```math
 \frac{c}{\sqrt{1-c^2}}=\frac{a}{\sqrt{1-a^2}}+\frac{Q}{V},
 \qquad T>\frac{R}{\sqrt{1-a^2}}+\frac{R}{\sqrt{1-c^2}} .
```
The estimate uses the two homogeneous endpoint cones. Before the incoming front and backwards from the final state they each enforce their own value at the centre, so the two closed intervals cannot overlap. This condition on exact endpoints gives no preferred filling or lifetime for the planar experiments.

## Three important exclusions

1. **Independent settings.** [1073](../encounters/studies/s1073.py) and [1074](../encounters/studies/s1074.py) examine sequential readings and changes of preparation. Sorting earlier outputs into bins can change the conditional distribution of the preparation. For independent settings, a common hidden state and complete local binary responses, the CHSH combination at fixed state is A₀(B₀+B₁)+A₁(B₀−B₁), hence ±2. Integration against one common distribution preserves the bound in expectation. Sorting cannot demonstrate its violation under those hypotheses. A joint law on configuration space requires an additional derivation.
2. **Long-range response.** With prescribed contacts [1095](../encounters/studies/s1095.py) tests a static kernel proportional to 1/R. Differentiating gives inverse-square scaling. The contact strength, sign and its relation to the work of a free body are still missing. A laboratory value of the background rate has not been inferred.
3. **Changing the action.** Stabilizing a prepared three-dimensional structure by an additional term quadratic in the pulled-back area changes the evolution. Such histories do not count as survival at α = 0 under the unmodified action. Particle masses, clock scales and spectra supplied from outside cannot serve as independent predictions.

The linked numerical examples test particular instances. They are distinct from a formal proof of each general statement or a new evolution of the archived three-dimensional fields.
