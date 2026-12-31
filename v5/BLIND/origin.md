# Joint origin and continuous residence

[Field equation](00-field.md) · [Passage](transfer/README.md) · [Local observables](10-tests.md)

## A sufficient single-history test

Take the smooth strictly admissible branch of the variational problem in volume 00 with Cauchy uniqueness. Set d = √D and C = d g⁻¹. For target rotations the current has components

```math
J^\mu=-C^{\mu\nu}N\times\partial_\nu N,\qquad
\partial_\mu J^\mu=0.
```

Indeed, the derivative of the density with respect to the field gradient is −C times that gradient. Contract with a constant infinitesimal rotation. The constraint term is parallel to N and its cross product with N vanishes. The two-gradient cross term vanishes by symmetry of C. No normalization by a cycle is used.

The exterior is n(t) = (cos at, sin at, 0) for fixed 0 < a < 1. Use two disjoint changes A and B. Replacing either one by the same exterior leaves the other unchanged. Exclude all other changes in the relevant past domains. For A alone assume reflection symmetry of the full Cauchy data under x ↦ −x. For B alone assume both initial map and velocity lie in the equatorial plane.

On x = 0, A alone gives zero normal derivative by uniqueness and reflection. The normal row of g has zero off-diagonal entries, so Jˣ vanishes. B alone remains equatorial by target reflection and uniqueness, so Jˣ is normal to the equatorial plane. Fix any equatorial direction p at the time of observation. A nonzero p · Jˣ rules out both single-input histories and the uniform exterior. This implication uses no subtraction of two measurements. A zero value is inconclusive. An odd spatial weight or a displaced detector need not preserve the first zero.

Nonzero readings are algebraically possible. At N = e₁, take just the spatial derivative ∂ₓN = u e₃ with zero time derivative. Then e₂ · Jˣ = u / √(1+u²). This local jet alone does not construct two disjoint earlier inputs. It also shows how dropping the preparation constraints permits a one-input imitation. For a finite comparison with an error bound, require the absolute reading to exceed the error plus the largest allowed single-input leakage. No one-history assignment of positive work to each incoming label follows.

## What a sequence of snapshots can force

Assume a conserved nonnegative work measure of total W > 0 admits a common representation by paths of speed at most one. For a moving ball of radius R with centre speed at most v and observation times covering the interval to within δ, measure fractions fᵢ in the smaller balls of radius R − (1+v)δ > 0. Any path belonging to every smaller ball at its sample time remains in the full moving ball throughout. The triangle inequality gives this directly. The union bound therefore gives a continuously resident fraction at least

```math
\max\left(0,1-\sum_i(1-f_i)\right).
```

Even a large instantaneous fraction can give a zero bound. A zero lower bound permits both replacement and residence. Endpoint measurements alone cannot decide between them without a sufficient geometric margin. A strictly positive bound for work need not put that work on a zero set of the map.

## Dependency and limits

The sampling argument requires the path representation and the speed bound for the chosen positive measure. Conservation of a signed component is insufficient. Neither the reflection conditions nor the residence bound have been established for all recorded encounters. The two tests answer different questions.

## Sharper protection by two samples

Let the reference centre move on a straight line. Between two registered hits, at time u after the first sample, every admissible path is in the intersection of two balls. Their centres are the two sample centres, their radii the two inner radii enlarged by u and by the remaining time. If this lens stays inside the outer moving ball for every u, the two hits protect the whole gap. Protect the initial and final segments by a single expanding ball each. A time-ordered chain of such hits gives a sufficient bound by subtracting the sum of the missed fractions on the selected samples. Minimizing that sum over the allowed chains improves the sufficient bound. With unrestricted variation of the inner radii, tests on pairs alone can miss constraints from three samples. Do not equate failure of this certificate with escape.
