# A local ambiguity and a test of its consequences

[Field rule](../BLIND_START/README.md) · [Measurements](README.md) · [Code](check.py)

## What is missing from two densities?

Use an orthonormal tangent frame. The columns of G are spatial derivatives of the map in that frame. Let u be its time derivative and M the two-dimensional matrix I + GGᵀ. The matrix determinant lemma and the given signature give

```math
D=\det(M-uu^T)=\det M\,(1-u^TM^{-1}u),\quad
\Pi=\frac{\det M}{\sqrt D}M^{-1}u,\quad
E=\sqrt{\det M+\Pi^TM\Pi},\quad u=M\Pi/E .
```

Here E includes the additive unit. The ordinary Hamiltonian density for the specified L is E − 1. For the chosen axis e write K = e × N, U = N × K and b = √(1 − a²). On the exterior the rotation has unit transverse amplitude and rate a. In the rotating frame the work and axial excess are

```math
w=E-aK\cdot\Pi-b,\qquad q=K\cdot\Pi-a/b .
```

Both vanish on this exterior. Off the two poles, q fixes the projection p of Π onto K. Set Π = p + λU. Given w and q, E is fixed. Complete the square in λ.

```math
\lambda_c=-\frac{U^TMp}{U^TMU},\qquad
E^2=\det M+p^TMp-\frac{(U^TMp)^2}{U^TMU}+(U^TMU)(\lambda-\lambda_c)^2 .
```

Below the minimum no regular input exists. At the minimum there is one solution. Above it there are two. The initial rate of the height e · N is

```math
U^Tu=\frac{U^TMU}{E}(\lambda-\lambda_c).
```

Thus the two choices have opposite vertical velocities. In the executable example N points along the first coordinate and e along the third. The two rows of G are (1, ¼, 0) and (½, −¾, ½). Use a = 0.6, p = (0.9, 0) in the tangent frame and λ displaced by ±¼ from its centre. Both yield w ≈ 1.09257661 and q = 0.15. The rates are ±0.21196660. The code substitutes both velocities back into the original determinant and checks the conjugate momenta.

For a smooth matched pair choose a smooth displacement supported away from the poles on a patch. Use a common base momentum with the central component on the support. A smooth cutoff to the exterior may be made identically for both preparations outside the support. This local construction alone does not enforce equal integrated spatial momentum or a later change in topology. The recorded test uses a symmetric map. At a lattice site its four tetrahedral terms have different matrices. The work is an average of four strictly convex square roots along U. The midpoint giving equal work at fixed nonzero separation follows by solving a monotone difference equation. The elementary quadratic above applies directly to the continuum, not to that average.

## From a count to a composition

On a regular time slice take both opposite pole preimages. For a closed pair of oriented disjoint curves use the signed linking number. In the chart used here all measured cross-pole pairs are included. For two positive and two negative lines there are four pairings. Their recorded links sort to (0,0,1,1). After a change there can be one of each with link 2. Summation cannot tell the difference. On a torus, homology and the choice of cut require separate checks. In particular a half-volume integral can include mutual linking. See [study 798](../encounters/studies/s798.py). The numerical audit tests the two supplied contour readings. It does not derive these linking entries from raw fields.

## Boundary and subtraction

For a fixed ball and a common background, define an interaction residual by taking the joint reading minus the two single-packet readings plus the background-only reading. Each includes the same outer shell in the axisymmetric comparison. For an isolated charge measured in a moving domain, the conservation law also has a boundary velocity term. For a density ρ with flux j and boundary velocity v, the rate is minus the integral of (j − ρv) dotted into the outward normal. Compare [the common derivation](../encounters/DERIVATION.md).

For each momentum history on the 17 integer samples from time s to s + 16 take the negative least-squares slope. The denominator is the sum of squares of integers from −8 to 8, equal to 408. Subtract the corresponding two single slopes from each pair and form the contrast

```math
 B=(F_{++}-F_{+-}-F_{-+}+F_{--})/4 .
```

Terms depending only on one label cancel. A nonzero B does not imply the four net forces have the required signs. Nor does it separate a field crossing the boundary from an acceleration of the core. The reader displays the two regions side by side.

## Two different senses of history

In the weak, constant-exterior construction of [787](../encounters/studies/s787.py), the first encounter leaves a transverse shape moment in the middle packet while its integrated transverse impulse vanishes. A subsequent probe reads a signed impulse of relative order δ⁴⁸. This finite-time small-amplitude statement concerns a prepared probe. In [788](../encounters/studies/s788.py) pairwise transfer tables through a merger fail to identify individual shares at a later split. Seeing a trace of history and reconstructing the whole history require different information. Neither example identifies a persistent material carrier.
