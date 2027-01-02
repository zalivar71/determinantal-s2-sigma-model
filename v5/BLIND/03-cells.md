# S2D-03 · Periodic cells and exchange

### Reading through 1105 · Does repetition in a periodic cell count as return?

For an initially uniform ball the two endpoint travel times give a strict lower bound on attaining minimum work at a prescribed nonzero excess moment (1103).

Changing the integration domain of the initial squared tilt changes a ratio from 10.84 to 4.37. The same late numerator is used twice.

An initially balanced integrated momentum does not fix a stationary pattern. Compare the motion of the centre of work with the motion of an extracted level.

Studies 964–966 vary the medium or the probe to distinguish transverse measures. One successful inversion does not establish uniqueness for every preparation.

At fixed geometry, degree d and minimum work 4πdL, the periodic cell retains 4d transverse zero modes. Only one additional real pair can approach zero frequency across the minimizing family. A bound uniform under enlargement needs a separate estimate.

In a box of side L the first possible geometric path from a copy of an input at separation d to a receiver has length at least L − d − r_in − r_read along the separation axis when the nearest copy lies on that axis. Subtract the receiver radius, not the radius of another input. At speed bounded by one, L = 48, d = 20, r_in = 5 and r_read = 6 leave only 17 time units of guaranteed geometric separation on this path.

The estimate requires compact support and bounds for every other path. It gives no size for a possible contamination. Refining a grid at the same L cannot test this effect. Compare an enlarged domain at the same mesh spacing and keep a separate step-size test. In a periodic volume the complementary cut contributes to a half-volume balance. Increase the period at fixed spacing before assigning the sign to either source.

Mean stress and total work need separate controls. A periodic sample does not specify a unique exterior. [Joint-origin test](origin.md)

**[Transfer test](transfer/README.md)** · Split the outgoing work into disjoint bands. Compare the number of bands with the number of initial maxima.

**Environment supplement.** In a periodic volume the integrated axial density is conserved. A drifting mean in a fixed cell requires a balance check. Spatial cancellation of an oriented sum does not imply a small local squared magnitude. [Derivation and scope](variation/README.md).

[Common input and balances](base/CORE.md) · [Calculations](base/NUMERICS.md) · [All studies](studies.md) · [Nine records](records.md)

A calculation on a cell has three independent choices. One fixes the lattice, the admissible perturbations and the observables retained in a coarse description. We will vary these choices separately. A solved corrector illustrates why a positive frozen coefficient can disappear.

[Conditions and dependencies](DEPENDENCIES.md) · [Reading order](README.md)

<a id="s3.1"></a>
## 3.1 · How much does a square relax?

**Reduction** · theta-series degree-two square and translation corrector · prescribed periods or a chosen cover.

Previous steps [0.2](00-field.md#s0.2). Common results B, C, N1.

On a transverse square put $`X=N_x,Y=N_y,JX=N\times X,f=N\cdot(X\times Y)`$. For a static map $`\sqrt D=\sqrt{1+|X|^2+|Y|^2+f^2}`$. Multiplication by the conjugate factor gives
```math
\sqrt D-1-f=\frac{|X+JY|^2}{\sqrt D+1+f}.
```
At a positive conformal map $`Y=JX`$ the spatial energy is exactly the signed area. The first variation of $`X+JY`$ is $`(\nabla_x+J\nabla_y)V`$ because $`J`$ is parallel on the oriented sphere. At fixed degree the Hessian is therefore the integral of $`|(\nabla_x+J\nabla_y)V|^2/(1+j)`$, $`j=|X|^2`$.

Translation gives a zero vector of this operator, in the sense that it annihilates the section $`V=X`$. Modulating by $`e^{i\epsilon x}`$ produces $`i\epsilon X`$ in the differentiated section. Adding $`i\epsilon\chi`$ before modulation cancels it if $`(\nabla_x+J\nabla_y)\chi=-X`$. The construction below supplies this corrector and the independent midpoint computation. Only the coefficient of order two for this translation is settled.

### Supporting argument 1 · Periodic square, frozen and relaxed responses

Use C of CORE.md at zero velocity, period $`L=4\pi`$ on both axes. With $`z=\pi(x+iy)/L`$, set
```math
 a=2\sum_{j\ge0}(-1)^j e^{-\pi(j+1/2)^2}\sin((2j+1)z),\quad
 b=1+2\sum_{j\ge1}(-1)^j e^{-\pi j^2}\cos(2jz).
```
Take the stereographic coordinate $`w=A/B`$, $`A=\sqrt{2}b^2-a^2`$, $`B=a^2`$. The sphere coordinate is $`(2\Re w,2\Im w,1-|w|^2)/(1+|w|^2)`$. The squared tangent stretch of this holomorphic map is
```math
 j=\left[\frac{2\pi}{L}\frac{|A'B-B'A|}{|A|^2+|B|^2}\right]^2 .
```
Primes differentiate in $`z`$. The quotient is periodic by the theta translation identities. Its sole double pole on the cell gives degree two. For $`X=N_x,Y=N_y`$ and $`f=N\cdot(X\times Y)`$, rationalizing $`\sqrt{1+|X|^2+|Y|^2+f^2}-1-f`$ gives $`|X+JY|^2/(\sqrt D+1+f)`$ with $`Jv=N\times v`$. Since the integral of $`f`$ is fixed, the transverse Hessian at $`Y=JX`$ has density $`|(\nabla_x+J\nabla_y)V|^2/(1+j)`$. Modulating the translation $`V=X`$ by a slow phase along $`x`$ gives frozen coefficient $`\langle j/(1+j)\rangle`$.

For the relaxed cell set $`Z=(\pi/L)a'/a+2\pi i y/L^2`$. The theta translation law cancels the affine jump and $`\partial_{\bar{x+iy}}Z=-\pi/L^2`$ off the pole. Multiplying by the holomorphic tangent section $`X`$, which vanishes at the branch point, removes the pole. Thus $`\chi=L^2(\Re Z\,X+\Im Z\,Y)/(2\pi)`$ solves $`(\nabla_x+J\nabla_y)\chi=-X`$. In the complexified variation $`e^{i\epsilon x}(X+i\epsilon\chi)`$ the linear term in the differentiated section vanishes. The quadratic response coefficient after relaxation is zero by nonnegativity. This conclusion is for this variation on this cell.

Use the centred periodic square and midpoint sums with $`(n,\text{terms})=(16,4),(32,5),(64,6)`$. Differentiate the series directly. Output the integrated degree and the frozen response. The relaxed value follows from the corrector identity.

**Boundary.** One cancelled coefficient does not imply stability.

Further arguments with their own hypotheses · [190](studies/LIII.md#p190)

<a id="s3.2"></a>
## 3.2 · Which variations are allowed?

**Identity** · prescribed periods or a chosen cover · separate competitor class or action, never an input to a pure-root claim.

Previous steps [3.1](03-cells.md#s3.1). Common results A.

A perturbation on the double cover of a period $`L`$ splits under translation by $`L`$ into $`(V(x)+V(x+L))/2`$ and $`(V(x)-V(x+L))/2`$. Translation-invariance of the Hessian about the repeated profile makes these two spaces orthogonal for the quadratic form. A minimum on the original cell controls only the first space. On an $`m`$-fold cover the corresponding projections are finite Fourier sums over translations. This accounts for precisely the new phase sectors that need checking.

The triangular certificates in 214 and 218 address specified lattices, degrees, cost parameters and classes of competitors. A strict gap at positive correction needs a bound uniform in that correction before passing to zero. A minimizer on one doubled lattice supplies no such general bound.

**Boundary.** Positivity on a fundamental cell need not extend to other phases.

Further arguments with their own hypotheses · [214](studies/LIX.md#p214) · [218](studies/LX.md#p218)

<a id="s3.3"></a>
## 3.3 · Does dependence on three coordinates imply full rank?

**Identity** · specified regular locus and rank.

Previous steps [0.2](00-field.md#s0.2). Common results B.

Write the spatial stress as $`T=\mathcal L I+B^T\Lambda B`$ with $`B`$ the two-by-three spatial derivative. If $`T`$ were pointwise scalar, the positive semidefinite part would also be scalar. Its rank is at most two, so it must vanish, and $`B=0`$. For a spatial average, the same argument works if all $`B`$ share a fixed kernel direction. The averaged positive part annihilates that direction. Its zero trace then forces the local positive traces to vanish almost everywhere.

Without that common direction the average of three equally weighted projections onto the coordinate planes is $`2I/3`$. This illustrates the algebraic loophole. It constructs no compatible gradient. To pass to a single field use a spatially varying kernel, such as the data in 248, then check variation on larger covers separately.

**Boundary.** An average of independent matrices need not be a field.

Further arguments with their own hypotheses · [248](studies/LXVII.md#p248)

<a id="s3.4"></a>
## 3.4 · What survives averaging?

**Reduction** · periodic cube and six prescribed directions · limited small-amplitude lift of the indicated reduced system.

Previous steps [3.2](03-cells.md#s3.2). Common results B, C.

A concrete loss of closure is visible in the reduced three-direction problem in 550. For $`x=|A|^2`$, $`y=(1-x)/2`$, $`\delta=2(\arg B-\arg A)`$, the invariant is $`H=x^2+5y^2+6xy\cos\delta`$. Reversing $`\delta`$ preserves the intensities and this invariant, while $`x'=-6x(1-x)\sin\delta`$ changes sign. No autonomous law for these intensities and $`H`$ can assign both derivatives in the interior at nonzero sine.

For the specified small periodic family the transfer coefficient between orthogonal components is $`2/k^2-1`$. It vanishes at $`k=\sqrt2`$ and agrees with the parallel coefficient at $`k=1/\sqrt2`$. These are different tests. At the second value the two equal components remain equal. The calculation below eliminates the angle and recovers the period. Its approximation to the full equation is controlled on a growing interval in slow time, with fixed scale and small smooth data. Results for independently prescribed amplitude systems in 529–530 still require their own lifts.

### 550. Repeated exchange along three axes

For the specified small six-component periodic preparation the slow variable is $`\epsilon^2 k^3 t`$. The cross coefficient is $`2/k^2-1`$ for orthogonal directions and 3 for common directions. These coincide at $`k=1/\sqrt2`$. For the symmetric reduction of unit total, write $`y=(1-x)/2`$, $`\delta=2(\arg B-\arg A)`$. Then $`H=x^2+5y^2+6xy\cos\delta`$, $`x'=-6x(1-x)\sin\delta`$, $`\delta'=5-9x+6(2x-1)\cos\delta`$. Eliminating the angle gives $`(x')^2=4(H_+-H)(H-H_-)`$ with $`H_+=5/4+x/2-3x^2/4`$, $`H_-=5/4-11x/2+21x^2/4`$. Starting at $`x=1/2,\delta=0`$, solve $`H_+=H`$ and integrate one round trip. The cosine substitution removes the endpoint singularities. The script recomputes the roots and period. The lift requires small smooth data at fixed scale and $`\epsilon^2 k^3 t\le c_*\log(1/\epsilon)`$. This allows a growing number of exchanges as amplitude decreases. Perpetual recurrence at fixed amplitude remains open.

**Boundary.** Control on growing slow intervals is distinct from eternal recurrence.

Further arguments with their own hypotheses · [403](studies/CI.md#p403) · [527](studies/CXVII.md#p527) · [529](studies/CXVII.md#p529) · [530](studies/CXVII.md#p530) · [542](continuation.md#p542) · [548](continuation.md#p548) · [550](continuation.md#p550)

<a id="s3.5"></a>
## 3.5 · What does a second moment determine?

Prior steps · [0.2](00-field.md#s0.2) · [3.2](03-cells.md#s3.2)

Take four equal-weight unit columns in three dimensions. Write their matrix as X. Vanishing mean gives $`X\mathbf1=0`$ and isotropic covariance gives $`XX^t=(4/3)I`$. Hence $`(3/4)X^tX`$ is a rank-three orthogonal projection with kernel spanned by the constant vector. Every distinct pair has scalar product −1/3. The four directions are fixed up to an orthogonal transformation and permutation. Enlarging the allowed number of directions destroys uniqueness. Six opposite coordinate directions have the same normalized first two moments. Neither moment measures perturbation growth. In a separate periodic construction inverse images over different regular values return in cycles of lengths 2, 3 and 5. Their simultaneous return needs 30 field periods. This count cannot evaluate $`\int \Pi\cdot dN`$.

**Limit.** Moment symmetry and a return of the field do not establish stability or return of labels.

Further arguments with their own hypotheses · [555](recent.md#p555) · [566](recent.md#p566) · [569](recent.md#p569)

<a id="s3.6"></a>
## 3.6 · Can a cell switch its motion without changing its totals?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [3.5](03-cells.md#s3.5). Common results B, C.

A small initial error can produce a transition between two great-circle motions while retaining mechanical data, winding and total internal moment. Compare characteristic angles with opposite changes of the second profile and follow the solution across the cell. Test the switch in the field itself.

For the quantitative test use study 709 and inspect `E`, `P`, `growth`, `length`, `rows`, `slope`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The spatial cell and characteristic preparation are part of the construction.

[Reproduction](survival/README.md) · [Study 709](recent.md#p709)
