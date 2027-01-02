# S2D-03 · Periodic cells and exchange · extended reading

### Reading through 1105 · Does repetition in a periodic cell count as return?

For an initially uniform ball the two endpoint travel times give a strict lower bound on attaining minimum work at a prescribed nonzero excess moment (1103).

Changing the integration domain of the initial squared tilt changes a ratio from 10.84 to 4.37. The same late numerator is used twice.

An initially balanced integrated momentum does not fix a stationary pattern. Compare the motion of the centre of work with the motion of an extracted level.

Studies 964–966 vary the medium or the probe to distinguish transverse measures. One successful inversion does not establish uniqueness for every preparation.

At fixed geometry, degree d and minimum work 4πdL, the periodic cell retains 4d transverse zero modes. Only one additional real pair can approach zero frequency across the minimizing family. A bound uniform under enlargement needs a separate estimate.

In a box of side L the first possible geometric path from a copy of an input at separation d to a receiver has length at least L − d − r_in − r_read along the separation axis when the nearest copy lies on that axis. Subtract the receiver radius, not the radius of another input. At speed bounded by one, L = 48, d = 20, r_in = 5 and r_read = 6 leave only 17 time units of guaranteed geometric separation on this path.

The estimate requires compact support and bounds for every other path. It gives no size for a possible contamination. Refining a grid at the same L cannot test this effect. Compare an enlarged domain at the same mesh spacing and keep a separate step-size test. In a periodic volume the complementary cut contributes to a half-volume balance. Increase the period at fixed spacing before assigning the sign to either source.

Mean stress and total work need separate controls. A periodic sample does not specify a unique exterior. [Joint-origin test](../origin.md)

**[Transfer test](../transfer/README.md)** · Split the outgoing work into disjoint bands. Compare the number of bands with the number of initial maxima.

**Environment supplement.** In a periodic volume the integrated axial density is conserved. A drifting mean in a fixed cell requires a balance check. Spatial cancellation of an oriented sum does not imply a small local squared magnitude. [Derivation and scope](../variation/README.md).

A calculation on a cell has three independent choices. One fixes the lattice, the admissible perturbations and the observables retained in a coarse description. We will vary these choices separately. A solved corrector illustrates why a positive frozen coefficient can disappear.

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. [Short edition](../03-cells.md) · [All volumes](README.md) · [Notation](../base/CORE.md)

Start at [the common calculation](#input). Read the prerequisites in order or go to [the main argument](#main). The [selected studies](#details) keep their own notation, hypotheses and level of evidence. A study may compare actions. Its stronger premises apply only inside that comparison.

- [3.1 · How much does a square relax?](#s3.1)
- [3.2 · Which variations are allowed?](#s3.2)
- [3.3 · Does dependence on three coordinates imply full rank?](#s3.3)
- [3.4 · What survives averaging?](#s3.4)
- [3.5 · What does a second moment determine?](#s3.5)
- [3.6 · Can a cell switch its motion without changing its totals?](#s3.6)

[190](#p190) · [214](#p214) · [218](#p218) · [248](#p248) · [403](#p403) · [527](#p527) · [529](#p529) · [530](#p530) · [542](#p542) · [548](#p548) · [550](#p550) · [555](#p555) · [566](#p566) · [569](#p569) · [709](#p709)

<a id="input"></a>
## Common calculation

### A. Input and domain

Let $`N:\mathbb R^{1,3}\to S^2`$ be smooth, $`\eta=\mathrm{diag}(-1,1,1,1)`$, $`g_{\mu\nu}=\eta_{\mu\nu}+N_\mu\cdot N_\nu`$, $`N_\mu=\partial_\mu N`$, $`D=-\det g>0`$ and $`\mathcal L=1-\sqrt D`$. Use compactly supported variations. For integral identities use a periodic direction or convergent integrals with the stated boundary fluxes. The constant in the action assigns zero energy to a constant map. A time-dependent reference requires a separate subtraction.

### B. The equation and the inverse map

Use orthonormal tangent coordinates at a point. Write $`V=N_t`$, $`G_i=N_i`$, $`A=I+\sum_iG_iG_i^T`$ and $`M=A-VV^T`$. The determinant lemma gives
```math
D=\det M=\det A(1-V^TA^{-1}V).
```
Indeed $`\det(I+UV)=\det(I+VU)`$ reduces the spacetime determinant to the tangent plane. Congruence by $`A^{-1/2}`$ leaves a rank-one subtraction from the identity. Thus $`M>0`$. Put $`\Lambda=\sqrt D M^{-1}`$. Its determinant is one. Differentiating the determinant yields
```math
 \delta\mathcal L=(\Lambda V)\cdot\nabla_t\delta N-\sum_i(\Lambda G_i)\cdot\nabla_i\delta N .
```
Here $`\nabla`$ projects the derivative onto the tangent plane. Integration by parts gives
```math
 \Pi=\Lambda V,\qquad \nabla_t\Pi=\sum_i\nabla_i(\Lambda G_i).
```
In ambient coordinates apply the tangent projection to the whole residual. The unit constraint gives $`N\cdot\Pi=0`$. Define $`H_0=1+e`$ with $`e=\Pi\cdot V-\mathcal L`$. Since $`M^{-1}V=A^{-1}V/(1-V^TA^{-1}V)`$, one has $`H_0=\det A/\sqrt D`$ and $`\Pi=H_0 A^{-1}V`$. This gives the unique positive branch
```math
 H_0=\sqrt{\det A+\Pi^TA\Pi},\qquad V=A\Pi/H_0,\qquad
 D=(\det A/H_0)^2 .
```
This specifies the initial velocity from the complete initial data. It does not imply global regularity. At principal order a variation with derivative $`\xi_\mu Y`$ changes the gradient by rank one. Write $`b=\sum_\mu \xi^\mu N_\mu`$. Then $`\delta M=bY^T+Yb^T`$ and $`\delta\sqrt D=Y^T\Lambda b`$. In $`\delta(\Lambda b)`$ the term from $`\delta\sqrt D`$ cancels the term parallel to $`M^{-1}b`$. The symbol is $`\Lambda(\eta^{\mu\nu}\xi_\mu\xi_\nu-b^TM^{-1}b)=\Lambda g^{\mu\nu}\xi_\mu\xi_\nu`$. Both tangent directions therefore have the same characteristic cone. Lower-order terms still affect finite-frequency propagation.

### C. Balances and subtraction

The chain rule in $`e`$ and the equation give $`\partial_t e=\sum_i\partial_i(V\cdot\Lambda G_i)`$. Thus $`S_i=-\Pi\cdot G_i`$ is the energy flux as well as the spatial momentum density. For constant unit axis $`u`$, set $`q=u\cdot(N\times\Pi)`$ and $`j_i=-u\cdot(N\times\Lambda G_i)`$. The terms with second derivatives cancel by B. The remaining cross products sum to zero because $`(VV^T-\sum G_iG_i^T)\Lambda=(I-M)\Lambda`$ is symmetric. Consequently
```math
 e_t+\mathrm{div}\,S=0,\qquad q_t+\mathrm{div}\,j=0 .
```
In a moving region with normal speed $`v_n`$ the energy loss rate is the boundary integral of $`S\cdot\nu-v_n e`$. For a constant frequency $`a`$ and another solution as reference, $`\Delta e-a\Delta q`$ has flux $`\Delta S-a\Delta j`$. The subtraction does not make the two terms separately integrable. If $`a`$ varies, differentiating the product introduces additional terms.

For $`N=(\cos at,\sin at,0)`$ and $`|a|<1`$, $`G=0`$, $`D=1-a^2`$, $`\Pi=V/\sqrt{1-a^2}`$ and $`\nabla_t V=0`$. Thus $`e=(1-a^2)^{-1/2}-1`$, $`q_3=a/\sqrt{1-a^2}`$. Relative to itself both excesses vanish. In coordinates $`N=(\cos f\cos(at+\theta),\cos f\sin(at+\theta),\sin f)`$, set $`s=\sqrt{1-a^2}`$. Expanding the determinant to quadratic order and discarding the linear total derivative $`a\theta_t/s`$ gives
```math
 2\mathcal L^{(2)}=s^{-3}\theta_t^2-s^{-1}|\nabla\theta|^2
 +s^{-1}(f_t^2-a^2 f^2)-s|\nabla f|^2 .
```
The two variational equations give $`\omega^2=s^2|k|^2`$ and $`\omega^2=a^2+s^2|k|^2`$. The common principal cone alone does not establish two gapless branches when $`a\ne0`$.

For $`N=U(t-z)`$, $`M=I`$, $`\Pi=U'`$, and time and longitudinal terms cancel in B. Its work per transverse area is $`\int|U'|^2dz`$. A nonconstant such wave on an infinite transverse plane has infinite total work. For a constant equatorial phase gradient from $`\phi=t-kz`$, $`0<k<1`$, $`D=k^2`$ and longitudinal null speeds solve $`(1+k^2)c^2-2kc=0`$. A boost of speed $`k`$ gives phase $`\sqrt{1-k^2}\,t'`$. These are statements about a prescribed background.

## Reading order including prerequisites

- [0.1 · What is given?](#s0.1)
- [0.2 · How can one restart a solution?](#s0.2)
- [3.1 · How much does a square relax?](#s3.1)
- [3.2 · Which variations are allowed?](#s3.2)
- [3.3 · Does dependence on three coordinates imply full rank?](#s3.3)
- [3.4 · What survives averaging?](#s3.4)
- [3.5 · What does a second moment determine?](#s3.5)
- [3.6 · Can a cell switch its motion without changing its totals?](#s3.6)

<a id="main"></a>
## Main argument and supporting steps

<a id="s0.1"></a>
## 0.1 · What is given?

**Input** · Minkowski metric, one sphere map, pure root · smooth data on D>0.

Common results A.

Fix the signature $`(-,+,+,+)`$, one smooth $`N`$ with $`N^TN=1`$ and the graph metric $`g=\eta+dN^T dN`$. We vary $`\int(1-\sqrt{D})\,d^4x`$ with compact support, where $`D=-\det g>0`$. Smoothness and a positive determinant are hypotheses throughout the interval. No condition of perpetual regularity is built in. A background is a second solution used to define differences. It must be specified before integrating any density over an infinite domain.

In a local oriented orthonormal frame of the tangent plane write $`V=N_t`$, $`G_i=N_i`$, $`A=I+\sum_iG_iG_i^T`$ and $`M=A-VV^T`$. The determinant of $`I+UV`$ equals that of $`I+VU`$ for rectangular factors of compatible sizes. Applying this identity and then the rank-one determinant formula gives
```math
D=\det M=\det A(1-V^TA^{-1}V).
```
The matrix $`A`$ dominates the identity. Congruence by $`A^{-1/2}`$ leaves one eigenvalue equal to one and the other equal to $`1-V^TA^{-1}V`$, so both are positive. Positivity on the tangent plane justifies the following inverse.

**Boundary.** No selection of an action among alternatives.

<a id="s0.2"></a>
## 0.2 · How can one restart a solution?

**Identity** · smooth data on D>0.

Previous steps [0.1](#s0.1). Common results B.

Set $`\Lambda=\sqrt D M^{-1}`$. The determinant differential gives $`\Pi=\Lambda V`$ and spatial derivative of the Lagrangian $`-\Lambda G_i`$. Integration by parts with tangent variations yields $`\nabla_t\Pi=\sum_i\nabla_i(\Lambda G_i)`$ with the projected connection. Rank-one inversion gives $`\Pi=hA^{-1}V`$ with $`h=\det A/\sqrt D`$. Substituting for $`V`$ in the preceding formula for $`D`$ gives
```math
h^2=\det A+\Pi^TA\Pi,\qquad V=A\Pi/h,\qquad e=h-1.
```
The positive square root returns a unique tangent velocity for every finite tangent momentum. Its inverse is pointwise. It does not extend an evolving solution across a singularity.

For a derivative variation $`\xi_\mu Y`$ put $`b=\xi^\mu N_\mu`$. Variation of $`\Lambda b`$ includes $`\delta b=(\xi^\mu\xi_\mu)Y`$ and $`\delta M=bY^T+Yb^T`$. The terms along $`M^{-1}b`$ cancel. The result is $`\Lambda Y(\xi^\mu\xi_\mu-b^TM^{-1}b)`$. Inverting the graph metric identifies the scalar as $`g^{\mu\nu}\xi_\mu\xi_\nu`$. Its zero set is common to both tangent directions.

**Boundary.** Pointwise recovery does not guarantee a global trajectory.

<a id="s3.1"></a>
## 3.1 · How much does a square relax?

**Reduction** · theta-series degree-two square and translation corrector · prescribed periods or a chosen cover.

Previous steps [0.2](#s0.2). Common results B, C, N1.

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

Further arguments with their own hypotheses · [190](#p190)

<a id="s3.2"></a>
## 3.2 · Which variations are allowed?

**Identity** · prescribed periods or a chosen cover · separate competitor class or action, never an input to a pure-root claim.

Previous steps [3.1](#s3.1). Common results A.

A perturbation on the double cover of a period $`L`$ splits under translation by $`L`$ into $`(V(x)+V(x+L))/2`$ and $`(V(x)-V(x+L))/2`$. Translation-invariance of the Hessian about the repeated profile makes these two spaces orthogonal for the quadratic form. A minimum on the original cell controls only the first space. On an $`m`$-fold cover the corresponding projections are finite Fourier sums over translations. This accounts for precisely the new phase sectors that need checking.

The triangular certificates in 214 and 218 address specified lattices, degrees, cost parameters and classes of competitors. A strict gap at positive correction needs a bound uniform in that correction before passing to zero. A minimizer on one doubled lattice supplies no such general bound.

**Boundary.** Positivity on a fundamental cell need not extend to other phases.

Further arguments with their own hypotheses · [214](#p214) · [218](#p218)

<a id="s3.3"></a>
## 3.3 · Does dependence on three coordinates imply full rank?

**Identity** · specified regular locus and rank.

Previous steps [0.2](#s0.2). Common results B.

Write the spatial stress as $`T=\mathcal L I+B^T\Lambda B`$ with $`B`$ the two-by-three spatial derivative. If $`T`$ were pointwise scalar, the positive semidefinite part would also be scalar. Its rank is at most two, so it must vanish, and $`B=0`$. For a spatial average, the same argument works if all $`B`$ share a fixed kernel direction. The averaged positive part annihilates that direction. Its zero trace then forces the local positive traces to vanish almost everywhere.

Without that common direction the average of three equally weighted projections onto the coordinate planes is $`2I/3`$. This illustrates the algebraic loophole. It constructs no compatible gradient. To pass to a single field use a spatially varying kernel, such as the data in 248, then check variation on larger covers separately.

**Boundary.** An average of independent matrices need not be a field.

Further arguments with their own hypotheses · [248](#p248)

<a id="s3.4"></a>
## 3.4 · What survives averaging?

**Reduction** · periodic cube and six prescribed directions · limited small-amplitude lift of the indicated reduced system.

Previous steps [3.2](#s3.2). Common results B, C.

A concrete loss of closure is visible in the reduced three-direction problem in 550. For $`x=|A|^2`$, $`y=(1-x)/2`$, $`\delta=2(\arg B-\arg A)`$, the invariant is $`H=x^2+5y^2+6xy\cos\delta`$. Reversing $`\delta`$ preserves the intensities and this invariant, while $`x'=-6x(1-x)\sin\delta`$ changes sign. No autonomous law for these intensities and $`H`$ can assign both derivatives in the interior at nonzero sine.

For the specified small periodic family the transfer coefficient between orthogonal components is $`2/k^2-1`$. It vanishes at $`k=\sqrt2`$ and agrees with the parallel coefficient at $`k=1/\sqrt2`$. These are different tests. At the second value the two equal components remain equal. The calculation below eliminates the angle and recovers the period. Its approximation to the full equation is controlled on a growing interval in slow time, with fixed scale and small smooth data. Results for independently prescribed amplitude systems in 529–530 still require their own lifts.

### 550. Repeated exchange along three axes

For the specified small six-component periodic preparation the slow variable is $`\epsilon^2 k^3 t`$. The cross coefficient is $`2/k^2-1`$ for orthogonal directions and 3 for common directions. These coincide at $`k=1/\sqrt2`$. For the symmetric reduction of unit total, write $`y=(1-x)/2`$, $`\delta=2(\arg B-\arg A)`$. Then $`H=x^2+5y^2+6xy\cos\delta`$, $`x'=-6x(1-x)\sin\delta`$, $`\delta'=5-9x+6(2x-1)\cos\delta`$. Eliminating the angle gives $`(x')^2=4(H_+-H)(H-H_-)`$ with $`H_+=5/4+x/2-3x^2/4`$, $`H_-=5/4-11x/2+21x^2/4`$. Starting at $`x=1/2,\delta=0`$, solve $`H_+=H`$ and integrate one round trip. The cosine substitution removes the endpoint singularities. The script recomputes the roots and period. The lift requires small smooth data at fixed scale and $`\epsilon^2 k^3 t\le c_*\log(1/\epsilon)`$. This allows a growing number of exchanges as amplitude decreases. Perpetual recurrence at fixed amplitude remains open.

**Boundary.** Control on growing slow intervals is distinct from eternal recurrence.

Further arguments with their own hypotheses · [403](#p403) · [527](#p527) · [529](#p529) · [530](#p530) · [542](#p542) · [548](#p548) · [550](#p550)

<a id="s3.5"></a>
## 3.5 · What does a second moment determine?

Prior steps · [0.2](#s0.2) · [3.2](#s3.2)

Take four equal-weight unit columns in three dimensions. Write their matrix as X. Vanishing mean gives $`X\mathbf1=0`$ and isotropic covariance gives $`XX^t=(4/3)I`$. Hence $`(3/4)X^tX`$ is a rank-three orthogonal projection with kernel spanned by the constant vector. Every distinct pair has scalar product −1/3. The four directions are fixed up to an orthogonal transformation and permutation. Enlarging the allowed number of directions destroys uniqueness. Six opposite coordinate directions have the same normalized first two moments. Neither moment measures perturbation growth. In a separate periodic construction inverse images over different regular values return in cycles of lengths 2, 3 and 5. Their simultaneous return needs 30 field periods. This count cannot evaluate $`\int \Pi\cdot dN`$.

**Limit.** Moment symmetry and a return of the field do not establish stability or return of labels.

Further arguments with their own hypotheses · [555](#p555) · [566](#p566) · [569](#p569)

<a id="s3.6"></a>
## 3.6 · Can a cell switch its motion without changing its totals?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [3.5](#s3.5). Common results B, C.

A small initial error can produce a transition between two great-circle motions while retaining mechanical data, winding and total internal moment. Compare characteristic angles with opposite changes of the second profile and follow the solution across the cell. Test the switch in the field itself.

For the quantitative test use study 709 and inspect `E`, `P`, `growth`, `length`, `rows`, `slope`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The spatial cell and characteristic preparation are part of the construction.

[Reproduction](../survival/README.md) · [Study 709](#p709)

<a id="details"></a>
## Selected studies

These are excerpts from the local treatments. For the notation preceding an excerpt, follow its source link. Numbers refer to the study sequence. Omitted material remains omitted. Where the argument depends on a missing table or a separate calculation the excerpt cannot certify that step.

<a id="p190"></a>
[Source 190](../studies/LIII.md#p190) · [Contents](#main)

## 2. Periodic Cell Invariants, Pure-Root Bloch Correctors, Modulations, and Non-Abelian Defect Orbits (Package 190)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Two-Point Orbit Reconstruction, Primary/Secondary Homotopy Classification, and Exact Rank-4 Average-Form Criterion).**
*Let $`N : \mathcal{D} \to S^2`$ be a smooth map on a periodic domain (or spacetime history) with two-point kernel $`K(x, y) = N(x)\cdot N(y)`$, pullback metric $`G_{\mu\nu} = \partial_\mu N\cdot\partial_\nu N`$, and area 2-form $`\omega = N^*\sigma`$ ($`\int_{S^2}\sigma = 4\pi`$):*
1. *(Complete $`O(3)`$/$`SO(3)`$ reconstruction vs. insufficiency of single-point jets.) On any countable dense grid, sequentially selecting pivot points that increase the Gram rank up to $`\ell \le 3`$ produces a positive definite $`\ell\times\ell`$ Gram block $`A`$ and inner-product columns $`c(x)`$ satisfying $`K(x, y) = c(x)^{\mathsf{T}} A^{-1} c(y)`$, which determines $`N`$ uniquely up to global $`O(3)`$ isometry (and up to $`SO(3)`$ upon adding a single orientation sign bit for $`\ell = 3`$). Conversely, all single-point scalar jet invariants of all orders together with all single-point target moments $`\langle N^{\otimes k}\rangle`$ fail to fix $`N`$ up to isometry (explicit counterexample: permuting disjoint identical flat-ended meridional excursions with unequal spacing preserves $`G`$, $`\omega = 0`$, and every target moment while altering $`K`$). For every smooth map, $`\mathrm{rank}\,G \le 2`$, $`\omega_{ij}\omega_{kl} = G_{ik}G_{jl} - G_{il}G_{jk}`$, $`d\omega = 0`$, and $`\omega \wedge \omega = 0`$ pointwise.*
2. *(Homotopy sectors on $`T^2`$ and $`T^3`$.) On $`T^2`$, the primary flux integer $`c = [\omega/(4\pi)] \in \mathbb{Z}`$ classifies homotopy classes completely. On $`T^3`$, fixing the primary flux vector $`c = (c_1, c_2, c_3) \in \mathbb{Z}^3`$ leaves a secondary homotopy torsor over $`\mathbb{Z}/(2\gcd(c)\mathbb{Z})`$ (reducing to the Hopf integer $`H = \int_{T^3} A \wedge dA/(4\pi)^2 \in \mathbb{Z}`$, $`dA = \omega`$, when $`c = 0`$; for $`c \neq 0`$, no canonical absolute integer linking exists without a basepoint).*
3. *(Exact rank-4 spatial-average criterion.) Writing $`E_i = \omega_{0i}`$ and $`B = (\omega_{23}, \omega_{31}, \omega_{12})`$, the Pfaffian of the spatially averaged 2-form on $`T^3`$ satisfies $`\langle E\rangle\cdot\langle B\rangle = -\sum_i \mathrm{cov}(E_i, B_i)`$ and vanishes identically for static maps, $`c = 0`$ maps, uniform drifts, global target rotations, and 2D-independent histories. On a given spatial slice with constant average flux $`\bar B_i = 4\pi c_i/(L_j L_k)`$ and free tangent velocity $`U`$,*

```math
\bar E \cdot \bar B = \bigl\langle N \cdot \bigl(U \times dN(\bar B)\bigr)\bigr\rangle,
```

   *so rank `4` of the spatial average is achievable (with $`D > 0`$ via $`U = \varepsilon\,dN(\bar B) \times N`$) **if and only if** $`dN(\bar B) \not\equiv 0`$. By contrast, on a fixed periodic torus any single linear variation $`\delta\omega = d\ell`$ ($`\ell_i = N\cdot(V \times \partial_i N)`$) has $`\delta\bar B = 0`$ and hence $`\mathrm{rank}(\delta\bar\omega) \le 2`$, whereas two-scale slow modulation $`\delta\Omega = d_X\langle\ell\rangle`$ can attain rank `4` whenever $`\mathrm{span}\{\langle\ell(V)\rangle\}`$ has dimension at least `2` across four independent slow coordinates.*

**Theorem 2.2 (Degree Lower Bounds, Exact Pure-Root Holomorphic Flat Bands and Theta Corrector, and Small $`\alpha`$ Primitive-Cell Local Minimality).**
*Consider static periodic maps on $`T^2`$ (area $`S`$, degree $`m`$) or $`T^3`$ (primary flux vector $`J = (\omega_{23}, \omega_{31}, \omega_{12})`$) for $`\alpha \ge 0`$:*
1. *(Exact topological energy lower bounds.) Since $`B \ge 2\lvert j\rvert`$ ($`j = \omega_{12}`$) and $`\sqrt{A} \ge 1 + \lvert j\rvert`$ on $`T^2`$, and $`B \ge 2\lvert J\rvert`$ on $`T^3`$,*

```math
W \ge 4\pi\lvert m\rvert + \frac{\alpha}{1 + 2\alpha}\frac{(4\pi m)^2}{S}\quad(\text{on } T^2), \qquad \frac{W}{\mathrm{Vol}} \ge \lvert\langle J\rangle\rvert + \frac{\alpha}{1 + 2\alpha}\lvert\langle J\rangle\rvert^2\quad(\text{on } T^3).
```

   *For $`\alpha > 0, m \neq 0`$, equality on $`T^2`$ is impossible for any smooth map (constant nonzero Jacobian would make $`T^2 \to S^2`$ a covering). For $`\alpha = 0`$, equality requires (anti-)holomorphicity, attained for every $`\lvert m\rvert \ge 2`$ by elliptic functions and strictly unattained (infimum $`4\pi`$) for $`\lvert m\rvert = 1`$ (proved by a stereographic $`\varepsilon/z`$ disk cap glued at cost $`O(\varepsilon^2)`$).*
2. *(Exact $`4m`$ pure-root flat Bloch bands and analytic corrector.) At $`\alpha = 0`$, near any smooth holomorphic degree $`m > 0`$ map on $`T^2`$ (or its $`z`$-independent 3D stack), $`J v = N \times v`$, $`N_y = J N_x`$, $`j = \lvert N_x\rvert^2 = \lvert N_y\rvert^2`$, $`A = (1 + j)^2`$, $`M = I`$, and $`\sqrt{A} - 1 - j = \lvert N_x + J N_y\rvert^2/(\sqrt{A} + 1 + j)`$, giving the exact second variation*

```math
\delta^2 W = \int\left[\frac{\lvert(\nabla_x + J\nabla_y)V\rvert^2}{1 + j} + \lvert\partial_z V\rvert^2\right]
```

   *(and its Hermitian Bloch twist $`\nabla \mapsto \nabla + i\kappa`$ for all real quasimomenta $`\kappa`$, precluding any negative mode on every multiple torus at $`\alpha = 0`$). Because $`E = N^* TS^2`$ has degree $`2m > 0`$, $`\bar\partial`$ on $`E`$ has zero cokernel and exact complex kernel dimension $`2m`$ uniformly for every flat unitary twist $`(\kappa_x, \kappa_y)`$; combining conjugate blocks produces **exactly $`4m`$ flat bottom branches** with $`\omega^2 = \kappa_z^2`$ (identically `0` in 2D) and countably many gapped upper branches with directional group velocity norm $`\le 1`$. On the square degree-2 cell with complex coordinate $`z_0 = x + iy`$ and $`w = \sqrt{2}\,\vartheta_4(\pi z_0/L\mid i)^2/\vartheta_1(\pi z_0/L\mid i)^2 - 1`$, the explicit periodic corrector*

```math
Z = \frac{\pi}{L}\frac{\vartheta'_1(\pi z_0/L)}{\vartheta_1(\pi z_0/L)} + \frac{2\pi i y}{L^2}, \qquad \chi = \frac{L^2}{2\pi}(\mathrm{Re}\,Z\,N_x + \mathrm{Im}\,Z\,N_y), \qquad (\nabla_x + J\nabla_y)\chi = -N_x,
```

   *cancels the frozen longitudinal stiffness $`\langle j/(1 + j)\rangle > 0`$ (`0.132438637`) identically to `0` under $`V = N_x + i\delta\chi`$. Moreover, along $`z`$, every smooth family of flat static solutions parameterized by $`z \mp t`$ is an exact 3+1 solution, and pure-root planar shifts $`u(t, z)`$ have exact restricted excess density $`(1 + j)[\sqrt{\det(I + j H/(1 + j))} - 1]`$, $`H = u_z u_z^{\mathsf{T}} - u_t u_t^{\mathsf{T}}`$ (requiring normal-complement elimination $`-\frac{1}{2}\langle Q f, R Q f\rangle`$ for fourth-order head-on collisions).*
3. *(Small $`\alpha`$ continuation and local minimality on the primitive square cell.) On the square degree-2 map, coordinate inversion and the two joint half-shifts (which descend to orthogonal $`\pi`$-rotations on $`S^2`$, enforcing $`\langle N\rangle = 0`$) eliminate the entire 8-dimensional kernel at $`\alpha = 0`$ (2 translations, 3 rotations, 3 Möbius height gradients), so the implicit function theorem in Hölder spaces $`C^{2,\gamma} \to C^{0,\gamma}`$ produces a smooth symmetric stationary branch for all sufficiently small $`\alpha > 0`$. On the primitive cell, the first-order reduced cost $`\alpha\int j^2`$ along Möbius boosts $`h`$ has second derivative $`\int j^2(20 h^2 - 4)`$ with pushforward sphere weight $`\propto \sqrt{(1 - X^2)(1 - Z^2)}\,dS`$, mean weight $`\le \langle(1 + Y^2)/2\rangle = 2/3`$, and exact moment lower bounds*

```math
\bigl\langle X^2\sqrt{(1 - X^2)(1 - Z^2)}\bigr\rangle \ge \bigl\langle X^2\sqrt{1 - X^2}(1 - Z^2)\bigr\rangle = \frac{1}{2}\int_0^1 x^2\sqrt{1 - x^2}(1 + x^2)\,dx = \frac{3\pi}{64} > \frac{2}{15}, \qquad \bigl\langle Y^2\sqrt{(1 - X^2)(1 - Z^2)}\bigr\rangle \ge \langle Y^4\rangle = \frac{1}{5},
```

   *so all three normalized moments strictly exceed `1/5` ($`\ge 9\pi/128`$ for $`X, Z`$ and $`\ge 3/10`$ for $`Y`$). Hence the primitive square cell is a **strict local minimum modulo the 5 exact symmetries** for all sufficiently small $`\alpha > 0`$ (without covering period doubling, where the $`\alpha = 0`$ kernel is larger).*

**Theorem 2.3 (Exact Meridional & Time-Running Cell Classes, Long-Wave Pulsation Speed vs. Finite $`k`$ Instability, and Exact Spiral Spectrum & Counter-Wave Expansion).**
1. *(Static meridional class and instability.) The ansatz $`N = (\sin f(x)\cos qy, \sin f(x)\sin qy, \cos f(x))`$ satisfies the longitude equation identically and admits exact periodic zero-mean sign-changing area solutions for all $`\alpha \ge 0`$ via the strictly decreasing first integral $`c_* = [\sqrt{(1 + h)/(1 + v^2)} + \alpha(1 + h)(1 - v^2)]/(1 + 2\alpha)`$ ($`v = f' > 0, h = q^2\sin^2 f`$). At $`q = 0.45, L_x = \pi/q, L_y = 2\pi/q`$ ($`\alpha = 0, 0.04`$), $`\min v > q`$ forces $`N\cos\tau + e_\varphi\sin\tau`$ to have strictly negative second variation on both the primitive and doubled cells.*
2. *(Periodic time-running pulsation and subluminal long-wave speed.) The ansatz $`N = (\cos f\cos qx, \cos f\sin qx, \sin f)`$, $`f = f(t, y)`$, satisfies $`D = A(1 + f_y^2 - f_t^2)`$ ($`A = 1 + q^2\cos^2 f`$) with conserved $`E + F_\alpha(1) = [\sqrt{A/(1 - v^2)} + \alpha A(1 + v^2)]/(1 + 2\alpha)`$ ($`v = f_t`$) and smooth $`T`$-periodic time-running orbits whenever $`E + F_\alpha(1)`$ exceeds the rest maximum. In the invariant modulation sector $`h(t)e^{iky}`$, the symplectic monodromy matrix $`S_k`$ satisfies $`S_0 = \begin{pmatrix}1 & -T'(E)\\ 0 & 1\end{pmatrix}`$ ($`T'(E) = -\oint df/(M v^3) < 0`$) and*

```math
\mathrm{tr}\,S_k = 2 + k^2 T'(E)\int_0^T A c\,v^2\,dt + O(k^4), \qquad c_{\mathrm{slow}}^2 = -\frac{T'(E)}{T^2}\int_0^T A c\,v^2\,dt > 0,
```

   *which is strictly subluminal ($`c_{\mathrm{slow}}^2 < 1`$) for the benchmark start ($`q = 0.5, f(0) = 0.45, v(0) = 0.63`$ at $`\alpha = 0, 0.04`$), while finite wavenumbers exit the stability interval with $`\mathrm{tr}\,S_k > 2`$ (witnessed numerically at $`k = 32/37`$ by midpoint-monodromy and 4-cycle integration, not interval-certified, showing that long-wave stability misses finite $`k`$ parametric instability).*
3. *(Exact spiral spectrum and nonlinear counter-wave expansion.) On the rank-1 equatorial spiral $`\varphi = q x + a t`$, $`P = q^2 - a^2`$, $`B = 1 + P > 0`$, $`\beta = c'(B)/c(B) = -[2B(1 + 2\alpha\sqrt{B})]^{-1}`$, co-moving perturbation variables $`(\psi, z)`$ have exact constant-coefficient symbols $`(H, \mu) = (\eta + 2\beta p\otimes p, 0)`$ and $`(B\eta - p\otimes p, -P)`$ with zero Bloch corrector. For timelike spirals ($`a^2 > q^2`$, e.g. $`q = 0.5, a = 0.75`$), both spatial blocks are positive definite, yielding one gapless phase branch, one gapped latitudinal branch with gap $`\sqrt{(a^2 - q^2)/(1 + q^2)}`$, and causal group velocities $`\lvert v_g\rvert \le 1`$ (whereas static spirals $`a = 0, q \neq 0`$ are linearly unstable with $`\omega^2 = (K_x^2 + B\lvert K_\perp\rvert^2 - q^2)/(1 + q^2) < 0`$ inside the ellipsoid). For counter-propagating $`\psi`$ and $`z`$ trains of amplitude $`\varepsilon`$, the $`O(\varepsilon^2)`$ ($`\psi z`$) and $`O(\varepsilon^3)`$ ($`\psi^2 z`$) coefficients are governed by exact hyperbolic Taylor differentiation of $`(CT)_t = (CY)_y`$ and $`[C((A + Y^2)z_t - T Y z_y)]_t = [C((A - T^2)z_y + T Y z_t)]_y + C(D_0 - 1)z`$ on fixed smooth intervals.*

**Theorem 2.4 (Non-Abelian Orbit Homotopy Groups and Ambiguity of Unspecified Defect Work).**
*Let $`G = T^d \times SO(3)`$, $`\Gamma \subset G`$ be the full pattern stabilizer, $`H \subset \mathbb{R}^d \times SU(2)`$ its preimage, and $`H_0`$ the identity component of $`H`$.*
1. *(Exact orbit homotopy groups.) The bundle sequence yields*

```math
\pi_1(G/\Gamma) = \pi_0(H), \qquad \pi_2(G/\Gamma) = \pi_1(H_0), \qquad \pi_3(G/\Gamma) = \mathbb{Z}/\mathrm{im}\bigl[\pi_3(H_0) \to \pi_3(SU(2))\bigr].
```

   *For every nonconstant smooth periodic map, two non-collinear target values eliminate pure target stabilizers, making $`H_0`$ contractible, so $`\pi_2(G/\Gamma) = 0`$ and $`\pi_3(G/\Gamma) = \mathbb{Z}`$. Specifically: constant map $`(0, \mathbb{Z}, \mathbb{Z})`$; 1D spiral $`(\mathbb{Z}_2, 0, \mathbb{Z})`$; meridional runner $`(\mathbb{Z}\times\mathbb{Z}_2, 0, \mathbb{Z})`$; generic primitive map $`(\mathbb{Z}^d\times\mathbb{Z}_2, 0, \mathbb{Z})`$; and the square degree-2 holomorphic cell and its small $`\alpha`$ symmetric branch have the **non-Abelian** fundamental group*

```math
\pi_1(G/\Gamma) = \bigl\langle u, v, c \;\big|\; c^2 = 1,\; c\text{ central},\; [u, v] = c \bigr\rangle, \qquad \pi_2(G/\Gamma) = 0, \qquad \pi_3(G/\Gamma) = \mathbb{Z},
```

   *because the lifts of the two orthogonal half-shift $`\pi`$-rotations anti-commute in $`SU(2)`$.*
2. *(Contrasting defect-work regimes.) On the static equatorial spiral, $`\varphi = qx + m\arg(y + iz)`$ is an exact exterior solution for every $`\alpha \ge 0`$ with logarithmic excess per unit length $`2\pi F'_\alpha(1 + q^2) m^2 \ln R + O(1)`$ (and $`4\pi F'_\alpha(1 + q^2)\ln R + O(1)`$ for an opposite unit pair; equatorial minimum on annuli, though unstable in full $`S^2`$). By contrast, on the pure-root ($`\alpha = 0`$) holomorphic degree $`m`$ background, $`N_0(\xi + B\log\xi/(2\pi i))`$ realizes a single-valued outer dislocation with **identically zero excess density** $`\sqrt{A} - 1 - j \equiv 0`$ relative to oriented area, while smooth periodic filling of the core solid torus is obstructed by Stokes' theorem (degree $`\pm m`$ on meridian $`\times`$ period). On the constant-map orbit, spherical shells of degree $`d`$ grow linearly ($`\ge 4\pi\lvert d\rvert + 4\pi\alpha d^2/[(1 + 2\alpha)r^2]`$ per $`dr`$, opposite pairs $`\Theta(R)`$), while $`\pi_3`$ textures have finite isolated excess and identically zero interaction when disjoint. Hence homotopy labels alone do not determine a universal pair potential without fixing core fillability, boundary class, and background stability.*

### Tier II — Primary-Verified Data Tables (Package 190)

#### Table 1. Package 190: Pure-Root Theta Corrector, $`2\times 1`$ Anti-Periodic Ritz & Finite-Difference Curvature ($`\alpha = 0.04`$), Free Growth, and Relaxation Control

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Residual |
|---|---|---|---|---|
| Theta corrector (`correct.json`) | $`n = 16 / 32 / 64`$, $`\alpha = 0`$ | frozen: `0.132438639` / `0.132438637` / `0.132438637` | corrected: `5.324e-07` / `1.234e-16` / `3.679e-26` | mass `0.159154943`, sup `3.281e-12` ($`n = 64`$) |
| $`2\times 1`$ anti-periodic Ritz (`ritz-48-10`) | $`n = 48`$, $`\alpha = 0.04`$, sector `10` | Ritz 1, 2: `-0.000222335`, `-0.000222335` | FD `h = 0.001 / 0.0005`: `-0.000222265`, `-0.000222316` | $`r_1 = 9.311\times 10^{-11}`$, res `5.035e-05` |
| $`2\times 1`$ anti-periodic Ritz (`ritz-80-10`) | $`n = 80`$, $`\alpha = 0.04`$, sector `10` | Ritz 1, 2: `-0.000195259`, `-0.000195259` | FD `h = 0.001 / 0.0005`: `-0.000195155`, `-0.000195229` | $`r_1 = 7.332\times 10^{-10}`$, res `4.424e-05` |
| $`2\times 1`$ anti-periodic Ritz (`ritz-128-10`) | $`n = 128`$, $`\alpha = 0.04`$, sector `10` | Ritz 1, 2: `-0.000185979`, `-0.000185979` | FD `h = 0.001 / 0.0005`: `-0.000185867`, `-0.000185942` | $`r_1 = 8.555\times 10^{-10}`$, res `4.223e-05` |
| Primitive vs. checkerboard (`ritz-80-00 / 11`) | $`n = 80`$, $`\alpha = 0.04`$, sectors `00` / `11` | `00` Ritz 1: `-3.435e-13` (5 near-zero modes) | `11` Ritz 1: `0.00147956`, FD `0.00147958` | `00` FD `7.994e-09`; `11` res `4.162e-04` |
| Free anti-periodic release (`negative-48/80/128-1`) | $`t = 0 \to 48`$, $`h = 0.005`$, $`\alpha = 0.04`$ | `n = 48`: `1.263427`, `n = 80`: `1.230149` | `n = 128`: `1.218823` (start `0.999986`) | end deg `3.996046` ($`n = 128`$), $`\min D = 1.000152`$ |
| Relaxed vs. unrelaxed control (`cont-80-0-1 / 1-1`) | $`n = 80`$, $`\alpha = 0.04`$, $`t = 16`$ | $`W`$: `25.341229` $`\to`$ `25.340499`, shift `0.005392` | relaxed drift `3.985e-11` (single cell) | unrelaxed double-cell drift `0.003677` |

#### Table 2. Package 190: Modulated Pulsation Floquet Traces, Counter-Propagating Spiral Wave Trains, 3D Rank-4 Stack, and Spiral Defect Excess

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Scaling |
|---|---|---|---|---|
| Pulsation monodromy (`mono-0.0 / 0.04`) | $`k = 32/37 \approx 0.864865`$, $`n = 8192`$ | $`\alpha = 0`$: $`T = 9.554427`$, $`\mathrm{tr}(k) = 2.399975`$ | $`\alpha = 0.04`$: $`T = 9.536830`$, $`\mathrm{tr}(k) = 2.428867`$ | det err `7.749e-14` / `4.219e-14` |
| Pulsation 4-cycle free growth (`pulse-test-128-*`) | $`n = 128`$, $`n_y = 74`$, $`t = 4T`$ | $`\alpha = 0`$: $`df(4T) = 10.833785`$ | $`\alpha = 0.04`$: $`df(4T) = 11.725436`$ | $`\min D = 0.561964`$ / `0.558736` |
| Counter-wave trains 8-per (`waves-96`, `jet` 8-per) | $`n = 96`$, $`\varepsilon = 0.02`$, $`t = 6`$, $`\alpha = 0 / 0.04`$ | $`\lvert C_{11}\rvert`$: `0.057732` (err `0.002950`) / `0.058547` (`0.002946`) | $`\lvert C_{21}\rvert`$: `0.008740` (err `0.000523`) / `0.008919` (`0.000510`) | pred `11`: `0.057646` / `0.058460`; `21`: `0.008736` / `0.008914` |
| Counter-wave trains 16-per (`waves-64`, `jet` 16-per) | $`n = 64`$, $`\varepsilon = 0.02`$, $`t = 6`$, $`\alpha = 0 / 0.04`$ | $`\lvert C_{11}\rvert`$: `0.032055` (err `0.006807`) / `0.032520` (`0.006798`) | $`\lvert C_{21}\rvert`$: `0.002425` (err `0.001231`) / `0.002473` (`0.001198`) | pred `11`: `0.031919` / `0.032382`; `21`: `0.002422` / `0.002470` |
| 3D rank-4 deformed stack (`cell-rank-36-*` / `stack-48`) | $`36^3`$ ($`t = 8`$) / $`48^3`$ ($`t = 6`$, `both`) | `rank` $`\mathrm{Pf}(0) = 0.00112601`$, $`\mathrm{Pf}(8) = -0.00012431`$ ($`\alpha = 0`$) | $`\alpha = 0.04`$: $`\mathrm{Pf}(8) = -0.00012541`$, deg `1.975063` | `stack-48`: $`\mathrm{Pf}(0) = -7.957\times 10^{-5}`$, $`\mathrm{Pf}(6) = -5.707\times 10^{-6}`$ |
| Equatorial spiral defects (`defect-24-0.0 / 0.04`) | $`n = 24`$, $`q = 0.5`$, $`R = 4 \to 32`$ | $`\alpha = 0`$: single `9.504286`, slope `2.808534` (exact `2.809926`) | $`\alpha = 0.04`$: single `9.607137`, slope `2.833188` (exact `2.834494`) | pair slope `5.663763` / `5.710629` |

---

<a id="p214"></a>
[Source 214](../studies/LIX.md#p214) · [Contents](#main)

## 2. Uniform Continuous-Phase Bloch Stability, Scale-Separation Limit, and Symmetry-Protected Angular Crossings (Package 214)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Exact Integer-Fourier / Bernstein Continuous-Phase Certificate, Uniform All-Phase Bloch Stability of the True Continued Branch, and Scale-Separation Uniformity).**
*Fix the nondegenerate Eisenstein triangular lattice $`\Lambda = (1, \tau)`$ ($`\tau = (1 + i\sqrt{3})/2`$) and let $`m : \mathbb{C}/\Lambda \to S^2`$ be the tetrahedral holomorphic degree-$`2`$ cover (using auxiliary half-period coordinate $`z = 2(x + iy)`$ so $`j`$ retains physical factor $`4`$ and is invariant under half-period shifts, $`\pi/3`$ rotation, and reflection).*
1. *(Exact 8-dimensional kernel and 2-level Klein reduction.) At $`\alpha = 0`$, the transverse quadratic form on $`D > 0`$ is $`\langle \lvert\mathcal{D}_p V\rvert^2/(1 + j)\rangle`$ with $`\mathcal{D}_p = (\nabla_x + ip_x) + J(\nabla_y + ip_y)`$ ($`J V = m \times V`$) obeying $`\mathcal{D}_p \mathcal{D}_p^\dagger = -(\nabla^p)^2 + j`$; since $`j > 0`$ a.e., $`\mathcal{D}_p`$ has zero cokernel. For every Bloch phase $`p = 2\pi(b_1, b_2)`$ on the full lattice, the complexified real kernel $`K(p) = \ker L_0(p)`$ has exact dimension $`8`$, decomposing into four 2-dimensional blocks indexed by the half-period characters $`\beta_i = (b_i + \nu_i)/2`$ ($`\nu_i \in \{0, 1\}`$). In stereographic coordinates $`\delta w = w' f`$, each character space is complex 1-dimensional, spanned by the explicit quasi-periodic section*

```math
f(z) = e^{-c\lvert\delta\rvert^2/2 - c\bar\delta z}\,\frac{\sigma(z + \delta)}{\sigma(z)}, \qquad \delta = X + \tau Y = -\beta_2 + \tau\beta_1, \qquad c = \frac{\pi}{\Im\tau},
```

   *with Weierstrass-normalized $`\sigma(z) = e^{c z^2/2}\theta_1(z\mid\tau)/\theta'_1(0\mid\tau) = z + O(z^7)`$ and partner $`g(z) = f(-z)`$. On the holomorphic manifold, the second variation of $`\mathcal{U} = \langle j^2\rangle`$ in each opposing pair reduces to the two exact scalars*

```math
M = \mathcal{U}_{f\bar f} = \langle j^2 \lvert f'\rvert^2\rangle = \langle\partial\bar\partial(j^2)\lvert f\rvert^2\rangle, \qquad Q = \mathcal{U}_{fg} = 2 G_0(6 a_{-1} a_3 - a_1^2), \qquad n = \frac{1}{4}\langle j\lvert f\rvert^2\rangle,
```

   *where $`f(z) = \sum_{l \ge -1} a_l z^l`$, yielding the exact leading $`O(\alpha)`$ eigenvalue pair $`2(M \pm \lvert Q\rvert)/n`$ at every fixed Bloch phase. With $`q_k = m^2 - mn + n^2`$ ($`k = (m, n)`$), $`\eta = e^{-\pi/\sqrt{3}}`$, $`H_k = (-1)^{q_k}\eta^{q_k}`$, $`R_k = \eta^{2 q_k}`$, $`S = R^{-4}`$, $`C = 4/c`$, $`G = \langle S H^2\rangle`$, and $`d_H = H_{11}(0) = \sum -4 q_k H_k > 0`$, the dimensionless quantities $`m_* = M/[G_0(c/2)^2]`$, $`q_* = Q/[G_0(c/2)^2]`$, and $`P(\delta) = m_*^2 - \lvert q_*\rvert^2`$ admit exact absolutely convergent Fourier series (`FOURIER.md`).*
2. *(Zero-missed-phase integer-Fourier and Bernstein positivity certificate.) Setting $`a = \cos\pi(X + Y)`$ and $`b = \cos\pi(X - Y)`$, lattice reflection and inversion symmetrize $`P`$ into Chebyshev products covered by four patches $`(a, b) = (u, \pm u v)`$ and $`(u v, \pm u)`$ on $`[0, 1]^2`$. Using pure integer arithmetic at scale $`D = 10^{36}`$ (truncating $`H`$ at $`q \le 48`$, $`R`$ at $`q \le 16`$, non-cyclic $`S = R^{-4}`$ at $`q \le 324`$ with verified convolution residual $`\|R_{\mathrm{fin}}^4 S_{\mathrm{fin}} - 1\|_1 < 10^{-22}`$, and polynomial cut $`q \le 31`$ with weighted $`C^2`$ tail $`< 5 \times 10^{-6}`$ via Markov's inequality on $`[-1, 1]^2`$), removing exact symmetry zeros yields a polynomial $`T_0`$ with $`\|P - T_0\|_{C^2} < 10^{-4}`$ whose integer Bernstein coefficients satisfy $`T_0/u^2 - \tfrac{1}{10}(2 - u - v)^{\kappa_{\pm}} \ge 0`$ immediately at subdivision depth `0` on all four patches ($`\kappa_+ = 2`$ on the two `+` patches, $`\kappa_- = 1`$ on the two `−` patches), proving rigorously for **all** continuous phases*

```math
P(\delta) \ge 0.09\,u^2(2 - u - v)^{\kappa_{\pm}} \qquad \text{on every patch } (u, v) \in [0, 1]^2,
```

   *with sharp quartic vanishing $`O(\lvert\delta\rvert^4)`$ at the trivial phase and sharp quadratic vanishing $`O(\lvert\delta\rvert^2)`$ at all three half-period phases (requiring zero FFT accuracy assumptions).*
3. *(Uniform Schur-complement elimination and inversion-parity protection on the true continued branch.) By the implicit function theorem normal to the holomorphic manifold ($`H^k \to H^{k-2}, k \ge 5`$) and nondegeneracy of the three conformal Möbius second variations ($`8 G_0/3 > 0`$ by tetrahedral isotropy), the static map continues smoothly to an exact stationary branch $`m_\alpha = m + O(\alpha)`$ preserving all joint isometries of $`m`$. Eliminating $`K(p)^\perp`$ via the exact spectral-zero Schur complement yields $`S(p, \alpha) = \alpha[B(p) + \alpha R(p, \alpha)]`$ with $`R`$ smooth in $`p`$ on local orthonormal frames (no eigenvector smoothness across crossings assumed), where $`B(p)`$ coincides with the holomorphic leading matrix at all phases by rational-cover density and normal stationarity. Near $`p = 0`$, the four Klein 2×2 blocks are preserved identically by $`L_\alpha(p)`$ and $`S(p, \alpha)`$; spatial inversion acts as $`-1`$ on the translation block and $`+1`$ on each of the three rotation-conformal blocks, forcing **every reduced matrix $`S(p, \alpha)`$ to be strictly even in $`p`$** (a conclusion not obtainable from spectral reality alone). Aligning the five exact zero modes at $`p = 0`$ by a $`p`$-independent unitary $`1 + O(\alpha)`$ yields*

```math
\frac{S_{\mathrm{new}}(p, \alpha)}{\alpha} = B(p) + \mathrm{diag}\bigl(0, O(\alpha)\bigr) + O\bigl(\alpha\lvert p\rvert^2\bigr)
```

   *(with zero constant shift in the translation block and $`O(\lvert p\rvert^2)`$ lower-upper coupling in the rotational blocks). Together with the global lower bound $`B(p) \ge c(\lvert p\rvert^2 I + \mathrm{diag}(0, 1))`$ near $`p = 0`$ and strict positivity on compact subsets away from $`p = 0`$, there exists a **single uniform constant $`\alpha_* > 0`$** such that for all $`0 < \alpha < \alpha_*`$ the second variation of $`m_\alpha`$ is nonnegative across **all** Bloch phases $`p`$ (including paths $`\lvert p\rvert \ll \sqrt{\alpha}`$ and arbitrarily fast approaches to $`p = 0`$), with exact longitudinal extension $`\omega^2 = k_z^2 + \omega_\perp^2(p)`$ because the longitudinal and kinetic matrices coincide identically as $`K_\alpha = 2 D F'_\alpha(D)(I + m_{\alpha,x} m_{\alpha,x}^{\mathsf{T}} + m_{\alpha,y} m_{\alpha,y}^{\mathsf{T}})^{-1}`$. On any fixed finite cover, $`m_\alpha`$ is a strict local minimum modulo isometries (the neighborhood radius is not claimed uniform in cover degree; on open space only spectral nonnegativity is proved, not global or nonlinear stability, and no numerical lower bound on $`\alpha_*`$ is computed).*
4. *(Scale-separation uniformity for all finite $`\alpha > 0`$ and free-period incompatibility.) Writing $`t = L^{-2} \in [0, T]`$, $`\beta = \alpha/(1 + 2\alpha) \in [0, 1/2]`$, and $`\rho = \beta t`$, let $`m_x, m_y, j = m \cdot (m_x \times m_y)`$ be evaluated in **unit-period coordinates** (so the physical determinant is $`D = 1 + t(\lvert m_x\rvert^2 + \lvert m_y\rvert^2) + t^2 j^2`$). Then the rescaled cell density obeys the exact identity*

```math
\frac{F_\alpha(D) - F_\alpha(1)}{t} = j + \left[\frac{1 - 2\beta}{\sqrt{D} + 1 + t j} + \beta\right]\lvert m_x + m \times m_y\rvert^2 + \beta t\,j^2.
```

   *Both boundary edges $`t = 0`$ and $`\beta = 0`$ share the identical holomorphic minimum manifold and uniform normal invertibility; hence for every $`T < \infty`$ there exists $`\rho_*(T) > 0`$ such that for all $`0 < t \le T`$ and $`0 < \rho < \rho_*(T)`$, the true continued branch has nonnegative second variation at every Bloch phase with the same five zero modes. Because $`\beta < 1/2`$, taking $`L`$ sufficiently large guarantees all-phase Bloch stability **simultaneously for every finite $`\alpha > 0`$**. Nevertheless, on the continued branch the mean work per unit-period area is $`\overline{W}_{\mathrm{cell}} = W_{\mathrm{cell}}/\lvert X\rvert = J + \rho G_0 + O(\rho^2)`$ (total per-cell work $`W_{\mathrm{cell}} = \lvert X\rvert[J + \rho G_0 + O(\rho^2)]`$) with positive derivative $`\partial_t \overline{W}_{\mathrm{cell}} = \beta[G_0 + O(\rho)] > 0`$, so free isotropic expansion strictly lowers cell energy: fixed-lattice Bloch stability does not select an equilibrium period.*

**Theorem 2.2 (Long-Wavelength Five-Mode Dispersion, Untuned Symmetry-Protected Angular Crossings, and All-Order Linear Instrument Separation).**
*For fixed $`0 < \alpha < \alpha_*`$ (or $`0 < \rho < \rho_*(T)`$) and physical transverse wavevector $`p = \lvert p\rvert(\cos\varphi, \sin\varphi)`$:*
1. *(Five soft modes and three gapped conformal modes.) Eliminating the rigid complement dynamically via $`L_\alpha - \omega_\perp^2 K_\alpha`$ lifts the three conformal Möbius modes at $`p = 0`$ by $`4\alpha G_0 + O(\alpha^2)`$ (conformal norm $`2/3`$), while the five soft modes obey*

```math
\omega^2 = k_z^2 + \alpha\lvert p\rvert^2\bigl[\gamma(\varphi) + O(\alpha + \lvert p\rvert^2)\bigr] \qquad \bigl(\text{or } \omega^2 - k_z^2 = \rho\lvert p\rvert^2\bigl[\gamma(\varphi) + O(\rho + \lvert L p\rvert^2)\bigr]\bigr).
```

   *On the two translation branches ($`\delta = i(p_x + ip_y)/(4c)`$), $`Q/G_0 = (p_x - ip_y)^2/8 + O(\lvert p\rvert^4)`$ and $`M/G_0 = \mu\lvert p\rvert^2 + O(\lvert p\rvert^4)`$ yield exact isotropic transverse and longitudinal shift coefficients (persisting to all orders in small $`\alpha`$ by 6-fold rotational and reflection symmetry):*

```math
\gamma_T = \frac{8 G_0}{J}\Bigl(\mu - \frac{1}{8}\Bigr), \qquad \gamma_L = \frac{8 G_0}{J}\Bigl(\mu + \frac{1}{8}\Bigr), \qquad \gamma_L - \gamma_T = \frac{2 G_0}{J}.
```

   *On the three internal-rotation half-period characters, reflection and $`60^\circ`$ symmetry force exact rotated ellipses*

```math
\gamma_i(\varphi) = \gamma_{\max}\cos^2(\varphi - \varphi_i) + \gamma_{\min}\sin^2(\varphi - \varphi_i), \qquad \varphi_i \in \{0^\circ, 60^\circ, 120^\circ\}.
```

   *Rational interval bounds from the Fourier certificate establish $`53 < \gamma_T < 54`$, $`57 < \gamma_{\min} < 58`$, $`124 < \gamma_L < 125`$, and $`233 < \gamma_{\max} < 234`$. Consequently, $`\gamma_T`$ remains strictly below all three internal branches at every angle, whereas each internal branch intersects the longitudinal shift branch $`\gamma_L`$ at the exact untuned angle*

```math
\cos^2(\varphi - \varphi_i) = \frac{\gamma_L - \gamma_{\min}}{\gamma_{\max} - \gamma_{\min}} \qquad (\varphi_c \approx 51.96^\circ \text{ for } \varphi_i = 0^\circ),
```

   *which persists smoothly for every sufficiently small positive $`\alpha`$ and small fixed nonzero $`\lvert p\rvert`$ without tuning $`L`$ or $`\alpha`$.*
2. *(All-order linear separation of vector charge and oriented area.) For demodulated velocity amplitude $`V`$, define the two fixed-axis linear instruments*

```math
\mathcal{Q} = \langle m_\alpha \times K_\alpha V\rangle, \qquad \mathcal{A}_i = \langle m_\alpha \cdot (V \times \partial_i m_\alpha)\rangle.
```

   *In the zero-phase limit, argument shifts $`V = u_i \partial_i m_\alpha`$ yield $`\mathcal{A} = J(-u_y, u_x, 0)`$ and $`\mathcal{Q} = 0`$, while internal rotations $`V = e_i \times m_\alpha`$ yield $`\mathcal{Q} = (\tfrac{2}{3} + O(\alpha))e_i`$ and $`\mathcal{A} = 0`$. Because $`\mathcal{A}`$ transforms in the trivial Klein character $`(+,+)`$ while the three components of $`\mathcal{Q}`$ transform in the three nontrivial sign characters, cross-readings between shift and internal-rotation eigenmodes vanish **identically to all orders in $`\alpha`$ in the linear problem**, including directly at the angular crossing degeneracy (in addition, the spatial current satisfies $`\mathbf{k} \cdot \mathbf{J} = \omega\mathcal{Q}`$ and $`J_z = (k_z/\omega)\mathcal{Q}`$).*

### Tier II — Verified Numerical Certificates (Package 214)

**Table 1. Exact integer Fourier / Bernstein continuous-phase certificate (`packet_214/raw/certificate.json`) and direct 8-level Bloch verification across grids and phases (`packet_214/raw/direct.json`).**

| Audit Suite / Grid $`N`$ | Phase / Metric $`(b_1, b_2)`$ | Max 8-Level Error / Residual | Lowest Level / Tail | Highest Level / Depth | Pairing Defect |
|---|---|---|---|---|---|
| Integer cert (`q ≤ 324 / 31`) | `inv_res / poly_tail / depth` | `1.20703931e-23` | `4.16479355e-06` | `0` | — |
| Direct Bloch `N = 24` | `(0.5, 0)` | `9.22354842e-13` | `296.041767` | `2425.20601` | `1.81898940e-12` |
| Direct Bloch `N = 48` | `(0.5, 0)` | `1.37974216e-13` | `296.041767` | `2425.20601` | `8.64019967e-12` |
| Direct Bloch `N = 96` | `(0.5, 0)` | `1.95192373e-13` | `296.041767` | `2425.20601` | `3.02975423e-11` |
| Direct Bloch `N = 96` | `(0, 0.5)` | `1.16541328e-13` | `296.041767` | `2425.20601` | `3.42765816e-11` |
| Direct Bloch `N = 96` | `(0.5, 0.5)` | `1.86389579e-13` | `296.041767` | `2425.20601` | `1.81898940e-11` |
| Direct Bloch `N = 96` | `(0.137, -0.233)` | `1.74823490e-13` | `311.791884` | `3321.59119` | `3.83124643e-11` |
| Direct Bloch `N = 96` | `(0.03125, 0)` | `4.15843332e-09` | `2.75022642` | `4082.23036` | `5.62143221e-09` |
| Direct Bloch `N = 96` | `(0.034854846, 0.009339328)` | `6.51895602e-09` | `2.75710163` | `4083.22643` | `3.05585868e-09` |
| Direct Bloch `N = 96` | `(0.036084392, 0.018042196)` | `3.44127158e-09` | `2.76400297` | `4083.59146` | `2.65740452e-09` |

**Table 2. Long-wavelength transverse squared-velocity coefficients $`\gamma(\varphi)`$ (`packet_214/raw/reading.json`; $`J = 29.0207898`$, $`G_0 = 1022.931928`$) and linear instrument separation on the five soft modes at $`N = 96`$, divisor `32`, $`30^\circ`$ from the first reciprocal vector (equivalent to physical wavevector along $`x`$, $`\varphi = 0^\circ`$, where Modes 2–3 are degenerate at $`\gamma_2 = \gamma_3 = 101.375921`$; `packet_214/raw/direct.json`).**

| Angle $`\varphi`$ / Soft Mode | $`\gamma_T`$ / $`\lvert\mathcal{Q}\rvert^2`$ | $`\gamma_L`$ / $`\mathcal{A}_x^2`$ | $`\gamma_1`$ / $`\mathcal{A}_y^2`$ | $`\gamma_2`$ | $`\gamma_3`$ |
|---|---|---|---|---|---|
| `0°` | `53.6656236` | `124.162115` | `233.074406` | `101.375921` | `101.375921` |
| `15°` | `53.6656236` | `124.162115` | `221.311572` | `145.275416` | `69.2392604` |
| `30°` | `53.6656236` | `124.162115` | `189.174911` | `189.174911` | `57.4764261` |
| `90°` | `53.6656236` | `124.162115` | `57.4764261` | `189.174911` | `189.174911` |
| Mode `1` (`trans. shift y`) | `3.98766371e-20` | `28.9993606` | `8.82384700e-16` | — | — |
| Mode `2` (`rot a`) | `0.666041818` | `1.59846968e-19` | `8.27778673e-19` | — | — |
| Mode `3` (`rot b`) | `0.666041818` | `2.13399257e-19` | `2.44264897e-18` | — | — |
| Mode `4` (`long. shift x`) | `1.38998565e-19` | `1.34621781e-15` | `28.9993606` | — | — |
| Mode `5` (`rot c`) | `0.666041751` | `1.11930802e-21` | `2.70601806e-19` | — | — |

---

<a id="p218"></a>
[Source 218](../studies/LX.md#p218) · [Contents](#main)

## 2. Global Degree-Four Minimum on the Doubled Triangular Cell and Open-Column Limit (Package 218)

### Tier I — Exact Continuum and Computer-Assisted Results

**Theorem 2.1 (Global Degree-Four Holomorphic Minimum $`G(N) \ge G(N_0)`$, Rank-Two Cubic Identity, and Exact Integer-Arithmetic Dual Sum-of-Squares Certificate).**
*Fix the doubled Eisenstein triangular torus $`X = \mathbb{C}/(2, \tau)`$ ($`\tau = \tfrac{1}{2} + i b_\tau`$, $`b_\tau = \sqrt{3}/2`$, Cartesian coordinates $`x, y`$, area $`\lvert X\rvert = 2 b_\tau = \sqrt{3}`$) and consider **all** smooth holomorphic maps $`N : X \to S^2`$ of topological degree $`d = +4`$ (including non-repeating maps and unequal row norms; periods and area are held fixed):*
1. *(Rank-two matrix parameterization and exact Fourier series.) After a transverse torus translation aligning the sum of four divisor zeros to the reference degree-4 holomorphic line bundle (unique up to common-zero-free pairs of sections), every holomorphic degree-4 map is written as $`C f`$ with $`C \in \mathbb{C}^{2 \times 4}`$ and theta-section basis*

```math
f_j(w) = \sum_{k \equiv j \pmod 4} e^{i\pi \tau k^2 / 8 + i\pi k w}, \qquad w = x + i y = 2 X_1 + \tau X_2, \qquad j \in \{0, 1, 2, 3\}.
```

   *Setting $`Y = 4 C^{\mathsf{T}} \bar C / \mathrm{tr}(C^{\mathsf{T}} \bar C)`$ produces a Hermitian positive-semidefinite $`4 \times 4`$ matrix of trace $`4`$ and rank $`2`$. In the unitary, trace-orthogonal Weyl–Heisenberg basis $`(W_i)_{\ell, \ell - a} = e^{-i\pi b'(\ell - a/2)/2}`$ indexed by $`i = (a, b') \in \mathbb{Z}_4^2`$ (numbered $`4 a + b' \in \{0, \dots, 15\}`$, $`W_i^* = W_{-i}`$), expanding $`Y = \sum_{i} r_i W_i`$ gives $`r_i = \tfrac{1}{4}\sum_{\ell=0}^3 Y_{\ell, \ell - a} e^{i\pi b'(\ell - a/2)/2}`$ with $`r_0 = 1`$, $`r_{-i} = \bar r_i`$, $`\lvert r_i\rvert \le 1`$, and real $`r_2 \in [0, 1]`$ (after a $`\tau/4`$ cyclic shift of sections fixing $`r_2 \ge 0`$). Choosing representative $`p_i = (a, b') \in \{0, 1, 2, 3\}^2`$ on the smaller of $`\{i, -i\}`$ and $`-p_{-i}`$ on the larger, the weighted squared spinor norm $`H`$ (weight $`e^{-4\pi b_\tau X_2^2}`$, normalized to torus mean $`1`$) has exact Fourier coefficients ($`k = (m, n)`$, $`\xi_k = (m - n, \sqrt{3}\,n)`$, $`q_k = \lvert\xi_k\rvert^2`$)*

```math
H_k = w_k r_{[k]}, \qquad w_k = (-1)^{(m n - a b')/4} e^{-\pi\sqrt{3}\,q_k / 24}, \qquad (a, b') = p_{[k]}.
```

   *With scaled derivative $`\partial`$ (symbol $`i\xi_k`$) and $`L = \partial^*\partial`$ (symbol $`q_k`$; physical $`-\Delta`$ has symbol $`(4\pi^2/3) q_k`$), direct differentiation of $`\log H`$ gives the exact area density and squared-area functional*

```math
j = \frac{8\pi}{b_\tau} - \frac{4\pi^2}{3} L\log H, \qquad G(N) = \int_X j^2\,dX = 2 b_\tau\left[\left(\frac{8\pi}{b_\tau}\right)^2 + \left(\frac{4\pi^2}{3}\right)^2 \mathcal{F}\right], \qquad \mathcal{F} = \bigl\langle\lvert L\log H\rvert^2\bigr\rangle,
```

   *where $`\langle\cdot\rangle`$ is the unit-measure torus average and the repeated background $`N_0`$ ($`(f_0, f_2)`$) has $`r_0 = r_2 = 1`$ with all other $`r_i = 0`$ ($`H_*, \mathcal{F}_* \approx 1.04362126, G_0 \approx 1771.77007169`$). Every admissible rank-two matrix satisfies the exact scalar positivity and cubic matrix identity*

```math
R_{\mathrm{rk}} = \sum_{i \neq 0}\lvert r_i\rvert^2 - 1 = \frac{1}{4}\mathrm{tr}(Y^2) - 2 \ge 0, \qquad Y^3 - 4 Y^2 + \Bigl(8 - 2\sum_i \lvert r_i\rvert^2\Bigr) Y = 0,
```

   *whose Weyl–Heisenberg coefficients $`E_i`$ vanish identically (and whose Hermitian conjugation pairing allows replacing $`E_i`$ by $`\Re E_i`$ before multiplying by $`r_{-i+s}`$, $`s \in \{0, 2\}`$).*
2. *(Dual quartic reduction and exact integer-arithmetic sum-of-squares proof.) For any real test vector field $`T`$ with Fourier coefficients $`i T_k`$ ($`T_{-k} = -\bar T_k`$, linear in $`r`$), define $`A_{\mathrm{du}} = \langle T \cdot \partial H\rangle = \sum_k (T_k \cdot \xi_k) H_{-k}`$ and $`K_k = (\xi_k / q_k) \cdot \sum_l T_l H_{k - l}`$ ($`k \neq 0`$). The exact identity $`\partial H = H\,\partial\log H`$ yields $`A_{\mathrm{du}} = \sum_{k \neq 0} K_k \overline{(L\log H)_k}`$, hence $`A_{\mathrm{du}}^2 \le \mathcal{F} \sum_{k \neq 0}\lvert K_k\rvert^2`$ without expanding $`\log H`$ of an unknown map. Therefore, for any strictly positive quadratic form $`B_{\mathrm{du}} = \sum_i b_i \lvert r_i\rvert^2`$ (ruling out $`K = 0`$), the quartic inequality*

```math
\mathcal{P} = 2 A_{\mathrm{du}} B_{\mathrm{du}} - B_{\mathrm{du}}^2 - \mathcal{F}_* \sum_{k \neq 0}\lvert K_k\rvert^2 \ge 0
```

   *implies $`\mathcal{F} \ge \mathcal{F}_*`$, saturating identically at $`N_0`$ with $`T_* = \partial L\log H_* / (H_* \mathcal{F}_*)`$ and $`B_{\mathrm{du}} = 1`$. Partitioning $`[0, 1]`$ into two overlapping closed regions — **outer** ($`0 \le r_2 \le 1/2`$, diagonal frequency blocks, $`C_1 = (\tfrac{1}{4} - r_2^2)\sum a_i\lvert r_i\rvert^2`$) and **near/mix** ($`1/2 \le r_2 \le 1`$, mixing characters $`g`$ with $`g + 2`$, exact $`T_*`$ anchor on $`[k] \in \{0, 2\}`$, $`b_0 = 1 - b_2`$, $`C_1 = (1 - r_2^2)\sum b'_i\lvert r_i\rvert^2 + (r_2 - \tfrac{1}{2})[a_0(1 - r_2)^2 + \sum_{i \neq 0, 2} a_i\lvert r_i\rvert^2]`$) — and subtracting $`D_{\mathrm{rank}} = \sum_i \Re[(h_i r_{-i} + h'_i r_{2-i}) E_i] = 0`$, $`C_{\mathrm{con}} = R_{\mathrm{rk}}\sum l_i\lvert r_i\rvert^2 + C_1 \ge 0`$, and the symmetry-grouped rational Gram squares $`\sum_g m_g Z_g^* Q_g Z_g`$, exact integer arithmetic at denominator $`D_{\mathrm{int}} = 10^{40}`$ ($`Q = 288, N = 24`$, cross-checked at $`Q = 144, N = 20`$) with exact Bareiss leading-minor positivity of $`Q_g - \gamma I > 0`$ certifies (`raw/proof.json`, `raw/outer.json`, `raw/mix.json`, `ERROR.md`):*
   - *Outer ($`0 \le r_2 \le 1/2`$): $`\gamma = 0.002`$, finite polynomial residual $`\ell^1`$-norm $`1.582126 \times 10^{-12}`$, infinite-series/rounding error $`< 2 \times 10^{-5}`$ (total $`< 0.001`$), giving $`\mathcal{P} \ge 0.002 - 0.001 = 0.001`$ everywhere on $`0 \le r_2 \le 1/2`$.*
   - *Near ($`1/2 \le r_2 \le 1`$): $`\gamma = 0.040`$, finite polynomial residual $`\ell^1`$-norm $`1.358307 \times 10^{-7}`$, total error $`< 0.001`$, exact cancellation on $`r_0 = r_2 = 1`$ yielding $`\lvert\mathcal{R}\rvert \le 0.004 s_0`$ ($`s_0 = \sum_{i \notin \{0, 2\}} \lvert r_i\rvert^2`$, $`1 - r_2 \le s_0`$), giving $`\mathcal{P} \ge (0.04 - 0.004) s_0 > 0.03 s_0`$ everywhere on $`1/2 \le r_2 \le 1`$.*
3. *(Uniqueness on the orbit, quadratic normal gap, and boundary exclusion.) Equality $`G(N) = G(N_0)`$ forces $`s_0 = 0`$ and (from $`R_{\mathrm{rk}} \ge 0, r_2 \ge 0`$) $`r_2 = 1`$, i.e. $`Y = \mathrm{diag}(2, 0, 2, 0)`$, returning uniquely to the translation and $`SO(3)`$-rotation orbit $`\mathcal{O}_0 = K`$ of $`N_0`$ with a strict quadratic normal gap transverse to the 5-dimensional symmetry orbit. Along any holomorphic sequence with bounded $`G`$, $`\int_X \lvert dN\rvert^4 = 4 G`$ yields Morrey uniform convergence preserving degree $`4`$, so any boundary degeneration toward a common zero or rank loss sends $`G \to \infty`$ (cannot hide a cheaper boundary competitor).*

**Theorem 2.2 (Global Finite-$`\beta`$ and Uniform Scale-Separation Coercivity Without Tube Restriction, and Existence of the Open-Column Limiting Coefficient $`\mu`$).**
*On the same fixed doubled torus $`X = \mathbb{C}/(2, \tau)`$ ($`d = +4`$, no lattice-matrix variation within a comparison), introduce the diagnostic transverse length scale $`S`$ via $`t_{\mathrm{sc}} = S^{-2} \in (0, T]`$ ($`T < \infty`$), $`\beta = \alpha/(1 + 2\alpha) \in (0, 1/2]`$, and $`\rho = \beta t_{\mathrm{sc}}`$ (unscaled cell: $`t_{\mathrm{sc}} = 1`$; $`\beta = 1/2`$ included as the mathematical limit):*
1. *(Global coercivity over all smooth degree-4 maps without tube or derivative cap.) With $`U = N_x + N \times N_y`$, $`Z_{\mathrm{vec}} = (1 + t_{\mathrm{sc}} j, \sqrt{t_{\mathrm{sc}}}\,U)`$, the exact static slice work is*

```math
W_{\mathrm{slice}}(N) - 4\pi d = (1 - 2\beta)\int_X \frac{\lvert Z_{\mathrm{vec}}\rvert - (1 + t_{\mathrm{sc}} j)}{t_{\mathrm{sc}}}\,dX + \beta\int_X \lvert U\rvert^2\,dX + \rho\int_X j^2\,dX.
```

   *The repeated primitive continuation $`m_\alpha`$ from Paper LIX yields the unique nearby smooth critical orbit $`\mathcal{O}_{\beta, t_{\mathrm{sc}}}`$ of cost $`w_{\beta, t_{\mathrm{sc}}} = 4\pi d + \rho G_0 + O(\rho^2)`$ (normal implicit-function sections $`S_{\beta, t_{\mathrm{sc}}}(p) = p + O(\rho)`$ have uniform $`O(\rho)`$ control up to the corner $`t_{\mathrm{sc}} = \beta = 0`$ because the holomorphic Cauchy–Riemann operator has zero cokernel). There exist constants $`c_T, \rho_T > 0`$ (no effective numerical threshold computed) such that for all $`0 < \rho < \rho_T`$ and **every** smooth degree-4 map $`N : X \to S^2`$ (no proximity, tube, or gradient restriction), the nearest $`L^2`$-orbit map $`O \in \mathcal{O}_{\beta, t_{\mathrm{sc}}}`$ satisfies*

```math
W_{\mathrm{slice}}(N) - w_{\beta, t_{\mathrm{sc}}} \ge c_T \rho\Bigl(\|N - O\|_{H^1(X)}^2 + \|j_N - j_O\|_{L^2(X)}^2\Bigr).
```

   *In particular, at fixed unscaled periods ($`t_{\mathrm{sc}} = 1`$) no cheaper transverse degree-4 map exists for all sufficiently small $`\beta > 0`$; and at sufficiently large fixed scale $`S`$ ($`T = 1`$), the inequality holds simultaneously for **all** $`\alpha > 0`$ with coefficient $`c_1 \beta / S^2`$ (this does not select an equilibrium area, nor does it establish all $`\beta \in (0, 1/2)`$ at $`t_{\mathrm{sc}} = 1`$; at $`\beta = 0`$ all holomorphic maps tie at $`16\pi`$). Proof outline: in a strong neighborhood of $`\mathcal{O}_{\beta, t_{\mathrm{sc}}}`$, comparing against the same-moment conditional section $`M`$ via $`R_0 = \int (\lvert Z_N\rvert - \widehat Z_M \cdot Z_N)/t_{\mathrm{sc}} \ge 0`$ and $`\|\nabla r\|_2^2 \le \|\Delta U\|_2^2 + C_T \|r\|_2 D_*`$ rules out $`o(\rho D_*^2)`$ excess; globally, any violating sequence at $`\rho \to 0`$ obeys $`\limsup \int (\lvert U\rvert^2/t_{\mathrm{sc}} + j^2) \le G_0`$, forcing $`U \to 0`$ in $`L^1`$, weak $`H^1`$ convergence to a smooth holomorphic degree-4 limit with $`G \le G_0`$, which by Theorem 2.1 must lie on $`\mathcal{O}_0`$ with strong $`H^1`$ and $`L^2(j)`$ convergence, reducing to the strong neighborhood.*
2. *(Closure of the Paper LIX open double-column alternative and existence of the exact limiting coefficient $`\mu`$. On the open column $`X \times \mathbb{R}_z`$ with $`t_{\mathrm{sc}} = 1`$, $`h = \sqrt{\beta} \downarrow 0`$, exact static background at both ends, compact axial perturbation, primary degrees $`(4, 0, 0)`$, and relative twist $`\nu = 1 \bmod 8`$, Part 1 eliminates the $`M_1^{\mathrm{all}} = -\infty`$ branch of Paper LIX's `FREE.md` alternative for all sufficiently small $`h > 0`$. Using Paper LIX's upper witness `TRIAL` (with `CERT` conditions) and profile-decomposition threshold $`> 239.97688`$, every $`o(h)`$-minimizing sequence obeys*

```math
0 < c \le \liminf_{h \downarrow 0}\frac{M_1^{\mathrm{all}}}{h} \le \limsup_{h \downarrow 0}\frac{M_1^{\mathrm{all}}}{h} < 223, \qquad \sup_{B_h} h^{-1}\int_{B_h} \sqrt{1 + \lvert dN\rvert^2 + \sum_{i < j}\lvert N_i \times N_j\rvert^2}\,dX\,dz \longrightarrow 0
```

   *(ruling out physical $`h`$-ball concentration while permitting localization in the slow coordinate $`Z = h z`$). Constructing an $`O(h^2)`$-close equivariant tubular-neighborhood diffeomorphism $`D_h`$ on the holomorphic moduli space $`\mathcal{M}`$ mapping $`\mathcal{O}_0`$ onto the nearest holomorphic projection orbit $`\mathcal{O}_h`$ of the exact continued background (using discreteness of the stabilizer of $`N_0`$, smoothness of the normal slice, and the quadratic normal gap of Theorem 2.1) yields the **relative** potential comparison*

```math
(1 - C h^2)\bigl(G(p) - G_0\bigr) \le \frac{V_h(D_h p)}{h^2} \le (1 + C h^2)\bigl(G(p) - G_0\bigr)
```

   *uniformly over arbitrarily long axial domains (with matching $`1 \pm C h^2`$ kinetic-metric equivalence). Consequently, the exact limiting cost coefficient exists without joint axial-box cutoffs:*

```math
\lim_{h \downarrow 0}\frac{M_1^{\mathrm{all}}}{h} = \mu := \inf_p \int_{\mathbb{R}} \left[\frac{1}{2}\|p_Z\|_{L^2(X)}^2 + G(p) - G_0\right] dZ = \inf_p \int \sqrt{2\bigl(G(p) - G_0\bigr)}\,\|dp\|_{L^2(X)}, \qquad 0 < \mu < 223,
```

   *taken over piecewise-regular holomorphic paths in $`\mathcal{M}`$ returning to $`N_0`$ outside a finite interval with primary degrees $`(4, 0, 0)`$ and $`\nu = 1`$. On a closed slow circle of fixed period $`P \ge 1`$, the corresponding periodic infimum applies; on the open axis, fixing total vector momentum and charge yields static envelope $`\sqrt{(M_1^{\mathrm{all}})^2 + P_z^2}`$ with distant zero-cost compensation of the other five integrals (a single-slice static infimum statement; neither dynamical stability nor existence of a stationary 3D extremum follows).*

### Tier II — Verified Primary Certificates (Tables 1–2)

**Table 1 (Package 218 · Exact Integer-Arithmetic Sum-of-Squares Certificates and Direct Dual-Equality Field Checks).** *Top block: exact $`D_{\mathrm{int}} = 10^{40}`$ integer-arithmetic certificates from `packet_218/raw/proof.json` across both cutoffs ($`Q = 144, N = 20`$ and primary $`Q = 288, N = 24`$), showing verified $`\mathcal{F}_*`$, active terms, finite $`\ell^1`$ polynomial residual (strictly below `0.000000000002` outer and `0.00000014` near, and `< 0.001` including infinite-series/rounding error `< 2e-5`), exact Bareiss margin $`\gamma`$, minimum constraint multiplier `minL`, and `maxNorm` of test field $`T`$. Bottom block: independent grid verification of $`A_{\mathrm{du}}`$, dual polynomial $`\mathcal{P}`$, SOS lower bound, and rank identity $`E_i = 0`$ on three representative maps from `packet_218/raw/read.json`.*

| Witness / Map | Grid / Cutoff | `N` / $`r_2`$ | `thetaTerms` / $`\mathcal{F}`$ | `terms` / $`A_{\mathrm{du}}`$ | $`\ell^1`$ Residual / $`\lvert A - \mathrm{rhs}\rvert`$ | Margin $`\gamma`$ / $`\mathcal{P}`$ | `minL` / SOS Lower | `maxNorm` / $`\lvert\mathcal{P} - \mathrm{lower}\rvert`$ | Block Dims / Rank Err |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `outer` (SOS) | `Q=144` | `20` | `257` ($`\mathcal{F}_* = 1.04362126`$) | `154` | `1.582126e-12` | `0.002` | `0.003682` | `111.248387` | `10,8,10,8,8,8,8,10,8,10` |
| `mix` (SOS) | `Q=144` | `20` | `257` ($`\mathcal{F}_* = 1.04362126`$) | `288` | `1.358307e-07` | `0.040` | `0.100285` | `226.477049` | `19,16,16,16,20,16` |
| `outer` (SOS) | `Q=288` | `24` | `515` ($`\mathcal{F}_* = 1.04362126`$) | `154` | `1.582126e-12` | `0.002` | `0.003682` | `111.248387` | `10,8,10,8,8,8,8,10,8,10` |
| `mix` (SOS) | `Q=288` | `24` | `515` ($`\mathcal{F}_* = 1.04362126`$) | `288` | `1.358307e-07` | `0.040` | `0.100285` | `226.477049` | `19,16,16,16,20,16` |
| `repeat` (read) | `48` | `1.000000` | `1.043621` | `1.000000` | `1.110e-16` | `4.441e-16` | `4.130e-32` | `4.441e-16` | `0.000e+00` |
| `near` (read) | `48` | `0.757742` | `5.107689` | `1.734886` | `0.000e+00` | `1.252434` | `1.252434` | `5.580e-10` | `2.665e-15` |
| `far` (read) | `48` | `0.111005` | `25.962027` | `1.396769` | `1.480e-07` | `1.208790` | `1.208790` | `3.708e-14` | `9.930e-16` |
| `repeat` (read) | `96` | `1.000000` | `1.043621` | `1.000000` | `2.220e-16` | `4.441e-16` | `4.130e-32` | `4.441e-16` | `0.000e+00` |
| `near` (read) | `96` | `0.757742` | `5.107689` | `1.734886` | `4.441e-16` | `1.252434` | `1.252434` | `5.580e-10` | `2.665e-15` |
| `far` (read) | `96` | `0.111005` | `25.962293` | `1.396769` | `3.997e-15` | `1.208790` | `1.208790` | `3.797e-14` | `9.930e-16` |

**Table 2 (Package 218 · Direct Holomorphic Degree-4 Grid Benchmark and Rejected Near-Degenerate Neck Control).** *All 18 entries (9 section pairs at $`N = 24`$ and $`N = 48`$) from `packet_218/raw/direct.json`. Every accepted pair confirms $`G \ge G_0 = 1771.77007`$ with exact degree $`4`$ and Fourier/$`\log H`$ agreement; the deliberately near-degenerate `neck` control fails the two-grid tolerance (`REJECT`, $`G`$ drops from `111202.74831` to `69177.34314` and degree misses `4`), illustrating why global boundary exclusion relies on Morrey $`W^{1,4}`$ compactness rather than finite-grid sampling.*

| Pair | Grid $`N`$ | Degree $`d`$ | $`G`$ (direct) | $`G(\log H)`$ | $`\min H`$ | Max $`H`$ Fourier Err | Max $`j`$ Lap Err | Two-Grid Tolerance |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `repeat0` | `24` | `4.000000` | `1771.77007` | `1771.77007` | `0.920371` | `1.332e-15` | `3.874e-05` | `PASS` |
| `repeat1` | `24` | `4.000000` | `1771.77007` | `1771.77007` | `0.920371` | `1.332e-15` | `3.874e-05` | `PASS` |
| `other-1,1` | `24` | `4.000000` | `1951.85450` | `1951.85450` | `0.822218` | `1.555e-15` | `1.086e-04` | `PASS` |
| `other-1,-1` | `24` | `4.000000` | `5291.74678` | `5291.74126` | `0.245033` | `2.221e-15` | `7.582e-03` | `PASS` |
| `other1,1` | `24` | `4.000000` | `5291.74678` | `5291.74126` | `0.245033` | `2.887e-15` | `7.582e-03` | `PASS` |
| `other1,-1` | `24` | `4.000000` | `1951.85450` | `1951.85450` | `0.822218` | `1.334e-15` | `1.086e-04` | `PASS` |
| `unbalanced` | `24` | `4.000000` | `1993.59689` | `1993.59689` | `0.670899` | `1.555e-15` | `7.176e-04` | `PASS` |
| `generic` | `24` | `4.000000` | `2990.75565` | `2990.75681` | `0.280141` | `2.665e-15` | `1.257e-01` | `PASS` |
| `neck` | `24` | `4.331794` | `111202.74831` | `88173.20740` | `0.018749` | `1.557e-15` | `4.870e+02` | `REJECT` |
| `repeat0` | `48` | `4.000000` | `1771.77007` | `1771.77007` | `0.920371` | `1.332e-15` | `2.086e-11` | `PASS` |
| `repeat1` | `48` | `4.000000` | `1771.77007` | `1771.77007` | `0.920371` | `1.332e-15` | `2.294e-11` | `PASS` |
| `other-1,1` | `48` | `4.000000` | `1951.85450` | `1951.85450` | `0.822218` | `1.999e-15` | `5.299e-11` | `PASS` |
| `other-1,-1` | `48` | `4.000000` | `5291.73882` | `5291.73882` | `0.245033` | `2.221e-15` | `1.541e-07` | `PASS` |
| `other1,1` | `48` | `4.000000` | `5291.73882` | `5291.73882` | `0.245033` | `2.888e-15` | `1.541e-07` | `PASS` |
| `other1,-1` | `48` | `4.000000` | `1951.85450` | `1951.85450` | `0.822218` | `1.666e-15` | `5.783e-11` | `PASS` |
| `unbalanced` | `48` | `4.000000` | `1993.59689` | `1993.59689` | `0.670899` | `1.555e-15` | `8.418e-10` | `PASS` |
| `generic` | `48` | `4.000000` | `2990.75561` | `2990.75561` | `0.274863` | `3.331e-15` | `2.281e-05` | `PASS` |
| `neck` | `48` | `4.001905` | `69177.34314` | `69015.79247` | `0.018749` | `1.556e-15` | `5.790e+01` | `REJECT` |

---

<a id="p248"></a>
[Source 248](../studies/LXVII.md#p248) · [Contents](#main)

## 4. Single-Field 3D Isotropic-Stress Rotating Family, Shear and Band Probes, and Complete Large-Cover Instability (Package 248)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Local Isotropy Obstruction, Exact Single-Field 3D Rotating Cubic-Torus Family, Exact Zero-Trace Curve, and Root-Deficit Identity).**
*Consider the unmodified determinantal $`S^2`$ action on flat Minkowski spacetime ($`g = (1 + 2\alpha)^{-1} \in (0, 1]`$, $`\alpha \ge 0`$) with tangent-plane matrices $`G = I + \sum_i B_i B_i^{\mathsf{T}} - U U^{\mathsf{T}}`$, $`D = \det G > 0`$, $`K = 2 D F'_\alpha(D) G^{-1}`$, $`E = U^{\mathsf{T}} K U - \mathcal{L}_\alpha`$, $`P_i = -U^{\mathsf{T}} K B_i`$, $`T_{ij} = \mathcal{L}_\alpha\delta_{ij} + B_i^{\mathsf{T}} K B_j`$, and $`X = \mathrm{tr}(G - I)`$, $`Y = \det(G - I)`$ ($`D = 1 + X + Y`$).*
1. *(Pointwise and fixed-kernel isotropy obstructions, and exact stress-trace identity.) Because $`\mathrm{rank}(B^{\mathsf{T}} K B) \le 2`$ on the two-dimensional tangent plane $`T_N S^2`$, pointwise spatial isotropy $`T_{ij} = p\,\delta_{ij}`$ in three spatial dimensions forces $`B_i \equiv 0`$. More generally, if $`\nabla N`$ shares any fixed spatial kernel direction over the averaging domain, isotropic spatial averaging forces $`\nabla N \equiv 0`$; non-trivial isotropic stress requires a spatially rotating gradient kernel. Pointwise, the stress-energy trace obeys the exact algebraic identity*

```math
\Theta = \sum_{i = 1}^3 T_{ii} - E = 4\mathcal{L}_\alpha + 2 F'_\alpha(D)(X + 2 Y) = g\!\left[4 - 3\sqrt{D} + \frac{Y - 1}{\sqrt{D}} - 2\alpha X\right].
```

2. *(Exact analytical 3D rotating cubic-torus family with isotropic cell-averaged stress and pointwise zero momentum.) Fix any spatial wavenumber $`K_0 > 0`$ ($`b = K_0^2`$, $`y = K_0 x \in (\mathbb{R}/2\pi\mathbb{Z})^3`$) and set*

```math
N(t, x) = \bigl(r(y)\cos\Omega t,\; r(y)\sin\Omega t,\; \sqrt{1 - r(y)^2}\bigr), \qquad m = \Omega^2, \qquad D = (1 - m r^2)\!\left(1 + \frac{b\lvert\nabla r\rvert^2}{1 - r^2}\right).
```

   *In the co-rotating disk coordinates $`v = (r, s)`$, stationary solutions are critical points of the exact reduced static functional $`\mathcal{U}(v) = \langle F_\alpha(D) - F_\alpha(1)\rangle`$ ($`D = 1 - m\rho + b\lvert\nabla v\rvert^2 + [b(1 - m)\lvert v \cdot \nabla v\rvert^2 + b^2\sum_{i < j}(\partial_i r\partial_j s - \partial_j r\partial_i s)^2]/(1 - \rho)`$, $`\rho = \lvert v\rvert^2`$), which is even in $`s`$. On the invariant cubic subspace of reflection/permutation-even functions obeying $`r(y + \pi(1, 1, 1)) = -r(y)`$, $`-b\Delta - m`$ at $`m = b`$ has the simple kernel $`\phi = \cos y_1 + \cos y_2 + \cos y_3`$ ($`n = \langle\phi^2\rangle = 3/2`$). By the implicit function theorem on $`H^j \to H^{j - 2}`$ ($`j \ge 6`$), an exact smooth analytical solution branch $`r = \epsilon\phi + w(\epsilon)`$ ($`w = O(\epsilon^3) \perp \phi`$) exists for all sufficiently small $`\epsilon > 0`$ with*

```math
m = b + \mu\epsilon^2 + O(\epsilon^4), \qquad \mu = \frac{4 C}{n} = \frac{5 b - (5 + 3 g) b^2}{2}, \qquad C = \frac{15 b - (15 + 9 g) b^2}{16}.
```

   *At regular points ($`r\nabla r \neq 0`$), the spacetime map has rank $`2`$ while the spatial map has rank $`1`$ with rotating gradient direction; pointwise momentum vanishes identically ($`P \equiv 0`$), cell-averaged stress is **strictly isotropic** ($`\langle T\rangle = p\,I_3`$) at every instant, the Hopf index and primary fluxes vanish (image inside a polar cap), and the axial internal charge density $`\langle 2 F'_\alpha(D)\Omega r^2(1 + b\lvert\nabla r\rvert^2/(1 - r^2))\rangle`$ is strictly **non-zero**.*
3. *(Exact zero-trace curve and positive root-deficit identity.) Scaling derivatives gives $`\langle E\rangle = b n\epsilon^2 + O(\epsilon^4)`$ and*

```math
3 p - \langle E\rangle = \frac{30 b - (60 + 36 g) b^2}{16}\,\epsilon^4 + O(\epsilon^6), \qquad b_{\mathrm{tr}}(\epsilon) = \frac{5}{10 + 6 g} + O(\epsilon^2),
```

   *realizing positive, zero, and negative average stress trace along one smooth branch. Subtracting $`\Theta`$ from $`-2(\sqrt{D} - 1)`$ yields the exact pointwise identity $`-2(\sqrt{D} - 1) - \Theta = 2 F'_\alpha(D)(\sqrt{G_{11}} - \sqrt{G_{22}})^2 \ge 0`$; on the exact zero-trace curve $`b = b_{\mathrm{tr}}(\epsilon)`$, the cell-averaged root deficit is strictly positive:*

```math
1 - \langle\sqrt{D}\rangle = \frac{3}{2}\,b_{\mathrm{tr}}(0)^2\epsilon^4 + O(\epsilon^6) > 0,
```

   *with regions of both signs of $`D - 1`$ present at every small $`\epsilon > 0`$ (so average $`3 p = \langle E\rangle`$ does not equate local characteristic cones to lightcones).*

**Theorem 4.2 (Edge Acoustic Shear Channels and Area-to-Stress Readout, Complete Large-Cover Spectral Instability Including Exact Double-Degeneracy Sixth-Order Resolution, and Oblique Circular Band Probes).**
*Consider the exact linearized Bloch pencil $`\mathcal{P}(q, \nu) = H(q) - i\nu G(q) - \nu^2 C`$ ($`C = I + O(\epsilon^2) > 0`$, $`G = 2\Omega J + O(\epsilon^2)`$) on the rotating branch of Theorem 4.1 for fixed $`b > 0, \alpha \ge 0, \Omega > 0`$ and sufficiently small $`\epsilon > 0`$.*
1. *(First-shell Schur reduction and edge acoustic shear channels.) Reducing the complement of the first Fourier shell $`\{\cos y_i, \sin y_i\}`$ (spectral gap $`b`$ at $`q = \nu = \epsilon = 0`$) gives leading $`O(\epsilon^2)`$ static Hessian eigenvalues $`0, D_a = b(b - 1), 2\mu`$ in the first component (sines, zero-sum cosines, total cosine) and $`D_s = b[(4 + 2 g) b - 3], D_p = \frac{3}{2} b[(3 + g) b - 2], 0`$ in the second component. Along a cube edge $`q = (q_1, 0, 0)`$, the two odd-transverse shear sectors ($`j = 2, 3`$, shift $`t_j = \sin y_j + O(\epsilon^2)`$) obey $`S q_1^2 - R\nu^2 + O_\epsilon((\lvert q_1\rvert + \lvert\nu\rvert)^4) = 0`$ with $`S = 1 + O(\epsilon^2)`$ and $`R = 4 b/(\epsilon^2 D_s)(1 + O(\epsilon^2))`$. Thus for $`b > b_s = 3/(4 + 2 g)`$, two independent acoustic shear branches propagate at*

```math
\nu = \left(\frac{\epsilon}{2}\sqrt{(4 + 2 g) b - 3} + O(\epsilon^3)\right) q_1 + O_\epsilon(q_1^3),
```

   *carrying orthogonal frame-free cell-averaged stress perturbations $`\delta\langle T_{1 l}\rangle_q = -i q_1\epsilon K_0(\delta_{jl}/2 + O(\epsilon^2)) + o_\epsilon(q_1)`$ ($`l = 2, 3`$) and second-order oriented-area response $`\delta\overline{\mathcal{F}}_{tj} = \frac{\epsilon q_1^2}{4}(1 + O(\epsilon^2)) + o_\epsilon(q_1^2)`$ obeying exact momentum balance and universal $`D_s`$-independent area-to-stress ratio (for $`\Omega > 0`$):*

```math
\nu\,\delta\bar{P}_j = q_1\,\delta\bar{T}_{1 j}, \qquad \lim_{q_1 \to 0}\frac{\delta\overline{\mathcal{F}}_{tj}}{i q_1\,\delta\bar{T}_{1 j}} = \frac{1 + O(\epsilon^2)}{2 K_0}.
```

   *(Reversing background rotation flips the sign of $`\delta\overline{\mathcal{F}}_{tj}`$ while preserving $`\delta\bar{T}_{1 j}`$; along the body diagonal $`q = \lvert q\rvert(1, 1, 1)/\sqrt{3}`$, $`\lim_{\lvert q\rvert \to 0} \nu^2/\lvert q\rvert^2 = -D_s/(3 D_a) + O(\epsilon^2)`$, already turning negative for $`b > 1`$, proving that isotropic mean stress does not imply isotropic wave transport.)*
2. *(Complete large-cover spectral instability obstruction at every fixed $`b > 0, \alpha \ge 0`$.) For every fixed $`b > 0`$ and $`\alpha \ge 0`$, the small $`\epsilon`$ rotating branch is spectrally unstable on sufficiently large periodic covers (compatible with zero first variation of all global conservation laws):*
   - *For $`b < b_s`$ (which strictly contains the exact zero-trace curve $`b_{\mathrm{tr}}(0) = 5/(10 + 6 g) < 3/(4 + 2 g)`$ for all $`g \in (0, 1]`$), $`D_s < 0`$ gives exponential edge-shear growth.*
   - *For $`b > b_s`$ (including $`b = 1`$), $`D_p > 0`$ and the jointly scaled diagonal Bloch mode $`q = \epsilon^2\ell(1, 1, 1)/(2 K_0)`$, $`\nu = \epsilon^2 w`$ reduces in the standard permutation representation to $`H_1 = \bigl(\begin{smallmatrix} D_a & -i\ell \\ i\ell & 0 \end{smallmatrix}\bigr)`$, $`H_2 = \bigl(\begin{smallmatrix} D_p & -i\ell \\ i\ell & D_s \end{smallmatrix}\bigr)`$, where $`4 b w^2`$ equals the eigenvalues of $`H_2 H_1`$; for every $`0 < \ell^2 < D_p D_s`$,*

```math
\det(H_2 H_1) = -\ell^2(D_p D_s - \ell^2) < 0,
```

*giving a simple negative root $`w^2 < 0`$ (growth rate $`O(\epsilon^2)`$) that persists analytically to rational large-cover phases (missed by any scan keeping $`\lvert q\rvert`$ bounded below independently of $`\epsilon`$).*
   - *For $`b = b_s`$ with $`g < 1`$, $`D_a D_p < 0`$ already gives $`\nu^2 = \epsilon^4 D_a D_p/(4 b) + O(\epsilon^6) < 0`$ at $`q = 0`$ in the cosine-difference sector.*
   - *At the double degeneracy $`g = 1, b = 1/2`$ ($`\alpha = 0`$, where $`D_s = D_p = 0`$ simultaneously), eliminating the full complement of the first shell at sixth order ($`W_6 = \langle U_6\rangle - \sum_{\lvert k\rvert^2 \neq 1} d_k \cdot d_{-k}/(\lvert k\rvert^2 - 1)`$, exact rational convolution `special.json`, Table 9) yields*

```math
\mu = \frac{1}{4}, \qquad \lambda_4 = \frac{127}{128}, \qquad D^{(4)}_{\sin} = -\frac{17}{32}, \qquad D^{(4)}_{\cos_1 - \cos_2} = -\frac{9}{16}, \qquad D^{(4)}_\phi = 0,
```

*giving $`\lim_{q_1 \to 0}\nu^2/q_1^2 = -\frac{17}{64}\epsilon^4 + O(\epsilon^6) < 0`$ along the cube edge. (Scope: holds for every fixed $`(b, \alpha)`$ as $`\epsilon \downarrow 0`$; neither uniform behavior along specially tuned curves approaching the double degeneracy nor arbitrary spatial-rank $`2`$ volume fields is ruled out.)*
3. *(Two oblique circular band-probe channels even at exact zero mean trace.) In the opposite limit order — fixing a compact oblique momentum band $`0 < k = \lvert q\rvert < K_0/20`$ bounded away from the six coordinate axes and taking **first** $`\epsilon \to 0`$ — the two simple co-rotating roots $`\nu_s = s\Omega + k`$ ($`s = \pm 1`$) are uniformly separated from all other cell harmonics and continue smoothly as real Bloch waves on every branch (including exact $`3 p = \langle E\rangle`$):*

```math
\omega_s = \nu_s - s\Omega = k + \epsilon^2\!\left(\frac{s K_0 n_0}{2} - \frac{(1 + g) b k}{2}\right) + O(\epsilon^4), \qquad \nabla_q\nu_s = \widehat{q}\!\left(1 - \frac{(1 + g) b\epsilon^2}{2}\right) + O(\epsilon^4).
```

   *Both circular polarizations share the same leading subluminal group speed while splitting in phase; by half-period shift parity $`y \mapsto y + \pi(1, 1, 1)`$, their zero-cell-harmonic linearized stress and oriented-area readouts vanish identically, whereas the transverse internal Noether current $`e_3 \times \partial_t\delta N`$ distinguishes both circular polarizations (with finite-time full-PDE approximation $`O_T(\delta^2)`$ on any fixed interval $`T`$, without claiming infinite-time nonlinear survival).*

### Tier II — Primary-JSON Verified Certificates (Tables 8–11)

**Table 8.** Single-Field 3D Cubic-Torus Branch Quadratures, Residual Controls, Stress Trace, and Hessian Shifts at $`\epsilon = 0.005`$ (`packet_248/raw/cell.json`, `16` rows across $`N \in \{8, 12\}`$, $`\alpha \in \{0, 0.5\}`$, $`b \in \{0.25, 1, 2, b_{\mathrm{tr}}(0)\}`$; `Omitted Control` removes $`g b^2 H_\phi\phi/2`$ from the cubic force and degrades residual by $`> 10^3`$, verifying the $`O(\epsilon^5)`$ corrected residual).

| $`N`$ | $`\alpha`$ | $`b`$ | $`\min D`$ | Initial Residual | Corrected Residual | Omitted Control | $`\Theta/\epsilon^4`$ | $`D_s`$ | $`D_p`$ | Shear Coeff. |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `8` | `0` | `0.25` | `0.99994375` | `8.1903809e-08` | `4.7698762e-12` | `1.288206e-08` | `0.093734731` | `-0.37499145` | `-0.3749937` | `0.50001094` |
| `8` | `0` | `1` | `0.99977501` | `1.0825724e-07` | `1.6337463e-11` | `2.0609704e-07` | `-4.1252122` | `3.0000172` | `3.0000047` | `0.49999688` |
| `8` | `0` | `2` | `0.99955003` | `6.3121698e-07` | `2.0403399e-10` | `8.2440603e-07` | `-20.251395` | `17.999847` | `17.999703` | `0.49997813` |
| `8` | `0` | `0.3125` | `0.99992969` | `9.5848816e-08` | `5.3606759e-12` | `2.0127695e-08` | `-2.0607276e-05` | `-0.35155172` | `-0.3515542` | `0.50000977` |
| `8` | `0.5` | `0.25` | `0.99994375` | `7.9564167e-08` | `4.5041562e-12` | `6.4406082e-09` | `0.16404801` | `-0.43749189` | `-0.42186866` | `0.50001133` |
| `8` | `0.5` | `1` | `0.99977501` | `5.4128111e-08` | `5.6346807e-12` | `1.030507e-07` | `-3.0001778` | `2.0000316` | `2.2500258` | `0.49999844` |
| `8` | `0.5` | `2` | `0.99955001` | `7.0159334e-07` | `2.0235877e-10` | `4.1231079e-07` | `-15.75112` | `14.000019` | `14.999897` | `0.49998125` |
| `8` | `0.5` | `0.38461538` | `0.99991346` | `1.0301424e-07` | `5.4051518e-12` | `1.5243132e-08` | `-2.6775972e-05` | `-0.41418837` | `-0.37720774` | `0.50000901` |
| `12` | `0` | `0.25` | `0.99994375` | `8.1903882e-08` | `4.8140734e-12` | `1.2882074e-08` | `0.093734912` | `-0.37499145` | `-0.3749937` | `0.50001094` |
| `12` | `0` | `1` | `0.99977501` | `1.0825825e-07` | `1.6294074e-11` | `2.0609721e-07` | `-4.125212` | `3.0000172` | `3.0000047` | `0.49999688` |
| `12` | `0` | `2` | `0.99955003` | `6.3121779e-07` | `2.0414534e-10` | `8.2440675e-07` | `-20.251395` | `17.999847` | `17.999703` | `0.49997813` |
| `12` | `0` | `0.3125` | `0.99992969` | `9.5848915e-08` | `5.4072413e-12` | `2.0127714e-08` | `-2.0644394e-05` | `-0.35155172` | `-0.3515542` | `0.50000977` |
| `12` | `0.5` | `0.25` | `0.99994375` | `7.9564223e-08` | `4.5262145e-12` | `6.4406097e-09` | `0.16404798` | `-0.43749189` | `-0.42186866` | `0.50001133` |
| `12` | `0.5` | `1` | `0.99977501` | `5.4128619e-08` | `5.7569683e-12` | `1.0305068e-07` | `-3.0001778` | `2.0000316` | `2.2500258` | `0.49999844` |
| `12` | `0.5` | `2` | `0.99955001` | `7.0159334e-07` | `2.022754e-10` | `4.1231075e-07` | `-15.751121` | `14.000019` | `14.999897` | `0.49998125` |
| `12` | `0.5` | `0.38461538` | `0.99991346` | `1.0301433e-07` | `5.4164757e-12` | `1.5243131e-08` | `-2.6656536e-05` | `-0.41418837` | `-0.37720774` | `0.50000901` |

**Table 9.** Exact Rational Sixth-Order Convolution at the Double Degeneracy $`\alpha = 0, g = 1, b = 1/2`$ (`packet_248/raw/special.json`, all `3` probes; exact zero lift on global `phase` certifies frequency renormalization $`\lambda_4 = 127/128`$, while negative fourth-order lifts prove edge-shear instability $`-17\epsilon^4/64`$).

| Probe | Bilinear Norm | $`\mu`$ | $`\lambda_4`$ | 2nd-Order Lift | 4th-Order Lift |
|---|---:|---:|---:|---:|---:|
| sin | `-1/2` | `1/4` | `127/128` | `0` | `-17/32` |
| difference | `1` | `1/4` | `127/128` | `0` | `-9/16` |
| phase | `3/2` | `1/4` | `127/128` | `0` | `0` |

**Table 10.** Direct Oblique Circular Band-Probe Coupling Coefficients at $`k/K_0 = 1/25`$ (`packet_248/raw/probe.json`, `16` rows at positive background orientation across $`N \in \{8, 12\}`$, $`\alpha \in \{0, 0.5\}`$, $`b \in \{0.25, 1, 2, b_{\mathrm{tr}}(0)\}`$, Richardson-extrapolated from the two smallest amplitudes along $`(1, 1, 1)`$ and $`(1, 2, 3)`$ for $`s = \pm 1`$; exact match to $`(-s\cdot 1.5 b/25 + (1 + g) b^2/625)/2`$).

| $`N`$ | $`\alpha`$ | $`b`$ | $`(1,1,1)`$ $`s = +1`$ | $`(1,1,1)`$ $`s = -1`$ | $`(1,2,3)`$ $`s = +1`$ | $`(1,2,3)`$ $`s = -1`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `8` | `0` | `0.25` | `-0.007399989` | `0.0076000098` | `-0.007399989` | `0.0076000098` |
| `8` | `0` | `1` | `-0.028399988` | `0.031600006` | `-0.028399988` | `0.031600006` |
| `8` | `0` | `2` | `-0.053600084` | `0.066399901` | `-0.053600084` | `0.066399901` |
| `8` | `0` | `0.3125` | `-0.0092187371` | `0.0095312615` | `-0.0092187371` | `0.0095312615` |
| `8` | `0.5` | `0.25` | `-0.0074249889` | `0.00757501` | `-0.0074249889` | `0.00757501` |
| `8` | `0.5` | `1` | `-0.028799984` | `0.031200012` | `-0.028799984` | `0.031200012` |
| `8` | `0.5` | `2` | `-0.055200055` | `0.064799939` | `-0.055200055` | `0.064799939` |
| `8` | `0.5` | `0.38461538` | `-0.011360932` | `0.01171599` | `-0.011360932` | `0.01171599` |
| `12` | `0` | `0.25` | `-0.007399989` | `0.0076000098` | `-0.007399989` | `0.0076000098` |
| `12` | `0` | `1` | `-0.028399988` | `0.031600006` | `-0.028399988` | `0.031600006` |
| `12` | `0` | `2` | `-0.053600084` | `0.066399901` | `-0.053600084` | `0.066399901` |
| `12` | `0` | `0.3125` | `-0.0092187371` | `0.0095312615` | `-0.0092187371` | `0.0095312615` |
| `12` | `0.5` | `0.25` | `-0.0074249889` | `0.00757501` | `-0.0074249889` | `0.00757501` |
| `12` | `0.5` | `1` | `-0.028799984` | `0.031200012` | `-0.028799984` | `0.031200012` |
| `12` | `0.5` | `2` | `-0.055200055` | `0.064799939` | `-0.055200055` | `0.064799939` |
| `12` | `0.5` | `0.38461538` | `-0.011360932` | `0.01171599` | `-0.011360932` | `0.01171599` |

**Table 11.** Root-Deficit and Edge-Shear Area-to-Stress / Momentum Readouts at $`\epsilon = 0.005`$ (`packet_248/raw/readout.json`, `12` rows across $`N \in \{8, 12\}`$, $`\alpha \in \{0, 0.5\}`$, $`b \in \{b_{\mathrm{tr}}(0), 1, 2\}`$; dashes denote $`b = b_{\mathrm{tr}}(0) < b_s`$, outside the stable edge-shear regime).

| $`N`$ | $`\alpha`$ | $`b`$ | Deficit $`(1 - \langle\sqrt{D}\rangle)/\epsilon^4`$ | $`\delta\overline{\mathcal{F}}_{tj}/(\epsilon q_1^2)`$ | $`\delta\overline{\mathcal{F}}_{tj}/(i q_1\delta\bar{T}_{1 j})`$ | $`\nu\delta\bar{P}_j/(q_1\delta\bar{T}_{1 j})`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `8` | `0` | `0.3125` | `0.14647394` | — | — | — |
| `8` | `0` | `1` | `-0.56254688` | `0.25000391` | `0.50001094` | `1.0000313` |
| `8` | `0` | `2` | `-4.1256235` | `0.25000391` | `0.35357438` | `1.0000812` |
| `8` | `0.5` | `0.38461538` | `0.22188458` | — | — | — |
| `8` | `0.5` | `1` | `-1.1729581e-05` | `0.25000391` | `0.50000938` | `1.000025` |
| `8` | `0.5` | `2` | `-1.8753422` | `0.25000391` | `0.35357217` | `1.0000688` |
| `12` | `0` | `0.3125` | `0.14647397` | — | — | — |
| `12` | `0` | `1` | `-0.56254687` | `0.25000391` | `0.50001094` | `1.0000313` |
| `12` | `0` | `2` | `-4.1256235` | `0.25000391` | `0.35357438` | `1.0000812` |
| `12` | `0.5` | `0.38461538` | `0.22188459` | — | — | — |
| `12` | `0.5` | `1` | `-1.1724463e-05` | `0.25000391` | `0.50000938` | `1.000025` |
| `12` | `0.5` | `2` | `-1.8753422` | `0.25000391` | `0.35357217` | `1.0000688` |

---

<a id="p403"></a>
[Source 403](../studies/CI.md#p403) · [Contents](#main)

## 7. Package 403: Neighbouring-Cell Splitting on the Unmodified Square Torus, Small-Bloch-Phase Growth, and Modulated-Branch Instability

### 7.1 Tier I — Exact Continuum Theorems (Package 403 `PAIR.md`, `BOUND.md`, `LONG.md`, `RELEASE.md`, `REJECTED.md`)

Keep the **exact unmodified square torus** ($`b = 1`$) and slow rotation $`0 < a \ll 1`$ around $`e = Y`$ of §6, now releasing neighbouring transverse cells to carry independent Bloch phases ($`v(x + 1, y) = e^{2\pi i p} v(x, y)`$, $`v(x, y + 1) = (-1)^d v(x, y)`$ with anti-periodicity bit $`d \in \{0, 1\}`$ at $`p = 1/2`$). Write $`(\mu^2 M_a + \mu G_a + L_a + k^2 K_a)v = 0`$ with slow scaling $`\mu = a\lambda`$, $`k^2 = a^2 s`$. At $`a = 0`$, the pulled-back holomorphic tangent bundle has degree $`4`$ on the base torus regardless of twist character, giving an **eight-dimensional real conformal kernel** spanned by $`V_{\epsilon r} = (1, r)(h_0 + \epsilon h_1)`$ and $`i V_{\epsilon r}`$ ($`\epsilon, r = \pm 1`$), where $`h_j = \sum_{\ell \equiv j\,(2)} (-1)^{d\lfloor\ell/2\rfloor}\exp[-\frac{1}{2}\pi(\ell + 1/2)^2 + 2\pi i(\ell + 1/2)w]`$. Note that in `BOUND.md` the stereographic denominator $`\lvert A\rvert^2 + \lvert B\rvert^2`$ is written $`D_{\mathrm{den}}`$ here to avoid collision with the action determinant $`D`$.

**Theorem 7.1 (Integer-Certified Anti-Periodic Splitting: One-Axis Narrow Band vs. Checkerboard $`k_z = 0`$ Instability).**
Inversion and $`x`$-reflection with $`Y`$-flip decouple the eight-dimensional kernel into four invariant two-dimensional real dynamical sectors, each governed at leading order by the quartic $`\det M\,\lambda^4 + (A_{11} M_{22} + A_{22} M_{11} - 2 A_{12} M_{12} + G_{12}^2)\lambda^2 + \det A(s) = 0`$ ($`A(s) = L + s M`$). Using pure-integer arithmetic (`N = 128`, scale $`P = 10^{24}`$, internal scale $`S = 10^{54}`$) together with the analytic complex-strip factorization $`D_{\mathrm{den}} = H(x)H(y)`$ ($`\lvert D_{\mathrm{den}}\rvert > 0.6`$ on $`\lvert\mathrm{Im}\,x\rvert, \lvert\mathrm{Im}\,y\rvert \le 1/20`$, Fourier truncation error $`< 2 \times 10^{-8}`$), all `35` leading matrix entries are certified within $`\pm 10^{-6}`$ of the six-decimal centres of `BOUND.md`:

1. *(One-axis alternation $`(\pi, 0)`$, $`d = 0`$.)* All off-diagonal entries of $`M, L`$ vanish by symmetry; in the unstable sector $`M \approx \mathrm{diag}(2.482522, 5.577572)`$, $`L \approx \mathrm{diag}(-0.121056, -0.286683)`$, $`G_{12} \approx 1.841516`$. At $`s = 0`$, the quadratic coefficient exceeds `1.9` and the discriminant exceeds `1`, so **gyroscopic stabilization persists at $`k_z = 0`$**; at $`s = 1/20 = 0.05`$, the two diagonal static thresholds split strictly across $`s`$ into $`(0.0487, 0.0489)`$ and $`(0.0513, 0.0515)`$, forcing $`\det A(1/20) < -2 \times 10^{-5}`$ and a genuine real exponentially growing longitudinal wave for all sufficiently small $`a > 0`$.
2. *(Two-axis checkerboard alternation $`(\pi, \pi)`$, $`d = 1`$.)* All four static blocks are equivalent by symmetry, with $`M \approx 4.060320 I_2`$, $`L_{11} \approx 1.005673`$, $`L_{22} \approx 0.009407`$, $`L_{12} \approx -0.498133`$, $`G_{12} \approx 2.030160`$. Already at $`s = 0`$, $`\det L < -0.23 < 0`$ certifies a simple **real growing mode at $`k_z = 0`$** with rate $`\lambda \approx 0.165674 a`$ for sufficiently small $`a > 0`$.

**Theorem 7.2 (Arbitrarily Small Nonzero Bloch-Phase Instability, Neighbouring-Cell Contrast, and Transfer to Modulated Equilibria).**
1. *(Analytic resultant splitting for all sufficiently small nonzero Bloch phases $`p \neq 0`$.)* Define $`A_{\mathrm{op}} = H_Z\tau_{x,1/2}`$ and $`B_{\mathrm{op}} = H_X\tau_{y,1/2}`$, whose product $`A_{\mathrm{op}} B_{\mathrm{op}}`$ is a dynamical symmetry ($`A_{\mathrm{op}} B_{\mathrm{op}} = -e^{i\pi p}`$ splits statically into $`B_{\mathrm{op}} = \pm 1`$, each carrying two small eigenvalues of $`L_a v = \nu K_a v`$). For fixed sufficiently small $`a > 0`$, the two monic quadratic polynomials of these small static pairs have coefficients real-analytic in $`p \in [0, 1/2]`$. At $`p = 1/2`$, the integer certificate separates the limiting root intervals for $`\nu/a^2`$ as $`a\downarrow0`$ strictly — $`(-0.0489, -0.0487)`$ and $`(0.1488, 0.1491)`$ for $`B_{\mathrm{op}} = +1`$ vs. $`(-0.0515, -0.0513)`$ and $`(0.4612, 0.4616)`$ for $`B_{\mathrm{op}} = -1`$ — so their resultant does not vanish identically and has an isolated zero at $`p = 0`$. Thus for every sufficiently small nonzero $`p \neq 0`$ (in particular $`p = 1/n`$ on finite multi-cell tori), the two negative eigenvalues $`\nu_1,\nu_2`$ split strictly, and any $`k^2`$ strictly between $`-\nu_1`$ and $`-\nu_2`$ yields one negative square in the real-structured $`A_{\mathrm{op}} B_{\mathrm{op}}`$ sector and hence a **real growing longitudinal wave** (whose band shrinks to $`k_c(a)`$ with vanishing growth rate as $`p \to 0`$).
2. *(Deformation contrast, surviving high-$`s`$ band, and instability of the `402` modulated branch.)* On any growing mode of Theorem 7.1, the neighbouring-cell contrast remains strictly positive even after projecting out independent per-cell translations and target rotations (by real-analyticity of periodic vs. anti-periodic holomorphic sections). Conversely, for every fixed $`s \ge 0.11`$ and sufficiently small $`a > 0`$, $`L_a + a^2 s K_a > 0`$ across all four $`2 \times 2`$ characters, so the `402 EQUAL` recovery harmonic ($`s \approx 0.461064`$) remains linearly bounded on the doubled torus. However, on the $`2 \times 2`$ torus with one period of the exact `402 WAVE` modulated branch, analytic Fredholm continuation of the isolated positive $`(\pi, \pi)`$ root ($`\approx 0.166 a`$) from $`\delta = 0`$ proves that **all sufficiently close nontrivial modulated equilibria of Theorem 6.2 are linearly unstable** when neighbouring cells are freed. $`\square`$

### 7.2 Tier II — Verified Numerical Certificates (Package 403 `raw/data.json`, Tables 18–19)

The entire `128×128` pure-integer certificate (`certificate`, scale $`10^{24}`$, internal scale $`10^{54}`$), all integer inequalities of `certify`, and the full `N = 32` floating-point matrices and eigenvalue `tests` are recomputed independently from scratch in pure Python stdlib; the fine `N = 64` `rows` are audited directly against `packet_403/raw/data.json`.

**Table 18 (Package 403 — Pure-Integer Certified Matrix Means (`N = 128`, Scale $`10^{24}`$) Before Analytic Tail Bound $`< 2 \times 10^{-8}`$ (`certificate`)).**
*Tiny `-5e-25` values in symmetry-zero columns reflect integer floor division (`-1/(2 * 10^{24})`) of exact analytic zeros; denominator floor `lower` satisfies `0.7 < lower/10^{24} < 1.0`. Audit maxima (`packet_403/raw/data.json`): `symmetry` $`\le 2.221 \times 10^{-16}`$, `sectors` $`\le 2.221 \times 10^{-16}`$, `integer` $`\le 8.882 \times 10^{-16}`$, `grid` $`\le 8.882 \times 10^{-16}`$.*

| Sector (`d, t`) | $`M_1`$ | $`M_2`$ | $`M_{12}`$ | $`L_1`$ | $`L_2`$ | $`L_{12}`$ | $`G_{12}`$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `d=0, +` | `2.482522222` | `5.577572405` | `-5e-25` | `-0.1210560852` | `-0.2866828567` | `-5e-25` | `1.841516341` |
| `d=0, -` | `5.577572405` | `2.482522222` | `-5e-25` | `2.573594602` | `0.3696899425` | `-5e-25` | `1.841516341` |
| `d=0, i+` | `2.482522222` | `5.577572405` | `-5e-25` | `0.3696899425` | `2.573594602` | `-5e-25` | `1.841516341` |
| `d=0, i-` | `5.577572405` | `2.482522222` | `-5e-25` | `-0.2866828567` | `-0.1210560852` | `-5e-25` | `1.841516341` |
| `d=1, +` | `4.060320337` | `4.060320337` | `-5e-25` | `1.005672664` | `0.009407420523` | `-0.4981326216` | `2.030160169` |

**Table 19 (Package 403 — Slow-Time Growth Rates and Extremal Eigenvalue Moduli Across $`s = k_z^2/a^2`$ on the $`N = 64`$ Grid (`rows`)).**
*Both $`N = 32`$ and $`N = 64`$ grids are audited identically (`grid` $`\le 8.882 \times 10^{-16}`$). Note the narrow $`d = 0`$ growth window at $`s = 0.05`$ (`0.00265887891`), the immediate $`d = 1`$ instability at $`s = 0`$ (`0.1656737571`), and neutrality at $`s = 0.11`$ and $`s = 0.4610640939`$. Audit maxima (`packet_403/raw/data.json`): `spectrum` $`\le 1.555 \times 10^{-15}`$, `growth` $`\le 4.998 \times 10^{-16}`$.*

| $`d`$ | $`s = k_z^2/a^2`$ | Max $`\mathrm{Re}\,\lambda`$ | Min $`\lvert\lambda\rvert`$ | Max $`\lvert\lambda\rvert`$ |
|---:|---:|---:|---:|---:|
| `0` | `0` | `1.425831716e-16` | `0.1418052684` | `0.8749199405` |
| `0` | `0.03` | `1.951321777e-16` | `0.04449911287` | `0.8978801595` |
| `0` | `0.05` | `0.00265887891` | `0.00265887891` | `0.9127681564` |
| `0` | `0.1` | `1.359934528e-16` | `0.08591298942` | `0.9486673696` |
| `0` | `0.11` | `1.801844292e-16` | `0.100593168` | `0.9556380993` |
| `0` | `0.4610640939` | `1.024695542e-16` | `0.4397296458` | `1.168421044` |
| `1` | `0` | `0.1656737571` | `0.1656737571` | `0.7262560112` |
| `1` | `0.03` | `0.1031976351` | `0.1031976351` | `0.7554136297` |
| `1` | `0.05` | `4.997408182e-16` | `0.02953762941` | `0.7740332864` |
| `1` | `0.1` | `1.276419108e-16` | `0.1751033574` | `0.818131294` |
| `1` | `0.11` | `9.642249491e-17` | `0.1917564825` | `0.8265769483` |
| `1` | `0.4610640939` | `6.349151921e-17` | `0.5221192459` | `1.072156556` |

---

<a id="p527"></a>
[Source 527](../studies/CXVII.md#p527) · [Contents](#main)

## 3. Package 527: Joint-Mean Signature Obstructions, Split-Signature Boxes, and Rotor Area Scaling

### 3.1 Tier I — Principal-Cone Dispersion Identities, Split-Signature Theorem, Rotor Scaling, and Gradient Spikes (`JOINT.md`, `SPLIT.md`, `GROWTH.md`, `SPIKES.md`)

Let $`Y_\mu = \partial_\mu N`$, $`K_{\mu\nu} = Y_\mu\cdot Y_\nu`$, oriented area $`F_{\mu\nu} = N\cdot(Y_\mu\times Y_\nu)`$ with temporal part $`E_i = F_{0i}`$ and spatial part $`B = (F_{23}, F_{31}, F_{12})`$, while work density is $`e = H - 1`$. Fix the divergence-free principal representative **before** averaging with any common normalized positive measure $`\langle\cdot\rangle`$:

```math
A^{\mu\nu} = d g^{\mu\nu} = \eta^{\mu\nu} - T^{\mu\nu}, \qquad T^{00} = e, \qquad T^{0i} = S_i, \qquad T^{ij} = G_i\cdot\Lambda G_j + (1 - d)\delta_{ij}.
```

**Theorem 3.1 (Joint-Mean Covariance, Null/Temporal Cone Decompositions, and Split-Signature Counterexample; `JOINT.md`, `SPLIT.md`).**
1. *Covariance and oriented-area ceiling:* In an oriented tangent frame $`a_\mu = Y_\mu\cdot e_1 + i Y_\mu\cdot e_2`$ with $`m_\mu = \langle a_\mu\rangle`$, Hermitian positivity $`\mathcal{R}_{\mu\nu} = \bar{K}_{\mu\nu} + i\bar{F}_{\mu\nu} - m_\mu^* m_\nu \succeq 0`$ implies
```math
2\sqrt{\lvert\bar{E}\rvert^2 + \lvert\bar{B}\rvert^2 + 2\lvert\bar{E}\cdot\bar{B}\rvert} \le \mathrm{tr}_{\mathrm{Eucl}}\,\bar{K},
```
even though pointwise $`E\cdot B = 0`$ does not force $`\bar{E}\cdot\bar{B} = 0`$.
2. *Exact null-direction and temporal dispersion identities:* From $`d^2 = 1 + \mathrm{tr}(\eta^{-1} K) + \lvert B\rvert^2 - \lvert E\rvert^2`$ and $`A(v^\flat, v^\flat) = d\,\eta(v, v) - d^{-1}[\lvert Yv\rvert^2 + \eta^{-1}(i_v F, i_v F)]`$, for every flat null vector $`v = (1, n)`$ ($`\lvert n\rvert = 1`$) with $`P_n=I-nn^\top`$, $`Z_n = (V + Gn, P_n(E - n\times B))`$ and for temporal $`Z = (1, G, B)`$:
```math
-\bar{d}\,\bar{A}(v^\flat, v^\flat) = \lvert\bar{V} + \bar{G}n\rvert^2 + \lvert P_n(\bar{E} - n\times\bar{B})\rvert^2 + \bar{d}\left\langle d\left\lvert\frac{Z_n}{d} - \frac{\bar{Z}_n}{\bar{d}}\right\rvert^2\right\rangle,
```
```math
\bar{H}\bar{d} = 1 + \lvert\bar{G}\rvert^2 + \lvert\bar{B}\rvert^2 + \bar{d}\left\langle d\left\lvert\frac{Z}{d} - \frac{\bar{Z}}{\bar{d}}\right\rvert^2\right\rangle.
```
Hence $`\bar{A}(v^\flat, v^\flat) = 0`$ holds if and only if $`\partial_v N = 0`$ almost everywhere (and on an open spacetime region with positive weight forces straight null rays along $`v`$; no such future propagation follows from a single Cauchy slice).
3. *Sharp Lorentzian-mean threshold and equal-mean split-signature boxes:* The Schur complement $`W = I - \overline{T^{ij}} + \bar{S}\bar{S}^\top/\bar{H}`$ is positive definite whenever $`\bar{e} < 1`$ (sharp at $`\bar{e} = 1`$, where two disjoint counterpropagating equatorial null waves give $`\bar{A}^{zz} = 1 - \bar{e}`$). Above threshold, combining six unit static intervals with paired slopes $`\pm\sqrt{\alpha} f\sqrt{2+\alpha f^2}`$ for entries $`\alpha`$ of triples $`I = (0, 3, 3)`$ versus $`II = (1, 1, 4)`$ (matching $`\sum a`$ and $`\sum a^2`$ while separating the sums of the three static $`A^{zz}`$ values by the following amount at $`x_*=f^2>0`$ before doubling, integrating and averaging, namely $`12 x_*^3/[(1 + x_*)(1 + 3x_*)(1 + 4x_*)] > 0`$), two counterpropagating null waves of matched amplitude $`h`$, and one common genuinely 2D target insert $`u = \lambda f(z)(x, y), u_t = \lambda f'(z)(-y, x)`$ yields two smooth, locally hyperbolic Cauchy boxes sharing **identical** $`\bar{Y}_\mu, \bar{K}, \bar{F}, \bar{e}, \bar{S}, \bar{d}`$ and rank-4 mean area ($`\bar{E}\cdot\bar{B} < 0`$) yet having strictly **opposite signs** for the minimal eigenvalue of $`W`$ (`+0.0154163736214` vs. `-0.0154163736214`). Both boxes extend smoothly on a short time interval; arithmetic averaging of $`A`$ does not determine homogenized wave speeds or imply loss of local hyperbolicity.

**Theorem 3.2 (Growing-Region Convergence on Silence and Rotor, Sharp Temporal Area Rates, and Gradient Spikes; `GROWTH.md`, `SPIKES.md`).**
1. *Exact rotor excess identity and area/principal-matrix bounds:* On $`N_\infty = (\cos at, \sin at, 0)`$ ($`\lvert a\rvert < 1, b = \sqrt{1 - a^2}`$, including silence $`a = 0`$), with $`L = e_3 \times N`$, $`q=L\cdot\Pi`$, $`w = H - aq - b \ge 0`$, $`P = \Pi - aHL`$, and $`\mathcal{E} = E - a\nabla N_3`$:
```math
2Hw = (bH - 1)^2 + \lvert P\rvert^2 + \lvert G\rvert^2 + \lvert B\rvert^2 + \lvert S\rvert^2 + a^2 H^2 N_3^2, \qquad b\lvert B\rvert \le w, \qquad \lvert\mathcal{E}\rvert \le w.
```
With $`m = \bar{w}`$, the spatial principal block obeys $`\langle\|A^{ij} - bI\|_{\mathrm{op}}\rangle \le 6m + \sqrt{2m}`$ (with the componentwise estimate $`\langle\lvert A^{\mu\nu} - \eta^{\mu\nu}\rvert\rangle \le m`$ at $`a = 0`$), forbidding continuation of a second negative axis of $`\bar{A}`$ across growing volumes at finite $`W = \int w`$. By contrast, constraining only signed $`\int\Delta e = 0`$ fails to force $`\bar{A}^{ij} \to bI`$.
2. *Sharp temporal area scaling on the rotor:* For $`0 < \lvert a\rvert < 1`$, integrating the gradient term $`a\nabla N_3`$ yields
```math
\lvert\langle E\rangle_{B_R}\rvert \le C_a\left(\frac{W}{R^3} + \frac{\sqrt{W_R}}{R^2}\right), \qquad \lvert\langle E\rangle_{\rho_R}\rvert \le \frac{\|\rho\|_\infty W}{R^3} + \frac{\sqrt{2W}\|\nabla\rho\|_2}{R^{5/2}},
```
where $`W_R = \int_{R-1 < r < R} w`$. Both uniform exponents ($`R^{-2}`$ for sharp balls, $`R^{-5/2}`$ for smooth compact weights $`\rho_R(x) = R^{-3}\rho(x/R)`$) are sharp across families of uniform-budget Cauchy slices $`N = (\cos\theta, 0, \sin\theta), V = aL`$ (where $`B = 0, E = a\nabla\sin\theta`$ exactly).
3. *Unbounded raw gradient squares at finite energy:* Because large single-circle gradients cost linearly in $`e \le \lvert\nabla u\rvert`$ while $`K_{11} = u_1^2`$, compactly supported oscillatory bumps achieve arbitrarily large $`\bar{K}_{11}`$ at bounded energy on a fixed ball, and an infinite non-compact sequence of disjoint cubes ($`l_j = 2^{-2j}, M_j = 2^{5j}, \delta_j = 2^{-j}`$) has finite total work while $`\bar{K}_{11}`$ grows at least as $`2^j`$ on balls of radius $`2^{j+1}`$ (a single-slice Cauchy construction; finite $`\int e^2`$ suffices to restore $`\bar{K}`$ control on one slice).

### 3.2 Tier II — Preserved First-Run Sign Failure, Split-Signature Boxes, and Rotor Scaling Certificates (Tables 5–8)

**Transparent primary failure and repair record (`REJECTED.md`, `packet_527/raw/first.json`):** The first preregistered run (`packet_527/raw/first.json`, SHA-256 `f7c71bd97691996d4776c0ad67b8fc22683c7ccff32ee2424c0c821faf9c7bdb`) **FAILED** the $`A - \eta + T = 0`$ identity check with error `6.21114374971561` (`first_fail_err` $`\le 6.212 \times 10^{0}`$) because the independent stress-energy assembly reversed the signs of the first row and column ($`T^{00}`$ and $`T^{0i}`$). Correcting strictly those two expressions ($`T^{00} = d - 1 + V\cdot\Pi`$, $`T^{0i} = -G_i\cdot\Pi`$) without altering any formula, grid, or tolerance passed all checks (`jet_id_err` $`\le 1.777 \times 10^{-14}`$) while reproducing every other entry of `first.json` bit-for-bit. Across `packet_527/raw/data.json` (`8` mutations rejected): `split_match_err` $`\le 1.333 \times 10^{-15}`$, `split_insert_err` $`\le 1.400 \times 10^{-15}`$, `split_gap_err` $`\le 2.387 \times 10^{-15}`$, `split_grid_err` $`\le 7.396 \times 10^{-11}`$, `rotor_grid_err` $`\le 6.647 \times 10^{-12}`$, `rotor_outer_err` $`\le 1.111 \times 10^{-16}`$, and `rotor_parts_err` $`\le 6.030 \times 10^{-13}`$.

**Table 5 (Package 527 — Trigonometric 256-Jet Local Identity Audits and Preserved First-Run Sign Failure (`jets`, `first.json`)).**

Accepted local/null/temporal identities (`jet_id_err` $`\le 1.777 \times 10^{-14}`$, positive covariance/cost/spatial margins) juxtaposed directly against the preserved rejected first-run error `first_fail = 6.21114374972` (`first_fail_err` $`\le 6.212 \times 10^{0}`$).

| `a` | `minD` | `first_fail` | `local_max` | `covariance` | `cost` | `null` | `temporal` | `spatial` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `-0.6` | `1.72050482516` | `6.21114374972` | `1.7763568394e-14` | `0.202345237729` | `3.18300605636` | `4.88498130835e-15` | `1.7763568394e-15` | `10.3957927333` |
| `0.6` | `1.72050482516` | `6.21114374972` | `1.19348975147e-14` | `0.202345237729` | `3.18300605636` | `4.88498130835e-15` | `1.7763568394e-15` | `10.4339364969` |

**Table 6 (Package 527 — Equal-Lower-Mean Split-Signature Boxes and Rank-Four Oriented Area (`split`)).**

Two locally hyperbolic boxes matching across $`\bar{Y}, \bar{K}, \bar{F}, \bar{e}, \bar{S}, \bar{d}`$ to `split_match_err` $`\le 1.333 \times 10^{-15}`$ (`e = 1.43058657299`, `d = 1.65570748133`, `h = 0.758432111127`, `pf = -1.53237598171e-07 < 0`) with strictly opposite minimal Schur eigenvalues `minI = 0.0154163736214` vs. `minII = -0.0154163736214` (`split_insert_err` $`\le 1.400 \times 10^{-15}`$, `split_gap_err` $`\le 2.387 \times 10^{-15}`$, `split_grid_err` $`\le 7.396 \times 10^{-11}`$).

| `n` | `k` | `h` | `e` | `d` | `pf` | `minI` | `minII` | `insert` | `gap` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `128` | `8` | `0.758432536107` | `1.43058657299` | `1.65570748152` | `-1.53237426743e-07` | `0.0154163736214` | `-0.0154163736214` | `4.15407418129e-16` | `4.99600361081e-16` |
| `256` | `12` | `0.758432111201` | `1.43058657299` | `1.65570748133` | `-1.53237598141e-07` | `0.0154163736214` | `-0.0154163736214` | `8.38200002224e-16` | `2.38697950294e-15` |
| `512` | `16` | `0.758432111127` | `1.43058657299` | `1.65570748133` | `-1.53237598171e-07` | `0.0154163736214` | `-0.0154163736214` | `1.39993796699e-15` | `1.49880108324e-15` |

**Table 7 (Package 527 — Sharp-Ball Rotor Temporal Area Scaling at $`R^2`$ Across $`R = 8, 16, 32, 64`$ (`rotor`, sharp)).**

Sharp-boundary rotor slices ($`a = 0.6`$, `n = 512, k = 16`): $`R^2\langle E_z\rangle`$ converges to `limit = 0.6` (`direct = 0.59998535169` at `R = 64`) at uniformly bounded joint excess `W = 5.99850634278` (`rotor_grid_err` $`\le 6.647 \times 10^{-12}`$, `rotor_outer_err` $`\le 1.111 \times 10^{-16}`$, `rotor_parts_err` $`\le 6.030 \times 10^{-13}`$).

| `R` | `W` | `direct` | `boundary` | `limit` | `grid` | `outer` | `parts` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `8` | `6.04974881236` | `0.599063023007` | `0.599063023007` | `0.6` | `6.64646115922e-12` | `1.11022302463e-16` | `6.02962124674e-13` |
| `16` | `6.01062924156` | `0.599765657694` | `0.599765657695` | `0.6` | `6.06747985188e-12` | `0` | `5.87307980027e-13` |
| `32` | `6.00092688851` | `0.599941408293` | `0.599941408294` | `0.6` | `5.82767167856e-12` | `1.11022302463e-16` | `5.83422199441e-13` |
| `64` | `5.99850634278` | `0.59998535169` | `0.59998535169` | `0.6` | `5.72031311208e-12` | `0` | `5.82534021021e-13` |

**Table 8 (Package 527 — Smooth-Weight Rotor Temporal Area Scaling at $`R^{5/2}`$ Across $`R = 8, 16, 32, 64`$ (`rotor`, smooth)).**

Smooth compact-weight rotor slices ($`a = 0.6`$, `n = 512, k = 16`): $`R^{5/2}\langle E_z\rangle`$ converges to `limit = 0.177674562376` (`direct = 0.177674556932` at `R = 64`) at uniformly bounded joint excess `W = 0.0139856363831`.

| `R` | `W` | `direct` | `boundary` | `limit` | `grid` | `outer` | `parts` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `8` | `0.0234884016803` | `0.177671774938` | `0.177671774938` | `0.177674562376` | `4.0800696155e-15` | `0` | `1.38777878078e-16` |
| `16` | `0.0162482783148` | `0.177674213944` | `0.177674213944` | `0.177674562376` | `4.0800696155e-15` | `5.55111512313e-17` | `1.66533453694e-16` |
| `32` | `0.014438172473` | `0.177674518822` | `0.177674518822` | `0.177674562376` | `4.0800696155e-15` | `5.55111512313e-17` | `1.66533453694e-16` |
| `64` | `0.0139856363831` | `0.177674556932` | `0.177674556932` | `0.177674562376` | `4.0800696155e-15` | `3.46944695195e-18` | `1.38777878078e-16` |

---

<a id="p529"></a>
[Source 529](../studies/CXVII.md#p529) · [Contents](#main)

## 5. Package 529: Spectral Rotation Classification for Closed Finite-Direction Amplitude Systems

### 5.1 Tier I — All-Wavevector Hermite Criterion, Two-Speed Necessary Bound, Vertex-Disjoint Classification, and Homogeneous Transfer (`SYMBOL.md`, `PAIR.md`, `CLASS.md`, `NEAR.md`, `TRANSFER.md`)

**Scope boundary (`FREEZE.md`, `README.md`):** Packages `529–530` study the standalone closed finite-direction complex amplitude system on finite $`V \subset S^2`$ (closed under $`v + w - u \in V`$ whenever $`\lvert v + w - u\rvert = 1`$):

```math
(\partial_T + v\cdot\nabla_X)a_v = i\partial_{\bar{a}_v}\Phi, \qquad \Phi = \sum_h f\!\left(K(4 - \lvert h\rvert^2)\right)\left\lvert\sum_{v < w,\, v + w = h} a_v a_w\right\rvert^2, \qquad f(s) = \frac{s^2}{2} - s, \quad K > 0.
```

No applicability or transfer back to an underlying full-field $`S^2`$ PDE is assumed in Sections 5–6. Write $`g_h = f(K(4 - \lvert h\rvert^2))`$, $`b_h = \sum_{v < w,\, v+w=h} c_v c_w`$, $`R_{hv} = \partial_{c_v} b_h`$, $`G = \mathrm{diag}(g_h)`$.

**Theorem 5.1 (All-Wavevector Hermite Criterion, Two-Speed Obstruction, and Vertex-Disjoint Classification; `SYMBOL.md`, `PAIR.md`, `CLASS.md`).**
1. *Exact existence and all wavevector $`k`$ algebraic stability test:* A common rotation $`a_v = c_v e^{i\mu T}`$ ($`c_v \neq 0`$) exists if and only if $`R^* G b = \mu c`$ ($`\mu = 2\sum_h g_h\lvert b_h\rvert^2 / \sum_v \lvert c_v\rvert^2 \in \mathbb{R}`$). For modes $`e^{i\lambda T-ik\cdot X}`$ put $`D_k=\mathrm{diag}(k\cdot v)`$ and $`J=\mathrm{diag}(I_n,-I_n)`$. Linearizing $`a = e^{i\mu T}(c + z)`$ gives the $`2n \times 2n`$ symbol (Hermitian with respect to $`J`$)
```math
\mathcal{L}(k) = \begin{pmatrix} D_k + A & B \\ -\bar{B} & D_k - \bar{A} \end{pmatrix}, \qquad A = R^* G R - \mu I, \qquad B_{vu} = g_{v+u} b_{v+u}\ (u \neq v),\quad B_{vv} = 0.
```
All eigenvalues of $`\mathcal{L}(k)`$ are real for every $`k \in \mathbb{R}^3`$ if and only if the real symmetric Hermite matrix $`H_{ij}(k, s) = \mathrm{tr}(L(k, s)^{i+j})`$ ($`L(k, s) = \mathrm{diag}(D_k, D_k) + s\mathcal{L}(0)`$, $`0 \le i, j < 2n`$) is positive semidefinite across the sphere $`\lvert k\rvert^2 + s^2 = 1`$ (equivalently, none of the finitely many real polynomial critical systems for principal minors has a negative solution). This spectral test permits Jordan growth.
2. *Two-speed necessary condition:* Under all-wavevector spectral stability, whenever $`A_{vv} = d`$ is uniform across $`V`$ — ensured automatically by zero first moment $`\sum \rho_v v = 0`$ and isotropic second moment $`\sum \rho_v v v^\top = (I_0/3) I_3`$ ($`\rho_v = \lvert c_v\rvert^2`$, $`d = \mu_0 - \mu`$, $`\mu_0 = (8K^2/3 - 2K)I_0`$) — every pair $`v \neq u`$ with $`p = \lvert B_{vu}\rvert > 0`$ and $`h = \lvert A_{vu}\rvert`$ must satisfy
```math
h \ge \lvert d\rvert + p.
```
Choosing $`k = L m + 2\delta(v - u)/\lvert v - u\rvert^2`$ ($`m \perp v - u`$, separating the selected common projection from all others) isolates the 4x4 block $`\lambda^2 = (d \pm \sqrt{h^2 + \delta^2})^2 - p^2`$ as $`L \to \infty`$; any violation of $`h \ge \lvert d\rvert + p`$ generates an open set of finite $`k`$ with exponential growth arbitrarily close to $`\gamma = \sqrt{p^2 - [h - \lvert d\rvert]_+^2}`$ at $`\delta^2 = [d^2 - h^2]_+`$.
3. *Complete classification for vertex-disjoint active exchange groups:* Call a sum $`h`$ an *active group* if it contains at least two distinct unordered pairs and $`g_h \neq 0`$. Assume a common rotation with zero first moment and isotropic second moment and that each direction belongs to at most one active group. If no active group exists, the spectrum is real for all $`k`$ (triangular phase transport, allowing linear phase growth). If at least one active group exists, all wavevector $`k`$ spectral stability holds **if and only if**, up to $`O(3)`$ rotation and relabeling,
```math
V = \{\pm e_1, \pm e_2, \pm e_3\}, \qquad K = 1, \qquad \lvert c_v\rvert^2 = \rho > 0, \qquad \sum_{j=1}^3 c_{+j} c_{-j} = 0.
```
In this unique equilateral-triangle family, $`\mu = 0`$, $`B = 0`$, $`A = 4 R_0^* R_0`$, and linear evolution is unitary for every $`k \in \mathbb{R}^3`$. Consequently, **every** active-exchange rotation with strictly nonzero frequency $`\mu \neq 0`$ in the vertex-disjoint class is exponentially unstable. (Scope: does not extend automatically to intersecting active groups such as the eight cube directions; see `OPEN-529.1`.)

**Theorem 5.2 (Asymmetric Instability Departure and Exact Reversible Homogeneous Transfer; `NEAR.md`, `TRANSFER.md`).**
1. *Asymmetric growth on both sides of $`K = 1`$:* Perturbing $`K = 1 + \varepsilon`$ in the triangular octahedral state ($`\rho = 1`$) yields isolated-block growth $`2\varepsilon + O(\varepsilon^2)`$ for $`\varepsilon > 0`$ (optimal $`\delta > 0`$) versus $`\sqrt{3}\lvert\varepsilon\rvert + O(\varepsilon^2)`$ for $`\varepsilon < 0`$ (optimal $`\delta = 0`$). Keeping $`K = 1`$ with equal phases $`c_v = 1`$ yields $`\mu = 12, \mathcal{L}(0)^2 = 0`$ (invisible at $`k = 0`$) yet large wavevector $`k`$ growth $`\gamma = 12`$ at $`\delta = \sqrt{48}`$; setting $`K = 1/2`$ turns off pair exchange ($`L_0 = 0`$) and yields a nilpotent Jordan block $`\mathcal{L}(0)^2 = 0`$.
2. *Reversible homogeneous weight transfer:* In the stable $`K = 1`$ octahedral family, rotating $`c_{+1}`$ by $`\theta`$ triggers immediate weight exchange $`D_{\pm 1}\lvert a_{\pm 1}\rvert^2 = -8\rho^2\sin\theta`$. For any homogeneous data with $`2\lvert b_*\rvert < I`$ ($`I=\sum_v\lvert a_v(0)\rvert^2`$, $`b_* = \sum_j a_{+j}(0)a_{-j}(0)`$, $`\omega = 2\sqrt{I^2 - 4\lvert b_*\rvert^2}`$), the exact nonlinear solution
```math
a_v(T) = e^{2iIT}\left[\left(\cos\omega T - \frac{2i I}{\omega}\sin\omega T\right)a_v(0) + \frac{4i b_*}{\omega}\sin\omega T\,\bar{a}_{-v}(0)\right]
```
returns all weights identically at period $`\pi/\omega`$ and all amplitudes up to global phase $`-e^{2iI\pi/\omega}`$, with uniform orbital stability in the homogeneous sector near the equilateral-triangle state $`b_*=0`$ (explicitly noting that spatial gradients break homogeneous conservation of $`b`$).

### 5.2 Tier II — Full-Symbol, Two-Speed Growth, and Homogeneous RK4 Certificates (Tables 13–15)

Primary JSON certificate (`packet_529/raw/data.json`, `5` rotation points, `9` high parameter $`L`$ spectral samples, `6` RK4 runs, `10` mutations rejected) passes every preregistered check with zero anomalies: `rot_stat_err` $`\le 2.893 \times 10^{-15}`$, `rot_diff_err` $`\le 1.156 \times 10^{-9}`$, `unitary_imag_err` $`\le 3.046 \times 10^{-15}`$, `pair_growth_err` $`\le 3.794 \times 10^{-11}`$, `rk4_field_err` $`\le 1.204 \times 10^{-10}`$, and `rk4_weight_err` $`\le 2.052 \times 10^{-10}`$.

**Table 13 (Package 529 — Five Octahedral Rotation Configurations: Stationarity, Linearization, and Nilpotency (`cases`)).**

Triangular (`t`) at $`K = 1, 0.8, 1.2, 0.5`$ and equal-phase (`s`) at $`K = 1`$: `rot_stat_err` $`\le 2.893 \times 10^{-15}`$, `rot_diff_err` $`\le 1.156 \times 10^{-9}`$, `t, K = 1` Hermiticity error `3.20237283399e-15` and `unitary_imag_err` $`\le 3.046 \times 10^{-15}`$ across `27` wavevectors $`\{-3, 0, 3\}^3`$, and nilpotent $`\mathcal{L}(0)^2 = 0`$ at `t, K = 0.5` (`square = 1.66533453694e-16`) and `s, K = 1` (`square = 0`).

| `kind` | `K` | $`\mu`$ | `d` | `B` | `stationary` | `difference` | `matrix` | `square` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `t` | `1` | `2.13649828497e-31` | `4` | `1.60118641699e-15` | `1.60118641699e-15` | `6.02814872327e-10` | `4` | `96` |
| `t` | `0.8` | `-1.28` | `1.92` | `0.32` | `8.89505840856e-16` | `2.97994403599e-10` | `2.09838032778` | `24.576` |
| `t` | `1.2` | `1.92` | `6.72` | `0.48` | `2.89259685456e-15` | `1.15503737725e-09` | `6.72` | `258.048` |
| `t` | `0.5` | `-2` | `0` | `0.5` | `2.22044604925e-16` | `2.15506085363e-10` | `0.5` | `1.66533453694e-16` |
| `s` | `1` | `12` | `-8` | `12` | `0` | `7.77420398927e-10` | `12` | `0` |

**Table 14 (Package 529 — High-Wavevector Two-Speed Spectral Growth Convergence Across $`L = 2^{12}, 2^{16}, 2^{20}`$ (`series`)).**

Full `12x12` symbol eigenvalues inside radius `50` of the isolated two-speed center confirm exact asymptotic limits `0.26566983017` (`K = 0.8`, measured `0.265669830132`), `0.48` (`K = 1.2`, measured `0.479999999994`), and `12` (`s, K = 1`, measured `12`), with `pair_growth_err` $`\le 3.794 \times 10^{-11}`$ at $`L = 2^{20}`$.

| `kind` | `K` | `h` | `p` | $`\delta`$ | `L` | `count` | $`\gamma`$ | `growth` | `error` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `t` | `0.8` | `2.09838032778` | `0.32` | `0` | `4096` | `4` | `0.26566983017` | `0.265669783041` | `4.71288409964e-08` |
| `t` | `0.8` | `2.09838032778` | `0.32` | `0` | `65536` | `4` | `0.26566983017` | `0.265669829986` | `1.83852932878e-10` |
| `t` | `0.8` | `2.09838032778` | `0.32` | `0` | `1048576` | `4` | `0.26566983017` | `0.265669830132` | `3.79331011047e-11` |
| `t` | `1.2` | `6.49331964406` | `0.48` | `1.73066461222` | `4096` | `4` | `0.48` | `0.479999842077` | `1.57922618871e-07` |
| `t` | `1.2` | `6.49331964406` | `0.48` | `1.73066461222` | `65536` | `4` | `0.48` | `0.479999999385` | `6.1549981778e-10` |
| `t` | `1.2` | `6.49331964406` | `0.48` | `1.73066461222` | `1048576` | `4` | `0.48` | `0.479999999994` | `5.76833025789e-12` |
| `s` | `1` | `4` | `12` | `6.92820323028` | `4096` | `4` | `12` | `11.9999999981` | `1.91899651725e-09` |
| `s` | `1` | `4` | `12` | `6.92820323028` | `65536` | `4` | `12` | `12` | `2.22399876293e-12` |
| `s` | `1` | `4` | `12` | `6.92820323028` | `1048576` | `4` | `12` | `12` | `3.43973738381e-11` |

**Table 15 (Package 529 — Exact Homogeneous Phase-Perturbation Weight Transfer and Return (`runs`)).**

Classical RK4 integration (`128, 256, 512` steps) of the full homogeneous right-hand side for $`\theta = \pm\pi/6`$ (`period = 0.265785787741`, `rate = ∓4`, `change = 0.185239796694`): fourth-order convergence (`> 8x` per doubling) to `rk4_field_err` $`\le 1.204 \times 10^{-10}`$ and `rk4_weight_err` $`\le 2.052 \times 10^{-10}`$.

| `sign` | `steps` | `period` | `rate` | `change` | `error` | `drift` | `impulse` | `weights` | `amplitude` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `-1` | `128` | `0.265785787741` | `4` | `0.185236438681` | `3.12489196293e-08` | `1.15760445674e-09` | `2.44249065418e-15` | `5.26863763728e-08` | `3.12489198921e-08` |
| `-1` | `256` | `0.265785787741` | `4` | `0.185236440398` | `1.93439911637e-09` | `3.61835006402e-11` | `4.88498130835e-15` | `3.28614646605e-09` | `1.93439935967e-09` |
| `-1` | `512` | `0.265785787741` | `4` | `0.185239796694` | `1.2030885754e-10` | `1.12976294986e-12` | `6.66133814775e-15` | `2.05141459375e-10` | `1.20309118386e-10` |
| `1` | `128` | `0.265785787741` | `-4` | `0.185236440035` | `3.11240251204e-08` | `1.15761333852e-09` | `5.10702591328e-15` | `5.19072209659e-08` | `3.11240253849e-08` |
| `1` | `256` | `0.265785787741` | `-4` | `0.185236440453` | `1.93064182179e-09` | `3.61823904171e-11` | `2.6645352591e-15` | `3.26179305787e-09` | `1.93064210319e-09` |
| `1` | `512` | `0.265785787741` | `-4` | `0.185239796694` | `1.20192926277e-10` | `1.12554410236e-12` | `4.88498130835e-15` | `2.04379624336e-10` | `1.20193191983e-10` |

---

<a id="p530"></a>
[Source 530](../studies/CXVII.md#p530) · [Contents](#main)

## 6. Package 530: Sharp Floquet Instability of All Exchanging Octahedral Cycles and Exact Nonlinear Return

### 6.1 Tier I — Homogeneous Nilpotency, Exact All-Wavevector Spectral Maximum, and Zero-Truncation Nonlinear Pulse (`RETURN.md`, `GROWTH.md`, `PULSE.md`)

Continuing the standalone octahedral $`K = 1`$ system $`D_v a_v = 4i b \bar{a}_{-v}`$ ($`(Pa)_v=a_{-v}`$, $`b = \frac{1}{2}a^\top P a, \Phi = 4\lvert b\rvert^2`$), let $`c`$ be arbitrary homogeneous initial data with $`I = \sum\lvert c_v\rvert^2`$, $`b(c) = B`$ (by global phase choice), $`0 < 2B < I`$, $`\omega = 2\sqrt{I^2 - 4B^2}`$, and weight period $`\tau = \pi/\omega`$. In the co-rotating frame $`x = e^{-2iIT}a`$, $`x(T + \tau) = -x(T)`$ and $`a(T + \tau) = e^{i\theta}a(T)`$ ($`\theta = 2I\tau + \pi`$).

**Theorem 6.1 (Homogeneous Nilpotency vs. Exact All-Wavevector Floquet Maximum; `RETURN.md`, `GROWTH.md`).**
1. *Homogeneous fixed-time return:* The linearized fixed-time return map $`M(0) = e^{-i\theta} DF_\tau(c)`$ of the homogeneous flow $`F_T`$ at fixed $`\tau,\theta`$ satisfies
```math
M(0)h = h + i c\,d\theta[h] - \dot{a}(0)\,d\tau[h], \qquad (M(0) - 1)^2 = 0,
```
with rank-2 perturbation in real dimension `12` (all multipliers equal `1`, zero exponential growth). Differentiate $`F_{\tau(c)}(c)=e^{i\theta(c)}c`$. The two differentials of period and phase are independent since $`dI,d\lvert b\rvert`$ are independent for $`0<2B<I`$, $`\partial_B\tau\ne0`$ and $`d\theta=2\tau\,dI+2I\,d\tau`$. Both annihilate the independent phase and time directions by conservation of the two invariants. This gives rank two and square zero for the perturbation.
2. *Exact all wavevector $`k`$ maximum growth:* For every $`0 < 2B < I`$ (in particular, every cycle with changing weights — noting that $`0 < 2B < I`$ also admits constant-weight solutions such as $`c_+ = (a, a, a), c_- = (b, b, b)`$ with $`a,b>0`$ and $`a \neq b`$), the $`12\times 12`$ linearized flow norm over $`[0, T]`$ is bounded above by $`\exp(4BT)`$ for all wavevectors, with equality at the resonant diagonal, giving the exact Floquet spectral-radius maximum
```math
\max_{k \in \mathbb{R}^3} r(M(k)) = \exp(4B\tau) > 1.
```
*Proof sketch:* The diagonal blocks of the linearized generator are skew-Hermitian and its Hermitian part has eigenvalues $`\pm4B`$, so the squared norm grows at most by $`\exp(8BT)`$. Because $`\mathrm{span}_{\mathbb{C}}\{u(T), w(T)\}`$ ($`u = x_+, w = \bar{x}_-`$) is constant and at most two-dimensional, choose unit $`d \in \mathbb{C}^3`$ with $`u^\dagger d = w^\dagger d = 0`$. On $`k = q(1, 1, 1)`$ (and sign-flipped diagonals), the physical perturbation $`z_+ = p d e^{-ik\cdot X}, \bar{z}_- = r d e^{-ik\cdot X}`$ enforces $`\delta b \equiv 0`$ identically and reduces the $`12\times 12`$ ODE to the constant-coefficient $`2\times 2`$ block $`\gamma^2 = 16B^2 - (q - 2I)^2`$, yielding multipliers $`-\exp(\pm\gamma\tau)`$ on $`\lvert q - 2I\rvert < 4B`$ and attaining exact growth rate $`4B`$ at $`q = 2I, p = ir`$. By continuity of $`M(k)`$, growth persists on an open 3D wavevector set. On a small ball isolate a growing spectral cluster by a contour outside the unit circle. Fourier data in its spectral subspace, paired with the conjugate data at opposite wavevectors, give growing finite-norm packets by Plancherel.

**Theorem 6.2 (Exact Zero-Truncation Nonlinear Periodic Excursion and Delayed Homoclinic Return; `PULSE.md`).**
At $`k = 2I(1, 1, 1)`$ ($`E = e^{-ik\cdot X}`$), the ansatz $`x_+ = U + p d E`$, $`\bar{x}_- = W + r d E`$ ($`U, W \in d^\perp`$) closes the full nonlinear system with zero neglected harmonics and spatially homogeneous $`b(x) = \beta`$. Write $`n=\lvert p\rvert^2+\lvert r\rvert^2`$ for the sideband weight. Setting $`p = ir`$ ($`\beta, r \in \mathbb{R}`$) and $`Z = u - iw`$ yields the exact global solution
```math
\beta = -B\tanh(4BT), \qquad r = \frac{B}{\sqrt{I}}\,\mathrm{sech}(4BT), \qquad n = \frac{2B^2}{I}\,\mathrm{sech}^2(4BT), \qquad U = u - ihZ, \qquad W = w - hZ,
```
with $`h = (B - \beta)/I`$. Pointwise total weight $`I`$ is conserved identically while $`\Phi = 4\beta^2`$ varies. The inhomogeneous weight fraction rises from arbitrarily small early perturbations ($`T \to -\infty`$) to exact peak $`F = 2B^2/I^2 < 1/2`$ and returns asymptotically to the exact same homogeneous orbit as $`T \to +\infty`$ with uniform asymptotics
```math
a(T, X) = a^0(T) + O(e^{4BT}) \quad (T \to -\infty), \qquad a(T, X) = -i e^{-2iI\Delta} a^0(T + \Delta) + O(e^{-4BT}) \quad (T \to +\infty),
```
where $`\Delta = -\omega^{-1}\arccos(2B/I)`$. Eliminating $`B/I`$ yields the parameter-free identities linking Floquet gain $`G = \exp(4B\tau)`$, peak fraction $`F`$, and fractional period delay $`d_\tau = -\Delta/\tau = \arccos(2B/I)/\pi \in (0, 1/2)`$:
```math
\log G = \pi\cot(\pi d_\tau), \qquad F = \frac{1}{2}\cos^2(\pi d_\tau).
```
(Scope: demonstrates nonlinear orbital instability coexisting with asymptotic homoclinic return for a specially chosen spatially periodic plane modulation; neither finite-time return, repeated bursts, nor localized 3D nonlinear return is asserted.)

### 6.2 Tier II — Full Floquet Operator, Nonlinear Periodic Excursion, and Asymptotic Tail Certificates (Tables 16–21)

Primary JSON certificate (`packet_530/raw/data.json`, `2` isotropic exchanging preparations at `I = 6`, `B = 1, 2`, `8` Floquet modes, `8` nonlinear FFT+RK4 evolutions, `6` tail windows, `10` mutations rejected) passes all preregistered checks with zero anomalies: `init_check_err` $`\le 1.111 \times 10^{-16}`$, `zero_sq_err` $`\le 2.248 \times 10^{-10}`$, `floquet_fine_diff` $`\le 1.201 \times 10^{-7}`$, `eigvec_res_err` $`\le 2.115 \times 10^{-11}`$, `pulse_nl_err` $`\le 8.530 \times 10^{-10}`$, and `pulse_grid_diff` $`\le 5.943 \times 10^{-15}`$.

**Table 16 (Package 530 — Two Exchanging Cycles ($`B = 1, 2`$, $`I = 6`$) and Spatial Grid Control).**

Exact periods `tau = 0.277680183635` (`B = 1`) and `0.351240736552` (`B = 2`), sharp Floquet caps `cap = 3.03654614964` and `16.6086873435`, shifts `-0.108802468921` and `-0.0940343360568`, fractional delays `0.391826552031` and `0.267720472801`, initial checks `init_check_err` $`\le 1.111 \times 10^{-16}`$, and `24` vs. `48`-node spatial control `pulse_grid_diff` $`\le 5.943 \times 10^{-15}`$.

| `B` | `I` | `rate` | $`\tau`$ | `cap` | `shift` | `delay` | `checks` | `grid` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `6` | `8` | `0.277680183635` | `3.03654614964` | `-0.108802468921` | `0.391826552031` | `1.11022302463e-16` | `5.77556115341e-15` |
| `2` | `6` | `13.8564064606` | `0.351240736552` | `16.6086873435` | `-0.0940343360568` | `0.267720472801` | `5.63871384859e-17` | `5.94280514136e-15` |

**Table 17 (Package 530 — Homogeneous Fixed-Time Return Nilpotency and Rank-Two Jordan Structure (`zero`)).**

At $`k = 0`$, $`(M(0) - 1)^2 = 0`$ holds to `zero_sq_err` $`\le 2.248 \times 10^{-10}`$ with strictly separated rank-2 singular values (`second = 2.22144146901` and `5.61985178557` vs. `third <= 8.2981488467e-11`).

| `B` | `gain` | `square` | `second` | `third` | `coarse` | `fine` |
|---:|---:|---:|---:|---:|---:|---:|
| `1` | `2.60527770902` | `3.20572403604e-11` | `2.22144146901` | `5.24815485538e-11` | `7.332312372e-09` | `4.54359688957e-10` |
| `2` | `5.79248913988` | `2.24752115581e-10` | `5.61985178557` | `8.2981488467e-11` | `5.4477068229e-08` | `3.36348287928e-09` |

**Table 18 (Package 530 — Full `12x12` Linear Return Operator Across Nonzero Wavevector Regimes (`centre`, `side`, `tilt`)).**

Spectral radius and operator norm across `centre` ($`\ell = 0`$), `side` ($`\ell = 0.6`$), and tilted `tilt` ($`k = (2I, 2I + B, 2I - B)`$): `centre` saturates `cap` (`3.03654614964` and `16.6086873431`), all modes respect `gain <= cap`, and RK4 matrix differences converge by `> 8x` to `floquet_fine_diff` $`\le 1.201 \times 10^{-7}`$.

| `B` | `mode` | `gain` | `radius` | `coarse` | `fine` |
|---:|---|---:|---:|---:|---:|
| `1` | `centre` | `3.03654614964` | `3.03654614964` | `2.6949375642e-07` | `1.68334215158e-08` |
| `1` | `side` | `2.87353495076` | `2.43166592337` | `4.32806079113e-07` | `2.70301816542e-08` |
| `1` | `tilt` | `3.03372517899` | `2.99246731577` | `2.67946761085e-07` | `1.6735894222e-08` |
| `2` | `centre` | `16.6086873431` | `16.6086873431` | `6.54624876053e-07` | `4.08494934187e-08` |
| `2` | `side` | `11.7880832858` | `9.4682179774` | `1.92054513036e-06` | `1.20090809942e-07` |
| `2` | `tilt` | `16.4936359626` | `16.2503342516` | `6.34187668084e-07` | `3.95669940878e-08` |

**Table 19 (Package 530 — Exact Eigenmode Verification on Diagonal Wavevectors (`centre`, `side`)).**

Exact eigenvector residual `eigvec_res_err` $`\le 2.115 \times 10^{-11}`$ and nearest eigenvalue match against $`-\exp(4B\tau\sqrt{1 - \ell^2})`$.

| `B` | `mode` | $`\ell`$ | `target` | `radius` | `nearest` | `residual` |
|---:|---|---:|---:|---:|---:|---:|
| `1` | `centre` | `0` | `-3.03654614964` | `3.03654614964` | `2.02846175797e-13` | `2.03980201783e-13` |
| `1` | `side` | `0.6` | `-2.43166592337` | `2.43166592337` | `6.94033379942e-14` | `6.71544503062e-14` |
| `2` | `centre` | `0` | `-16.6086873435` | `16.6086873431` | `2.11455577881e-11` | `2.11461292574e-11` |
| `2` | `side` | `0.6` | `-9.46821797747` | `9.4682179774` | `6.93566201483e-12` | `6.9363338202e-12` |

**Table 20 (Package 530 — Free Nonlinear Periodic Excursion Over $`4BT \in [-1, 1]`$ (`runs`)).**

Unfiltered FFT+RK4 evolution (`12/256`, `24/512`, `48/1024`): peak fractions match $`2B^2/I^2`$ (`0.0555555555531` for `1/18`, `0.222222222222` for `2/9`) with joint three-slice error `pulse_nl_err` $`\le 8.530 \times 10^{-10}`$.

| `B` | `N` | `steps` | `peak` | `field` | `error` |
|---:|---:|---:|---:|---:|---:|
| `1` | `12` | `256` | `0.0555555546744` | `6.90534617029e-08` | `2.19313073426e-07` |
| `1` | `24` | `512` | `0.055555555511` | `4.27219317057e-09` | `1.36674838453e-08` |
| `1` | `48` | `1024` | `0.0555555555531` | `2.65566664432e-10` | `8.52917635799e-10` |
| `2` | `12` | `256` | `0.222222222096` | `8.09160595428e-09` | `2.37053122815e-08` |
| `2` | `24` | `512` | `0.222222222215` | `5.02904903541e-10` | `1.47856492937e-09` |
| `2` | `48` | `1024` | `0.222222222222` | `3.13446373638e-11` | `9.23191311337e-11` |

**Table 21 (Package 530 — Asymptotic Formula Comparison Against Past and Future Limit Cycles (`tails`)).**

Direct formula evaluation at $`4BT = \pm 4, \pm 8, \pm 12`$ confirms exponential convergence (`> 20x` per step of `4`, down to `7.77191763396e-06` at `R = 12`).

| `B` | `R` | `before` | `after` |
|---:|---:|---:|---:|
| `1` | `4` | `0.0107266153986` | `0.0106277186669` |
| `1` | `8` | `0.000193699796099` | `0.000193744374896` |
| `1` | `12` | `3.54738445178e-06` | `3.5473698995e-06` |
| `2` | `4` | `0.0232219874117` | `0.023372452238` |
| `2` | `8` | `0.000424446358732` | `0.00042440249423` |
| `2` | `12` | `7.77189371592e-06` | `7.77191763396e-06` |

---

<a id="p542"></a>
[Source 542](../continuation.md#p542) · [Contents](#main)

## 542. Mean stress does not determine the history

Weight the first-jet law by work density $`e`$. Physical cancellation averages $`T/e`$ against this measure wherever $`e>0`$. Averaging $`T`$ instead retains an extra factor of $`e`$. Jets with one fixed map value and nonzero derivatives expose the missing compatibility condition. A smooth constant map has zero derivative. Even smooth kinematics and both global budgets do not enforce the field equation. In the equal-stretch torus class the direction of winding need not be recovered from the distribution. Transfer to an open domain requires a separate estimate.

<a id="p548"></a>
[Source 548](../continuation.md#p548) · [Contents](#main)

## 548. Regional closure

Keep the map together with interval integrals of work, longitudinal momentum and vector internal momentum on the plane-reduced open line. Matching cut values and cell integrals at mesh $`r`$ controls the indicated later errors by $`C_c r e^{4T}`$ while this expression stays small. At $`T=\beta\log(1/r)`$ the factor is $`r^{1-4\beta}`$, proving decay for $`\beta<1/4`$. The estimate alone says nothing about necessity at the endpoint.

<a id="p550"></a>
[Source 550](../continuation.md#p550) · [Contents](#main)

## 550. Repeated exchange along three axes

For the specified small six-component periodic preparation the slow variable is $`\epsilon^2 k^3 t`$. The cross coefficient is $`2/k^2-1`$ for orthogonal directions and 3 for common directions. These coincide at $`k=1/\sqrt2`$. For the symmetric reduction of unit total, write $`y=(1-x)/2`$, $`\delta=2(\arg B-\arg A)`$. Then $`H=x^2+5y^2+6xy\cos\delta`$, $`x'=-6x(1-x)\sin\delta`$, $`\delta'=5-9x+6(2x-1)\cos\delta`$. Eliminating the angle gives $`(x')^2=4(H_+-H)(H-H_-)`$ with $`H_+=5/4+x/2-3x^2/4`$, $`H_-=5/4-11x/2+21x^2/4`$. Starting at $`x=1/2,\delta=0`$, solve $`H_+=H`$ and integrate one round trip. The cosine substitution removes the endpoint singularities. The script recomputes the roots and period. The lift requires small smooth data at fixed scale and $`\epsilon^2 k^3 t\le c_*\log(1/\epsilon)`$. This allows a growing number of exchanges as amplitude decreases. Perpetual recurrence at fixed amplitude remains open.

<a id="p555"></a>
[Source 555](../recent.md#p555) · [Contents](#main)

## 555. What do two moments hide?

For four equal travelling latitude directions the isotropic first and second moments give a regular tetrahedron. If the columns are the unit directions, their Gram matrix is 4/3 times the orthogonal projection off the constant vector. Higher products still retain information missing from the two moments.

<a id="p566"></a>
[Source 566](../recent.md#p566) · [Contents](#main)

## 566. Does repeated exchange suppress errors?

Spatially synchronized nonconstant cycles of the tested family amplify a band of perturbations. An exact repeated exchange within a restricted family does not give stability to spatially varying data.

<a id="p569"></a>
[Source 569](../recent.md#p569) · [Contents](#main)

## 569. What returns after a field period?

In the degree-five construction, continuation around one field period permutes inverse images. Different value regions require two, three or five periods. Their common return uses the least common multiple, thirty. This is a count of periods. The canonical integral carries a separate normalization.

<a id="p709"></a>
[Source 709](../recent.md#p709) · [Contents](#main)

## 709. Can a cell switch its motion without changing its totals?

A small initial error can produce a transition between two great-circle motions while retaining mechanical data, winding and total internal moment. Compare characteristic angles with opposite changes of the second profile and follow the solution across the cell. Test the switch in the field itself.

The spatial cell and characteristic preparation are part of the construction.

The table groups are `E`, `P`, `growth`, `length`, `rows`, `slope`. Run `python3 -IB -O repeat.py 709` from the survival directory. This checks the recorded calculation within the stated tolerances.
