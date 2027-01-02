# S2D-05 · Regular fibres, tubes and columns

### Reading through 1105 · Does a missing fibre determine the work?

Displacement of a marked feature and displacement of a work centre need not coincide (1084).

The eight prescribed tubes have 28 absolute unit pair links on two decompositions at 0 and 1.2. The determinant test stops the next interval after 2.

For alternating circulations, preserve the parity of the first position of a like-sign pair. Translation by a single position changes the assigned circulation.

Studies 970–972 ask what information travels with a measured ordering. Carrying a label and carrying the surrounding field are separate conditions.

For a sampled trace add the principal changes of argument relative to a fixed centre. A unit net turn on a finite interval gives neither closure of the path nor a second turn.

For a regular target value on a compact domain, local persistence of a transverse preimage follows from the implicit function theorem. It does not bound the integral of the derivative cost on a neighbourhood. Conversely, rotate the selected target slightly beyond the range of a smooth nonconstant map into a small cap. The preimage is empty but the static gradient cost is positive somewhere.

In an axial reduction archive the axis, target, two transverse components, winding convention and threshold. Separate the last detected time from the first failure of regularity. Neither an empty detector nor a failed interpolation continues the topological history across a gap. Replace the centre line by a window of fixed width before comparing infima. Passing to zero width can remove the cost being measured.

An input extended through a periodic direction samples the transverse image geometry. Compact inputs need a separate comparison. [Joint-origin test](origin.md)

**[Transfer test](transfer/README.md)** · Positive mean retention without concentration requires all three integrated directions in a bounded neighbourhood under the stated assumptions.

**Environment supplement.** A regular level line may leave a finite aperture. Test its continuation on a larger region before inferring loss. At a failed edge monitor report the last admitted interval, even if a later diagram looks smooth. [Derivation and scope](variation/README.md).

[Common input and balances](base/CORE.md) · [Calculations](base/NUMERICS.md) · [All studies](studies.md) · [Nine records](records.md)

A regular level, a flow tube and a periodic column describe three different structures. We derive a local velocity formula, track two exact inequalities and then solve the inverse problem in the doubly saturated degree-two class. In this chapter $`J`$ acting on a vector denotes rotation in the tangent plane. The scalar spatial moment will be written $`J_z`$.

[Conditions and dependencies](DEPENDENCIES.md) · [Reading order](README.md)

<a id="s5.1"></a>
## 5.1 · How does a regular fibre move?

**Identity** · specified regular locus and rank.

Previous steps [0.3](00-field.md#s0.3). Common results B.

For a fixed regular target value on a moving fibre differentiate $`N(t,x(t))`$ to get $`Bv=-V`$ in tangent coordinates with $`B=d_xN`$. Rank two gives
```math
v_\perp=-B^T(BB^T)^{-1}V.
```
Multiplication by $`B`$ yields the constraint. Orthogonality to every vector in $`\ker B`$ proves minimal norm and uniqueness of the normal part. The work flux is $`S=-B^T\Pi`$, where $`\Pi=\Lambda V`$. Neither the inverse matrix nor its normalization agrees in general with $`S/e`$. For example take $`B`$ with columns $`(1,0),(0,1),(0,0)`$ and $`V=(1,0)`$. Then $`D=2`$, $`e=2\sqrt2-1`$ and the two normal speeds in magnitude are $`1`$ and $`\sqrt2/(2\sqrt2-1)`$. Both readings are regular. When the smallest singular value tends to zero this velocity formula can fail before the work ceases to be finite.

**Boundary.** At loss of rank a smooth work field need not continue the label.

Further arguments with their own hypotheses · [347](studies/XCII.md#p347)

<a id="s5.2"></a>
## 5.2 · When is a section cheaper than two separate ones?

**Identity** · constant asymptote on the transverse plane.

Previous steps [3.1](03-cells.md#s3.1). Common results E.

On the open plane a degree is defined after imposing a constant limit and the required regularity. At zero velocity, completing the square as in 3.1 gives $`e\ge |N\cdot(N_x\times N_y)|`$ on a transverse plane. Equality holds for the matching orientation of a conformal map with no additional axial gradient. Integrating gives at least $`4\pi|d|`$ per section. Rescaling a holomorphic degree-two section preserves that bound and its attainment. On this pure static plane the two units together cost exactly the sum of their separate lower bounds. No preferred width follows.

A twist, a fixed moment or a nonzero correction changes the functional. For a strict comparison one must specify whether the same twist or the same conjugate charge is held fixed and allow all admissible separated competitors. Use 275 for its helical class before considering how a bend changes it.

**Boundary.** No preferred transverse length from the area bound.

Further arguments with their own hypotheses · [275](studies/LXXIV.md#p275) · [276](studies/LXXIV.md#p276) · [303](studies/LXXXI.md#p303)

<a id="s5.3"></a>
## 5.3 · What traverses a periodic column?

**Reduction** · open transverse plane and prescribed support, with axial period where stated · dependence on the specified null coordinate.

Previous steps [2.3](02-waves.md#s2.3), [5.2](05-tubes.md#s5.2). Common results E.

For period $`L`$ in $`z`$ let $`\xi=t-z`$, $`k=2\pi/L`$. Integrate over the transverse plane and average over one axial period. The completed squares below show that on the first edge $`E=4\pi d+P`$, the section is holomorphic and $`V=-N_z=\Pi`$. Its periodic motion can leave a nonzero transported current after one cycle. The second inequality $`P\ge kQ`$ involves a signed axial moment. It follows by Fourier expansion of $`N_1+iN_2`$, since $`j(j-1)`$ is nonnegative for every integer $`j`$. Replacing a period by a freely chosen length alters this argument at its first step.

On the second edge with $`Q>0`$, only frequencies zero and one can occur, with $`N_3`$ constant along each null circle. Since $`|U_0+U_1e^{ik\xi}|^2`$ is constant, $`\bar U_0U_1=0`$. On a nonempty rotating patch the zero mode vanishes. For a connected plane the meromorphic identity theorem applied to $`e^{-ik\xi}w(\xi,\zeta)`$ at two phases extends this conclusion across isolated poles and zeros. Here $`w=(N_1+iN_2)/(1+N_3)`$, $`\zeta=x+iy`$. The assumed global meromorphic sections and finite integrals matter.

### Supporting argument E · A lower bound and a second equality test

On the open transverse plane with constant limit and degree $`d=2`$, impose an axial period $`L`$. Integrals are per unit axial length. Set $`X=N_x,Y=N_y,Z=N_z`$, $`Jv=N\times v`$, $`f=N\cdot(X\times Y)`$ and $`P=\int S_z`$. Since $`\det\Lambda=1`$, the oriented area is unchanged by $`\sqrt\Lambda`$. Expand the squares using $`\mathrm{tr}(\Lambda M)=2\sqrt D`$ to obtain
```math
 2(e-f-S_z)=\mathrm{tr}\Lambda-2+
 |\sqrt\Lambda X+J\sqrt\Lambda Y|^2+|\sqrt\Lambda(V+Z)|^2 .
```
The trace is at least two by positivity and determinant one. Integration gives $`E\ge8\pi+P`$. Equality requires $`\Lambda=I`$, $`Y=JX`$ and $`V=-Z`$. Then $`S_z=|V|^2`$ and $`\Pi=V`$. Write $`\xi=t-z`$, $`U=N_1+iN_2=\sum_j U_j e^{ijk\xi}`$ with $`k=2\pi/L`$. For an equality history with convergent charges, Parseval on each circle gives
```math
 P-kQ_3=\int (\partial_\xi N_3)^2+
 k^2\int_{\mathbb R^2}\sum_{j\in\mathbb Z} j(j-1)|U_j|^2\,dxdy\ge0.
```
The first integral includes averaging over the circle. Integrate first on transverse disks and pass to the limit. The second equality allows only harmonics 0 and 1 and constant $`N_3`$ along each circle. On an open rotating patch, constant modulus forces the zero harmonic to vanish there. This is a necessary restriction. Reconstructing the global shape requires further arguments. Neither the period nor a universal unit of action is derived here.

**Boundary.** A second equality and finite integrals are additional conditions.

Further arguments with their own hypotheses · [249](studies/LXVII.md#p249) · [271](studies/LXXIII.md#p271)

<a id="s5.4"></a>
## 5.4 · Do the integrals determine a section?

**Reduction** · open transverse plane and prescribed support, with axial period where stated · both equalities, finite moments, degree two and meromorphic extension.

Previous steps [5.3](05-tubes.md#s5.3). Common results E.

With north at infinity, finite transverse area and the rational extension hypothesis, $`w=e^{ik\xi}w_0(\zeta)`$. Put $`I=\int(1-N_3^2)dxdy`$. We have $`Q=kI`$, $`P=k^2I`$. A nonzero $`1/\zeta`$ term at infinity gives a logarithmic divergence of $`I`$, excluding degree one in this class. In degree two the numerator must be constant. Translation removes the linear denominator term. Spatial rotation and a constant phase leave
```math
w_0=\lambda/(\zeta^2-b),\qquad\lambda>0,\quad b\ge0.
```
Set $`A_0=\int(1-N_3)dxdy`$. Pointwise differentiation gives $`I=\lambda\partial_\lambda A_0`$ at fixed $`b`$. Holomorphicity gives $`\partial_\phi\arg w_0=r\partial_r\log|w_0|`$ away from the poles. Integrating $`-k r\partial_r(1-N_3)`$ over the plane yields $`J_z=2kA_0`$ because the outer boundary vanishes and the original integrand extends through the poles. The axis here passes through the centred denominator.

Put $`s=b/\lambda`$, $`m=s^2/(1+s^2)`$. In polar coordinates set $`u=r^2/\lambda`$. Integration over angle uses $`\int_0^{2\pi}(a-c\cos 2\phi)^{-1}d\phi=2\pi/\sqrt{a^2-c^2}`$, so
```math
A_0=2\pi\lambda\int_0^\infty\frac{du}{\sqrt{(1+(u-s)^2)(1+(u+s)^2)}}=\frac{2\pi\lambda K(m)}{\sqrt{1+s^2}}.
```
Indeed $`u=\sqrt{1+s^2}\tan\theta`$ leaves the integrand $`(1-m\sin^2 2\theta)^{-1/2}`$ up to the prefactor. Here $`K,E_c`$ integrate $`(1-m\sin^2\theta)^{\mp1/2}`$ over a quadrant, respectively. Differentiate under the integral at fixed $`b`$, using $`2m(1-m)K'=E_c-(1-m)K`$ from integration by parts. This yields
```math
I=\frac{2\pi\lambda(2K-E_c)}{\sqrt{1+s^2}},\qquad
\frac{J_z}{Q}=\frac2{2-E_c/K},\qquad
\lambda=\frac{Q^2\sqrt{1+s^2}}{2\pi P(2K-E_c)}.
```
Since $`E_c`$ decreases strictly while $`K`$ increases strictly and diverges at one, the ratio falls from two toward one. Recover $`m`$, then $`s,\lambda,b`$ and the separation $`2\sqrt b`$. The input $`P/Q`$ must agree with the imposed $`k`$. At $`b=0`$ the poles coincide and $`I=A_0=\pi^2\lambda`$. Fixing only $`P,Q`$ permits a whole family. Outside either equality the inversion has no such warrant. [Independent inversion test](replay.py).

**Boundary.** Inverse uniqueness is restricted to the doubly saturated family modulo the stated symmetries.

Further arguments with their own hypotheses · [513](studies/CXV.md#p513)

<a id="s5.5"></a>
## 5.5 · Which part of a tube can survive a disturbance?

Prior steps · [5.1](05-tubes.md#s5.1) · [0.3](00-field.md#s0.3)

Let a solid torus be swept by meridian disks. Suppose the side wall misses a connected open target patch C. The degree of each disk at a value in C is constant as the disk moves around the torus, by homotopy invariance with the boundary excluded. For almost every regular value, the preimage inside is a finite collection of oriented closed curves. The sum of their winding numbers around the torus is their algebraic intersection with the disk. If the degree is one, at least one component has nonzero winding. This proof allows oppositely oriented components and exchange of identities.

A cap $`N_3>h`$ has area $`2\pi(1-h)`$, or fraction $`(1-h)/2`$ of the target. For h=0.77 this equals 0.115. It is an area fraction, independent of how much work the curves carry. When the wall meets the cap, stop the argument. To restore it check the boundary and degree again. A coarse counter returning zero on ambiguous samples cannot certify loss. In record 33 the per-sample sufficient test for the fixed cap gives 17, 24 and 27 of 46 observations at disk radii 4.1, 4.5 and 4.9, although the less restrictive flag is true 45 times for each.

**Limit.** Degree controls a sum over components while the wall excludes the chosen values.

Further arguments with their own hypotheses · [568](recent.md#p568) · [570](recent.md#p570)
