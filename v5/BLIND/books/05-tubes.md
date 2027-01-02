# S2D-05 · Regular fibres, tubes and columns · extended reading

### Reading through 1105 · Does a missing fibre determine the work?

Displacement of a marked feature and displacement of a work centre need not coincide (1084).

The eight prescribed tubes have 28 absolute unit pair links on two decompositions at 0 and 1.2. The determinant test stops the next interval after 2.

For alternating circulations, preserve the parity of the first position of a like-sign pair. Translation by a single position changes the assigned circulation.

Studies 970–972 ask what information travels with a measured ordering. Carrying a label and carrying the surrounding field are separate conditions.

For a sampled trace add the principal changes of argument relative to a fixed centre. A unit net turn on a finite interval gives neither closure of the path nor a second turn.

For a regular target value on a compact domain, local persistence of a transverse preimage follows from the implicit function theorem. It does not bound the integral of the derivative cost on a neighbourhood. Conversely, rotate the selected target slightly beyond the range of a smooth nonconstant map into a small cap. The preimage is empty but the static gradient cost is positive somewhere.

In an axial reduction archive the axis, target, two transverse components, winding convention and threshold. Separate the last detected time from the first failure of regularity. Neither an empty detector nor a failed interpolation continues the topological history across a gap. Replace the centre line by a window of fixed width before comparing infima. Passing to zero width can remove the cost being measured.

An input extended through a periodic direction samples the transverse image geometry. Compact inputs need a separate comparison. [Joint-origin test](../origin.md)

**[Transfer test](../transfer/README.md)** · Positive mean retention without concentration requires all three integrated directions in a bounded neighbourhood under the stated assumptions.

**Environment supplement.** A regular level line may leave a finite aperture. Test its continuation on a larger region before inferring loss. At a failed edge monitor report the last admitted interval, even if a later diagram looks smooth. [Derivation and scope](../variation/README.md).

A regular level, a flow tube and a periodic column describe three different structures. We derive a local velocity formula, track two exact inequalities and then solve the inverse problem in the doubly saturated degree-two class. In this chapter $`J`$ acting on a vector denotes rotation in the tangent plane. The scalar spatial moment will be written $`J_z`$.

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. [Short edition](../05-tubes.md) · [All volumes](README.md) · [Notation](../base/CORE.md)

Start at [the common calculation](#input). Read the prerequisites in order or go to [the main argument](#main). The [selected studies](#details) keep their own notation, hypotheses and level of evidence. A study may compare actions. Its stronger premises apply only inside that comparison.

- [5.1 · How does a regular fibre move?](#s5.1)
- [5.2 · When is a section cheaper than two separate ones?](#s5.2)
- [5.3 · What traverses a periodic column?](#s5.3)
- [5.4 · Do the integrals determine a section?](#s5.4)
- [5.5 · Which part of a tube can survive a disturbance?](#s5.5)

[347](#p347) · [275](#p275) · [276](#p276) · [303](#p303) · [249](#p249) · [271](#p271) · [513](#p513) · [568](#p568) · [570](#p570)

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
- [0.3 · Which features can be read from a map?](#s0.3)
- [5.1 · How does a regular fibre move?](#s5.1)
- [0.2 · How can one restart a solution?](#s0.2)
- [3.1 · How much does a square relax?](#s3.1)
- [5.2 · When is a section cheaper than two separate ones?](#s5.2)
- [2.1 · Can a front propagate without a distinguished curve?](#s2.1)
- [2.3 · Which wave already has a support?](#s2.3)
- [5.3 · What traverses a periodic column?](#s5.3)
- [5.4 · Do the integrals determine a section?](#s5.4)
- [5.5 · Which part of a tube can survive a disturbance?](#s5.5)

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

<a id="s0.3"></a>
## 0.3 · Which features can be read from a map?

**Identity** · specified regular locus and rank.

Previous steps [0.1](#s0.1). Common results A.

The differential into the tangent plane has at most two independent columns after transposition. At rank two the implicit function theorem leaves one spatial parameter in dimension three. At constant rank one a regular value *within the image curve* can instead have a two-dimensional level. At a critical point neither count follows. For example $`N=(\cos at,\sin at,0)`$ has spatial rank zero although its values over a cycle span a plane. A non-equatorial small circle $`U(t-z)`$ has spatial rank one where $`U'\ne0`$ and its values can span all three ambient directions. Thus the span of many values and the differential rank at one point are different measurements. See [nine records](../records.md).

**Boundary.** The dimension of a critical level is undecided by rank alone.

<a id="s5.1"></a>
## 5.1 · How does a regular fibre move?

**Identity** · specified regular locus and rank.

Previous steps [0.3](#s0.3). Common results B.

For a fixed regular target value on a moving fibre differentiate $`N(t,x(t))`$ to get $`Bv=-V`$ in tangent coordinates with $`B=d_xN`$. Rank two gives
```math
v_\perp=-B^T(BB^T)^{-1}V.
```
Multiplication by $`B`$ yields the constraint. Orthogonality to every vector in $`\ker B`$ proves minimal norm and uniqueness of the normal part. The work flux is $`S=-B^T\Pi`$, where $`\Pi=\Lambda V`$. Neither the inverse matrix nor its normalization agrees in general with $`S/e`$. For example take $`B`$ with columns $`(1,0),(0,1),(0,0)`$ and $`V=(1,0)`$. Then $`D=2`$, $`e=2\sqrt2-1`$ and the two normal speeds in magnitude are $`1`$ and $`\sqrt2/(2\sqrt2-1)`$. Both readings are regular. When the smallest singular value tends to zero this velocity formula can fail before the work ceases to be finite.

**Boundary.** At loss of rank a smooth work field need not continue the label.

Further arguments with their own hypotheses · [347](#p347)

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

<a id="s5.2"></a>
## 5.2 · When is a section cheaper than two separate ones?

**Identity** · constant asymptote on the transverse plane.

Previous steps [3.1](#s3.1). Common results E.

On the open plane a degree is defined after imposing a constant limit and the required regularity. At zero velocity, completing the square as in 3.1 gives $`e\ge |N\cdot(N_x\times N_y)|`$ on a transverse plane. Equality holds for the matching orientation of a conformal map with no additional axial gradient. Integrating gives at least $`4\pi|d|`$ per section. Rescaling a holomorphic degree-two section preserves that bound and its attainment. On this pure static plane the two units together cost exactly the sum of their separate lower bounds. No preferred width follows.

A twist, a fixed moment or a nonzero correction changes the functional. For a strict comparison one must specify whether the same twist or the same conjugate charge is held fixed and allow all admissible separated competitors. Use 275 for its helical class before considering how a bend changes it.

**Boundary.** No preferred transverse length from the area bound.

Further arguments with their own hypotheses · [275](#p275) · [276](#p276) · [303](#p303)

<a id="s2.1"></a>
## 2.1 · Can a front propagate without a distinguished curve?

**Construction** · translation invariance in two directions and work per area · dependence on the specified null coordinate.

Previous steps [0.2](#s0.2). Common results B, C.

Let $`u=t-z`$ and let $`U`$ be any smooth spherical path constant outside a finite interval. Set $`N=U(u)`$. We have $`V=U'`$, $`G_z=-U'`$, $`M=I`$ and $`D=1`$. The two projected second derivatives cancel, including the terms normal to the sphere. The exact solution has
```math
\Pi=U',\qquad e=S_z=|U'|^2,\qquad q=j_z=u_0\cdot(U\times U')
```
for a fixed axis $`u_0`$. Integrating gives finite work per unit area. Multiplying by the area of a growing transverse disk makes the full work diverge for a nonconstant path. Cutting off the path in that disk introduces extra derivatives and ceases to be this solution.

**Boundary.** Total work diverges in an infinite transverse plane.

<a id="s2.3"></a>
## 2.3 · Which wave already has a support?

**Construction** · open transverse plane and prescribed support, with axial period where stated · dependence on the specified null coordinate.

Previous steps [2.1](#s2.1). Common results B, C, E.

A second exact family helps identify what a support contributes. Write $`N=R_3(\psi(t-z))m(x,y)`$ with $`m`$ a smooth conformal harmonic map of positive orientation. In the tangent frame $`\sum_{i=x,y}G_iG_i^T=jI`$, where $`j=|m_x|^2`$. The null derivatives cancel in $`M`$, so $`M=(1+j)I`$ and $`\Lambda=I`$. The equation reduces to the transverse harmonic map equation at each $`u`$. Put $`I_m=\int(1-m_3^2)\,dxdy`$. For a compactly supported $`\psi'`$ the added work is $`I_m\int(\psi')^2du`$ and the axial charge is $`I_m\int\psi'\,du`$, provided $`I_m`$ is finite.

The unperturbed section itself costs $`4\pi d`$ per unit length at degree $`d`$. Neither finiteness of this difference nor the pulse speed pays for an infinite column. Study 211 instead fixes a periodic support and a relation between two small parameters. Its expansion cannot be interchanged with this open-plane construction.

**Boundary.** The prescribed support is part of the input.

<a id="s5.3"></a>
## 5.3 · What traverses a periodic column?

**Reduction** · open transverse plane and prescribed support, with axial period where stated · dependence on the specified null coordinate.

Previous steps [2.3](#s2.3), [5.2](#s5.2). Common results E.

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

Further arguments with their own hypotheses · [249](#p249) · [271](#p271)

<a id="s5.4"></a>
## 5.4 · Do the integrals determine a section?

**Reduction** · open transverse plane and prescribed support, with axial period where stated · both equalities, finite moments, degree two and meromorphic extension.

Previous steps [5.3](#s5.3). Common results E.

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
Since $`E_c`$ decreases strictly while $`K`$ increases strictly and diverges at one, the ratio falls from two toward one. Recover $`m`$, then $`s,\lambda,b`$ and the separation $`2\sqrt b`$. The input $`P/Q`$ must agree with the imposed $`k`$. At $`b=0`$ the poles coincide and $`I=A_0=\pi^2\lambda`$. Fixing only $`P,Q`$ permits a whole family. Outside either equality the inversion has no such warrant. [Independent inversion test](../replay.py).

**Boundary.** Inverse uniqueness is restricted to the doubly saturated family modulo the stated symmetries.

Further arguments with their own hypotheses · [513](#p513)

<a id="s5.5"></a>
## 5.5 · Which part of a tube can survive a disturbance?

Prior steps · [5.1](#s5.1) · [0.3](#s0.3)

Let a solid torus be swept by meridian disks. Suppose the side wall misses a connected open target patch C. The degree of each disk at a value in C is constant as the disk moves around the torus, by homotopy invariance with the boundary excluded. For almost every regular value, the preimage inside is a finite collection of oriented closed curves. The sum of their winding numbers around the torus is their algebraic intersection with the disk. If the degree is one, at least one component has nonzero winding. This proof allows oppositely oriented components and exchange of identities.

A cap $`N_3>h`$ has area $`2\pi(1-h)`$, or fraction $`(1-h)/2`$ of the target. For h=0.77 this equals 0.115. It is an area fraction, independent of how much work the curves carry. When the wall meets the cap, stop the argument. To restore it check the boundary and degree again. A coarse counter returning zero on ambiguous samples cannot certify loss. In record 33 the per-sample sufficient test for the fixed cap gives 17, 24 and 27 of 46 observations at disk radii 4.1, 4.5 and 4.9, although the less restrictive flag is true 45 times for each.

**Limit.** Degree controls a sum over components while the wall excludes the chosen values.

Further arguments with their own hypotheses · [568](#p568) · [570](#p570)

<a id="details"></a>
## Selected studies

These are excerpts from the local treatments. For the notation preceding an excerpt, follow its source link. Numbers refer to the study sequence. Omitted material remains omitted. Where the argument depends on a missing table or a separate calculation the excerpt cannot certify that step.

<a id="p347"></a>
[Source 347](../studies/XCII.md#p347) · [Contents](#main)

## 3. Quiet-Vacuum Colour-Tag Slip, Curved-Tube Circulation Bounds, Local Polar Flow Tori, and Straight Chiral Stability (Package 347)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Exact Colour-on-Work-Tag Identity, Causal Deficit Current, Curved-Tube Integral Bound, and Inevitable Quadratic Colour Slip on Curved Null Starts):**
*Work in unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ over the quiet vacuum ($`a = 0`$, $`s = 1`$, $`e = h - 1`$, $`S_i = -\Pi\cdot N_i`$, $`T_{ij} = (1 - \sqrt{D})\delta_{ij} + N_i^{\mathsf{T}}\Lambda N_j`$, $`\mathsf{B}^{\mu\nu} = \frac{1}{2}\epsilon^{\mu\nu\rho\sigma} F_{\rho\sigma}`$, $`\mathbf{b}_i = \mathsf{B}^{0i}`$, where $`B\mathbf{b} = 0`$ and $`S \perp \mathbf{b}`$ identically, so $`S`$ is everywhere orthogonal to any regular colour-fibre tangent).*

1. *(Pointwise colour-tag slip identity and causal deficit current.) For any unit spatial axis $`l`$ and orientation $`\varepsilon = \pm 1`$, set $`\Delta_l = e - l\cdot(S + \varepsilon\mathbf{b})`$ and $`\Delta_* = e - \sqrt{\lvert S\rvert^2 + \lvert\mathbf{b}\rvert^2} = \min_{\lvert l\rvert = 1}\Delta_l`$. On $`e > 0`$, tracking work tags at velocity $`V = S/e`$ obeys the exact identities*

```math
e^2 - \lvert S\rvert^2 - \lvert\mathbf{b}\rvert^2 = h(\mathrm{tr}\,\Lambda - 2), \qquad (\partial_t + V\cdot\nabla)N = \frac{\Pi - U}{e},
```

```math
e\lvert(\partial_t + V\cdot\nabla)N\rvert^2 = \Delta_*\,\frac{e + \sqrt{\lvert S\rvert^2 + \lvert\mathbf{b}\rvert^2}}{e}\,\frac{\Pi\cdot U}{h} \le 2\Delta_*,
```

> [Line omitted in this extract.]

```math
\partial_\mu D_l^\mu = -\mathsf{A}^{\mu i}\partial_\mu l_i.
```

   *For a fixed constant axis $`l`$ on a straight periodic cylinder of length $`P`$ and transverse degree $`n`$ ($`\varepsilon n = \lvert n\rvert`$, zero transverse boundary flux), $`\mathcal{D}_l = \int\Delta_l = E - P_l - 4\pi\lvert n\rvert P`$ is exactly conserved and bounds both $`\int e\lvert(\partial_t + V\cdot\nabla)N\rvert^2 \le 2\mathcal{D}_l`$ and the mean-square accumulated angular colour drift $`\le 2 t^2\mathcal{D}_l`$ on smooth tracked subsets.*
2. *(Curved-tube integral deficit bound and momentum-transfer balance.) Let $`\Omega(t)`$ lie inside a non-self-intersecting normal tube of a smooth closed curve with tangent $`l`$, curvature $`\kappa = \kappa_0/(1 - \kappa_0\cdot y)`$ ($`\partial_i l_j = l_i \kappa_j`$), outer normal $`n`$, and boundary velocity $`u_n`$. For any unit normal $`n_\perp \perp l`$, decomposing $`l = K - t_0`$ and applying causality of the transposed current yields the cross-stress bound*

```math
\lvert\mathsf{A}(l, n_\perp)\rvert \le 3\sqrt{2 e \Delta_l}.
```

   *Integrating $`\partial_\mu D_l^\mu = -\mathsf{A}(l, \kappa)`$ over $`\Omega(t)`$ with $`D_\Omega(t) = \int_{\Omega(t)}\Delta_l`$, $`E_\Omega(t) = \int_{\Omega(t)} e`$, and boundary inflow $`I(t) = \int_0^t \int_{\partial\Omega(\tau)} [u_n \Delta_l - \mathbf{D}_l\cdot n]_+\,dA\,d\tau`$ gives*

```math
\sqrt{D_\Omega(t)} \le \sqrt{D_\Omega(0) + I(t)} + \frac{3}{\sqrt{2}}\int_0^t \|\kappa\|_{\infty,\Omega(\tau)}\sqrt{E_\Omega(\tau)}\,d\tau,
```

   *which controls the deficit up to a fraction of the curvature time whenever initial deficit and boundary inflow are small (with an extra $`-\mathsf{A}^{0i}\partial_t l_i`$ term bounded by $`\sqrt{2 e \Delta_l}\lvert\partial_t l\rvert`$ if the reference axis moves). Confinement of the tube additionally obeys the exact momentum-transfer balance for every smooth test field $`Z`$:*

```math
\frac{d}{dt}\int_\Omega Z\cdot S = \int_\Omega (Z_t\cdot S + \partial_i Z_j T_{ij}) - \int_{\partial\Omega} Z\cdot(T n - u_n S).
```

> [Line omitted in this extract.]

```math
\left.\nabla_{t + V}\bigl[(\partial_t + V\cdot\nabla)N\bigr]\right|_{t = 0} = -\frac{2 B_0 A}{(j + B_0)(d + B_0)}, \qquad \Delta_*(t) = \frac{2 d B_0 \lvert\kappa\rvert^2}{(j + B_0)(d + B_0)}t^2 + O(t^3),
```

   *even when $`T_{ll} = 0`$ ($`B_0 = d`$) or $`B_0 = j`$ (where $`\nabla_t C_1 = 0`$); minimizing over all axes in $`\Delta_*`$ rules out explaining this slip by a pure axis rotation. More generally, on a mid-cylinder $`r = R`$ where $`U = -\sigma b`$ satisfies $`\sigma(R) = 1`$ with radial derivative $`\chi = R\partial_r\sigma \in \{0, 1, j/(j + B_0)\}`$ (corresponding respectively to uniform null speed, prescribed rigid angular velocity $`U = -(r/R) b`$ — equivalently $`U = -\omega_0(e_3 \times N)`$ on an azimuthal winding profile $`N_\varphi = m(e_3 \times N)`$ with $`\omega_0 = m/R`$ — and prescribed canonical momentum $`\Pi = -(r/R) b`$, where Legendre inversion gives $`U = -c\sqrt{(j + B_0)/(j + c^2 B_0)}\,b`$ with $`c = r/R`$, matching $`U = -b`$ only on $`r = R`$), even when $`B_0 = d`$ zeroes $`T_{rr}, T_{zz}, T_{rz}, T_{\varphi\varphi}`$, the mixed shear stresses $`T_{li} = b\cdot m_i`$ retain $`T_{lr}^2 + T_{l2}^2 = d B_0 > 0`$, and the exact initial jet obeys*

```math
R\nabla_t C_1 = \frac{(j - B_0)m_r + 2\chi(m_r\cdot b)b}{j + B_0}, \qquad W_{\mathrm{tag}} = (1 - \chi)m_r + R\nabla_t C_1 - \chi\frac{m_r\cdot b}{d + B_0}b,
```

```math
\left.\nabla_{t + V}\dot N_{\mathrm{tag}}\right|_{t = 0} = +\frac{B_0 W_{\mathrm{tag}}}{R j(d + B_0)}
```

   *which is strictly nonzero at every regular moving point ($`d, B_0 > 0`$) for $`\chi = 0`$ and $`\chi = j/(j + B_0)`$, and for $`\chi = 1`$ whenever $`B_0 \neq j`$ or $`m_r\cdot b \neq 0`$ (in particular at all hoop-free points $`B_0 = d`$, whereas at the regular moving state $`\chi = 1, B_0 = j = 1 + d, m_r \perp b`$ we have $`W_{\mathrm{tag}} = 0`$; the positive overall sign is confirmed by direct Cartesian differentiation of $`(\Pi - U)/e`$ and sealed in commit `287838524`, reducing to the formula above at $`\chi = 0`$ since $`A = -m_r/R`$).*

**Theorem 3.2 (Local Rotating Polar Flow Tori vs. Exterior Obstruction, Straight-Limit Trichotomy, Differential Work-Tag Lag, and Absence of Growing Floquet Modes):**
*Continue in unmodified $`\mathcal{L}_0`$ over the quiet vacuum ($`a = 0`$).*

1. *(Local analytic polar ring with nested work-flow tori, positive colour slip, and mandatory lateral momentum support.) Around a ring of radius $`R > 0`$ ($`x = r - R`$, $`y = z`$, $`\rho = \sqrt{x^2 + y^2}`$), consider $`N = R_3(\omega t - m\varphi)n(x, y)`$ ($`\omega \neq 0`$, $`m \in \mathbb{Z}`$) with regular north-pole axis $`n(0, 0) = e_3`$, $`n_x(0, 0) = p e_1`$, $`n_y(0, 0) = c e_2`$ ($`p, c > 0`$). For every $`(R, p, c, \omega, m)`$, the reduced analytic PDE $`g^{\mu\nu}\nabla_\mu N_\nu = 0`$ is non-characteristic in $`x`$ (leading coefficient $`1/(1 + p^2)`$ on both northern-chart components) with $`D(0) = (1 + p^2)(1 + c^2) > 0`$, so Cauchy–Kovalevskaya yields an exact local analytic solution on an open torus satisfying $`\frac{n_{\perp,xx}}{1 + p^2} + \frac{n_{\perp,yy}}{1 + c^2} + \frac{n_{\perp,x}}{R} = 0`$ on the axis. Setting $`J_0 = \sqrt{(1 + p^2)(1 + c^2)}`$, $`e_0 = J_0 - 1`$, $`\lambda = \sqrt{(1 + c^2)/(1 + p^2)}`$, and $`\mathcal{K} = e_3 \times N`$, the stationary axisymmetric work flow obeys*

```math
e = e_0 + O(\rho), \qquad (S_x, S_y) = \omega p c\left(\lambda y, -\frac{x}{\lambda}\right) + O(\rho^2), \qquad S_\varphi = \frac{m\omega}{r}\mathcal{K}^{\mathsf{T}}\Lambda\mathcal{K},
```

   *where $`\partial_x(r S_x) + \partial_y(r S_y) = 0`$ gives a stream function with a nondegenerate extremum at $`0`$. Hence all sufficiently close level surfaces are **nested invariant work-flow tori** (no work flux across their lateral boundary, so tags remain trapped on their torus for all $`t`$ in the local solution), while for $`p \neq c`$ the matrix $`\Lambda \neq I`$ gives strictly positive colour-slip speed on every small orbit and meridional return time $`T_\rho`$ with azimuthal shift $`\Delta\varphi = O(\rho^2)`$ obeys*

```math
\frac{\omega T_\rho - m\Delta\varphi}{2\pi} \longrightarrow \mathrm{sign}(\omega)\,\frac{e_0}{p c}, \qquad \frac{e_0}{p c} - 1 = \frac{(p - c)^2}{p c(J_0 + 1 + p c)}.
```

   *Nevertheless, every small invariant torus $`\Omega`$ requires nonzero lateral radial-momentum support from its surroundings by Theorem 3.1(2) with $`Z = e_r`$:*

```math
\int_{\partial\Omega} e_r\cdot T n\,dA = \int_\Omega \frac{T_{\varphi\varphi}}{r}\,d^3 x = -\left(\frac{e_0}{R} + O(\rho)\right)\lvert\Omega\rvert.
```

> [Line omitted in this extract.]
2. *(Straight-limit trichotomy, differential work-tag lag under internal shape motion, and absence of growing Floquet modes.) Consider straight smooth solutions $`N = R_3(\omega t - ks)n(x, y)`$ ($`\omega \neq 0`$) on $`\mathbb{R}^2`$ with quiet north limit, $`D > 0`$, and finite energy per unit length:*
   - *Spacelike ($`k^2 > \omega^2`$):* boosting to the static frame ($`\nu = \sqrt{k^2 - \omega^2}`$) and applying transverse dilation $`\sqrt{\lambda}`$ defines the dilated integrand $`f_{\mathrm{dil}}(\lambda) = \sqrt{A_{\mathrm{tr}}\lambda^2 + B_{\mathrm{tr}}\lambda + C_{\mathrm{tr}}} - \lambda`$ ($`A_{\mathrm{tr}} = 1 + \lvert b\rvert^2`$, $`b = \nu e_3 \times n`$, $`B_{\mathrm{tr}} = \sum_{i=x,y}(\lvert n_i\rvert^2 + \lvert n_i \times b\rvert^2)`$, $`C_{\mathrm{tr}} = \lvert n_x \times n_y\rvert^2`$, obeying $`B_{\mathrm{tr}}^2 \ge 4 A_{\mathrm{tr}} C_{\mathrm{tr}}`$), giving $`f_{\mathrm{dil}}'(1) \ge \sqrt{1 + \lvert b\rvert^2} - 1 \ge 0`$, whose vanishing by transverse stress balance forces $`n \equiv e_3`$.
   - *Timelike ($`\omega^2 > k^2`$, restricted to axisymmetric radial profiles):* for $`n = (\sin f(r)\cos m\theta, \sin f(r)\sin m\theta, \cos f(r))`$ ($`m \in \mathbb{Z}`$), boosting to $`k = 0`$ ($`\nu = \sqrt{\omega^2 - k^2}`$, $`A = m^2/r^2 - \nu^2`$, $`G = 1 + A\sin^2 f`$) yields $`f' \to 0`$ and $`Y = (\sqrt{r} f, (\sqrt{r} f)') \in L^2(dr)`$ satisfying $`\lvert Y_2' + \nu^2 Y_1\rvert \le C(r^{-2} + f^2 + f'^2)\lvert Y\rvert`$, forcing $`Y \equiv 0`$ and $`f \equiv 0`$ (general non-axisymmetric timelike profiles remain `OPEN`).
   - *Null ($`k^2 = \omega^2`$):* the same dilation virial forces conformal holomorphic transverse sections ($`\Lambda = I`$, zero colour slip), and conversely every smooth periodic holomorphic stereographic family $`W(z, u)`$ ($`u = s - t`$, $`z = x + iy`$, period $`P`$; Paper LXXXI, Package 303 `MOTIONS.md`) solves unmodified $`\mathcal{L}_0`$. Tracking any regular preimage branch $`W(Z(w, u), u) = w`$ of joint period $`P_*`$ gives $`e = d + B_0`$, $`S_s = B_0 = d\lvert Z_u\rvert^2`$, $`S_\perp = -d Z_u`$, $`\dot s = \lvert Z_u\rvert^2/(1 + \lvert Z_u\rvert^2)`$, axial advance $`L(w) = \int_0^{P_*}\lvert Z_u(w, u)\rvert^2\,du`$, return time $`T(w) = P_* + L(w)`$, and exact subharmonicity*

```math
\Delta_w L = 4\int_0^{P_*} \lvert\partial_w Z_u\rvert^2\,du \ge 0.
```

   *Hence constant $`L(w)`$ on any open set of regular colours forces $`Z(w, u) = Z_0(w) + C(u)`$ (pure rigid translation); every genuine internal shape motion (including intrinsic twist) forces strictly different work-tag speeds and unbounded longitudinal separation along an open axis without energy leakage (explicitly realized by $`W = (\lambda/z)^2 e^{-iku}`$, $`k > 0`$, where $`B_0/d = k^2 r^2/4`$, $`E_{\mathrm{len}} = 8\pi + \pi^2\lambda^2 k^2`$, $`P_s = \pi^2\lambda^2 k^2`$, and $`\int T_{ss} = \pi^2\lambda^2 k^2 - 8\pi`$, vanishing in mean tension at $`k = \sqrt{8/\pi}/\lambda`$, with Riemann–Lebesgue phase mixing on the periodic quotient of length $`P`$ without dissipation). Finally, for any smooth periodic null wave on the cylinder of period $`P`$, the conserved nonnegative functional $`\mathcal{D}_l = E - P_l - 4\pi\lvert n\rvert P`$ keeps initially small deficits small for all smooth times, and its conserved positive-semidefinite second variation rules out **any growing normalizable Floquet mode** (and likewise for real Bloch phases) among degree-preserving smooth perturbations with finite quadratic form and vanishing transverse boundary flux, since zero quadratic form requires $`h - j_0 - S_s = \frac{\lvert C_0^{1/2}\Pi + j_0 C_0^{-1/2} N_s\rvert^2}{h + j_0 + S_s}`$ (where $`C_0 = I + N_x N_x^{\mathsf{T}} + N_y N_y^{\mathsf{T}}`$ and $`j_0 = \sqrt{\det C_0}`$) to vanish to second order, forcing $`(\nabla_t + \nabla_s)\delta N = 0`$ and pure transport without growth. (Zero-mode secular drift, nonlinear width drift, and loss of regularity are not excluded.)*

---

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Package 347)

Tables 3–5 verify Theorems 3.1–3.2 against `packet_347/raw/data.json`, combined with independent pure-stdlib recomputations of all 24 `algebra` 4×4 states, the 6 fine Table 3 curved-tube finite-difference jets, the 3 fine Table 4 $`(h, 0)`$ polar-ring quadratic jets, and all 6 open-plane chiral Gauss–Legendre quadratures ($`n \in \{80, 128\}`$) in `verify_paper_xcii.py`.

**Table 3.** Curved-tube mid-radius ($`R = 3`$, $`d = B_0 = 0.5`$) initial jet discrimination across angles $`\beta \in \{0, \pi/2\}`$ and preparations $`k \in \{0, 1, 2\}`$ corresponding to $`\chi \in \{0, 1, j/(j + B_0)\}`$ (`packet_347/raw/data.json`, fine step $`h = 0.001`$; across all 24 `algebra` states and all 144 `jets` rows: signed $`S`$ / orthogonality / gap / slip-square / Legendre / $`D`$ / cone-density residuals $`\le 2.154 \times 10^{-14}`$, causal and curvature-bound violations `0`, base $`D`$ / hoop / mixed-stress / graph-acceleration residuals $`\le 5.330 \times 10^{-15}`$, tag-acceleration residual $`\le 5.694 \times 10^{-8}`$ coarse and $`\le 1.424 \times 10^{-8}`$ fine, quadratic $`\Delta_*`$ residual $`\le 5.148 \times 10^{-8}`$ coarse and $`\le 1.412 \times 10^{-8}`$ fine).

| $`\beta`$ | Prep $`k`$ | $`(\nabla_t C_1)_1`$ | Formula tag accel. | Current tag accel. | Mixed stress norm |
|---|---|---|---|---|---|
| `0` | `0` | `0.1178511302` | `0.1178511302` | `0.1178511351` | `0.5` |
| `0` | `1` | `0.2357022604` | `0.03928371007` | `0.03928370976` | `0.5` |
| `0` | `2` | `0.2062394778` | `0.0589255651` | `0.05892556571` | `0.5` |
| `1.570796327` | `0` | `0.1178511302` | `0.1178511302` | `0.1178511297` | `0.5` |
| `1.570796327` | `1` | `0.1178511302` | `0.03928371007` | `0.03928370964` | `0.5` |
| `1.570796327` | `2` | `0.1178511302` | `0.0589255651` | `0.05892556428` | `0.5` |

**Table 4.** Local polar-thread work clocks ($`R = 4`$, $`m = 3`$, $`\omega = +0.6`$, fine step $`h = 0.0005`$, `packet_347/raw/data.json`; across all 12 `laps` rows including $`\omega = -0.6`$ and coarse $`h = 0.001`$: rotation $`x, y`$ residuals $`\le 6.480 \times 10^{-7}`$ fine / $`\le 2.592 \times 10^{-6}`$ coarse, meridional turn-period residual $`\le 6.187 \times 10^{-7}`$ fine / $`\le 2.475 \times 10^{-6}`$ coarse, lateral pressure residual $`\le 7.842 \times 10^{-8}`$ fine, and azimuthal $`S_\varphi`$ residual $`\le 3.300 \times 10^{-6}`$ fine, confirming $`O(h^2)`$ convergence and strictly positive linear colour-slip slope for $`p \neq c`$).

| $`p`$ | $`c`$ | Limit turns $`e_0/(pc)`$ | Jet-measured turns | Colour slip slope at $`x = \pm h`$ |
|---|---|---|---|---|
| `1` | `1` | `1` | `1.000000187` | `7.499999355e-05` |
| `2` | `0.5` | `1.5` | `1.500000619` | `0.799999424` |
| `0.7` | `1.3` | `1.101125248` | `1.101125519` | `0.1071993473` |

**Table 5.** Open-plane chiral degree-two wave $`W = (\lambda/z)^2 e^{-iku}`$ ($`\lambda = 1`$, $`n = 128`$ Gauss–Legendre nodes, `packet_347/raw/data.json`; across $`n \in \{80, 128\}`$: energy error $`\le 6.964 \times 10^{-13}`$, momentum error $`\le 4.264 \times 10^{-13}`$, longitudinal tension error $`\le 1.963 \times 10^{-13}`$, $`\det`$ / $`\dot N_{\mathrm{tag}}`$ / travel-ratio residuals $`\le 1.333 \times 10^{-13}`$, and two-grid discrepancy $`\le 5.969 \times 10^{-13}`$; zero mean tension attained at $`k = \sqrt{8/\pi} = 1.595769122\ldots`$).

| $`k`$ | Energy per length $`E_{\mathrm{len}}`$ | Momentum per length $`P_s`$ | Mean tension $`\int T_{ss}`$ |
|---|---|---|---|
| `0.8` | `31.44928805` | `6.316546817` | `-18.81619441` |
| `1.595769122` | `50.26548246` | `25.13274123` | `1.343e-14` |
| `2` | `64.61115883` | `39.4784176` | `14.34567638` |

---

<a id="p275"></a>
[Source 275](../studies/LXXIV.md#p275) · [Contents](#main)

## 3. Helical Transverse Width Selection, Degree-2 Fusion Advantage, and Free-Closure Radial-Stress Obstruction (Package 275)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Helical Transverse Energy, Scale Obstructions, Small-Twist Compactness, and Degree-2 Width Selection):**
*Consider static helical fields on the open transverse plane $`\mathbb{R}^2`$ with vacuum limit $`m_\infty = -e_3`$ and constant spatial twist $`N(x, y, z, t) = R_3(kz - \omega t) m(x, y)`$ in the spacelike regime $`\kappa^2 = k^2 - \omega^2 > 0`$ (rest frame $`\omega = 0`$, $`\lvert k\rvert = \kappa > 0`$, no axial symmetry assumed on $`m`$). Write $`J = m \cdot (m_x \times m_y)`$, $`T_{\mathrm{gr}} = \lvert\nabla m\rvert^2`$, $`b_{\mathrm{eq}} = 1 - m_3^2`$, $`Z_{\mathrm{tw}} = b_{\mathrm{eq}} + \lvert\nabla m_3\rvert^2`$, $`D_0 = 1 + T_{\mathrm{gr}} + J^2`$, $`D = D_0 + \kappa^2 Z_{\mathrm{tw}}`$, and*

```math
W_\kappa(m) = \int_{\mathbb{R}^2} \bigl[l_\alpha(\sqrt{D} - 1) + \beta(D - 1)\bigr]\,dx\,dy, \qquad I_n(\kappa) = \inf_{\deg m = n} W_\kappa(m) \qquad (n \in \mathbb{Z}_{>0}),
```

*(reflection gives $`-n`$). Then:*

1. *(Preimage geometry, budgets, and degenerate limits.) A regular colour preimage sheet is timelike iff $`dN\,\eta^{-1} dN^{\mathsf{T}} > 0`$ at rank $`2`$, giving $`D\lvert_{\mathrm{sheet}} = (1 + \sigma_1^2)(1 + \sigma_2^2)`$ (weaker condition $`D > 0`$ alone does not guarantee timelikeness, nor does a single regular colour sheet determine $`\sigma_1, \sigma_2`$ or tube width). In the rest frame ($`\mathbf{Q} = \mathbf{P} = 0`$), $`\int j_z^{(3)} = -\mathrm{sgn}(k)\,\partial_\kappa W_\kappa`$ and $`-\int T_{zz} = W_\kappa - \kappa\,\partial_\kappa W_\kappa`$ (derivatives at fixed $`m`$). Since $`D_0 \ge (1 + \lvert J\rvert)^2`$ and $`T_{\mathrm{gr}} \ge 2\lvert J\rvert`$, one has $`W_\kappa - 4\pi n \ge \beta\int(T_{\mathrm{gr}} - 2J + J^2 + \kappa^2 Z_{\mathrm{tw}})`$. At $`\kappa = 0`$, $`I_n(0) = 4\pi n`$ (unattained at $`\beta > 0`$; free conformal scale at $`\beta = 0`$). At $`\beta = 0, \kappa > 0`$, the dilation derivative is $`\ge \sqrt{1 + \kappa^2 b_{\mathrm{eq}}} - 1 > 0`$ on nontrivial maps (excluding dilation-admissible equilibria) while $`I_n(\kappa) = 4\pi n`$ by shrinking compact $`J \ge 0`$ maps. At $`\beta > 0, \kappa > 0`$, the Cauchy bound $`\sqrt{Y_{\mathrm{sq}} U_{\mathrm{eq}}} \ge \int\lvert J\rvert\sqrt{b_{\mathrm{eq}}} \ge n\int_{S^2}\sin f\,d\Omega = \pi^2 n`$ ($`U_{\mathrm{eq}} = \int b_{\mathrm{eq}}`$, $`Y_{\mathrm{sq}} = \int J^2`$) separates both $`U_{\mathrm{eq}}`$ and $`Y_{\mathrm{sq}}`$ above and away from zero on bounded budgets.*
2. *(Small-twist compactness, degree-1 divergence, and degree-2 width selection.) Fix any $`\beta \in (0, 1/2)`$ and let $`\kappa \downarrow 0`$. Setting $`\epsilon_{\mathrm{tw}} = \kappa/\sqrt{2\beta}`$ and $`y = \sqrt{\epsilon_{\mathrm{tw}}}\,x`$, redefine $`T_{\mathrm{gr}}, J, U_{\mathrm{eq}}, Y_{\mathrm{sq}}`$ and gradients with respect to $`y`$ (with $`G_{\mathrm{lat}} = \lvert\nabla_y m_3\rvert^2`$), so that $`D_0 = 1 + \epsilon_{\mathrm{tw}} T_{\mathrm{gr}} + \epsilon_{\mathrm{tw}}^2 J^2`$ and $`D = D_0 + \kappa^2(b_{\mathrm{eq}} + \epsilon_{\mathrm{tw}} G_{\mathrm{lat}})`$. This yields the exact identity*

```math
\frac{W_\kappa(m) - 4\pi n}{\beta\,\epsilon_{\mathrm{tw}}} = \underbrace{\frac{l_\alpha}{\beta\,\epsilon_{\mathrm{tw}}^2}\int\bigl(\sqrt{D_0} - 1 - \epsilon_{\mathrm{tw}} J\bigr) + \frac{1}{\epsilon_{\mathrm{tw}}}\int(T_{\mathrm{gr}} - 2 J)}_{\mathcal{R} \ge 0} + Y_{\mathrm{sq}} + \int a_\epsilon\bigl(b_{\mathrm{eq}} + \epsilon_{\mathrm{tw}} G_{\mathrm{lat}}\bigr), \qquad a_\epsilon = 2\beta + \frac{2 l_\alpha}{\sqrt{D} + \sqrt{D_0}} \in [2\beta, 1].
```

   *On any sequence with $`W_\kappa - 4\pi n = O(\kappa)`$, $`U_{\mathrm{eq}}`$ and $`Y_{\mathrm{sq}}`$ remain bounded, $`\int(T_{\mathrm{gr}} - 2J) \to 0`$, and $`\int b_{\mathrm{eq}} J = 8\pi n/3`$ forces a uniform lower bound on $`\int b_{\mathrm{eq}}^2`$, which by 2D tile interpolation yields after translation a nontrivial local $`L^2`$ limit satisfying $`\Delta m = -2 m_{y_1} \times m_{y_2}`$ in distributions (by divergence-form weak continuity of minors) and hence a smooth rational holomorphic map $`w(z)`$ of degree $`1 \le d \le n`$ with pole of order $`\ge 2`$ at $`\infty`$ (forced by $`U_{\mathrm{eq}} < \infty`$). This immediately rules out $`n = 1`$, proving*

```math
I_2(\kappa) = 8\pi + 4\pi^2\sqrt{\beta}\,\kappa + o(\kappa), \qquad \frac{I_1(\kappa) - 4\pi}{\kappa} \longrightarrow +\infty \qquad (\kappa \downarrow 0),
```

   *(while $`I_1(\kappa) \to 4\pi`$ with $`I_1 - 4\pi = O(\kappa\lvert\log\kappa\rvert)`$ via cut-off conformal trials). For $`n = 2`$, every limit has full degree $`2`$ and reduces up to translation, scaling, and pole inversion to $`w = z^2 + c`$ (explicitly allowing two-centre splitting!), where $`Y_c = 8\int \lvert w - c\rvert g^2\,d^2w`$ and $`U_c = \frac{1}{2}\int \lvert w\rvert^2 g\lvert w - c\rvert^{-1}\,d^2w`$ ($`g = 4/(1 + r^2)^2`$). Since the circular mean of $`\log\lvert w - c\rvert`$ equals $`\log\max(r, \lvert c\rvert)`$, Jensen's inequality gives $`Y_c/Y_0 \ge \mathbb{E}_1 M`$ and $`U_c/U_0 \ge \mathbb{E}_2 M^{-1}`$ ($`M(r) = \max(1, \lvert c\rvert/r)`$, probability densities proportional to $`r^2 g^2 dr`$ and $`r^2 g\,dr`$). Because both $`g`$ and $`M`$ are decreasing, positive covariance gives $`\mathbb{E}_1 M \ge \mathbb{E}_2 M`$ and Cauchy yields $`(Y_c/Y_0)(U_c/U_0) \ge (\mathbb{E}_2 M)(\mathbb{E}_2 M^{-1}) \ge 1`$, strictly $`> 1`$ whenever $`c \neq 0`$. At $`c = 0`$, $`Y_0 = 8\pi^2`$, $`U_0 = \pi^2`$, unique optimal rescaled scale $`s_* = 8^{1/4}`$, selecting on every sequence with cost $`W_\kappa = I_2(\kappa) + o(\kappa)`$ the physical profile $`w = ((x_1 + i x_2)/L)^2`$ with equator radius*

```math
L = \frac{2\beta^{1/4}}{\sqrt{\kappa}}, \qquad \frac{\sqrt{U_{\mathrm{phys}}}}{\pi} \sim L, \qquad \partial_\kappa W_\kappa \longrightarrow 4\pi^2\sqrt{\beta}, \qquad -\int T_{zz} = 8\pi + o(\kappa),
```

   *and strict fusion advantage $`I_2(\kappa) < 2 I_1(\kappa)`$ at sufficiently small common $`\kappa`$ (comparing one degree-2 helical plane against two independent degree-1 helical planes at the same $`\kappa`$, without assuming a mechanism maintaining equal $`k`$ during decay, and without claiming existence of a smooth finite $`\kappa`$ minimizer).*

**Theorem 3.2 (Free-Closure Radial-Stress Obstruction and Asymptotically Exact Degree-2 Ring Closure):**
*Consider smooth finite-energy rest configurations ($`\Pi = 0`$) in open $`\mathbb{R}^3`$:*

1. *(Curved-tube kinematics and compactly supported radial-stress bound.) Along a smooth injective tube $`x = \gamma(s) + u_i e_i`$ ($`h_{\mathrm{t}} = 1 - K\cdot u > 0`$), the longitudinal derivative in the orthonormal frame is $`V_{\mathrm{ax}} = h_{\mathrm{t}}^{-1}(\partial_s - \tau\partial_\theta) N`$ (showing geometric torsion $`\tau`$ combines gauge-covariantly with phase rate $`\chi' - n\tau`$). For any smooth rest map constant outside the torus $`A = \{(\rho - R)^2 + z^2 \le a^2\}`$ ($`a < R`$, arbitrary $`\varphi`$-dependence) having meridional degree $`n \neq 0`$ on every disk, concavity of $`F_\alpha`$ gives $`0 \le X_{\mathrm{ax}} F'_\alpha(D) \le w - w_0`$ and hence*

```math
16\pi^2\lvert n\rvert - \frac{E}{R - a} \le E_R = -\int T_{\hat\varphi\hat\varphi}\,d\xi\,dz\,d\varphi = -\left.\frac{d}{dt}\int e_\rho \cdot S\,d^3x\right|_0 \le \frac{E}{R - a}.
```

2. *(General-tail radial-stress obstruction without symmetry or compact support.) For **any** smooth finite-energy rest map on $`\mathbb{R}^3`$ (arbitrary exterior tail, no axial symmetry, no $`H_{\mathrm{hopf}}`$ assumption), let $`A = \{d \le a\}`$, $`E_{\mathrm{out}} = \int_{A^c} w\,d^3x`$, and measure the actual unsigned meridional area $`\mathcal{A} = \int_A \lvert N \cdot (N_\rho \times N_z)\rvert\,d\rho\,dz\,d\varphi`$. Testing spatial momentum conservation with the Lipschitz vector field $`Y_{\mathrm{rad}} = (x, y, 0)/\max(\rho, R - a)`$ (using $`\lvert T_{vv}\rvert \le w`$ in every unit direction and $`T_{\hat\varphi\hat\varphi} \le w - 2 w_0`$ on $`A`$) yields*

```math
\left.\frac{d}{dt}\int Y_{\mathrm{rad}} \cdot S\,d^3x\right|_0 = \int \nabla Y_{\mathrm{rad}} : T\,d^3x \le \frac{E + E_{\mathrm{out}}}{R - a} - 2\mathcal{A}.
```

   *For any smooth static equilibrium, the left-hand side vanishes; hence any static ring with $`\mathcal{A} \ge 16\pi^2 - o(1)`$, $`a = o(R)`$, and $`E_{\mathrm{out}} = o(R)`$ requires at least double the transverse topological energy per unit length, $`E \ge (32\pi^2 - o(1)) R`$ (whereas thick tori, heavy exterior tails, or moving rings remain outside this obstruction). (The spatial stress inequality $`\int \nabla Y_{\mathrm{rad}} : T\,d^3x \le (E + E_{\mathrm{out}})/(R - a) - 2\mathcal{A}`$ holds unconditionally on the rest slice as a spatial conservation test, while equating it to the global momentum derivative $`\left.\frac{d}{dt}\int Y_{\mathrm{rad}}\cdot S\,d^3x\right|_0`$ requires regular evolution with flux control or the limit of cut-off momentum tests.)*
3. *(Asymptotically exact degree-2 helical ring closure.) On circular helical maps $`N = R_3(m\varphi) u(\xi, z)`$ supported in the thin torus $`d \le a`$ with $`a/R \to 0`$, fixed $`m \in \mathbb{Z}\setminus\{0\}`$, fixed $`\beta \in (0, 1/2)`$, meridional degree $`+2`$ (hence $`H_{\mathrm{hopf}} = 2m`$ in orientation $`(x, y, z)`$), barycentric radius $`R = \int\rho w_0/\int w_0`$ (enforcing $`\int\xi w_0 = 0`$), and $`\kappa = \lvert m\rvert/R`$, concavity of $`F_\alpha`$ proves the exact lower bound*

```math
\liminf_{R\to\infty}\bigl(E - 16\pi^2 R\bigr) \ge 8\pi^3\sqrt{\beta}\,\lvert m\rvert,
```

   *attained asymptotically with equality by smooth spliced trials ($`L = 2\beta^{1/4}/\sqrt{\kappa}`$, $`h_* = \frac{3}{4} R^{0.85}`$, $`\pi - f = 2\arctan[(L/d)^2\chi(d/h_*)]`$ on $`[h_*, 2h_*]`$, $`\psi = 2\theta + m\varphi`$), which carry limiting meridional axial current $`-\mathrm{sgn}(m) 4\pi^2\sqrt{\beta}`$ (reversing under $`m \mapsto -m`$ at identical energy, radial force, and zero $`\mathbf{Q}, \mathbf{P}`$) and opposing radial stress integral $`E_R = -\left.\frac{d}{dt}\int e_\rho \cdot S\,d^3x\right|_0 \to +16\pi^2 > 0`$ (so the global radial momentum derivative is $`-E_R \to -16\pi^2 < 0`$). Thus the transverse fusion bonus is compatible with initial inward radial acceleration at $`t = 0`$ (without claiming subsequent nonlinear evolution or later collapse).*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 275)

*Table 4. Split-centre degree-2 rational family $`w = z^2 + c`$ (`packet_275/raw/shapes.json`, `8` rows, `N = 48, 96`). At $`c = 0`$, $`U_0 = \pi^2`$, $`Y_0 = 8\pi^2`$, $`P_{\mathrm{sh}} = Y_{\mathrm{sq}} U_{\mathrm{eq}}/(8\pi^4) = 1`$, and $`s_* = 8^{1/4}`$ hold to relative error $`\le 2.221 \times 10^{-15}`$; `N = 48` vs `96` max true relative diff is $`\le 8.243 \times 10^{-8}`$; every split centre $`c > 0`$ satisfies $`P_{\mathrm{sh}} \ge 1.3376 > 1`$, while $`U_{\mathrm{eq}}(c = 2) < U_{\mathrm{eq}}(0)`$ confirms that $`U_{\mathrm{eq}}`$ alone cannot select $`c = 0`$.*

| $`N`$ | $`c`$ | $`\int J`$ | $`U_{\mathrm{eq}}`$ | $`Y_{\mathrm{sq}}`$ | $`P_{\mathrm{sh}} = Y_{\mathrm{sq}} U_{\mathrm{eq}}/(8\pi^4)`$ | Optimal Scale $`s_*`$ |
|---|---|---|---|---|---|---|
| `48` | `0` | `25.132741229` | `9.8696044011` | `78.956835209` | `1` | `1.6817928305` |
| `48` | `0.5` | `25.132741229` | `10.285520957` | `101.34947304` | `1.3376987171` | `1.771735146` |
| `48` | `1` | `25.132741229` | `10.474120845` | `152.16411419` | `2.045221477` | `1.9523094905` |
| `48` | `2` | `25.132741201` | `9.3736900352` | `276.73860645` | `3.3288242017` | `2.3309866719` |
| `96` | `0` | `25.132741229` | `9.8696044011` | `78.956835209` | `1` | `1.6817928305` |
| `96` | `0.5` | `25.132741229` | `10.285520957` | `101.34947304` | `1.3376987171` | `1.771735146` |
| `96` | `1` | `25.132741229` | `10.474120845` | `152.16411419` | `2.045221477` | `1.9523094905` |
| `96` | `2` | `25.132741229` | `9.3736900323` | `276.73862926` | `3.3288244751` | `2.3309867201` |

*Table 5. Degree-1 cutoff axial versus lateral rotational inertia at $`\alpha = 0.003095`$ (`packet_275/raw/inertia.json`, `6` rows, `N = 48, 96`). Grid discrepancy (`N = 48` vs `96`) satisfies $`\le 1.063 \times 10^{-15}`$ and matches the closed-form analytical integral to true relative error $`\le 4.072 \times 10^{-15}`$, confirming the factor-of-two ratio between full axial inertia and half-axial coefficient $`I_{\mathrm{ax}}/2`$ as cutoff radius $`b_{\mathrm{cut}}`$ grows.*

| $`N`$ | $`\alpha`$ | $`b_{\mathrm{cut}}`$ | Axial Inertia | Lateral Inertia | $`I_{\mathrm{ax}}/2`$ |
|---|---|---|---|---|---|
| `48` | `0.003095` | `2` | `10.217875025` | `7.5192789432` | `5.1089375126` |
| `48` | `0.003095` | `4` | `23.827060751` | `38.424711895` | `11.913530376` |
| `48` | `0.003095` | `8` | `40.135357667` | `181.07036895` | `20.067678834` |
| `96` | `0.003095` | `2` | `10.217875025` | `7.5192789432` | `5.1089375126` |
| `96` | `0.003095` | `4` | `23.827060751` | `38.424711895` | `11.913530376` |
| `96` | `0.003095` | `8` | `40.135357667` | `181.07036895` | `20.067678834` |

*Table 6. Straight degree-2 helical tube (`k = +1/R`) and smoothly spliced closed ring (`m = ±1`, $`H_{\mathrm{hopf}} = 2m`$) quadratures (`packet_275/raw/tests.json`, all `36` rows across `N = 48, 96`, $`\alpha \in \{0.04, 0.003095\}`$, $`R \in \{64, 256, 1024\}`$). Scaled excess $`C_{\mathrm{tw}} = R(W - 8\pi)/(4\pi^2\sqrt{\beta}) \to 1`$ as $`R \to \infty`$, longitudinal tension $`\mathcal{T}`$ (or ring radial derivative $`E_R/(2\pi)`$) approaches $`8\pi \approx 25.132741229 > 0`$, `N = 48` vs `96` max true relative diff is $`\le 6.240 \times 10^{-10}`$ across all quadrature integrals, and $`m = +1`$ vs $`m = -1`$ satisfies exact current antisymmetry and energy/tension equality to FP64 precision (`0` discrepancy).*

| $`N`$ | $`\alpha`$ | $`R`$ | Support (`m`) | $`L`$ | $`\int J`$ | $`W`$ / length | $`C_{\mathrm{tw}}`$ | Axial Current $`j_3`$ | Tension $`\mathcal{T}`$ | $`\min D`$ |
|---|---|---|---|---|---|---|---|---|---|---|
| `48` | `0.04` | `64` | `straight` | `7.0190614024` | `25.132741229` | `25.251604033` | `1.0012628222` | `-7.6166102775` | `25.132594497` | `1.0000000005` |
| `48` | `0.04` | `64` | `1` | `7.0190614024` | `25.132741229` | `25.285643491` | `1.2880004948` | `-7.4193442889` | `25.166667016` | `1` |
| `48` | `0.04` | `64` | `-1` | `7.0190614024` | `25.132741229` | `25.285643491` | `1.2880004948` | `7.4193442889` | `25.166667016` | `1` |
| `48` | `0.04` | `256` | `straight` | `14.038122805` | `25.132741229` | `25.162428895` | `1.000318185` | `-7.6024466747` | `25.132731837` | `1.0000000001` |
| `48` | `0.04` | `256` | `1` | `14.038122805` | `25.132741229` | `25.167377639` | `1.1670648473` | `-7.5174733329` | `25.137779423` | `1` |
| `48` | `0.04` | `256` | `-1` | `14.038122805` | `25.132741229` | `25.167377639` | `1.1670648473` | `7.5174733329` | `25.137779423` | `1` |
| `48` | `0.04` | `1024` | `straight` | `28.07624561` | `25.132741229` | `25.140161376` | `1.000079709` | `-7.5988353731` | `25.132740638` | `1` |
| `48` | `0.04` | `1024` | `1` | `28.07624561` | `25.132741229` | `25.140878207` | `1.0966934357` | `-7.5625986008` | `25.133475316` | `1` |
| `48` | `0.04` | `1024` | `-1` | `28.07624561` | `25.132741229` | `25.140878207` | `1.0966934357` | `7.5625986008` | `25.133475316` | `1` |
| `48` | `0.003095` | `64` | `straight` | `3.768036897` | `25.132741229` | `25.166964712` | `1.0003549422` | `-2.1910238456` | `25.132729965` | `1.0000000009` |
| `48` | `0.003095` | `64` | `1` | `3.768036897` | `25.132741229` | `25.169842376` | `1.084469271` | `-2.180666169` | `25.135420264` | `1` |
| `48` | `0.003095` | `64` | `-1` | `3.768036897` | `25.132741229` | `25.169842376` | `1.084469271` | `2.180666169` | `25.135420264` | `1` |
| `48` | `0.003095` | `256` | `straight` | `7.536073794` | `25.132741229` | `25.141294843` | `1.0000910421` | `-2.1899205042` | `25.132740466` | `1.0000000002` |
| `48` | `0.003095` | `256` | `1` | `7.536073794` | `25.132741229` | `25.141708851` | `1.048497063` | `-2.1843677139` | `25.133150904` | `1` |
| `48` | `0.003095` | `256` | `-1` | `7.536073794` | `25.132741229` | `25.141708851` | `1.048497063` | `2.1843677139` | `25.133150904` | `1` |
| `48` | `0.003095` | `1024` | `straight` | `15.072147588` | `25.132741229` | `25.134879487` | `1.0000229283` | `-2.1896259377` | `25.13274118` | `1` |
| `48` | `0.003095` | `1024` | `1` | `15.072147588` | `25.132741229` | `25.134939205` | `1.027952135` | `-2.1869922712` | `25.132801646` | `1` |
| `48` | `0.003095` | `1024` | `-1` | `15.072147588` | `25.132741229` | `25.134939205` | `1.027952135` | `2.1869922712` | `25.132801646` | `1` |
| `96` | `0.04` | `64` | `straight` | `7.0190614024` | `25.132741229` | `25.251604033` | `1.0012628222` | `-7.6166102775` | `25.132594497` | `1` |
| `96` | `0.04` | `64` | `1` | `7.0190614024` | `25.132741229` | `25.285643491` | `1.2880004948` | `-7.4193442889` | `25.166667016` | `1` |
| `96` | `0.04` | `64` | `-1` | `7.0190614024` | `25.132741229` | `25.285643491` | `1.2880004948` | `7.4193442889` | `25.166667016` | `1` |
| `96` | `0.04` | `256` | `straight` | `14.038122805` | `25.132741229` | `25.162428895` | `1.000318185` | `-7.6024466747` | `25.132731837` | `1` |
| `96` | `0.04` | `256` | `1` | `14.038122805` | `25.132741229` | `25.167377639` | `1.1670648473` | `-7.5174733329` | `25.137779423` | `1` |
| `96` | `0.04` | `256` | `-1` | `14.038122805` | `25.132741229` | `25.167377639` | `1.1670648473` | `7.5174733329` | `25.137779423` | `1` |
| `96` | `0.04` | `1024` | `straight` | `28.07624561` | `25.132741229` | `25.140161376` | `1.000079709` | `-7.5988353731` | `25.132740638` | `1` |
| `96` | `0.04` | `1024` | `1` | `28.07624561` | `25.132741229` | `25.140878207` | `1.0966934357` | `-7.5625986008` | `25.133475316` | `1` |
| `96` | `0.04` | `1024` | `-1` | `28.07624561` | `25.132741229` | `25.140878207` | `1.0966934357` | `7.5625986008` | `25.133475316` | `1` |
| `96` | `0.003095` | `64` | `straight` | `3.768036897` | `25.132741229` | `25.166964712` | `1.0003549422` | `-2.1910238456` | `25.132729965` | `1` |
| `96` | `0.003095` | `64` | `1` | `3.768036897` | `25.132741229` | `25.169842376` | `1.084469271` | `-2.180666169` | `25.135420264` | `1` |
| `96` | `0.003095` | `64` | `-1` | `3.768036897` | `25.132741229` | `25.169842376` | `1.084469271` | `2.180666169` | `25.135420264` | `1` |
| `96` | `0.003095` | `256` | `straight` | `7.536073794` | `25.132741229` | `25.141294843` | `1.0000910421` | `-2.1899205042` | `25.132740466` | `1` |
| `96` | `0.003095` | `256` | `1` | `7.536073794` | `25.132741229` | `25.141708851` | `1.048497063` | `-2.1843677139` | `25.133150904` | `1` |
| `96` | `0.003095` | `256` | `-1` | `7.536073794` | `25.132741229` | `25.141708851` | `1.048497063` | `2.1843677139` | `25.133150904` | `1` |
| `96` | `0.003095` | `1024` | `straight` | `15.072147588` | `25.132741229` | `25.134879487` | `1.0000229283` | `-2.1896259377` | `25.13274118` | `1` |
| `96` | `0.003095` | `1024` | `1` | `15.072147588` | `25.132741229` | `25.134939205` | `1.0279521343` | `-2.1869922712` | `25.132801646` | `1` |
| `96` | `0.003095` | `1024` | `-1` | `15.072147588` | `25.132741229` | `25.134939205` | `1.0279521343` | `2.1869922712` | `25.132801646` | `1` |

---

<a id="p276"></a>
[Source 276](../studies/LXXIV.md#p276) · [Contents](#main)

## 4. Helical Bend-Response Descent Criterion, Axis-Invariant Dispersion Splitting, and Pointwise Colour-Fibre Pinning Failure (Package 276)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Exact Helical-Bend Second Variation, Tensionless Angular-Momentum Flux Descent Criterion, and Large-Ring Instability):**
*Let $`N(x, z) = R_3(kz) m(x)`$ be a smooth localized static helical field at rest ($`\Pi = 0`$, $`m_\infty = -e_3`$, open axis or period $`L_z`$ with $`p L_z, k L_z \in 2\pi\mathbb{Z}`$, rapid spatial decay justifying integration by parts). In co-rotated tangent coordinates write $`K = e_3 \times m`$, $`W_{\mathrm{tw}} = k K`$, $`m_i = \partial_i m`$, $`C = I + \sum_{i=1,2} m_i m_i^{\mathsf{T}} + W_{\mathrm{tw}} W_{\mathrm{tw}}^{\mathsf{T}}`$, $`M = 2 F'_\alpha(D)\,\mathrm{adj}(C)`$, $`C_z = \partial_{W_{\mathrm{tw}}}^2 w`$, and define the per-unit-length integrals*

```math
E = \int w, \qquad B_0 = \int W_{\mathrm{tw}} \cdot M W_{\mathrm{tw}}, \qquad \mathcal{T} = E - B_0 = -\int T_{zz}, \qquad V_{\mathrm{tr}} = \frac{1}{2}\int (T_{11} + T_{22}),
```

```math
A = \int (x_1 T_{2z} - x_2 T_{1z}), \qquad (D_m, D_s) = \frac{1}{2}\int r^2 \bigl(W_{\mathrm{tw}} \cdot M W_{\mathrm{tw}},\, W_{\mathrm{tw}} \cdot C_z W_{\mathrm{tw}}\bigr),
```

*where $`T_{iz} = m_i \cdot M W_{\mathrm{tw}}`$ and $`W_{\mathrm{tw}} \cdot C_z W_{\mathrm{tw}} = 2 g(F'_\alpha + 2 g F''_\alpha) \ge 0`$ ($`g = D - D_\perp`$). For axisymmetric profiles $`m(r, \theta) = R_3(n\theta) m(r, 0)`$, $`A = n k \int K \cdot M K = -n\int j_z^{(3)} \neq 0`$ whenever $`n k \neq 0`$ (reversing with $`k \mapsto -k`$), while $`\mathbf{Q} = \mathbf{P} = 0`$. Then:*

1. *(Exact helical-bend identities — valid without assuming stationarity.) Along the tilted helical displacement family $`N_X(x, z) = R_3(kz + k y \cdot X') m(y)`$ with $`y = x - X(z)`$, $`X(z) = (\cos p z, \sigma\sin p z)`$ ($`p > 0`$, $`\sigma = \pm 1`$), whose tangent variation is $`u = -m_i X_i + x_i W_{\mathrm{tw}} X'_i`$, the length-averaged second derivative of energy and kinetic norm equal exactly*

```math
\mathfrak{h}_\sigma(p) = (\mathcal{T} + V_{\mathrm{tr}}) p^2 + \sigma A p^3 + D_s p^4, \qquad \mathfrak{m}_\sigma(p) = E + V_{\mathrm{tr}} + \sigma A p + D_m p^2.
```

   *By contrast, the un-tilted pure shift $`R_3(kz) m(x - X)`$ produces strictly positive $`\mathfrak{h}^{\mathrm{shift}} = \frac{1}{2} p^2\int\sum_i m_i \cdot C_z m_i > 0`$, missing both the odd cubic term and any negative-energy bend.*
2. *(Unconditional descent criterion on open-plane static equilibria without spectral gap.) On any true open-plane static helical equilibrium, stress conservation $`\partial_i T_{ia} = 0`$ enforces $`V_{\mathrm{tr}} = 0`$, $`\int T_{iz} = 0`$, and origin-invariance of $`A`$. Consequently:*
   - *if $`\mathcal{T} = 0`$ and $`A \neq 0`$, then $`\sigma = -\mathrm{sgn}(A)`$ gives $`\mathfrak{h}_\sigma(p) < 0`$ for **every** sufficiently small $`p > 0`$ (with no spectral-gap hypothesis);*
   - *if $`\mathcal{T} > 0`$, the discriminant condition $`A^2 > 4\mathcal{T} D_s`$ suffices for strict descent at every admissible $`p`$ strictly between the two positive roots of $`\mathcal{T} - \lvert A\rvert p + D_s p^2 = 0`$;*
   - *if $`\mathcal{T} < 0`$, both $`\sigma = \pm 1`$ descend for sufficiently small $`p > 0`$.*
   *Transverse cutoff plus multi-period $`z`$-localization constructs compactly supported negative-energy variations (preserving $`\mathbf{Q} = \mathbf{P} = 0`$), implying negative spectrum and linear instability under positive kinetic metric $`M`$ (without determining the late-time nonlinear end-state).*
3. *(Consequence for large thin static rings.) If a sequence of true static rings converges in $`C^1`$ on compact neighbourhoods of a local segment to a straight equilibrium admitting a negative helical-bend test (for example, large $`R`$ axisymmetric rings with uniformly integrable meridional stress tails, where half-space azimuthal stress balance forces $`\mathcal{T} = 0`$ in the limit), then sufficiently large rings in the sequence cannot be local energy minimizers.*

**Theorem 4.2 (Relaxed Dispersion Splitting, Axis-Choice Invariance, Failure of Pointwise Colour-Fibre Pinning, and Constant-Curvature Ill-Posedness):**
*Under the setting of Theorem 4.1:*

1. *(Relaxed fourth-order dispersion and axis-choice invariance.) On an exact axisymmetric static straight equilibrium ($`V_{\mathrm{tr}} = 0`$), linearizing gives $`M u_{tt} + (H_0 + B\partial_z - C_z\partial_z^2) u = 0`$ ($`B^* = -B`$, $`H_0 U_i = 0`$, $`H_0 V_i = -B U_i`$). **Assuming the explicit spectral hypotheses** that within the equivariant $`m = \pm 1`$ transverse-vector sector $`\ker H_0`$ is exhausted by the translation pair $`U_i = -m_i`$ with a positive spectral gap on $`U^\perp`$, regular $`p`$-perturbation, and finite moments, Schur-complement elimination of internal modes enters only at $`O(p^4)`$ via $`-p^2 H_0^+ R_\sigma`$ ($`R_\sigma = (C_z U - B V - c^2 M U) e_\sigma`$, $`e_\sigma = (1, -i\sigma)^{\mathsf{T}}/\sqrt{2}`$), giving*

```math
\omega_\sigma^2 = c^2 p^2 + \sigma a p^3 + b_\sigma p^4 + o(p^4), \qquad c^2 = \frac{\mathcal{T}}{E}, \qquad a = \frac{A(1 - c^2)}{E} = \frac{A B_0}{E^2}, \qquad b_\sigma = \frac{D_s - c^2 D_m - a A - \langle R_\sigma, H_0^+ R_\sigma\rangle}{E}.
```

   *On any stable interval ($`c^2 > 0`$), the opposite-handedness frequency-squared splitting $`\omega_+^2 - \omega_-^2 = (2 A B_0/E^2) p^3 + O(p^4)`$ reverses sign with $`k \mapsto -k`$ and is **strictly invariant** under every first-order axis redefinition $`X = (1 + D\partial_z + \cdots)\widetilde{X}`$ (since the induced shifts $`\mathcal{T} i(D - D^{\mathsf{T}})`$ and $`E i(D - D^{\mathsf{T}})`$ cancel with weight $`c^2`$), whereas tracking an individual regular colour line shifts already at first order in slope via $`\delta x_* = X - (d_\perp m)^{-1} W_{\mathrm{tw}}(x_* \cdot X')`$, and positive bare $`D_s`$ does not guarantee $`b_\sigma > 0`$.*
2. *(Failure of pointwise colour-fibre pinning in $`H^1`$.) Around any smooth regular colour line $`x_*(z)`$ with bounded $`x_*'(z)`$ on a finite cylinder, multiplying any smooth tangent variation by the cubic-logarithmic ramp $`\chi(r) = 3 t^2 - 2 t^3`$ ($`t = 1 + \log(r/R_0)/b_{\mathrm{log}}`$ on $`[R_0 e^{-b_{\mathrm{log}}}, R_0]`$, $`0`$ inside, $`1`$ outside) satisfies*

```math
\int \lvert\nabla_\perp \chi\rvert^2\,d^2x = \frac{12\pi}{5 b_{\mathrm{log}}}, \qquad \lvert\chi_z\rvert \le \lvert x_*'\rvert\,\lvert\nabla_\perp\chi\rvert,
```

   *and converges to the original variation in $`H^1`$ as $`b_{\mathrm{log}} \to \infty`$ (and simultaneously for any finite set of regular colour lines, keeping the map strictly unchanged near them at fixed $`b_{\mathrm{log}}`$ and sufficiently small amplitude, though not uniformly at fixed finite amplitude). Hence pointwise colour-fibre pinning does not eliminate translations from the quadratic-form closure (unlike a finite-radius fixed disk boundary or integral centroid constraint).*
3. *(Ill-posedness of free constant-curvature bending when $`\mathcal{T} \neq 0`$.) For local constant-curvature energy $`\mathcal{E}(K_{\mathrm{c}}) = \int (1 + K_{\mathrm{c}} x_1)[F_\alpha(D_\perp + g/(1 + K_{\mathrm{c}} x_1)^2) - F_\alpha(1)]`$, the linear functional $`L = \int x_1(w - W_{\mathrm{tw}}\cdot M W_{\mathrm{tw}})`$ transforms under translation as $`L'[U_1] = \mathcal{T}`$. Whenever $`\mathcal{T} \neq 0`$, the coupled quadratic functional $`D_s + 2 L'[u] + \langle u, H_0 u\rangle`$ satisfies $`\inf = -\infty`$ even under pointwise colour pinning — reflecting incompatibility of the unconstrained constant-curvature problem (translating along the normal alters length cost), not infinite negative field stiffness (fixing the tension-density centroid restores $`L' = 0`$ and leaves $`D_s`$ when $`H_0 \ge 0`$, whereas fixing only the energy centroid leaves the $`W_{\mathrm{tw}}\cdot M W_{\mathrm{tw}}`$ moment).*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 276)

*Table 7. Open-plane degree-`+1` radial helical ODE continuation at $`\alpha = 0.003095`$ (`packet_276/raw/level0.json`, `level1.json`, `scan`, all `38` rows across resolutions `level = 0, 1` and `19` twist rates `k`). Both levels locate the tension sign change inside $`k \in (25.28125, 25.284375)`$ (a finite-domain numerical sign-change bracket under the boundary approximations $`f = \pi`$ at $`r_{\max}`$ and $`q_x = f`$ at $`r_{\min}`$, not an open-plane existence or uniqueness proof; see `O276-1`); excluding the boundary-sensitive endpoint `k = 51.2` (retained transparently; transverse-virial jump $`\lvert V_{\mathrm{tr}}^{(0)} - V_{\mathrm{tr}}^{(1)}\rvert \ge 0.09225 > 10^{-3}`$), `level = 0` vs `1` max scaled difference is $`\le 9.752 \times 10^{-6}`$ across $`(E, \mathcal{T}, A, D_s, D_m)`$. At `k = 25.28125` (`level = 1`), the `L¹` ODE residual is $`\le 1.244 \times 10^{-6}`$ and transverse virial is $`\le 2.445 \times 10^{-7}`$.*

| Lvl | $`k`$ | $`E`$ | $`\mathcal{T}`$ | $`V_{\mathrm{tr}}`$ | $`A`$ | $`D_s`$ | $`D_m`$ | $`\min D`$ | Nodes | ODE $`L^1`$ Err. |
|---|---|---|---|---|---|---|---|---|---|---|
| `0` | `0.8` | `13.915220116` | `12.821358275` | `4.8101817052e-07` | `1.3673273009` | `0.34962089041` | `0.36106241383` | `1` | `151` | `1.0115196015e-05` |
| `0` | `1.6` | `14.987603584` | `12.84139495` | `1.3475484177e-07` | `1.341380396` | `0.16679663086` | `0.18683338823` | `1` | `174` | `8.6689975829e-06` |
| `0` | `3.2` | `17.203143708` | `12.622085878` | `3.7507981163e-07` | `1.4315805717` | `0.10855814819` | `0.14561260995` | `1` | `178` | `9.0580168028e-06` |
| `0` | `6.4` | `22.063219709` | `11.819001813` | `-3.0439635285e-07` | `1.6006590461` | `0.094751615273` | `0.1607257199` | `1` | `184` | `8.4184916733e-06` |
| `0` | `12.8` | `33.239788601` | `9.1134540084` | `1.9810330946e-06` | `1.8848698901` | `0.11147085357` | `0.22254758855` | `1` | `204` | `5.5185791047e-06` |
| `0` | `25.6` | `60.595316791` | `-0.29330944713` | `-1.6381521731e-05` | `2.3784619624` | `0.19155517063` | `0.38983747765` | `1.0000000486` | `250` | `4.1707106147e-06` |
| `0` | `51.2` | `132.77699743` | `-33.170188387` | `0.092240305964` | `3.2411559729` | `0.47147613623` | `0.89723302092` | `2.0855936754` | `300` | `1.687077974e-06` |
| `0` | `19.2` | `46.129620333` | `5.044655384` | `1.7997854753e-06` | `2.1398419244` | `0.14599009547` | `0.29923826574` | `1.0000000009` | `191` | `1.1783276035e-05` |
| `0` | `22.4` | `53.171635552` | `2.5293931117` | `3.0221194385e-06` | `2.2608143946` | `0.16751519166` | `0.34276531484` | `1.0000000063` | `185` | `1.087363164e-05` |
| `0` | `24` | `56.836400687` | `1.1559360629` | `6.1777473584e-06` | `2.3200193593` | `0.17922765072` | `0.36585257094` | `1.0000000174` | `189` | `1.0096779119e-05` |
| `0` | `24.8` | `58.704155477` | `0.44071884068` | `6.8349654488e-06` | `2.3493321224` | `0.18531503697` | `0.37773178185` | `1.0000000291` | `185` | `1.039645657e-05` |
| `0` | `25.2` | `59.646790983` | `0.076055332993` | `1.4168570256e-05` | `2.3639180814` | `0.18841601182` | `0.38375515442` | `1.0000000376` | `185` | `1.0204788607e-05` |
| `0` | `25.4` | `60.120331523` | `-0.10803650597` | `-1.3967814043e-08` | `2.3711955917` | `0.1899808618` | `0.38678923418` | `1.0000000427` | `185` | `1.1038473731e-05` |
| `0` | `25.3` | `59.883377502` | `-0.015843369364` | `8.0014606703e-06` | `2.3675581372` | `0.18919724733` | `0.38527035344` | `1.00000004` | `186` | `9.7344866786e-06` |
| `0` | `25.25` | `59.76503802` | `0.030142755814` | `1.1383389135e-05` | `2.3657384263` | `0.18880633135` | `0.38451228877` | `1.0000000388` | `183` | `9.8226120611e-06` |
| `0` | `25.275` | `59.824196248` | `0.0071588866533` | `9.8124835479e-06` | `2.3666483625` | `0.1890017148` | `0.38489120292` | `1.0000000394` | `185` | `9.797652583e-06` |
| `0` | `25.2875` | `59.853783999` | `-0.0043399408092` | `8.9239572452e-06` | `2.36710327` | `0.18909946247` | `0.38508074924` | `1.0000000397` | `186` | `9.6234677405e-06` |
| `0` | `25.28125` | `59.838989405` | `0.0014100483543` | `9.3734557538e-06` | `2.3668758213` | `0.18905058398` | `0.38498596878` | `1.0000000396` | `186` | `9.5678282121e-06` |
| `0` | `25.284375` | `59.846386522` | `-0.0014648024825` | `9.1497369251e-06` | `2.3669895469` | `0.18907502206` | `0.3850333572` | `1.0000000396` | `186` | `9.5956553314e-06` |
| `1` | `0.8` | `13.91522185` | `12.821359381` | `2.8084888855e-08` | `1.3673280863` | `0.34962097138` | `0.36106251625` | `1` | `291` | `1.4397175106e-06` |
| `1` | `1.6` | `14.987604412` | `12.841395559` | `1.8358785554e-08` | `1.3413805336` | `0.16679661377` | `0.18683338155` | `1` | `320` | `1.3530684138e-06` |
| `1` | `3.2` | `17.203144692` | `12.622086354` | `7.1881312376e-09` | `1.4315807308` | `0.10855815146` | `0.14561262543` | `1` | `340` | `1.5542765787e-06` |
| `1` | `6.4` | `22.063220026` | `11.819002146` | `-4.8980208684e-08` | `1.6006590438` | `0.094751601515` | `0.16072570212` | `1` | `348` | `1.1713431524e-06` |
| `1` | `12.8` | `33.239793914` | `9.1134539909` | `9.6409050373e-08` | `1.8848703065` | `0.11147087612` | `0.22254773388` | `1` | `374` | `9.5037550111e-07` |
| `1` | `25.6` | `60.595284177` | `-0.29331289462` | `-4.0640992544e-08` | `2.3784608231` | `0.19155508301` | `0.38983643059` | `1` | `385` | `9.5386034278e-07` |
| `1` | `51.2` | `132.76744019` | `-33.159608195` | `-1.7654470735e-05` | `3.2407626637` | `0.47215934225` | `0.90324919684` | `1.0000114819` | `643` | `4.070455897e-07` |
| `1` | `19.2` | `46.129614046` | `5.0446510753` | `1.0045236274e-08` | `2.1398418214` | `0.14599008719` | `0.29923823065` | `1` | `372` | `1.3689551952e-06` |
| `1` | `22.4` | `53.171627372` | `2.5293906993` | `9.5789394213e-07` | `2.2608141372` | `0.1675151832` | `0.3427652524` | `1` | `365` | `1.4042836371e-06` |
| `1` | `24` | `56.836401515` | `1.15593298` | `4.1549503923e-07` | `2.3200195223` | `0.17922766847` | `0.36585276561` | `1` | `363` | `1.2658133172e-06` |
| `1` | `24.8` | `58.704155022` | `0.44072109294` | `2.3503932328e-07` | `2.3493320133` | `0.18531507283` | `0.37773193516` | `1` | `368` | `1.2290324169e-06` |
| `1` | `25.2` | `59.64680675` | `0.076049391327` | `2.4542452986e-07` | `2.3639189428` | `0.18841605707` | `0.38375593266` | `1` | `369` | `1.3024392075e-06` |
| `1` | `25.4` | `60.120318369` | `-0.10804625713` | `2.4689262584e-07` | `2.3711954577` | `0.18998082018` | `0.38678910685` | `1` | `368` | `1.32648879e-06` |
| `1` | `25.3` | `59.883380649` | `-0.015851978808` | `2.4580875941e-07` | `2.3675586019` | `0.18919725071` | `0.38527075311` | `1` | `373` | `1.2470872042e-06` |
| `1` | `25.25` | `59.765048205` | `0.030135334226` | `2.4411766826e-07` | `2.3657391236` | `0.18880635683` | `0.38451290147` | `1` | `370` | `1.2550601729e-06` |
| `1` | `25.275` | `59.824203055` | `0.0071508328601` | `2.4437393894e-07` | `2.3666489504` | `0.18900172951` | `0.38489171692` | `1` | `371` | `1.2461246351e-06` |
| `1` | `25.2875` | `59.853789009` | `-0.0043482844301` | `2.4443815034e-07` | `2.3671037981` | `0.18909947155` | `0.38508120744` | `1` | `372` | `1.2419823334e-06` |
| `1` | `25.28125` | `59.838995322` | `0.0014018463849` | `2.4448244644e-07` | `2.3668763797` | `0.18905059589` | `0.38498645528` | `1` | `371` | `1.2437782202e-06` |
| `1` | `25.284375` | `59.846391988` | `-0.0014730759855` | `2.4453829986e-07` | `2.3669900903` | `0.18907503256` | `0.38503382963` | `1` | `371` | `1.2428887089e-06` |

*Table 8. Finite-amplitude helical bend second derivatives at $`k = 25.28125`$ ($`\mathcal{T} > 0`$, `packet_276/raw/level0.json`, `level1.json`, `bend`, all `16` rows). Both moving-edge and fixed-exterior (`chi`-cutoff) variations at $`p = \lvert A\rvert/(2 D_s)`$ and commensurate 4-turn wavevector $`p = k/4`$ confirm strict negative descent for $`\sigma = -1`$ ($`H_{\mathrm{ext}} \approx -295.847`$) versus positive stiffening for $`\sigma = +1`$ ($`H_{\mathrm{ext}} \approx +899.299`$). Moving-edge Richardson extrapolations match analytical formula (1) to true relative error $`\le 1.972 \times 10^{-6}`$ (`level = 0`) and $`\le 1.631 \times 10^{-8}`$ (`level = 1`), with `level = 0` vs `1` max relative diff $`\le 7.517 \times 10^{-6}`$.*

| Lvl | Edge | $`p`$ | $`\sigma`$ | Step $`\lambda`$ | $`H_1`$ | $`H_2`$ | $`H_{\mathrm{ext}}`$ | Formula (1) |
|---|---|---|---|---|---|---|---|---|
| `0` | `moving` | `6.2599008462` | `-1` | `0.00020161073666` | `-290.24379774` | `-290.2450644` | `-290.24548662` | `-290.24491573` |
| `0` | `moving` | `6.2599008462` | `1` | `0.00020161073666` | `870.95976182` | `870.95769104` | `870.95700077` | `870.95723507` |
| `0` | `moving` | `6.3203125` | `-1` | `0.0001977750309` | `-295.84534114` | `-295.84660873` | `-295.84703126` | `-295.84644788` |
| `0` | `moving` | `6.3203125` | `1` | `0.0001977750309` | `899.30254091` | `899.3004566` | `899.29976183` | `899.2999991` |
| `0` | `fixed` | `6.2599008462` | `-1` | `0.00020161073666` | `-290.24195141` | `-290.24321562` | `-290.24363703` | `-290.24491573` |
| `0` | `fixed` | `6.2599008462` | `1` | `0.00020161073666` | `870.96171968` | `870.95964889` | `870.95895863` | `870.95723507` |
| `0` | `fixed` | `6.3203125` | `-1` | `0.0001977750309` | `-295.84346646` | `-295.84473405` | `-295.84515658` | `-295.84644788` |
| `0` | `fixed` | `6.3203125` | `1` | `0.0001977750309` | `899.30452749` | `899.30244318` | `899.30174841` | `899.2999991` |
| `1` | `moving` | `6.2599019288` | `-1` | `0.00014662593958` | `-290.24492151` | `-290.2455944` | `-290.2458187` | `-290.24581396` |
| `1` | `moving` | `6.2599019288` | `1` | `0.00014662593958` | `870.95867414` | `870.95757689` | `870.95721114` | `870.95721331` |
| `1` | `moving` | `6.3203125` | `-1` | `0.00014383638611` | `-295.84636827` | `-295.84704072` | `-295.84726488` | `-295.84726218` |
| `1` | `moving` | `6.3203125` | `1` | `0.00014383638611` | `899.30093574` | `899.29982849` | `899.2994594` | `899.2994668` |
| `1` | `fixed` | `6.2599019288` | `-1` | `0.00014662593958` | `-290.24492151` | `-290.2455944` | `-290.2458187` | `-290.24581396` |
| `1` | `fixed` | `6.2599019288` | `1` | `0.00014662593958` | `870.95867414` | `870.95757689` | `870.95721114` | `870.95721331` |
| `1` | `fixed` | `6.3203125` | `-1` | `0.00014383638611` | `-295.84636827` | `-295.84704072` | `-295.84726488` | `-295.84726218` |
| `1` | `fixed` | `6.3203125` | `1` | `0.00014383638611` | `899.30093574` | `899.29982849` | `899.2994594` | `899.2994668` |

*Table 9. Finite-radius ($`R_{\mathrm{d}} = 4`$) disk-bend curvature second-derivative controls (`packet_276/raw/level0.json`, `level1.json`, `plane`, `4` rows). Columns list the curvature-squared coefficient $`\frac{1}{2}\partial_{K_{\mathrm{c}}}^2 E`$ at $`K_{\mathrm{c}} = 0.001, 0.0005`$ and Richardson extrapolation: the `k = 0.8` radial ODE profile with interior dilation yields negative coefficient `-3.4854512615` (`level = 1`), whereas the `k = 0.5` rigid stereographic profile yields `+7.783203048`, confirming that rigid-disk and relaxed-profile coefficients at different twists cannot be combined.*

| Lvl | Profile | $`k`$ | Straight $`E_0`$ | Coeff. (`0.001`) | Coeff. (`0.0005`) | Extrap. Coeff. |
|---|---|---|---|---|---|---|
| `0` | `radial-ODE` | `0.8` | `15.776575585` | `-3.484824477` | `-3.4855087279` | `-3.4857368115` |
| `0` | `rigid-stereo` | `0.5` | `14.780554347` | `7.7832491971` | `7.7832145919` | `7.7832030569` |
| `1` | `radial-ODE` | `0.8` | `15.776577651` | `-3.4845389152` | `-3.4852231749` | `-3.4854512615` |
| `1` | `rigid-stereo` | `0.5` | `14.780554347` | `7.7832491954` | `7.7832145848` | `7.783203048` |

*Table 10. Logarithmic colour-fibre excision capacity check on $`R_0 = 1`$ (`packet_276/raw/level0.json`, `level1.json`, `capacity`, `6` rows). The Dirichlet excision cost matches exact $`12\pi/(5 b_{\mathrm{log}})`$ to relative error $`\le 4.241 \times 10^{-15}`$ while the $`L^2`$ loss decays monotonically toward zero as $`b_{\mathrm{log}} \to \infty`$.*

| Lvl | $`b_{\mathrm{log}}`$ | $`\int \lvert\nabla\chi\rvert^2`$ | Exact $`12\pi/(5 b_{\mathrm{log}})`$ | $`L^2`$ Loss $`\int(1 - \chi)^2`$ |
|---|---|---|---|---|
| `0` | `4` | `1.8849555922` | `1.8849555922` | `0.062259758852` |
| `0` | `16` | `0.47123889804` | `0.47123889804` | `0.00052075202284` |
| `0` | `64` | `0.11780972451` | `0.11780972451` | `2.3978147329e-06` |
| `1` | `4` | `1.8849555922` | `1.8849555922` | `0.062259758852` |
| `1` | `16` | `0.47123889804` | `0.47123889804` | `0.00052075202284` |
| `1` | `64` | `0.11780972451` | `0.11780972451` | `2.3983170424e-06` |

---

<a id="p303"></a>
[Source 303](../studies/LXXXI.md#p303) · [Contents](#main)

## 3. Degree-Two Conformal Counterflow Obstruction, Step Conversion, Dual-Front Payment, and Cubic Leakage (Package 303)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Degree-Two Rational Moduli, Exact Null Waves, and Nonlinear Conformal Counterflow Obstruction at $`a = \alpha = 0`$):**
*Work in coordinates $`(t, x, y, s)`$ ($`z = x + i y`$, $`u = s - t`$, $`v = s + t`$) on the open transverse plane in unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ with quiet north-pole exterior ($`W \to 0`$, $`N = (2\mathrm{Re}\,W, 2\mathrm{Im}\,W, 1 - \lvert W\rvert^2)/(1 + \lvert W\rvert^2)`$) and transverse degree $`n = 2`$ ($`\int F = 8\pi`$; no closed-3D Hopf invariant is assumed).*

1. *(Finite kinetic moduli, exact unidirectional null waves, and exhaustive zero-mode list.) Every holomorphic degree-two map with $`W(\infty) = 0`$ is rational without common factor:*

```math
W(z) = \frac{a_1 z + a_0}{z^2 + b_1 z + b_0}.
```

   *Any smooth variation of the tail residue $`a_1`$ has logarithmically divergent kinetic norm $`8\pi\lvert\delta a_1\rvert^2\log R`$ on the disk of radius $`R`$, so finite energy per slice freezes $`\partial_s a_1 = \partial_t a_1 = 0`$ globally, leaving three complex finite-energy null directions (overall translation $`C`$ with fixed norm $`8\pi\lvert\delta C\rvert^2`$, plus four real kinetically orthogonal internal moduli). Whenever $`W`$ depends smoothly only on $`u = s - t`$ (or only on $`v = s + t`$) with fixed $`a_1`$, $`A_{\mathrm{tan}} = (1 + d) I`$, $`L_{\mathrm{tan}} = I`$, and the map is an **exact solution** of $`\mathcal{L}_0`$ obeying*

```math
D = (1 + d)^2, \qquad \Pi = N_t, \qquad e = d + \lvert N_s\rvert^2, \qquad S_s = \pm\lvert N_s\rvert^2, \qquad T_{ss} = \lvert N_s\rvert^2 - d.
```

   *At $`a_1 = 0`$, the inverse coordinate $`P = 1/W = A_0(z - C)^2 + B_0`$ ($`A_0 \neq 0`$) is smooth across pole coalescence ($`B_0 = 0`$). On the symmetric double-pole support $`P_0 = z^2/\lambda^2`$ ($`\lambda > 0`$, $`h = 4/(1 + \lvert P_0\rvert^2)^2`$, $`d = h\lvert P_0'\rvert^2`$, $`\mu = h/(1 + d)`$), the closed non-negative static quadratic form $`\frac{1}{2}\int\mu\lvert 2\partial_{\bar{z}}\chi\rvert^2\,dx\,dy`$ has zero-mode kernel spanned **exhaustively** by the polynomials $`\{1, z, z^2\}`$ with exact orthogonal kinetic masses*

```math
M_0 = \pi^2\lambda^2, \qquad M_1 = 2\pi\lambda^4, \qquad M_2 = \pi^2\lambda^6,
```

   *(whereas $`z^3`$ diverges logarithmically).*
2. *(Exact nonlinear obstruction to simultaneous conformal counterflow.) Let $`N`$ be any smooth solution of $`\mathcal{L}_0`$ on an open domain $`U \subset \mathbb{R}^{1,1}`$ whose transverse slices remain holomorphic of degree two with finite energy per slice — with **no** restriction on amplitude, axis, or width. Writing $`h_W = 4/(1 + W\bar{W})^2`$, $`\Gamma_W = -2\bar{W}/(1 + W\bar{W})`$, $`T_{\mathrm{cx}} = W_a W^a = 4 W_u W_v`$, and $`b_{\mathrm{cx}} = 1 + h_W W_z\bar{W}_{\bar{z}} + \frac{1}{2} h_W W_a\bar{W}^a`$, the exact field equation takes the rationalized complex form*

```math
J^\mu = \frac{b_{\mathrm{cx}} W^\mu - \frac{1}{2} h_W T_{\mathrm{cx}}\bar{W}^\mu}{\sqrt{b_{\mathrm{cx}}^2 - \frac{1}{4} h_W^2 T_{\mathrm{cx}}\bar{T}_{\mathrm{cx}}}}, \qquad \partial_\mu J^\mu + \Gamma_W W_\mu J^\mu = 0.
```

   *Extending to independent complex variables $`(z, \zeta = \bar{z})`$ and expanding as $`\zeta \to \infty`$ at fixed generic $`z`$ forces $`W_{uv} \equiv 0`$ identically at $`O(1)`$; if $`a_1 \neq 0`$, order $`\zeta^{-1}`$ gives $`-2\bar{a}_1 T_{\mathrm{cx}} = 0`$. If $`a_1 = 0`$ ($`W = A/(z^2 + b_1 z + b_0)`$, $`\widetilde{W} = \bar{A}\zeta^{-2} + \bar{B}\zeta^{-3} + O(\zeta^{-4})`$), orders $`\zeta^{-2}`$ and $`\zeta^{-3}`$ yield the exact pair*

```math
\bar{A} T_{\mathrm{cx}} + (\partial_a T_{\mathrm{cx}})\partial^a\bar{A} = 0, \qquad \bar{B} T_{\mathrm{cx}} + (\partial_a T_{\mathrm{cx}})\partial^a\bar{B} - 4\bar{A}\,\partial_z T_{\mathrm{cx}} = 0,
```

   *which produces an algebraic pole-order contradiction on any open rectangle where both $`W_u \not\equiv 0`$ and $`W_v \not\equiv 0`$ (separately for distinct moving poles, a moving double pole, and stationary poles). Consequently, at every $`(s, t) \in U`$ either $`W_u \equiv 0`$ or $`W_v \equiv 0`$, and globally on all of $`\mathbb{R}^{1,1}`$ or a periodic cylinder only a single unidirectional null wave or static rest survives; any genuine counterflow collision must leave transverse conformality.*

**Theorem 3.2 (Branch-Point Forcing, Universal $`q^2 = 2`$ Node, Step-Induced Mode Conversion, Mandatory Dual-Front Payment, and Cubic Splitting Leakage):**
*Around the symmetric double-pole support $`P_0 = z^2/\lambda^2`$ ($`\lambda > 0`$), consider small counterpropagating polynomial waves $`P = P_0 + \varepsilon[f(u, z) + g(v, z)] + \varepsilon^2\eta + \dots`$ with $`\deg_z f, \deg_z g \le 2`$ and bilinear shear polynomial $`Z = f_u g_v = \sum_{j=0}^4 Z_j z^j`$ (requiring no holomorphicity of $`\eta`$). Then:*

1. *(Regular branch-point forcing, universal $`q^2 = 2`$ node, continuum masses, and step conversion.) The second-order full-sphere equation in kinetic weight $`h`$ reads*

```math
\mathcal{H} = -4 h^{-1}\partial_z(\mu\partial_{\bar{z}}), \qquad (\partial_t^2 - \partial_s^2 + \mathcal{H})\eta = 2(2 - \mathcal{H})(\Gamma Z),
```

   *with coefficients smooth across the branch point $`z = 0`$. Every channel $`j = 0, \dots, 4`$ shares the **universal** factor $`2 - q^2`$ on the radial continuum ($`q^2 = \Omega^2 - K^2 > 0`$), so at $`q^2 = 2`$ the localized response $`\eta_* = -2\Gamma Z`$ cancels all second-order outgoing tails simultaneously. Letting $`\mathcal{P}`$ denote $`h`$-orthogonal projection onto $`\{1, z, z^2\}`$, $`V_j = \Gamma z^j`$ ($`m = j - 2`$) satisfies*

```math
\mathcal{P}(\Gamma z^j) = -\frac{\lambda^2(j - 1)}{2} z^{j - 2} \quad (j \in \{2, 3, 4\}), \qquad \mathcal{P}(\Gamma z^j) = 0 \quad (j \in \{0, 1\}), \qquad \nu_j\bigl((0, \infty)\bigr) = \|V_j\|^2 - \|\mathcal{P} V_j\|^2 > 0 \quad (\forall\,j = 0, \dots, 4),
```

   *where $`\nu_j`$ is the purely absolutely continuous positive-spectrum measure of $`\sqrt{\mathcal{H}}`$ on $`V_j`$ (real-analytic in $`q > 0`$ up to non-degenerate normalization, with at most isolated zeros). For vanishing past inputs, $`\mathcal{P}\eta = -\mathcal{P}(\Gamma f g)`$, which for two pure translations $`f = -2 c_1 z/\lambda^2, g = -2 c_2 z/\lambda^2`$ merely completes the coordinate square $`2 c_1 c_2/\lambda^2`$ and vanishes identically in moving center coordinates; by contrast, when a compact scale/phase wave $`f = a(u) z^2`$ crosses a smooth splitting step $`g = b(v)`$ ($`0 \to b_+ \neq 0`$, finite work over the background), projecting onto the shifted post-step zero-mode basis $`P_{\mathrm{ref}} = z^2/\lambda^2 + \varepsilon b_+ + \varepsilon a(u) z^2`$ yields a reproducible outgoing splitting wave traveling with the right-moving packet:*

```math
\delta B_0 = \varepsilon^2\frac{\lambda^2}{2} b_+ a(s - t) + o(\varepsilon^2).
```

2. *(Mandatory dual-front radiation payment for arbitrary compact mixtures.) Let $`f(u, z), g(v, z)`$ be any two non-zero smooth compactly supported polynomial wave inputs of degree $`\le 2`$ (arbitrary mixtures of translation, scale/phase, and splitting, arbitrary relative phases, including equal-work zero-axial-momentum pairs). Because polynomials form an integral domain and Fourier transforms of compact inputs are analytic, at least one $`\widehat{Z}_j`$ is non-zero on a set of positive measure, forcing **both** directional continuum budgets to be strictly positive:*

```math
\mathcal{W}_\pm = \frac{1}{2\pi}\sum_{j=0}^4\int_{\mathbb{R}} dK\int_{q > 0}(2 - q^2)^2\,d\nu_j(q)\sum_{\delta = \pm 1}\frac{1 \pm \delta K/\omega}{2}\bigl\lvert\widehat{Z}_j(\delta\omega, K)\bigr\rvert^2 > 0 \qquad \bigl(\omega = \sqrt{K^2 + q^2}\bigr).
```

   *Using the two conserved non-negative directional counters $`\mathcal{B}_\pm(\Omega) = \frac{1}{2}\int_\Omega (e - F \pm S_s)\,d^3x`$ on comoving right/left strips $`\Omega_{R,L}(t)`$ enclosing the outgoing supports and their complement $`\Omega_0(t)`$, the cross-counter vanishes to quadratic order on each exact single wave ($`\mathcal{B}_- = 0`$ on $`f`$, $`\mathcal{B}_+ = 0`$ on $`g`$), forcing **both** fronts to pay their exact directional shares in the sequential limit:*

```math
\lim_{t \to \infty}\lim_{\varepsilon \to 0}\varepsilon^{-4}\mathcal{B}_\pm\bigl(\Omega_0(t)\bigr) = \mathcal{W}_\pm, \qquad \lim_{t \to \infty}\lim_{\varepsilon \to 0}\frac{\mathcal{E}_{R,L}^{\mathrm{in}}(\varepsilon) - \mathcal{E}\bigl(\Omega_{R,L}(t)\bigr)}{\varepsilon^4} = \mathcal{W}_{+,-} > 0,
```

   *(right front pays $`\mathcal{W}_+`$, left front pays $`\mathcal{W}_-`$, even when one input is purely internal and the other is a pure translation).*
3. *(Generic cubic $`m = -4`$ splitting obstruction at the $`q^2 = 2`$ node.) For periodic inputs $`f = F(z)e^{ipu}`$, $`g = G(z)e^{-ibv}`$ ($`p, b > 0`$, $`p b = 1/2`$, commensurable, $`\deg F, \deg G \le 2`$) with $`F(0)G(0) \neq 0`$, the non-conjugate cubic source at frequency labels $`(2p, -b)`$ and $`(p, -2b)`$ ($`q_3^2 = 8 p b = 4`$) equals $`-\Gamma^2(f^2 g + f g^2)`$. Its $`m = -4`$ component carries non-zero factors $`F(0)^2 G(0)`$ and $`F(0)G(0)^2`$ and cannot be touched by any free second-order zero-mode addition (all of which produce angular indices $`m \ge -2`$ under the bilinear source) or by period detuning. Scaling $`x = r/\lambda`$, $`R_0 = 1 + x^4`$, $`\beta = 2\lambda`$, and $`J = r^{-3}\mu D_{-4} U = 32 Y/R_0`$ reduces the $`m = -4`$ radial projection to the width-independent strictly positive operator*

```math
\mathcal{K} Y = \beta^2 Y, \qquad \mathcal{K} = -\partial_x^2 - \frac{7}{x}\partial_x + \frac{40 x^2}{R_0} - \frac{64 x^2}{R_0^2}, \qquad Y(0) = 1,\ Y'(0) = 0, \qquad P_4 = 256\lambda^4\int_0^\infty x^7 Y R_0^{-4}\,dx,
```

   *where $`V = R_0^{-5/2} > 0`$ obeys $`\mathcal{K} V = 76 x^2 R_0^{-9/2} > 0`$ (ruling out negative spectrum and zero eigenvalues). Completeness and inclined-ray real-analyticity in $`\beta > 0`$ prove $`P_4(\lambda) \neq 0`$ for every $`\lambda > 0`$ outside at most a discrete set, excluding regular cubic return for non-zero splitting inputs at all non-exceptional widths.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 7–10)

*Table 7. Degree-two Gram-matrix masses $`(M_0, M_1, M_2)`$ of Theorem 3.1(1), logarithmic decade norm increment of $`z^3`$ (between $`100\lambda`$ and $`1000\lambda`$), and step-conversion coefficient $`\lambda^2/2`$ of Theorem 3.2(1) (`packet_303/raw/controls.json`, key `gram`, all `6` rows across $`\lambda \in \{0.5, 1, 2\}`$ and Gauss-Legendre orders $`n \in \{32, 64\}`$). Transverse degree matches `2` within $`\le 1.481 \times 10^{-15}`$, Gram matrix within $`\le 3.528 \times 10^{-14}`$, $`z^3`$ tail increment within $`\le 2.456 \times 10^{-16}`$, translation square-completion within $`\le 1.481 \times 10^{-15}`$, and step coefficient within $`\le 1.111 \times 10^{-15}`$.*

| $`\lambda`$ | Nodes $`n`$ | Degree | $`M_0`$ | $`M_1`$ | $`M_2`$ | $`z^3`$ Decade Growth | Step Coeff. $`\lambda^2/2`$ |
|---|---|---|---|---|---|---|---|
| `0.5` | `32` | `2` | `2.4674011` | `0.3926990817` | `0.1542125688` | `0.2260557624` | `0.125` |
| `0.5` | `64` | `2` | `2.4674011` | `0.3926990817` | `0.1542125688` | `0.2260557624` | `0.125` |
| `1` | `32` | `2` | `9.869604401` | `6.283185307` | `9.869604401` | `57.87027517` | `0.5` |
| `1` | `64` | `2` | `9.869604401` | `6.283185307` | `9.869604401` | `57.87027517` | `0.5` |
| `2` | `32` | `2` | `39.4784176` | `100.5309649` | `631.6546817` | `14814.79044` | `2` |
| `2` | `64` | `2` | `39.4784176` | `100.5309649` | `631.6546817` | `14814.79044` | `2` |

*Table 8. Post-projection continuum spectral masses $`\nu_j((0, \infty)) = \|\Gamma z^j\|^2 - \|\mathcal{P}(\Gamma z^j)\|^2 > 0`$ across all five channels $`j = 0, \dots, 4`$ of Theorem 3.2(1) (`packet_303/raw/controls.json`, key `gram`, all `6` rows). All norms, zero-mode projections, and continuum remainders match exact Gamma-function formulas within $`\le 2.332 \times 10^{-15}`$, $`\le 1.330 \times 10^{-15}`$, and $`\le 2.519 \times 10^{-15}`$, respectively (spectral masses represent available continuum weight, not directly radiated energy).*

| $`\lambda`$ | Nodes $`n`$ | $`j = 0`$ | $`j = 1`$ | $`j = 2`$ | $`j = 3`$ | $`j = 4`$ |
|---|---|---|---|---|---|---|
| `0.5` | `32` | `1.23370055` | `0.2617993878` | `0.03855314219` | `0.008181230869` | `0.002409571387` |
| `0.5` | `64` | `1.23370055` | `0.2617993878` | `0.03855314219` | `0.008181230869` | `0.002409571387` |
| `1` | `32` | `4.934802201` | `4.188790205` | `2.4674011` | `2.094395102` | `2.4674011` |
| `1` | `64` | `4.934802201` | `4.188790205` | `2.4674011` | `2.094395102` | `2.4674011` |
| `2` | `32` | `19.7392088` | `67.02064328` | `157.9136704` | `536.1651462` | `2526.618727` |
| `2` | `64` | `19.7392088` | `67.02064328` | `157.9136704` | `536.1651462` | `2526.618727` |

*Table 9. Direct 4D-current divergence verification of Theorem 3.2(1,3) across phase-grid resolutions $`n_\theta \in \{12, 24\}`$ and amplitudes $`\varepsilon \in \{0.04, 0.02, 0.01\}`$ (`packet_303/raw/controls.json`, key `metric`, summarizing all `108` complex-step current evaluations across `6` polynomial pairs and `3` points including the branch point $`z = 0`$). All three error columns refine quadratically ($`4\times`$ per halving of $`\varepsilon`$) to $`\le 7.238 \times 10^{-5}`$ (second-order forcing), $`\le 8.319 \times 10^{-4}`$ (second-harmonic cancellation by $`\eta_* = -2\Gamma Z`$), and $`\le 4.453 \times 10^{-4}`$ (cubic source $`-\Gamma^2(f^2 g + f g^2)`$), with $`\pm\varepsilon`$ parity within $`\le 5.878 \times 10^{-16}`$, single-wave control residual $`\le 2.590 \times 10^{-15}`$, and sample $`\min D \ge 0.9911`$ (`0.9911222909`).*

| Phase Nodes $`n_\theta`$ | $`\varepsilon`$ | 2nd-Order Source Err. | Node Cancellation Res. | 3rd-Order Source Err. |
|---|---|---|---|---|
| `12` | `0.04` | `0.0011585269` | `0.013328878` | `0.0071269779` |
| `12` | `0.02` | `0.00028952677` | `0.0033284803` | `0.001781182` |
| `12` | `0.01` | `7.2375084e-05` | `0.00083188696` | `0.00044526053` |
| `24` | `0.04` | `0.0011585269` | `0.013328878` | `0.0071269779` |
| `24` | `0.02` | `0.00028952677` | `0.0033284803` | `0.001781182` |
| `24` | `0.01` | `7.2375084e-05` | `0.00083188696` | `0.00044526046` |

*Table 10. Regular radial projections for the open second-order splitting channel ($`m = -2, q = 1, \lambda = 1`$) and the third-order $`m = -4`$ splitting obstruction $`P_4`$ of Theorem 3.2(3) ($`\lambda \in \{0.5, 1, 2\}`$) across cutoffs $`R \in \{32, 64\}`$ (`packet_303/raw/controls.json`, key `radial`, all `8` rows; second-order and third-order rows use distinct normalizations). Independent pure-stdlib log-radius RK4 integration matches stored phase-space pairs within $`\le 7.939 \times 10^{-6}`$ and moments within $`\le 3.358 \times 10^{-7}`$.*

| Order | $`\lambda`$ | Cutoff $`R`$ | Primary Projection | Conditional Tail Bound | Independent RK4 |
|---|---|---|---|---|---|
| `2` | `1` | `32` | `-20.39748424` | `0.0258238` | `-20.3974771` |
| `2` | `1` | `64` | `-20.39752296` | `0.000277922` | `-20.39751578` |
| `3` | `0.5` | `32` | `0.6047425833` | `1.75813e-11` | `0.6047425831` |
| `3` | `0.5` | `64` | `0.6047425833` | `1.04399e-15` | `0.6047425831` |
| `3` | `1` | `32` | `7.500292764` | `1.95802e-13` | `7.500292761` |
| `3` | `1` | `64` | `7.500292764` | `2.79806e-17` | `7.500292761` |
| `3` | `2` | `32` | `47.22406754` | `8.02839e-16` | `47.22406745` |
| `3` | `2` | `64` | `47.22406754` | `1.78415e-19` | `47.22406745` |

---

<a id="p249"></a>
[Source 249](../studies/LXVII.md#p249) · [Contents](#main)

## 5. Sharp Neutral Lightlike Transition, Nonlinear One-Period Orbital Protection, Multi-Copy Curvature, Pure-Root Collapse, and Irrational-Phase Jordan Growth (Package 249)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Exact Lightlike Excess Decomposition, Sharp Neutral-Loop Cost, Partial-Pass Charge Diameter, and Nonlinear One-Period Orbital Stability).**
*Consider the unmodified determinantal $`S^2`$ action on a finite cover $`X`$ of the primitive degree $`+2`$ triangular torus with longitudinal period $`T > 0`$ ($`B = (N_x, N_y)`$, $`C = I + B B^{\mathsf{T}}`$, $`S = \det C`$, $`A = \mathrm{adj}\,C`$, $`U = N_t`$, $`Z = N_z`$, $`V = U + Z`$, $`f(D) = 2 F'_\alpha(D)`$, static transverse energy $`w = \int_X(F_\alpha(S_m) - F_\alpha(1))`$, orbital inertias $`I = \int_X (e \times m)^{\mathsf{T}} K_m (e \times m) > 0`$, $`J = \int_X m_x^{\mathsf{T}} K_m m_x > 0`$).*
1. *(Exact lightlike excess decomposition and exact unidirectional solutions.) Pointwise at every $`D = M - W > 0`$ ($`M = S + Z^{\mathsf{T}} A Z`$, $`W = U^{\mathsf{T}} A U + \lvert U \wedge Z\rvert^2`$):*

```math
E + \gamma + \beta = \frac{\gamma M}{\sqrt{D}} + \beta(M + W), \qquad E - P_z = F_\alpha(S) - F_\alpha(1) + \frac{\gamma(\sqrt{D} - \sqrt{S})^2}{2\sqrt{D}} + \frac{f(D)}{2}\bigl(V^{\mathsf{T}} A V + \lvert U \wedge Z\rvert^2\bigr).
```

   *For every smooth orbit path $`M_u = R(u) m(\cdot + h(u))`$ along $`u = t - z`$, $`N(t, x, y, z) = M_u(x, y)`$ is an **exact** solution of the full PDE with $`D = S \ge 1`$, $`V \equiv 0`$, $`j_z = q`$, $`\int_X q = \int_X j_z = I\Omega`$ ($`\widehat{\Omega} = R' R^{\mathsf{T}}`$), $`\int_X P_\perp = -J h'`$, and $`\int_X P_z = I\lvert\Omega\rvert^2 + J\lvert h'\rvert^2`$ (reversing the signs of $`P_z`$ and $`j_z`$ for $`u = t + z`$; any smooth monotone reparameterization $`u_{\mathrm{new}}(t - z)`$ from $`0`$ to $`T`$ on a finite open-axis strip of length $`L`$ remains an exact compact transition with infimum cost $`12\pi^2 I/L \to 0`$ as $`L \to \infty`$, selecting no intrinsic width).*
2. *(Sharp neutral-loop infimum and $`T`$-independent partial-pass charge diameter.) On the exact lightlike boundary $`\mathsf{E} - \mathsf{P}_z = T w`$, $`\mathsf{Q} = \mathsf{P}_\perp = 0`$ in the odd $`SU(2)`$ lift class ($`d \bmod 2 d`$ for transverse degree $`d`$),*

```math
\mathsf{E} - T w = \mathsf{P}_z \ge \frac{12\pi^2 I}{T},
```

   *three times the free-charge single-axis geodesic cost $`4\pi^2 I/T`$. Equality holds **if and only if** $`h' \equiv 0`$ and*

```math
R(u) = e^{u\widehat{\lambda}} e^{u\widehat{(\Omega_0 - \lambda)}} R(0), \qquad B = \frac{2\pi}{T}, \qquad \lvert\lambda\rvert = B, \qquad \Omega_0 \perp \lambda, \qquad \lvert\Omega_0\rvert = \sqrt{3}\,B,
```

   *(derived from $`\Omega' = \lambda \times \Omega`$ with integers $`k \ge 1 < l`$ of opposite parity giving cost $`(l^2 - k^2)(4\pi^2 I/T)`$, uniquely minimized at $`k = 1, l = 2`$). Along this minimizing family, the time-integrated section current traces a circle of radius $`\sqrt{3}\,I`$ with $`T`$-independent maximum partial-pass charge norm $`2\sqrt{3}\,I`$ and zero net charge over a full period; the local oriented winding vector $`\int_0^T \mathcal{J}(z) \times \partial_z\mathcal{J}(z)\,dz = -\sigma T I^2\lvert\Omega_0\rvert^2\lambda`$ ($`u = t - \sigma z`$) is invariant under $`\Omega_0 \mapsto -\Omega_0`$, so spatial winding orientation does not fix the sign of the current without a shared phase/frame reference.*
3. *(Full nonlinear $`H^1 \times L^2`$ orbital stability on one period at fixed sufficiently small $`\alpha > 0`$.) Let $`\alpha > 0`$ be sufficiently small that the static transverse Hessian on the fixed finite cover $`X`$ has a strict spectral gap outside its five symmetry zero modes. Then on a small $`L^2`$-tubular neighborhood of the orbit $`\mathcal{O}`$ on $`X`$,*

```math
e(n) := \int_X\bigl(F_\alpha(S_n) - F_\alpha(1)\bigr) - w \ge c\bigl(\lVert n - M_*\rVert_{H^1}^2 + \lVert n_x \times n_y - M_{*, x} \times M_{*, y}\rVert_2^2\bigr).
```

   *Consequently, for any family of smooth solutions on **one** longitudinal period $`T`$ entering this tube with odd lift class and satisfying $`\Delta = \mathsf{E} - \mathsf{P}_z - T w \to 0`$, $`\mathsf{P}_z \to 12\pi^2 I/T`$, $`\mathsf{Q} \to 0`$, $`\mathsf{P}_\perp \to 0`$, the full solution remains trapped in the tube and converges **uniformly over the entire smooth existence interval** ($`D > 0`$) to the minimizing family in $`H^1(N) \times L^2(U)`$, with $`L^1`$ convergence of $`E, P, q, j_z`$ (and hence uniform stability of the maximum strip charge norm $`2\sqrt{3}\,I`$), without imposing any symmetry constraints in the PDE. Moreover, in the co-moving frame for this fixed transversely gapped cover $`X`$, the quadratic form of $`\mathsf{E} - \mathsf{P}_z`$ is non-negative across all longitudinal repetitions and all Bloch phases, **unconditionally excluding exponential eigenmodes** (without proving global smoothness, phase locking, or uniform constants in $`(\alpha, T, X)`$).*

**Theorem 5.2 (Multi-Copy Negative Curvature, Equal-Budget Distinct Currents, and Pure-Root $`\alpha = 0`$ Conformal Collapse).**
1. *(Negative neutral curvature on $`r \ge 2`$ longitudinal copies.) On $`r \ge 2`$ identical longitudinal copies of the minimizing loop ($`R_\delta = e^{\delta\widehat{X}} R`$, $`X = e^{u\widehat{\lambda}} Y`$, $`H = \Omega_0 - \lambda`$, $`\lvert H\rvert = 2 B`$), the constrained second variation is $`\mathcal{H}(X) = \int[\lvert Y'\rvert^2 - Y' \cdot (H \times Y)]\,du`$. Rotating unit $`Y \perp H`$ positively at $`\omega = B/r`$ satisfies $`\delta\mathsf{Q} = 0`$ identically (whereas at $`r = 1, \omega = B`$, $`\delta\mathsf{Q} \neq 0`$) and yields strictly negative curvature per unit length:*

```math
\frac{\mathcal{H}(X)}{r T} = \omega(\omega - 2 B) = B^2\!\left(\frac{1}{r^2} - \frac{2}{r}\right) < 0 \qquad (r \ge 2).
```

   *Adding $`\sum c_i(\Omega \times e_i)`$ ($`c = O(\delta^2)`$) restores exact $`\mathsf{Q} = 0`$, and pairing the descended exact lightlike rotation with a transverse translation $`h(u) = s\sin(B u/r) e_x`$ of amplitude $`s^2 = 2 I\int(\lvert\Omega\rvert^2 - \lvert\Omega_\delta\rvert^2)\,du / [J(r T)(B/r)^2]`$ produces arbitrarily close exact lightlike solutions with **identical exact** $`\mathsf{E}, \mathsf{P}, \mathsf{Q}`$ yet strictly altered gauge-invariant current norm $`\int\lvert\int_X j_z\rvert^2 du = I^2\int\lvert\Omega_\delta\rvert^2 du`$ (a static-family budget comparison, not a proof of dynamical decay).*
2. *(Pure-root $`\alpha = 0`$ tetrahedral third-moment descent and zero-infimum dilation collapse on a single period.) At $`\alpha = 0`$, every smooth path of positively oriented degree $`d`$ holomorphic cross-sections is an exact lightlike solution with $`\mathsf{E} - \mathsf{P}_z = 4\pi d T`$. Varying the single-period loop by the conformal flow $`Y = c(u) - (c(u) \cdot N) N`$ yields exact constrained first variation $`2\int \mathcal{C}_u(c, \Omega, \Omega - 2\lambda)\,du`$ where $`\mathcal{C}_u(a, b, c) = \int_X (a \cdot N)(b \cdot N)(c \cdot N)`$. Placing the four branch values at tetrahedral vertices $`v_i = (\pm 1, \pm 1, \pm 1)/\sqrt{3}`$ ($`v_{i,1} v_{i,2} v_{i,3} > 0`$), the sphere area density $`W(n) \propto \prod_i(1 - v_i \cdot n)^{-1/2}`$ satisfies $`n_1 n_2 n_3[W(n) - W(-n)] > 0`$ almost everywhere, giving strictly positive mixed third moment $`\mathcal{C}(e_1, e_2, e_3) > 0`$ (per unit transverse area $`\mathcal{C}(e_1, e_2, e_3)/\lvert X\rvert = 0.04686181324`$ in `edge.json`) and immediate strict local descent on **one** period. Furthermore, allowing the initial cross-section to deform along the stereographic dilation family $`w_u(x, y) = r(u) e^{i\theta(u)} w_m(x, y)`$ ($`r > 0`$) with inertia $`I(r) = \int_X 4 r^2\lvert w_m\rvert^2/(1 + r^2\lvert w_m\rvert^2)^2 \sim C r^2\log(1/r)`$ ($`C > 0`$) and two plateaus $`r = \delta, 2\delta`$ carrying compensating turns $`\Theta_1 = 2\pi I(2\delta)/[I(2\delta) - I(\delta)]`$, $`\Theta_2 = 2\pi - \Theta_1`$ achieves exact $`\mathsf{Q} = 0`$, unchanged odd homotopy class $`d`$, and*

```math
\mathsf{P}_z = O\!\left(\frac{\delta^2\log(1/\delta)}{T}\right) \longrightarrow 0, \qquad \max\lvert\text{partial charge}\rvert = O\bigl(\delta^2\log(1/\delta)\bigr) \longrightarrow 0 \qquad (\delta \downarrow 0),
```

   *(and adding periodic $`h(u)`$ restores any prescribed $`\mathsf{P}_z`$ while keeping the current arbitrarily small — separating loss of measurable current from loss of homotopy class; any $`\beta > 0`$ restores the transverse $`\beta\int j^2`$ barrier).*

**Theorem 5.3 (Symplectic-Kernel Irrational Holonomy, Finite $`r`$ Linear Control, and Exact Open-Cover Jordan Secular Chain at $`\zeta_\pm = \exp(\pm i\pi\sqrt{7})`$ ).**
*Fix sufficiently small $`\alpha > 0`$ and a finite transverse cover $`X`$ as in Theorem 5.1(3).*
1. *(Exact canonical two-form restriction and finite $`r`$ linear $`H^1_u`$ control.) On the exact lightlike orbit manifold ($`M = R(u) m(x + h(u))`$, $`\Pi = K_M M_u`$), the canonical one-form $`\vartheta(X, b) = \int_0^{r T}(I\Omega \cdot X + J h' \cdot b)\,du`$ ($`X = \delta R\,R^{\mathsf{T}}`$, $`b = \delta h`$) has exact exterior derivative*

```math
\sigma\bigl((X, b), (Y, c)\bigr) = \int_0^{r T}\Bigl[I\bigl(2 X' - \Omega \times X\bigr)\cdot Y + 2 J b' \cdot c\Bigr]\,du.
```

   *Its kernel satisfies $`b' = 0`$ and $`X' = \Omega \times X/2`$, i.e. $`Y' = (\Omega_0/2 - \lambda) \times Y`$ for $`X = e^{u\widehat{\lambda}} Y`$. Across $`r`$ copies, the monodromy is a rotation about $`\Omega_0/2 - \lambda`$ by the irrational angle $`\pi r\sqrt{7}`$ (exact trace $`1 + 2\cos(\pi r\sqrt{7})`$, never a multiple of $`2\pi`$ for integer $`r \ge 1`$). Hence on **every fixed finite** $`r`$-copy repeat, the kernel of $`\sigma`$ consists **solely of the three exact isometries** ($`X = \mathrm{const}(\Omega/2 - \lambda)`$ and constant $`b`$), yielding global-in-time linear stability modulo isometries:*

```math
\inf_{\text{3 isometries}}\lVert(X, b)\rVert_{H^1_u} + \lVert v_\perp\rVert_{L^2_u H^1(X)} + \lVert w\rVert_2 \le C_{X, r, T, \alpha}\bigl(\lVert v(0)\rVert_{H^1} + \lVert w(0)\rVert_2\bigr),
```

   *ruling out any non-isometry linear axis drift on every fixed finite $`r`$-copy repeat.*
2. *(Exact irrational-phase Jordan secular chain on the open periodic cover and non-uniformity in $`r`$.) On the open periodic cover ($`u \in \mathbb{R}`$), the canonical kernel admits two non-trivial Bloch solutions $`Z`$ ($`b = 0`$, $`X(u) = e^{u\widehat{\lambda}} e^{u\widehat{(\Omega_0/2 - \lambda)}} X(0)`$, $`X(0)`$ circular perpendicular to $`\Omega_0/2 - \lambda`$) with Floquet multipliers*

```math
\zeta_\pm = \exp\bigl(\pm i\pi\sqrt{7}\bigr).
```

   *Because $`\mathcal{A} Z = 0`$ and $`\sigma_{\mathrm{full}}(Y, Z) = 0`$ on the entire co-phased tangential kernel while remaining bounded on the coercive normal space $`L^2_u H^1(X) \oplus L^2`$, solving $`\mathcal{B}(Y, W) = \sigma_{\mathrm{full}}(Y, Z)`$ uniquely on the normal space produces an **exact** smooth linear Jordan chain of length $`2`$ for the full linearized PDE:*

```math
\mathcal{A} W = Z, \qquad Y(t) = W + t Z, \qquad \delta\mathcal{J}_Z = -\frac{I}{2}\,\Omega \times X \neq 0,
```

   *with no length $`3`$ continuation (since $`\sigma_{\mathrm{full}}(W, Z) = \mathcal{B}(W, W) > 0`$). Its real part rotates the section current direction between adjacent periods ($`\delta\mathcal{J}(u + T) - \delta\mathcal{J}(u)`$ grows linearly in $`t`$ via factor $`\zeta_\pm - 1`$, leaving $`\lvert\mathcal{J}\rvert^2`$ unchanged at first order). Approximating $`\zeta_\pm`$ by $`r`$-th roots of unity and applying finite-time hyperbolic multiplier energy estimates ($`\partial_t + c\partial_z`$, $`0 < 1 - c \ll 1`$) proves that the finite $`r`$ linear constant $`C_{X, r, T, \alpha}`$ cannot be bounded uniformly as $`r \to \infty`$ (while nonlinear fate at finite amplitude remains open).*

### Tier II — Primary-JSON Verified Certificates (Tables 12–15)

**Table 12.** Direct Tangent-Plane Determinant Algebra and Lightlike Excess Decomposition (`packet_249/raw/field.json`, `96` jets total: `32` per $`\alpha \in \{0, 0.003095, 0.5\}`$; algebra witnesses verifying exact $`j_z = \sigma q`$ at $`V = 0`$ and strict positive excess at $`V \neq 0`$, without asserting small $`\alpha`$ spectral-gap membership for $`\alpha = 0.003095`$ or $`0.5`$).

| $`\alpha`$ | Jets | $`\min D`$ | Max $`\lVert j_z - \sigma q\rVert`$ ($`V = 0`$) | Min Excess ($`V \neq 0`$) |
|---:|---:|---:|---:|---:|
| `0` | `32` | `1.426688308` | `1.037033886e-15` | `0.01275870327` |
| `0.003095` | `32` | `1.426688308` | `9.485749681e-16` | `0.01275827972` |
| `0.5` | `32` | `1.426688308` | `1.86107292e-15` | `0.01272427932` |

**Table 13.** Neutral Lightlike Loops, Partial-Pass Charge Diameter, and Multi-Copy Curvature (`packet_249/raw/turn.json`, `6` rows at $`B = 1`$, $`N \in \{64, 128\}`$, $`r \in \{1, 2, 3\}`$; exact $`r = 1`$ row is retained as an uncompensated negative control showing first-order $`Q`$-violation `0.03001599105`, whereas $`r = 2, 3`$ restore exact $`\mathsf{Q} = 0`$ to $`< 5 \times 10^{-15}`$ with exact curvature $`1/r^2 - 2\sigma/r`$).

| $`N`$ | Copies $`r`$ | Lift Sign | Price per Length / $`I`$ | Diameter / $`I`$ | Curvature ($`\sigma = +1`$) | Curvature ($`\sigma = -1`$) | Max Mean $`\lVert Q\rVert / I`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `64` | `1` | `-1` | `3` | `3.464101615` | `-0.9999999999` | `3` | `0.03001599105` |
| `64` | `2` | `1` | `3` | `3.464101615` | `-0.7500000002` | `1.250000001` | `4.734967831e-15` |
| `64` | `3` | `-1` | `3` | `3.464101615` | `-0.5555555557` | `0.7777777782` | `3.577460827e-15` |
| `128` | `1` | `-1` | `3` | `3.464101615` | `-0.9999999999` | `3` | `0.03001599105` |
| `128` | `2` | `1` | `3` | `3.464101615` | `-0.7500000002` | `1.250000001` | `4.690849635e-15` |
| `128` | `3` | `-1` | `3` | `3.464101615` | `-0.5555555557` | `0.7777777782` | `3.563455928e-15` |

**Table 14.** Pure-Root ($`\alpha = 0`$) Tetrahedral Third Moment and Two-Plateau Dilation Cycles (`packet_249/raw/root.json` and `packet_249/raw/edge.json`, `12` rows across $`N \in \{24, 48\}`$, $`\delta \in \{0.1, 0.05, 0.025\}`$ at $`T = 1`$, all moments, inertias, charges, and excess energies reported per unit transverse area; `root` is preserved as the rejected coarse angular quadrature failing the `0.002` partial-charge convergence gate, while `edge` splits each spherical triangle edge at the stereographic pole and passes both charge and energy convergence).

| Series | $`N`$ | $`\delta`$ | Third Moment | $`I(\delta)`$ | $`I(2\delta)`$ | Positive Charge | Negative Charge | Excess Energy $`E`$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| root | `24` | `0.1` | `0.04686181323` | `0.1027498488` | `0.2574650487` | `1.07435141` | `-1.07435141` | `104.0620936` |
| root | `24` | `0.05` | `0.04686181323` | `0.03595764309` | `0.1027498488` | `0.3475573616` | `-0.3475573616` | `30.11807901` |
| root | `24` | `0.025` | `0.04686181323` | `0.01134424666` | `0.03595764309` | `0.1041298398` | `-0.1041298398` | `8.373910695` |
| root | `48` | `0.1` | `0.04686181324` | `0.1026312147` | `0.2574641017` | `1.072291367` | `-1.072291367` | `103.7521991` |
| root | `48` | `0.05` | `0.04686181324` | `0.03549162776` | `0.1026312147` | `0.3408839788` | `-0.3408839788` | `29.27234535` |
| root | `48` | `0.025` | `0.04686181324` | `0.01145483512` | `0.03549162776` | `0.1062718184` | `-0.1062718184` | `8.678956833` |
| edge | `24` | `0.1` | `0.04686181324` | `0.1026310007` | `0.2574641017` | `1.072287649` | `-1.072287649` | `103.7516422` |
| edge | `24` | `0.05` | `0.04686181324` | `0.03545798221` | `0.1026310007` | `0.3403906213` | `-0.3403906213` | `29.20909124` |
| edge | `24` | `0.025` | `0.04686181324` | `0.0113236912` | `0.03545798221` | `0.1045315424` | `-0.1045315424` | `8.475080741` |
| edge | `48` | `0.1` | `0.04686181324` | `0.1026310007` | `0.2574641017` | `1.072287649` | `-1.072287649` | `103.75164` |
| edge | `48` | `0.05` | `0.04686181324` | `0.03545798377` | `0.1026310007` | `0.3403906441` | `-0.3403906441` | `29.20909355` |
| edge | `48` | `0.025` | `0.04686181324` | `0.01132370542` | `0.03545798377` | `0.104531733` | `-0.104531733` | `8.475102876` |

**Table 15.** Symplectic-Kernel Holonomy Monodromy Across $`r = 1, 2, 3`$ Copies (`packet_249/raw/holonomy.json`, `6` rows at $`N \in \{64, 128\}`$ RK4 steps per copy; exact fourth-order convergence $`\approx 16\times`$ error drop to $`\le 5.942 \times 10^{-7}`$ against exact rotation by $`\pi r\sqrt{7}`$).

| $`N`$ per Copy | Copies $`r`$ | RK4 Trace | Exact Trace $`1 + 2\cos(\pi r\sqrt{7})`$ | Frobenius Error vs. Exact |
|---:|---:|---:|---:|---:|
| `64` | `1` | `0.115889138` | `0.1158848623` | `3.186119375e-06` |
| `64` | `2` | `-0.2183466706` | `-0.2183404232` | `6.347793685e-06` |
| `64` | `3` | `2.961263992` | `2.961268349` | `9.50758302e-06` |
| `128` | `1` | `0.1158851221` | `0.1158848623` | `1.990985195e-07` |
| `128` | `2` | `-0.2183408415` | `-0.2183404232` | `3.96686266e-07` |
| `128` | `3` | `2.96126813` | `2.961268349` | `5.94155645e-07` |

---

<a id="p271"></a>
[Source 271](../studies/LXXIII.md#p271) · [Contents](#main)

## 3. Curvature-Classified Vector Transport, Zero-Gap Rank-3 Synthesis, and Direct Aperture Readout (Package 271)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Operational Polarization Quotient, Curvature Law on the Open-Plane Holomorphic Family, Unique Sign-Reversal Radius $`r_*`$, Rank-3 Zero-Gap Scaling, and Root-Action Angular Flux Identity at $`\alpha = 0`$):**
*Fix $`\alpha = 0`$ on $`\mathbb{R}^2 \times \mathbb{R}_z`$. Then:*

1. *(Operational bound-vs-transport invariance.) Modifying any conserved current by an antisymmetric divergence $`\partial_\nu K^{\mu\nu}`$ ($`K^{\mu\nu} = -K^{\nu\mu}`$, i.e. $`(-\mathrm{div}\,P, \partial_t P + \mathrm{curl}\,M_b)`$) whose polarization $`P`$ returns uniquely whenever local field data return and whose lateral circulation vanishes after background subtraction contributes identically zero to the full-pass transported integral $`\int_{-\infty}^\infty dt\int_{\mathbb{R}^2} j_z\,dx_1 dx_2`$. (A zero full-pass integral for one experiment does not prove a current is bound, and adding a polarization variable with independent memory outside the field data is forbidden.)*
2. *(Exact one-way family, observables, and curvature classification.) For $`u = t - z`$, $`\xi = x_1 + i x_2`$, $`L > 0`$, and smooth compactly supported complex profiles $`X(u), b_{\mathrm{c}}(u)`$, the holomorphic wave*

```math
\zeta = \frac{\xi - X(u)}{L}, \qquad y = \zeta^2, \qquad w = y + b_{\mathrm{c}}(u), \qquad N = \frac{(2\Re w, 2\Im w, 1 - \lvert w\rvert^2)}{1 + \lvert w\rvert^2}, \qquad \Pi = N_t,
```

   *solves the full nonlinear $`\alpha = 0`$ PDE identically with $`j = 4\lvert\zeta\rvert^2 g/L^2`$, $`g = 4/(1 + \lvert w\rvert^2)^2`$, $`C = (1 + j) I`$, $`D = (1 + j)^2 \ge 1`$, $`M = I`$, $`\mathbf{j}_z = \mathbf{q}`$, $`C^{\mathrm{can}}_i = F_{ti}`$, $`C^{\mathrm{can}}_z = 0`$, and $`S \cdot B = 0`$, $`\mathbf{j}_i B_i = 0`$ on regular layers. Its exact area-weighted moments ($`\langle f\rangle_j = (8\pi)^{-1}\int f j\,d^2 x`$) and excess-work/momentum budgets over the static degree-2 support are*

```math
\langle\xi\rangle_j = X, \qquad \langle(\xi - X)^2\rangle_j = -L^2 b_{\mathrm{c}}, \qquad \int (F_{2t}, F_{t1})\,d^2 x = \int S_\perp\,d^2 x = 8\pi X', \qquad \int (e - e_0)\,d^2 x = \int S_z\,d^2 x = 8\pi\lvert X'\rvert^2 + I(b_{\mathrm{c}})\lvert b_{\mathrm{c}}'\rvert^2,
```

   *with $`I(b_{\mathrm{c}}) = \int g\,d^2 x`$. By inversion symmetry about $`X`$, translations $`X'`$ contribute zero sectional vector Noether charge instantaneously, while $`\int\mathbf{q}\,d^2 x = \mathbf{A}_b(b_{\mathrm{c}}')`$ ($`\mathbf{A}_b(db_{\mathrm{c}}) = \int N \times d_{b_{\mathrm{c}}} N\,d^2 x`$) admits the explicit bound-plus-transport splitting ($`r = \lvert b_{\mathrm{c}}\rvert`$, $`J(r) = \int (1 + \lvert w\rvert^2)^{-1}\,d^2 x`$)*

```math
A_+ = i\bigl[I(b_{\mathrm{c}}) - I(0)\bigr]\,db_{\mathrm{c}} + i\,d\!\left[I(0) b_{\mathrm{c}} - \int\bigl(N_+(b_{\mathrm{c}}) - N_+(0)\bigr)\,d^2 x\right], \qquad A_3 = -2\frac{J'(r)}{r}\Im(\bar b_{\mathrm{c}}\,db_{\mathrm{c}}).
```

   *Differentiating $`\mathbf{A}_b`$ yields the exact curvature 2-form $`d\mathbf{A}_b = \mathbf{K}(b_{\mathrm{c}})\,db_1 \wedge db_2`$ and Green's theorem formula for any piecewise-smooth closed cycle of winding multiplicity $`n(c)`$ (positive $`db_1 \wedge db_2`$ orientation in increasing $`u`$):*

```math
\mathbf{K}(b_{\mathrm{c}}) = 2\int N g\,d^2 x = (-\nabla I, \; I + r I'), \qquad \mathbf{Q} = \int_{\mathbb{C}} n(c)\,\mathbf{K}(c)\,d^2 c.
```

   *Writing $`m_{\mathrm{ell}} = r^2/(1 + r^2)`$ and complete elliptic integrals $`K_{\mathrm{ell}}(m_{\mathrm{ell}}), E_{\mathrm{ell}}(m_{\mathrm{ell}})`$, exact radial-angular integration gives*

```math
I(r) = 2\pi L^2\sqrt{1 - m_{\mathrm{ell}}}\,E_{\mathrm{ell}}(m_{\mathrm{ell}}), \qquad J(r) = \pi L^2\sqrt{1 - m_{\mathrm{ell}}}\,K_{\mathrm{ell}}(m_{\mathrm{ell}}), \qquad K_3(r) = 2\pi L^2(1 - m_{\mathrm{ell}})^{3/2}\bigl(2 E_{\mathrm{ell}}(m_{\mathrm{ell}}) - K_{\mathrm{ell}}(m_{\mathrm{ell}})\bigr),
```

   *with $`I(0) = \pi^2 L^2 = I_0`$ and $`I'(r) < 0`$ for all $`r > 0`$. Because $`E_{\mathrm{ell}}`$ strictly decreases and $`K_{\mathrm{ell}}`$ strictly increases to $`+\infty`$, $`K_3(r)`$ changes sign **strictly once** at a unique $`L`$-independent radius $`r_* \approx 2.1796604317`$ ($`2 E_{\mathrm{ell}}(m_*) = K_{\mathrm{ell}}(m_*)`$, positive for $`r < r_*`$, negative for $`r > r_*`$). Consequently, identically positively oriented disk pairs centered at $`\pm c`$ cancel $`\mathbf{Q}_\perp = 0`$ and deliver strictly opposite axial signs $`Q_3 > 0`$ ($`c + h < r_*`$) vs $`Q_3 < 0`$ ($`c - h > r_*`$), can be matched to **identical pointwise excess-work profiles** $`e - e_0`$ (via retraced metric-length excursions) and identical $`X(u)`$, and decouple completely from colour-sheet permutation parity $`n(c) \bmod 2`$ (repeating a pair twice gives even winding parity everywhere while doubling $`\mathbf{Q}`$, whereas a single small loop has odd parity with arbitrarily small $`\mathbf{Q}`$). Two separated co-moving passes on the same support maintain constant gap, exact additive work and momentum, and zero inter-pass force.*
3. *(Rank-3 vector synthesis and sharp zero-gap time-work scaling.) Inside any disk $`\lvert b_{\mathrm{c}}\rvert \le a`$ ($`a > 0`$), small origin-centered loops span $`e_3`$ while opposite-orientation pairs at $`\pm c`$ span the full transverse plane, so every finite vector $`\mathbf{Q} \in \mathbb{R}^3`$ is realizable inside an arbitrarily small disk $`a \downarrow 0`$ (without introducing three new linear field polarizations). From $`I(r) = I_0(1 - 3 r^2/4 + O(r^4))`$ and $`-2 J'/r = I_0(1/2 + O(r^2))`$, the shape work $`W_b = \int I(b_{\mathrm{c}})\lvert b_{\mathrm{c}}'\rvert^2\,du`$ and pass duration $`T`$ satisfy the sharp asymptotic infima over this family:*

```math
\inf_{\mathbf{Q} = q e_3} W_b T \sim \frac{4 q^2}{I_0 a^2}, \qquad \inf_{\mathbf{Q} = q e_1} W_b T \asymp \frac{q^2}{I_0 a^4} \qquad (a \downarrow 0,\ q \neq 0).
```

   *In particular, there is **no positive energy gap** at free duration $`T`$: stretching $`T \gg a^{-4}`$ achieves any prescribed $`\mathbf{Q} \in \mathbb{R}^3`$ at arbitrarily small work $`W_b`$, amplitude $`a`$, and derivatives, with zero winding around every fixed regular non-zero colour.*
4. *(Root-action algebraic angular-flux identity.) At $`\alpha = 0`$, on a conformal transverse slice ($`N_y = J N_x`$, so $`N_x N_x^{\mathsf{T}} + N_y N_y^{\mathsf{T}} = j I`$ on $`T_N S^2`$) with $`Z = N_z`$, $`\lvert Z\rvert^2 = j`$, $`r = 1 + j`$, $`\Pi = -h Z`$, and $`H_{\mathrm{rf}} = \sqrt{(r + j)(r + h^2 j)}`$, the velocity and conjugate derivative flux obey $`N_t = -(r + j) h Z/H_{\mathrm{rf}}`$ and $`T_z^{\mathrm{conj}} = (r + h^2 j) Z/H_{\mathrm{rf}}`$. Under an angular twist $`Z_z\vert_{\mathrm{ang}} = -\Omega J Z`$, averaging over a symmetric transverse section cancels derivatives of the base map by joint inversion and scalar-profile derivatives by orthogonality, leaving the exact angular contribution to the rate of the canonical flux density $`-\Pi \cdot J Z`$ equal to $`\Omega\,j r(1 - h^2)/H_{\mathrm{rf}}`$.*

**Theorem 3.2 (Canonical-Flux Divergence Obstruction vs Spatial-Pattern Deconvolution and Direct $`H^2 \to H^1`$ Charge Recovery):**
*In the exact family of Theorem 3.1:*

1. *(Divergence-integral obstruction.) On every transverse slice, $`\int C^{\mathrm{can}}_\perp\,d^2 x = 8\pi(X_2', -X_1')`$, $`C^{\mathrm{can}}_z = 0`$, and $`\int\mathrm{div}\,C^{\mathrm{can}}\,d^2 x = 0`$ identically. Adding any unambiguous smooth local polarization with vanishing lateral trace (including all smooth background-subtracted local functions of finite jets with bounded derivatives, which decay as $`O(R^{-3})`$ on a cylinder of radius $`R`$) and returning to background at both time ends still integrates to zero between full background slices — strictly forbidding extraction of the arbitrary transported charge $`\mathbf{Q}`$ via a divergence integral of $`C^{\mathrm{can}}`$ alone.*
2. *(Spatial-pattern injectivity and direct $`H^2 \to H^1`$ charge filter at $`X = 0`$.) Setting $`X = 0`$, the time-integrated transverse canonical flux $`U_i(\xi) = \int C^{\mathrm{can}}_i(t, \xi, z)\,dt`$ (independent of $`z`$) satisfies*

```math
U_i(\xi) = -\partial_{x_i} W\bigl((\xi/L)^2\bigr), \qquad W(y) = \int g(y + c)\,n(c)\,d^2 c, \qquad \widehat{W}(k) = \widehat{g}(k)\,\widehat{n}(-k),
```

   *where $`\widehat{g}(k) = 4\pi\int_0^\infty \exp[-t - \lvert k\rvert^2/(4 t)]\,dt > 0`$ ($`\le 8\pi\exp(-\lvert k\rvert/\sqrt{2})`$ ). Hence $`W`$ on $`\mathbb{R}^2_y`$ uniquely determines $`n(c)`$ a.e. (while full deconvolution of $`n`$ is exponentially unstable at high $`\lvert k\rvert`$). However, the charge density $`V(y) = \int 2 N(y + c) g(y + c) n(c)\,d^2 c`$ (whose weighted integral $`\int V(y)\frac{L^2}{2\lvert y\rvert}\,d^2 y = \mathbf{Q}`$) avoids dividing by $`\widehat{g}(k)`$ altogether via the exact Fourier identities ($`p = \lvert k\rvert > 0`$):*

```math
V_\perp = -\nabla_y W, \qquad \widehat{V}_3(k) = -\frac{k \cdot \nabla_k \widehat{g}(k)}{\widehat{g}(k)}\,\widehat{W}(k) = \mu_{\mathrm{ap}}(\lvert k\rvert)\,\widehat{W}(k), \qquad \mu_{\mathrm{ap}}(p) = p\,\frac{\int_{\mathbb{R}} e^{-p\cosh v}\,dv}{\int_{\mathbb{R}} \cosh v\,e^{-p\cosh v}\,dv} \in (0, p),
```

   *with $`\lim_{p \downarrow 0}\mu_{\mathrm{ap}}(p) = 0`$. Because $`\mu_{\mathrm{ap}}(p)`$ is isotropic, positive, and bounded by one derivative, any measurement error $`\Delta W \in H^2(\mathbb{R}^2_y)`$ controls $`\Delta V`$ in $`H^1(\mathbb{R}^2_y)`$, and for known support bound and $`L^1`$ norm of $`n`$ ($`V(y) = O(\lvert y\rvert^{-4})`$ ), the charge error on a disk of radius $`Y`$ is bounded by $`C\sqrt{Y}\|\Delta W\|_{H^2} + O(Y^{-3})`$. (Sensor noise conversion across the degenerate map $`\xi \mapsto y = (\xi/L)^2`$ at the origin remains an open inverse-problem task.)*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 271)

*Table 5. Cross-section inertia $`I(r)`$, curvature vector $`(K_1, K_3)`$, normalized second area moment $`\langle\zeta^2\rangle_j`$, and imaginary-axis current component $`(A_2)_3`$ for real $`b_{\mathrm{c}} = r \in \{0, 0.5, 1, 2, 3\}`$ at $`L = 1`$ across two quadrature grids (`packet_271/raw/section.json`). Coarse-vs-fine maximum true relative difference across non-zero entries is $`\le 2.452 \times 10^{-10}`$, metric-vs-area residual is $`\le 2.221 \times 10^{-15}`$, and exact $`\min D = 1`$. The unique sign-reversal radius (`packet_271/raw/zero.json`) is $`r_* = 2.17966043168`$ with $`K_1(r_*) = 1.39500842506`$ and $`\lvert K_3(r_*)\rvert \le 4.047 \times 10^{-16}`$; exact rational 256-term series certify $`2 E_{\mathrm{ell}} - K_{\mathrm{ell}} > 0`$ at $`r \in \{3/8, 5/8, 15/8, 17/8\}`$ and $`< 0`$ at $`r \in \{23/8, 25/8\}`$. Archived pre-correction `packet_271/raw/rejected.json` records the duplicated factor-two error in $`(A_2)_3`$ at $`r = 0.5`$ (`3.8347292555` vs `1.9173646278`, absolute error $`\ge 1.9173`$, `FACTOR.md`).*

| $`n \times m`$ | $`r`$ | Degree | $`I(r)`$ | $`K_1(r)`$ | $`K_3(r)`$ | $`\langle\zeta^2\rangle_j`$ | $`(A_2)_3`$ |
|---|---|---|---|---|---|---|---|
| `112x160` | `0` | `2` | `9.8696044011` | `1.2442003599e-16` | `9.8696044011` | `1.3441094472e-17` | `4.5906009368e-18` |
| `112x160` | `0.5` | `2` | `8.3681563289` | `4.8811542338` | `5.927579212` | `-0.5` | `1.9173646278` |
| `112x160` | `1` | `2` | `6.0007526546` | `4.1187183749` | `1.8820342797` | `-1` | `2.2366840952` |
| `112x160` | `2` | `2` | `3.3114693523` | `1.6276987749` | `0.056071802461` | `-2` | `1.51555517` |
| `112x160` | `3` | `2` | `2.1950964192` | `0.75610760285` | `-0.073226389295` | `-3` | `0.97578677077` |
| `176x256` | `0` | `2` | `9.8696044011` | `-3.9148177074e-16` | `9.8696044011` | `-3.7458448867e-17` | `-1.9532812698e-16` |
| `176x256` | `0.5` | `2` | `8.3681563289` | `4.8811542338` | `5.927579212` | `-0.5` | `1.9173646278` |
| `176x256` | `1` | `2` | `6.0007526546` | `4.1187183749` | `1.8820342797` | `-1` | `2.2366840952` |
| `176x256` | `2` | `2` | `3.3114693523` | `1.6276987749` | `0.056071802461` | `-2` | `1.51555517` |
| `176x256` | `3` | `2` | `2.1950964192` | `0.75610760283` | `-0.073226389313` | `-3` | `0.97578677077` |

*Table 6. Positive-orientation curvature disks of radius $`1/8`$ at centers $`c \in \{\pm 0.5, \pm 2, \pm 3\}`$ across grids $`32 \times 64`$ and $`64 \times 128`$ (`packet_271/raw/disk.json` and `packet_271/raw/outer.json`). Coarse-vs-fine maximum true relative difference across non-zero columns is $`\le 2.221 \times 10^{-16}`$, exterior winding index vanishes to $`\le 2.637 \times 10^{-17}`$, opposite-center pairs $`\pm c`$ cancel $`Q_1`$ and double $`Q_3`$, and paired axial charge flips strictly from $`+0.57880131496`$ ($`c = \pm 0.5`$) and $`+0.0056667265974`$ ($`c = \pm 2`$) to $`-0.0071729510238`$ ($`c = \pm 3`$, beyond $`r_*`$) at identical positive loop orientation.*

| $`n \times m`$ | Center $`c`$ | $`Q_1`$ | $`Q_3`$ | Paired $`Q_3`$ | $`W(\xi = 1)`$ | $`U_1(\xi = 1)`$ | Inside Turns | Outside Turns |
|---|---|---|---|---|---|---|---|---|
| `32x64` | `0.5` | `0.23569046073` | `0.28940065748` | `0.57880131496` | `0.018685660189` | `0.069017557206` | `1` | `2.125891584e-17` |
| `32x64` | `-0.5` | `-0.23569046073` | `0.28940065748` | `0.57880131496` | `0.12503157736` | `0.39315201255` | `1` | `1.3252311173e-17` |
| `32x64` | `2` | `0.079947760688` | `0.0028333632987` | `0.0056667265974` | `0.0019687200629` | `0.0047300984583` | `1` | `4.4174370576e-18` |
| `32x64` | `-2` | `-0.079947760688` | `0.0028333632987` | `0.0056667265974` | `0.049277626074` | `-0.19633156588` | `1` | `1.3804490805e-18` |
| `64x128` | `0.5` | `0.23569046073` | `0.28940065748` | `0.57880131496` | `0.018685660189` | `0.069017557206` | `1` | `-2.0637713753e-17` |
| `64x128` | `-0.5` | `-0.23569046073` | `0.28940065748` | `0.57880131496` | `0.12503157736` | `0.39315201255` | `1` | `-2.4502971179e-17` |
| `64x128` | `2` | `0.079947760688` | `0.0028333632987` | `0.0056667265974` | `0.0019687200629` | `0.0047300984583` | `1` | `-2.4157858909e-17` |
| `64x128` | `-2` | `-0.079947760688` | `0.0028333632987` | `0.0056667265974` | `0.049277626074` | `-0.19633156588` | `1` | `-9.8011884715e-18` |
| `32x64` | `3` | `0.037136542779` | `-0.0035864755119` | `-0.0071729510238` | `0.00068055023112` | `0.0012820059218` | `1` | `-7.1783352186e-18` |
| `32x64` | `-3` | `-0.037136542779` | `-0.0035864755119` | `-0.0071729510238` | `0.0078884195309` | `-0.025274406864` | `1` | `-7.1783352186e-18` |
| `64x128` | `3` | `0.037136542779` | `-0.0035864755119` | `-0.0071729510238` | `0.00068055023112` | `0.0012820059218` | `1` | `-2.6366577437e-17` |
| `64x128` | `-3` | `-0.037136542779` | `-0.0035864755119` | `-0.0071729510238` | `0.0078884195309` | `-0.025274406864` | `1` | `-2.6366577437e-17` |

*Table 7. Direct $`H^2 \to H^1`$ aperture-readout multiplier $`\mu_{\mathrm{ap}}(p)`$ across $`p \in \{0.25, 1, 4, 16\}`$ and Gauss half-node counts $`n \in \{64, 96\}`$ (`packet_271/raw/filter.json`). Coarse-vs-fine true relative difference is $`\le 1.242 \times 10^{-15}`$, confirming strict inequality $`0 < \mu_{\mathrm{ap}}(p) < p`$ at every tested wavenumber.*

| Half-Nodes $`n`$ | Wavenumber $`p`$ | Multiplier $`\mu_{\mathrm{ap}}(p)`$ |
|---|---|---|
| `64` | `0.25` | `0.10284868331` |
| `64` | `1` | `0.69948393559` |
| `64` | `4` | `3.5758167439` |
| `64` | `16` | `15.522081462` |
| `96` | `0.25` | `0.10284868331` |
| `96` | `1` | `0.69948393559` |
| `96` | `4` | `3.5758167439` |
| `96` | `16` | `15.522081462` |

*Table 8. Three-point root-action angular-flux algebraic control ($`j = (1/2, 1, 2)`$, $`h = 1 + e(\langle j^2\rangle/\langle j\rangle - j)`$, $`\Omega = 1`$, $`e = \pm 0.05`$, `packet_271/raw/bracket.json`). Direct tangent contraction matches the exact scalar formula $`\langle j r (1 - h^2)/H_{\mathrm{rf}}\rangle`$ to true relative difference $`\le 7.926 \times 10^{-14}`$ at zero mean momentum shift $`\lvert\langle j(h - 1)\rangle\rvert \le 7.402 \times 10^{-17}`$.*

| Perturbation $`e`$ | Angular Rate (Direct) | Scalar Formula $`\langle j r (1 - h^2)/H_{\mathrm{rf}}\rangle`$ | Mean Momentum Shift $`\langle j(h - 1)\rangle`$ |
|---|---|---|---|
| `0.05` | `-0.0038597232001` | `-0.0038597232001` | `-3.7007434154e-17` |
| `-0.05` | `0.0033544204171` | `0.0033544204171` | `-7.4014868308e-17` |

---

<a id="p513"></a>
[Source 513](../studies/CXV.md#p513) · [Contents](#main)

## 5. Package 513: Degree-Two Double-Saturation Scale Rigidity, Exact Elliptic Inversion, and Off-Boundary / Open-Axis Release

### 5.1 Tier I — Double-Saturation Rigidity, Elliptic Inversion, Equal-Budget Release, and Open-Axis Pulses (`EDGE.md`, `SHAPE.md`, `RELEASE.md`, `OPEN_AXIS.md`)

On open transverse $`\mathbb{R}^2`$ ($`\zeta = x + iy`$, $`N \to e_3`$ at infinity, transverse degree $`d > 0`$) with axial period $`L`$ ($`k = 2\pi/L`$), define per-unit-length energy $`E`$, longitudinal momentum $`P = -\langle\Pi\cdot N_z\rangle > 0`$, internal axial moment $`Q = \langle\Pi\cdot(e_3 \times N)\rangle > 0`$, and spatial axial moment $`J = -\langle\Pi\cdot\partial_\phi N\rangle`$.

**Theorem 5.1 (Double-Saturation Rigidity and Exact Degree-Two Elliptic Inversion; `EDGE.md`, `SHAPE.md`).**
1. *First saturation (energy-momentum edge):* From the exact tangent-plane identity $`2(e - f - p_z) = \mathrm{tr}\,\Lambda - 2 + \lvert\sqrt{\Lambda} X + N\times\sqrt{\Lambda} Y\rvert^2 + \lvert\sqrt{\Lambda}(V + Z)\rvert^2`$ follows $`E \ge 4\pi d + P`$. Equality holds if and only if $`N = m_\xi(\zeta)`$ ($`\xi = t - z`$) is holomorphic in $`\zeta`$ at each $`\xi`$ with $`\Pi = V = -Z`$, $`\sqrt{D} = 1 + f`$, and $`e = f + \lvert V\rvert^2`$. Every smooth rational family with integrable tails solves the full PDE identically.
2. *Second saturation (spectral edge and minimality of $`d = 2`$):* On the first edge, decomposing $`U = N_1 + i N_2`$ in Fourier modes $`U_j e^{i j k \xi}`$ yields
```math
P - kQ = \langle N_{3,\xi}^2\rangle + k^2\int_{\mathbb{R}^2}\sum_{j\in\mathbb{Z}} j(j - 1)\lvert U_j\rvert^2\,dx\,dy \ge 0.
```
Equality $`P = kQ`$ forces $`N_{3,\xi} = 0`$ and $`w = e^{ik\xi} w_0(\zeta)`$ globally by meromorphic uniqueness, with constant weighted area $`I(\xi) = \int_{\mathbb{R}^2}(1 - N_3^2)\,dx\,dy = Q/k = Q^2/P`$. Because a non-vanishing $`1/\zeta`$ term makes $`I`$ logarithmically divergent, **degree $`d = 1`$ is excluded**; $`d = 2`$ is the minimal positive degree permitting double saturation. On the first edge with finite $`\bar I`$ away from the second equality, $`\bar{I} \ge Q^2/P`$ and $`R(\xi) = \sqrt{I(\xi)}`$ obeys $`\max R - \min R \le (L/2)\sqrt{P - Q^2/\bar{I}}`$.
3. *Exact degree-two elliptic inversion:* Up to spatial translations, rotations, and phase, every finite-integral ($`I < \infty`$) degree-2 double-saturation solution takes the form $`w = \lambda e^{i\Omega\xi}/(\zeta^2 - b)`$ ($`\Omega=k, \lambda > 0, b \ge 0, s = b/\lambda, m = s^2/(1 + s^2)`$). With $`A = \int(1 - N_3)\,dx\,dy`$, exact identities $`I = \lambda\partial_\lambda A, J = 2\Omega A, Q = \Omega I`$ yield
```math
\frac{J}{Q} = \frac{2}{2 - \mathsf{E}(m)/\mathsf{K}(m)} \in (1, 2], \qquad \lambda = \frac{Q^2\sqrt{1 + s^2}}{2\pi P(2\mathsf{K}(m) - \mathsf{E}(m))}, \qquad b = s\lambda,
```
uniquely determining the entire geometry and separation $`2\sqrt{b}`$ from $`(P, Q, J)`$. Without fixing $`J`$, sending $`s \to \infty`$ at fixed $`P, Q`$ splits the map into two shrinking degree-1 spikes ($`\ell = \lambda/(2\sqrt{b}) \asymp (\log s)^{-1/2} \to 0`$) while keeping $`I = Q^2/P`$ constant.

**Theorem 5.2 (Off-Edge Equal-Budget Release and Open-Axis Pulse Concentration; `RELEASE.md`, `OPEN_AXIS.md`).**
1. *Periodic off-edge non-uniqueness:* Varying $`w = e^{i\psi(\xi)}/[(\zeta/r(\xi))^2 - s]`$ on the first edge gives $`P = G\overline{r'^2} + I_0\overline{r^2\psi'^2}, Q = I_0\overline{r^2\psi'}, J = 2 A_0\overline{r^2\psi'}`$. Here $`I_0,A_0`$ are the unit-scale values and $`G=\int\lvert xN_x+yN_y\rvert^2\,dx\,dy`$ at unit scale. Set $`Q>0,\ \psi=k\xi,\ r_*=\sqrt{Q/(kI_0)}`$ for the following harmonics. For any $`P = kQ(1 + \delta)`$ ($`\delta > 0`$) and any integer $`j \ge 1`$ satisfying $`G j^2 > 3\delta I_0`$ (ensuring $`0 < a_j^2 < 1`$ and strictly positive $`r_j(\xi)`$), harmonics $`r_j(\xi) = r_*(1 + a_j\cos(j k\xi))/\sqrt{1 + a_j^2/2}`$ ($`a_j^2 = 2\delta I_0/(G j^2 - \delta I_0)`$) share identical $`E, P, Q, J, \bar{I}`$ and winding `+1` with distinct radius ranges. In shape-space coordinate $`a = r e^{i\gamma\psi}`$ ($`\gamma = \sqrt{I_0/G}`$), zero-winding ellipses $`a = C + D_0(\cos k\xi + i\eta\sin k\xi)`$ ($`C > D_0 > 0, (\eta + \eta^{-1})/2 = n\gamma, n > 1/\gamma`$) preserve identical $`E, P, Q, J`$ ($`P = n k Q`$) while sweeping the slice half-work radius $`\propto C - D_0`$ across $`(0, \infty)`$. Adding a static tail $`w = (c\zeta + e^{ik\xi})/\zeta^2`$ makes $`I = \infty`$ while $`P - kQ \to 0`$ as $`c \downarrow 0`$.
2. *Open-axis pulses and core concentration:* Removing axial periodicity $`L`$, any smooth pulse with $`\mathcal P>0`$ on the first edge supported on length $`T`$ that restores the same static map at both ends obeys the sharp strict inequality $`T > 2\pi\lvert\mathcal{Q}\rvert/\mathcal{P}`$. Choosing the zero-winding circle family $`a = a_0[1 + e^{i\beta}(e^{i\theta} - 1)]`$ ($`\pi/3 < \beta \le 2\pi/3`$, monotone smooth $`\theta : [0, T] \to [0, 2\pi]`$) keeps $`\mathcal{P}, \mathcal{Q}, \mathcal{J}`$ and the entire per-slice longitudinal work profile $`\int_\perp p_z = G a_0^2 \theta'^2`$ strictly invariant while driving the core minimum $`r_{\min} = a_0(2\sin(\beta/2) - 1) \to 0`$ at $`\theta_{\min} = (\pi - \beta)/2`$, accompanied by genuine radial work flux $`\int_0^{2\pi} \rho p_\rho\,d\phi = (r'/r)\rho^2\int_0^{2\pi} f\,d\phi`$.

### 5.2 Tier II — Quadrature Resolution Caveat and Tables 13–15

**Transparent resolution disclosure (`TEST.md`, `OPEN_AXIS.md`):** On `s = 10`, the coarser `n = 192` quadrature exhibits inversion error `1.72e-6` (`ratio` approaches `1` slowly as $`s \to \infty`$), dropping to `8.01e-13` at `n = 384`. In the open-axis pulse test (`OPEN_AXIS.md`, stage `7888688d5`), nodal sampling `grid` at `gap = 0.001` severely overestimates the sharp core neck (`0.00159631602087` at `n = 4096` and `0.000868088195587` at `n = 16384` vs. exact `rmin = 0.000865900367702`), so exact evaluation at $`\theta_{\min} = (\pi - \beta)/2`$ is audited explicitly.

Primary JSON certificate (`packet_513/raw/data.json`, `36` rows, `7` mutations rejected) satisfies all five outward-rounded ceilings: `inv_err_384` $`\le 8.012 \times 10^{-13}`$, `scale_err_384` $`\le 4.774 \times 10^{-14}`$, `shape_err_384` $`\le 5.934 \times 10^{-13}`$, `pulse_flow_err` $`\le 1.638 \times 10^{-11}`$, and `pulse_Q_err` $`\le 2.843 \times 10^{-14}`$.

**Table 13 (Package 513 — Degree-Two Cross-Sectional Integrals and Exact Elliptic Inversion (`shapes`)).**

Comparing 2D complex-plane quadratures (`n = 192, 384`) against exact elliptic integrals $`\mathsf{K}(m), \mathsf{E}(m)`$ across $`s \in \{0, 0.25, 1, 3, 10\}`$ with inversion tested at scaled inputs $`\lambda = 1.7, \Omega = 1.3`$: `B = 8 pi = 25.1327412287`, `ratio = J/I` decreases strictly from `2` to `1.15909455325`, and `inv_err_384` $`\le 8.012 \times 10^{-13}`$.

| `s` | `n` | `B` | `A` | `I` | `G` | `ratio` | `inv` | `scale` | `error` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `192` | `25.1327412287` | `9.86960440109` | `9.86960440109` | `39.4784176044` | `2` | `0` | `1.7` | `2.09610107049e-13` |
| `0` | `384` | `25.1327412287` | `9.86960440109` | `9.86960440109` | `39.4784176044` | `2` | `0` | `1.7` | `5.54223333893e-13` |
| `0.25` | `192` | `25.1327412287` | `9.72058877655` | `10.0086549127` | `40.0882212217` | `1.9424365934` | `0.25` | `1.7` | `2.13162820728e-13` |
| `0.25` | `384` | `25.1327412287` | `9.72058877655` | `10.0086549127` | `40.0882212217` | `1.9424365934` | `0.25` | `1.7` | `5.64881474929e-13` |
| `1` | `192` | `25.1327412287` | `8.23743674985` | `10.4741208451` | `48.0060212371` | `1.57291229912` | `1` | `1.7` | `2.23820961764e-13` |
| `1` | `384` | `25.1327412287` | `8.23743674985` | `10.4741208451` | `48.0060212371` | `1.57291229912` | `1` | `1.7` | `5.9330318436e-13` |
| `3` | `192` | `25.1327412287` | `5.12245673148` | `8.04981704379` | `87.803856767` | `1.27268898252` | `3` | `1.7` | `1.88293824976e-13` |
| `3` | `384` | `25.1327412287` | `5.12245673148` | `8.04981704379` | `87.803856767` | `1.27268898252` | `3` | `1.7` | `4.90274487674e-13` |
| `10` | `192` | `25.1327399281` | `2.31358977104` | `3.99206394845` | `256.586699825` | `1.15909454403` | `10.0000017192` | `1.70000021082` | `2.89115344998e-08` |
| `10` | `384` | `25.1327412287` | `2.31358977268` | `3.99206391954` | `256.586712834` | `1.15909455325` | `10` | `1.7` | `2.6556534749e-13` |

**Table 14 (Package 513 — Fixed-Period Equal-Budget Release Families Across `n = 16384, 32768` (`runs`)).**

At $`s = 1, k = 1.3`$ ($`J/Q = 1.57291229912`$), `rotation` (`wind = 3`) and all five zero-winding ellipses (`shift1.01` to `shift101.0`) share identical $`P = 270.914044036, Q = 69.4651394965, J = 109.262572274`$ while varying minimum radius `lo` across four orders of magnitude (`0.01` to `100`); `near1, near2, near5` (`P = 1.01 kQ = 91.2077281589`, `wind = 1`, identical `meanI = 53.4347226896`) exhibit distinct radius oscillations.

| `name` | `n` | `lo` | `hi` | `P` | `Q` | `J` | `meanI` | `wind` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `rotation` | `16384` | `1.30404435188` | `1.30404435188` | `270.914044036` | `69.4651394965` | `109.262572274` | `17.8115742299` | `3` |
| `shift1.01` | `16384` | `0.01` | `2.62995101009` | `270.914044036` | `69.4651394965` | `109.262572274` | `45.6603721576` | `9.39419482375e-16` |
| `shift1.1` | `16384` | `0.1` | `2.67341211206` | `270.914044036` | `69.4651394965` | `109.262572274` | `47.6494077061` | `-8.5401771125e-17` |
| `shift2.0` | `16384` | `1` | `3.24553184589` | `270.914044036` | `69.4651394965` | `109.262572274` | `76.8722048638` | `0` |
| `shift11.0` | `16384` | `10` | `12` | `270.914044036` | `69.4651394965` | `109.262572274` | `1302.34434374` | `-1.06752213906e-17` |
| `shift101.0` | `16384` | `100` | `102` | `270.914044036` | `69.4651394965` | `109.262572274` | `106881.482462` | `-1.33440267383e-18` |
| `near1` | `16384` | `2.10700223447` | `2.40540917292` | `91.2077281589` | `69.4651394965` | `109.262572274` | `53.4347226896` | `1` |
| `near2` | `16384` | `2.18345324824` | `2.33265671746` | `91.2077281589` | `69.4651394965` | `109.262572274` | `53.4347226896` | `1` |
| `near5` | `16384` | `2.22873181584` | `2.28841320353` | `91.2077281589` | `69.4651394965` | `109.262572274` | `53.4347226896` | `1` |
| `rotation` | `32768` | `1.30404435188` | `1.30404435188` | `270.914044036` | `69.4651394965` | `109.262572274` | `17.8115742299` | `3` |
| `shift1.01` | `32768` | `0.01` | `2.62995102844` | `270.914044036` | `69.4651394965` | `109.262572274` | `45.6603721576` | `1.11022302463e-15` |
| `shift1.1` | `32768` | `0.1` | `2.67341211206` | `270.914044036` | `69.4651394965` | `109.262572274` | `47.6494077061` | `-8.5401771125e-17` |
| `shift2.0` | `32768` | `1` | `3.24553184589` | `270.914044036` | `69.4651394965` | `109.262572274` | `76.8722048638` | `-4.27008855625e-17` |
| `shift11.0` | `32768` | `10` | `12` | `270.914044036` | `69.4651394965` | `109.262572274` | `1302.34434374` | `-3.20256641719e-17` |
| `shift101.0` | `32768` | `100` | `102` | `270.914044036` | `69.4651394965` | `109.262572274` | `106881.482462` | `-1.33440267383e-18` |
| `near1` | `32768` | `2.10700223447` | `2.40540917292` | `91.2077281589` | `69.4651394965` | `109.262572274` | `53.4347226896` | `1` |
| `near2` | `32768` | `2.18345324824` | `2.33265671746` | `91.2077281589` | `69.4651394965` | `109.262572274` | `53.4347226896` | `1` |
| `near5` | `32768` | `2.22873181584` | `2.28841320353` | `91.2077281589` | `69.4651394965` | `109.262572274` | `53.4347226896` | `1` |

**Table 15 (Package 513 — Open-Axis Finite-Pulse Core Concentration at Identical Longitudinal Work Histories (`pulses`)).**

Across `gap = 0.8, 0.1, 0.01, 0.001` (`T = 1, s = 1, a_0 = 1`), all eight rows preserve identical total $`\mathcal{P} = 3719.41137621, \mathcal{Q} = 140.89205867, \mathcal{J} = 221.610851931`$ and strict duration bound `transit = 0.238008336104 < 1`, while `rmin` shrinks from `0.595553348281` to `0.000865900367702` (`pulse_flow_err` $`\le 1.638 \times 10^{-11}`$).

| `n` | `gap` | `rmin` | `grid` | `P` | `Q` | `J` | `error` | `transit` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `4096` | `0.8` | `0.595553348281` | `0.595553878429` | `3719.41137621` | `140.89205867` | `221.610851931` | `1.27329258248e-11` | `0.238008336104` |
| `4096` | `0.1` | `0.0853167208919` | `0.0853225026712` | `3719.41137621` | `140.89205867` | `221.610851931` | `1.27329258248e-11` | `0.238008336104` |
| `4096` | `0.01` | `0.00864771797954` | `0.00865101671148` | `3719.41137621` | `140.89205867` | `221.610851931` | `1.63709046319e-11` | `0.238008336104` |
| `4096` | `0.001` | `0.000865900367702` | `0.00159631602087` | `3719.41137621` | `140.89205867` | `221.610851931` | `1.27329258248e-11` | `0.238008336104` |
| `16384` | `0.8` | `0.595553348281` | `0.59555335821` | `3719.41137621` | `140.89205867` | `221.610851931` | `1.09139364213e-11` | `0.238008336104` |
| `16384` | `0.1` | `0.0853167208919` | `0.0853171815065` | `3719.41137621` | `140.89205867` | `221.610851931` | `1.45519152284e-11` | `0.238008336104` |
| `16384` | `0.01` | `0.00864771797954` | `0.00865101671148` | `3719.41137621` | `140.89205867` | `221.610851931` | `1.27329258248e-11` | `0.238008336104` |
| `16384` | `0.001` | `0.000865900367702` | `0.000868088195587` | `3719.41137621` | `140.89205867` | `221.610851931` | `1.45519152284e-11` | `0.238008336104` |

---

<a id="p568"></a>
[Source 568](../recent.md#p568) · [Contents](#main)

## 568. Which colours have a common path?

In a solid torus, the signed intersection number of a regular fibre with a meridian disk equals its longitudinal winding summed over components. If the side excludes a connected patch of values, this integer is constant over the patch. A separate free release joins, splits and rejoins paths for an open set of values. The latter construction selects no permanent body.

<a id="p570"></a>
[Source 570](../recent.md#p570) · [Contents](#main)

## 570. Can a surrounding layer change connection?

After direct transverse passage the layer can alter the number of loops for the same selected values. Altering the direction of motion in the surrounding region is a control for the source of the later response.
