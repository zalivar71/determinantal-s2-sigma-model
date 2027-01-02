# S2D-07 · A unit link and its internal states · extended reading

### Reading through 1105 · Can an exterior variation change a global moment?

Counting planar windings does not supply a three-dimensional linking invariant. A finite record cannot certify the limiting number of concentrations (1093).

Counting components and summing absolute links describes a sampled inverse image. The test alone cannot give a complete signed invariant on the entire history.

The signed cross sum for four initially linked tubes is the square of half the alternating sum of polarities for the specified handedness. See the worked four-position problem.

A north-pole face count gives no linking number without an oriented reconstruction and the required boundary control.

Reflection of a target component reverses orientation of the target sphere. The linking invariant of a compact map is multiplied by the square of this degree. A reversed local reading therefore need not change the global index.

At fixed N, use a tangent direction e with (N × e)₃ = 0, supported outside a specified core. Remove unwanted integrated linear variations by projection in the allowed subspace. If a direction u remains with nonzero derivative of integrated H, strict convexity of H(Π + λu) and growth as the absolute parameter increases give a second intersection with the initial level. For nonzero u, strict convexity follows from C > 0 and Cauchy–Schwarz in the S metric. A change of sign of any selected moment still needs a quantitative test.

In one discrete reconstruction the core up to 13.4 and the exterior from 28 were held fixed. The third spatial angular moment changed from +2711.60 to −684.71. The two current moments stayed positive. The inner sign and the sign of the whole answer different questions. This is a fixed-map construction, without a proof of spontaneous preparation. The same integrated internal vector can accompany opposite current moments on one meridional map. The map in that construction has trivial linking.

Count signed windings, area integrals and linking separately. The sign of a local area integral also depends on the chosen pole. [Joint-origin test](../origin.md)

**[Transfer test](../transfer/README.md)** · A signed winding on a meridian supplies no spatial linking number by itself.

**Environment supplement.** Ten attempted linked histories on a single grid all fail a monitor before the late comparison. A near-integer diagnostic beyond failure cannot measure retention. Compare at the earlier common cutoff and seek independent refinement. [Derivation and scope](../variation/README.md).

A nonzero homotopy class is a strong constraint. This volume asks exactly how much of a localized structure it fixes. The construction below separates its orientation from its energy, size and initial currents.

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. [Short edition](../07-hopf.md) · [All volumes](README.md) · [Notation](../base/CORE.md)

Start at [the common calculation](#input). Read the prerequisites in order or go to [the main argument](#main). The [selected studies](#details) keep their own notation, hypotheses and level of evidence. A study may compare actions. Its stronger premises apply only inside that comparison.

- [7.1 · How can a unit be constructed?](#s7.1)
- [7.2 · Can linking fix the size?](#s7.2)
- [7.3 · Which internal state was prepared?](#s7.3)
- [7.4 · Do all signed records follow from totals?](#s7.4)
- [7.5 · How long can two fixed regions share all values?](#s7.5)
- [7.6 · Can a mechanical tensor determine the linking integer?](#s7.6)
- [7.7 · Does the local degree travel with work?](#s7.7)
- [7.8 · Can opposite local integers appear across a zero-work cut?](#s7.8)
- [7.9 · Do equal budgets predict the next acceleration?](#s7.9)
- [7.10 · Can a zero-index probe read a remote sign?](#s7.10)
- [7.11 · Can one smooth angle produce arbitrary opposite integers?](#s7.11)
- [7.12 · Does the sign of a local link determine three moment signs?](#s7.12)
- [7.13 · Can an outgoing linked portion have a stationary centre?](#s7.13)
- [7.14 · Can the leading work loss vanish throughout an interval?](#s7.14)

[264](#p264) · [299](#p299) · [359](#p359) · [448](#p448) · [490](#p490) · [554](#p554) · [568](#p568) · [569](#p569) · [656](#p656) · [657](#p657) · [659](#p659) · [660](#p660) · [661](#p661) · [685](#p685) · [686](#p686) · [687](#p687) · [690](#p690)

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

### G. Three distinctions that cost no fitting parameter

**Orientation.** For a smooth spatial map with a constant limit use the compactified domain $`S^3`$. Normalize the target area form $`\Omega`$ to integral one. Its pullback is closed and equals $`dA`$ since $`H^2(S^3)=0`$. The Hopf integral $`\int A\wedge dA`$ is independent of the potential by Stokes' theorem and $`H^1(S^3)=0`$. By the standard Hopf classification $`\pi_3(S^2)\simeq\mathbb Z`$ this invariant classifies homotopy classes. Equivalently it counts oriented linking of regular fibres. Composing with an orientation-reversing spatial diffeomorphism changes the integral by its degree $`-1`$. Under a spatial reflection and the same pullback of $`\Pi`$, the integral of $`N\times\Pi`$ uses unsigned Euclidean volume and is unchanged. For two disjoint tubes with individually zero self-linking, the two ordered cross terms in a regular-fibre linking calculation give twice the oriented mutual linking for unit transverse degree. This count assumes that the two tubes with these framings have been constructed. It supplies neither the dynamical construction nor a force.

**Cycle.** A positive or negative uniform rotor on a periodic volume $`\mathcal V`$ completes a turn in $`T=2\pi/|a|`$. From B and C,
```math
 \mathcal A=\int_0^T\!\int\Pi\cdot N_t\,d^3x\,dt
 =\frac{2\pi\mathcal V|a|}{\sqrt{1-a^2}},\quad
 ET=\frac{2\pi\mathcal V}{|a|}\left(\frac1{\sqrt{1-a^2}}-1\right).
```
The integer winding is $`\mathrm{sgn}(a)`$, the frequency in cycles is $`|a|/(2\pi)`$ and the integrated Lagrangian is $`\mathcal A-ET`$. For fixed volume the first expression varies continuously from zero to infinity as a limit. A common action per turn does not follow from winding alone. A selection law on a smaller family would need additional proof.

**Compatibility.** If the corrected measurements are $`C_{ij}=u_i v_j`$, every two-by-two minor vanishes. Conversely, for a nonzero pivot $`C_{ab}`$ take $`u_i=C_{ib}`$ and $`v_j=C_{aj}/C_{ab}`$. The minor with rows $`i,a`$ and columns $`j,b`$ gives $`C_{ij}=u_i v_j`$. A zero table admits zero factors. This proves factorization on a complete grid. Clock recovery, phases accumulated before contact and admissible lengths are separate hypotheses when this test is applied to a field.

## Reading order including prerequisites

- [0.1 · What is given?](#s0.1)
- [0.2 · How can one restart a solution?](#s0.2)
- [7.1 · How can a unit be constructed?](#s7.1)
- [7.2 · Can linking fix the size?](#s7.2)
- [7.3 · Which internal state was prepared?](#s7.3)
- [7.4 · Do all signed records follow from totals?](#s7.4)
- [0.3 · Which features can be read from a map?](#s0.3)
- [5.1 · How does a regular fibre move?](#s5.1)
- [5.5 · Which part of a tube can survive a disturbance?](#s5.5)
- [7.5 · How long can two fixed regions share all values?](#s7.5)
- [7.6 · Can a mechanical tensor determine the linking integer?](#s7.6)
- [7.7 · Does the local degree travel with work?](#s7.7)
- [7.8 · Can opposite local integers appear across a zero-work cut?](#s7.8)
- [7.9 · Do equal budgets predict the next acceleration?](#s7.9)
- [7.10 · Can a zero-index probe read a remote sign?](#s7.10)
- [7.11 · Can one smooth angle produce arbitrary opposite integers?](#s7.11)
- [7.12 · Does the sign of a local link determine three moment signs?](#s7.12)
- [7.13 · Can an outgoing linked portion have a stationary centre?](#s7.13)
- [7.14 · Can the leading work loss vanish throughout an interval?](#s7.14)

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

<a id="s7.1"></a>
## 7.1 · How can a unit be constructed?

**Construction** · smooth compact disturbances of a constant exterior in three dimensions.

Previous steps [0.2](#s0.2). Common results G, J.

Compactify the domain at infinity and normalize the target area to one. The pullback is exact on the three-sphere, so write it as $`dA`$. A change of primitive adds an exact one-form. Stokes' theorem gives the same $`\int A\wedge dA`$ on this closed domain. For a map of degree $`k`$ on the domain the integral multiplies by $`k`$. The explicit construction below uses a smooth radial cutoff followed by the Hopf fibration. Its spatial reflection reverses the integer while the integrated axial density is unchanged under pullback with unsigned volume.

The two coordinate circles used to normalize the fibration are regular fibres in the intermediate three-sphere. One may rotate the pair of target values before pulling back to avoid the collapsed exterior. This distinction prevents a spurious linking count at the constant boundary.

### Supporting argument J · Construct a linked map and test its size

**Exercise.** On a quiet exterior in three open spatial directions, construct smooth compactly supported deviations of unit absolute Hopf index. Check the initial internal charge. Does the index enforce a positive lower bound on static work or a stationary size? Use A–D and G before reading on.

**Construction.** Let $`\beta(s)=\exp[-1/(1-s^2)]`$ for $`0\le s<1`$, zero otherwise. Put
```math
 F(r)=\pi\frac{\int_r^1\beta(s)\,ds}{\int_0^1\beta(s)\,ds}\quad(0\le r\le1),\qquad F=0\quad(r>1).
```
For $`r=|(x,y,z)|`$ define
```math
 u=\cos F+i z\,\frac{\sin F}{r},\qquad v=(x+iy)\frac{\sin F}{r},\qquad
 N=(2\Re(\bar u v),2\Im(\bar u v),|u|^2-|v|^2),\qquad\Pi=0 .
```
At zero take the continuous limit. Since $`\pi-F`$ is odd near zero under smooth extension, both $`\cos F`$ and $`\sin F/r`$ have smooth even extensions there. All derivatives match the constant map at the outer boundary. The identity $`|u|^2+|v|^2=1`$ gives $`|N|=1`$. From B, $`V=0`$ on this initial slice and $`D=\det A\ge1`$. Both spatial momentum and internal charge vanish pointwise.

**Index.** Compactify the domain by one point. The map $`(u,v)`$ covers the unit three-sphere once in absolute degree. A regular point with $`-1<\Re u<1`$ has a unique radius by strict monotonicity of $`F`$ and a unique direction by the other three coordinates. The map from $`(u,v)`$ to $`N`$ is the Hopf fibration. Its pole fibres are the two coordinate circles, linked once. For example, the disk in the three-sphere given by $`\Im v=0`$, $`\Re v\ge0`$ spans $`v=0`$ and intersects $`u=0`$ transversely once. By pullback of the Hopf integral in G, precomposition multiplies the index by the degree of the domain map. Thus $`|H|=1`$. Spatial reflection changes the sign, leaving the initial internal charge zero.

**Test.** For $`\lambda>0`$ the profile $`N(x/\lambda)`$ has the same index and compact exterior. By D its static work increases strictly with $`\lambda`$. For $`0<\lambda\le1`$ it is bounded above by
```math
 \lambda\int_{|x|\le1}\sqrt{1+C+B^2}\,d^3x ,
```
using the original profile's $`C,B`$. The right-hand side tends to zero. Since $`e\ge0`$ and zero static work forces a constant map, the static infimum in this class is zero and is unattained in the unit sector. This is a sequence of initial states. It supplies no collapse time and no verdict on a moving, rotating or continually exchanging solution.

**Boundary.** Linking parity does not determine the sign of a local charge.

<a id="s7.2"></a>
## 7.2 · Can linking fix the size?

**Obstruction** · smooth compact disturbances of a constant exterior in three dimensions · freely dilatable compact static competitors · separate competitor class or action, never an input to a pure-root claim.

Previous steps [7.1](#s7.1). Common results D, J.

Under dilation the class remains fixed. For the compact profile the term of order $`\lambda`$ in the shrinking static energy is $`\lambda\int B`$ with $`B`$ the product of the two singular values, by dominated convergence applied to the energy divided by $`\lambda`$. An upper bound of that order already rules out a positive topological floor. The strict derivative test below also excludes a nonconstant critical point when this variation is admissible. Neither conclusion predicts a collapse time.

For comparison only, writing the corrected static density as $`[(\sqrt D-1)+\alpha(D-1)]/(1+2\alpha)`$ adds a term proportional to $`\alpha\int B^2/\lambda`$. The limits in $`\alpha`$ and $`\lambda`$ cannot be interchanged along this family. Sending $`\lambda`$ to zero first at fixed positive correction makes the energy diverge, whereas setting the correction to zero first sends it to zero. A preferred scale at positive correction cannot be carried across this change without a new estimate.

### Supporting argument D · A size obstruction for static data

In three dimensions let $`a_1\ge a_2\ge0`$ be the two singular values of the spatial derivative. Write $`C=a_1^2+a_2^2`$, $`B=a_1a_2`$. For static data $`N(x/\lambda)`$ the energy in the original coordinates has integrand
```math
 \lambda\sqrt{\lambda^4+\lambda^2 C+B^2}-\lambda^3 .
```
The derivative is $`(3\lambda^4+2\lambda^2 C+B^2)/\sqrt{\lambda^4+\lambda^2C+B^2}-3\lambda^2`$. It is positive wherever $`C>0`$. To see this, square the two positive sides and subtract. The result is $`3\lambda^6 C+\lambda^4(4C^2-3B^2)+4\lambda^2 CB^2+B^4>0`$ since $`C\ge2B`$. Smooth compact disturbances over a constant exterior therefore have no nonconstant static critical point under freely allowed dilations in this branch. The scaling preserves linking. The proof extends when the dilation is an admissible variation and differentiation under the integral is justified. It does not cover fixed nonzero momenta, a prescribed transverse period, or a time-dependent remnant.

To see why another action matters, adding $`\alpha(D-1)/(1+2\alpha)`$ to the rescaled root energy adds a static term $`\alpha(\lambda C+B^2/\lambda)/(1+2\alpha)`$. For $`\alpha>0`$ and nonzero integrated $`B^2`$ this diverges as $`\lambda\downarrow0`$. This computation on one scaling family proves neither existence nor global minimality.

**Boundary.** Free static scaling makes no prediction about fixed nonzero momenta.

Further arguments with their own hypotheses · [264](#p264) · [299](#p299)

<a id="s7.3"></a>
## 7.3 · Which internal state was prepared?

**Construction** · smooth compact disturbances of a constant exterior in three dimensions.

Previous steps [7.1](#s7.1). Common results B.

Keep the compact map fixed on the slice and let $`\Pi_\sigma=\sigma\chi(u\times N)`$ with constant unit axis $`u`$ and a smooth nonnegative cutoff $`\chi`$ supported away from the exterior. Then
```math
Q_u=\sigma\int\chi|u\times N|^2,\qquad
E(\sigma)-E(0)=\int\frac{\sigma^2\chi^2(u\times N)^TA(u\times N)}
{\sqrt{\det A+\Pi_\sigma^TA\Pi_\sigma}+\sqrt{\det A}}.
```
The charge changes sign under $`\sigma\mapsto-\sigma`$ while the work remains the same. The initial determinant is positive by 0.2. The two velocities are opposite. These are admissible data, with no assertion of a stationary branch, a discrete spectrum or a common late remnant.

**Boundary.** No stationary internal levels follow from these data.

Further arguments with their own hypotheses · [359](#p359)

<a id="s7.4"></a>
## 7.4 · Do all signed records follow from totals?

**Construction** · smooth compact disturbances of a constant exterior in three dimensions.

Previous steps [7.3](#s7.3). Common results B, C.

One can even keep the integrated vector charge zero. Choose four disjoint smooth tangent pulses $`P_j`$ supported where the map is nonconstant. The four integrated vectors $`\int N\times P_j`$ are linearly dependent in dimension three. A nonzero linear combination of the pulses has zero integrated charge and, by disjoint support, nonzero local momentum somewhere. Negating it leaves the whole work density unchanged. To cancel three spatial momenta as well, use seven pulses and the six corresponding linear functionals. This constructs a nullspace at one slice. Additional constraints such as angular momentum need their own functionals. No relaxation law or persistence follows from the count.

**Boundary.** Finite totals do not determine the pulse order.

Further arguments with their own hypotheses · [359](#p359) · [448](#p448) · [490](#p490)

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

<a id="s5.5"></a>
## 5.5 · Which part of a tube can survive a disturbance?

Prior steps · [5.1](#s5.1) · [0.3](#s0.3)

Let a solid torus be swept by meridian disks. Suppose the side wall misses a connected open target patch C. The degree of each disk at a value in C is constant as the disk moves around the torus, by homotopy invariance with the boundary excluded. For almost every regular value, the preimage inside is a finite collection of oriented closed curves. The sum of their winding numbers around the torus is their algebraic intersection with the disk. If the degree is one, at least one component has nonzero winding. This proof allows oppositely oriented components and exchange of identities.

A cap $`N_3>h`$ has area $`2\pi(1-h)`$, or fraction $`(1-h)/2`$ of the target. For h=0.77 this equals 0.115. It is an area fraction, independent of how much work the curves carry. When the wall meets the cap, stop the argument. To restore it check the boundary and degree again. A coarse counter returning zero on ambiguous samples cannot certify loss. In record 33 the per-sample sufficient test for the fixed cap gives 17, 24 and 27 of 46 observations at disk radii 4.1, 4.5 and 4.9, although the less restrictive flag is true 45 times for each.

**Limit.** Degree controls a sum over components while the wall excludes the chosen values.

<a id="s7.5"></a>
## 7.5 · How long can two fixed regions share all values?

Prior steps · [5.5](#s5.5) · [7.1](#s7.1)

Take energy density $`e=H-1`$ and total E on the quiet exterior. With z normal to two planes separated by g write $`s=S_z`$, $`Z=|N\cdot(N_x\times N_y)|`$ and $`U=|N_x|^2+|N_y|^2`$. The stress identity
```math
e-2Z-T_{zz}=\frac{(e-Z)^2-s^2+U-2Z}{H}\ge0
```
uses $`e\ge Z+|s|`$ and $`U\ge2Z`$. The former follows by minimizing $`H\mp s`$ in momentum and bounding the transverse area factor by $`1+Z`$. For every value carried across the gap by one closed component, almost every intervening plane has at least two intersections. If their target area is m, the integral of Z in the slab is at least $`2gm`$.

Clamp z to the interval $`[-g/2,g/2]`$ to form ψ. Then $`|\int\psi s|\le gE/2`$ and its derivative is the slab integral of $`T_{zz}`$, at most $`E-4gm`$. Full coverage means $`m=4\pi`$. It costs at least $`8\pi g`$ at an instant. If maintained for time τ at $`E<16\pi g`$, integration yields $`\tau\le gE/(16\pi g-E)`$. In units of target area these two thresholds are 2g and 4g. Neither sufficient energy nor a large linking number ensures retention.

**Limit.** The duration bound uses a quiet exterior and simultaneous full coverage across a fixed gap.

Further arguments with their own hypotheses · [554](#p554) · [568](#p568) · [569](#p569)

<a id="s7.6"></a>
## 7.6 · Can a mechanical tensor determine the linking integer?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [7.5](#s7.5). Common results B, C.

A nonvanishing internal moment and an extendible far frame permit reconstruction. Use the tensor to reconstruct the plane data and lift the frame through the exterior. Test the necessity of the nonvanishing condition by allowing two simple zero curves. Equal tensor histories can then hide different parities.

For the quantitative test use study 656 and inspect `bundle`, `curve`, `fold`, `jets`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The reconstruction requires the frame hypotheses everywhere used.

[Reproduction](../survival/README.md) · [Study 656](#p656)

<a id="s7.7"></a>
## 7.7 · Does the local degree travel with work?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [7.6](#s7.6). Common results B, C.

The minimum speed of a regular value can differ from the work velocity. Solve the linear constraint DN times velocity equals minus the time derivative using the least norm solution. Compare with current divided by work at the same event. Failure of the signal bound for a level velocity concerns an intersection of level sets.

For the quantitative test use study 657 and inspect `budgets`, `far`, `points`, `wall`. Keep the limiting argument separate from the sampled calculation.

**Limit.** An integer supplies no common material trajectory.

[Reproduction](../survival/README.md) · [Study 657](#p657)

<a id="s7.8"></a>
## 7.8 · Can opposite local integers appear across a zero-work cut?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [7.7](#s7.7). Common results B, C.

A constant initial map can lead to integers +1 and −1 on separate sides with total zero. Cap each ball through a direction missed on its boundary. To change the integer the boundary must at some instant cover the target. Its degree is zero since it extends inside. Almost every regular value must then be covered at least twice with opposite signs. Integrating the area bound costs at least 8π in surface work.

For the quantitative test use study 659 and inspect `rays`, `wall`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The cut can carry topological change with zero normal work. Equal initial budgets also allow a zero-output control.

[Reproduction](../survival/README.md) · [Study 659](#p659)

<a id="s7.9"></a>
## 7.9 · Do equal budgets predict the next acceleration?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [7.8](#s7.8). Common results B, C.

Two separated outputs with equal marks and integrated budgets can accelerate differently. Differentiate the first moment twice. The second derivative samples the change of current. At a fixed separating plane compare traction with normal work flux. The former can be nonzero when the latter vanishes.

For the quantitative test use study 660 and inspect `disk`, `jet`, `pulse`. Keep the limiting argument separate from the sampled calculation.

**Limit.** A late snapshot does not select an equation for a point centre.

[Reproduction](../survival/README.md) · [Study 660](#p660)

<a id="s7.10"></a>
## 7.10 · Can a zero-index probe read a remote sign?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [7.9](#s7.9). Common results B, C.

A short transmitted arc sampled across the source can recover the integer in a controlled family. Retain both transverse components and their ordering on the arc. Compare the reconstructed winding with the source while reversing its orientation and keeping the probe index zero.

For the quantitative test use study 661 and inspect `jets`, `local`, `sweep`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The method needs spatially resolved data and the stated probe regime.

[Reproduction](../survival/README.md) · [Study 661](#p661)

<a id="s7.11"></a>
## 7.11 · Can one smooth angle produce arbitrary opposite integers?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [7.10](#s7.10). Common results B, C.

For each prescribed integer k a constant map and compact variation of velocity direction at constant speed give k and −k after one far-field turn. On a transverse disk choose an axis map of degree −k with constant rim. Undo the background in the associated rotation through 2π. Its lifted history has index k. Approximate the path by short cycles of rotations of unit tangent speed. Reconstruct the initial angle from the characteristic problem and enlarge the transverse support to preserve the index under continuous dependence.

For the quantitative test use study 685 and inspect `pulses`, `rays`, `walls`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The compact initial angle is designed. Neither the integer nor its probability is selected dynamically.

[Reproduction](../survival/README.md) · [Study 685](#p685)

<a id="s7.12"></a>
## 7.12 · Does the sign of a local link determine three moment signs?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [7.11](#s7.11). Common results B, C.

All sixteen strict sign choices for linking, two components of internal excess and one spatial moment occur at fixed direction of transport. Fix the coordinate axes and compare simultaneous signs on a common positive interval. Count the joint sign tuples rather than combining separate one-component examples.

For the quantitative test use study 686 and inspect `cut`, `rays`, `signs`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The signs do not determine universal magnitudes or an interaction law.

[Reproduction](../survival/README.md) · [Study 686](#p686)

<a id="s7.13"></a>
## 7.13 · Can an outgoing linked portion have a stationary centre?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [7.12](#s7.12). Common results B, C.

A marked outer output can have zero impulse, nonzero internal moment and a stationary work centre for a radius-scale time. Exclude the inner counterpropagating band when computing the outer portion. Compare its centre with the radial second moment. Symmetry can hold the former fixed as the latter increases.

For the quantitative test use study 687 and inspect `angles`, `cap`, `transport`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The outer portion expands. The time bound scales with its initial size.

[Reproduction](../survival/README.md) · [Study 687](#p687)

<a id="s7.14"></a>
## 7.14 · Can the leading work loss vanish throughout an interval?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [7.13](#s7.13). Common results B, C.

For the outgoing thin spherical band that condition forces zero integer and zero internal moment along each ray. Compare cancellation on an open interval with vanishing of a prescribed finite number of derivatives on one slice. The latter is possible with a different input for each order.

For the quantitative test use study 690 and inspect `evolution`, `integral`, `mono`. Keep the limiting argument separate from the sampled calculation.

**Limit.** Cancellation at one time cannot be extrapolated to a lossless interval.

[Reproduction](../survival/README.md) · [Study 690](#p690)

<a id="details"></a>
## Selected studies

These are excerpts from the local treatments. For the notation preceding an excerpt, follow its source link. Numbers refer to the study sequence. Omitted material remains omitted. Where the argument depends on a missing table or a separate calculation the excerpt cannot certify that step.

<a id="p264"></a>
[Source 264](../studies/LXXI.md#p264) · [Contents](#main)

## 4. Open-Space Topological Return, Hopf-Linked Concentration, Round-Tube Exclusion, and Adjacent-Doubling Binding (Package 264)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Open-Space Rotor Budget, Identical-Budget Linked vs. Unlinked Tori, Axial-Slide Erasure, Positive-$`\beta`$ Hopf Concentration, and Leading-Cost Limit).**
*Consider smooth Cauchy data $`(N, \Pi)`$ on open $`\mathbb{R}^3`$ ($`D > 0`$) coinciding outside a free compact set with the homogeneous equatorial rotor $`R_3(r\tau) e_1`$ ($`0 < r < 1`$, $`b = 1 - r^2`$, $`q_0 = r(l/\sqrt{b} + 2\beta)`$), with global excess budgets $`\mathbf{Q} = \int(\mathbf{q} - q_0 e_3)`$, $`\mathbf{P} = \int S`$, and reduced work $`W = \int[e - e_\infty - r(q_3 - q_0)]`$. Let $`X = \int\lvert B\rvert`$, $`Y = \int\lvert B\rvert^2`$, and let $`H = (4\pi)^{-2}\int A \cdot B \in \mathbb{Z}`$ ($`\nabla \times A = B`$) be the compactified Hopf invariant on $`S^3`$:*

1. *(Global lower bound and free charge adjustment.) Evaluating the Legendre supporting tangent at $`N_\tau = r K`$ yields $`D_* = \det(C + V V^{\mathsf{T}}) \ge (c + \lvert B\rvert)^2`$ and*

```math
W \ge \int \bigl[F_\alpha(D_*) - F_\alpha(b)\bigr] \ge l X + \beta Y + \frac{1}{2} l r^2\int N_3^2 + \beta b\int\lvert\nabla N\rvert^2.
```

   *Any fixed finite $`\mathbf{Q}`$-shift can be inserted on a distant ball of radius $`L`$ via $`N = R_2(\delta f_L) e_1`$, $`\Pi = q_0 e_2 + \epsilon_2 f_L(e_2 \times N) + \epsilon_3 f_L(e_3 \times N)`$ ($`r > 0`$) with $`\mathbf{P} = 0`$ and cost $`O(L^{-3}) \to 0`$, so the infimum $`I_h(\beta, r) = \inf\{W : H = h, \mathbf{P} = 0, \mathbf{Q} = 0\}`$ is independent of any prescribed finite $`\mathbf{Q}`$ (while $`\mathbf{P}`$ cannot be shifted for free).*
2. *(Identical-budget linked vs. unlinked tori, separation-gap bound, and barrier-free slide erasure.) Place two smooth toroidal tubes of radius $`a = R/5`$ around $`c_1(u) = R(\cos u, \sin u, 0)`$ and $`c_2(v) = R(d + \cos v, 0, -\sin v)`$ with cross-sectional profile $`f = 2\,\mathrm{atan2}(e^{-s^2/(1-s^2)}, s)`$, $`N = (\cos f, \sin f\cos\theta, \sigma\sin f\sin\theta)`$ ($`\sigma = \pm 1`$), $`\Pi = 0`$ inside $`\lvert x\rvert \le 8 R`$, and radial compensation $`q_0 e_2(1 - \chi_R + \psi_R)`$ on $`[8 R, 12 R]`$ restoring $`\mathbf{Q} = \mathbf{P} = 0`$ identically with $`D > 0`$. Comparing $`d = 1`$ (linked) against $`d = 4`$ (unlinked) preserves $`W, E, \mathbf{Q}, \mathbf{P}`$, spatial momentum moments, and local gradient spectra identically, while the four pairwise fibre linking numbers sum to*

```math
H(d = 1) = 0 + \sigma_1\sigma_2 + \sigma_1\sigma_2 + 0 = 2\sigma_1\sigma_2, \qquad H(d = 4) = 0.
```

   *Whenever two disjoint toroidal carriers each contain a linked regular-colour preimage circle across full $`S^2`$ separated by gap $`g > 0`$, Gauss's linking formula $`1 \le L_1 L_2/(4\pi g^2)`$ gives $`W \ge l X \ge 16\pi^{3/2} l g`$ (valid while carriers remain disjoint; ceases upon contact/reconnection). Conversely, for any compactly supported axisymmetric $`\Pi = 0`$ map $`M(\rho, z)`$ (independent of $`\varphi`$), the smooth axial-slide family $`N_\delta(\rho, \varphi, z) = M(\sqrt{\rho^2 + \delta^2}, z)`$ satisfies $`\rho\,d\rho = g\,dg`$ and $`D_\delta = 1 + \lvert M_z\rvert^2 + (1 - \delta^2/g^2)(\lvert M_g\rvert^2 + \lvert\Omega(M_g, M_z)\rvert^2)`$ ($`g \ge \delta`$), strictly decreasing $`W`$ to $`0`$ through the axis (erasing the unlinked $`d = 4`$ pair at $`\delta = 6 R/5`$, followed by linear contraction of the outer shell to the rotor with $`\mathbf{Q} = \mathbf{P} = 0`$; for $`d = 1`$, the slide initiates a strict local descent until carrier contact, where $`H = \pm 2`$ forbids continuation to $`H = 0`$).*
3. *(Positive-$`\beta`$ Hopf lower bound, uniform ball concentration, and exact leading open-space limit.) Using $`A = \nabla \times (-\Delta)^{-1} B`$ and splitting the Biot–Savart kernel at scale $`\delta > 0`$ gives $`16\pi^2\lvert h\rvert \le \delta Y + X^2/(4\pi\delta^2)`$, optimizing to $`16\pi^2\lvert h\rvert \le C(X Y)^{2/3}`$ ($`C = 3/[2(2\pi)^{1/3}]`$) and hence, for all $`0 < \beta < 1/2`$,*

```math
W \ge 2\sqrt{l\beta}\left(\frac{16\pi^2}{C}\right)^{3/4}\lvert h\rvert^{3/4}.
```

   *Moreover, whenever $`W \le M`$ and $`h \neq 0`$, setting $`K = 16\pi^2\lvert h\rvert`$, $`d_0 = K\beta/(4 M)`$, $`D_0 = M/(l\sqrt{\pi K})`$, and $`X_R^* = \sup_y\int_{\lvert x - y\rvert \le R}\lvert B(x)\rvert dx`$ enforces simultaneous non-collapse and non-evaporation:*

```math
X_{D_0}^* \ge \frac{2\pi K d_0^2 l}{M}, \qquad \sup_y W(B_{D_0}(y)) \ge l X_{D_0}^*, \qquad \lvert\mathrm{supp}\,B\rvert \ge \frac{X^2}{Y} \ge \left(\frac{K}{C}\right)^3 \frac{\beta^3}{M^3}.
```

   *At $`M = O(\sqrt{\beta})`$, both lengths scale as $`\sqrt{\beta}`$, a moving ball of radius $`O(\sqrt{\beta})`$ retains $`\Theta(\sqrt{\beta})`$ reduced work, and the support volume stays $`\Omega(\beta^{3/2})`$ (at $`\beta = 0`$, scaling $`s \downarrow 0`$ gives $`I_h(0, r) = 0`$ even for $`h \neq 0`$). For every fixed $`0 < r < 1`$ and integer $`h \neq 0`$, shrinking a smooth compact map by $`\sqrt{\beta}`$ eliminates the $`O_r(\beta^{3/2})`$ shell cost and proves*

```math
\lim_{\beta \downarrow 0} \frac{I_h(\beta, r)}{\sqrt{\beta}} = \mu_h := \inf_{H = h} 2\sqrt{X Y} = \inf_{H = h}(X + Y).
```

**Theorem 4.2 (Uniform Exclusion of Linked Round/Curved Tubes at $`H = 2`$, Two-Sided $`\lvert h\rvert^{3/4}`$ Records, and Forced Adjacent-Doubling Binding).**
*Within the same open-space rotor setting ($`0 < r < 1`$, $`\mathbf{Q} = \mathbf{P} = 0`$):*

1. *(Exclusion of two linked round or moderately curved full-flux tubes.) Suppose two disjoint embedded tubes of constant normal-disk radii $`a_i < R_i`$ around linked circular axes (or arbitrary smooth linked axes of lengths $`L_i`$ with $`a_i\max\lvert\kappa_i\rvert \le 2/3`$, for which radial projection from a convex-hull point yields $`L_i \ge 2\pi(a_1 + a_2)`$) each carry average absolute algebraic flux $`\ge 4\pi`$ across their normal disks at total $`H = \pm 2`$. Projecting $`f = \lvert B\rvert/\langle\lvert B\rvert\rangle`$ onto $`\{1, 1/w - 1\}`$ in the $`w`$-weighted inner product ($`M = \langle w f\rangle, T = \langle w f^2\rangle`$, $`c = (\langle 1/w\rangle - 1)^{-1}`$) yields $`M T \ge 18/35`$ when $`\delta_i = a_i/R_i \le 2/3`$ (and $`M T \ge 79/88`$ for the thinner tube when one $`\delta_i > 2/3`$, since $`\delta_1 + \delta_2 \le 1`$). Summing the geometric means gives uniformly*

```math
\frac{W}{\sqrt{\beta}} \ge 32\pi^2\sqrt{l}\,\min\!\left\{4\sqrt{\frac{18}{35}},\,3\sqrt{\frac{79}{88}}\right\} \ge 897.7247278\sqrt{l} > 64\sqrt{2}\,\pi^2\sqrt{l}.
```

   *By contrast, composing inverse stereographic projection $`\mathbb{R}^3 \to S^3 \subset \mathbb{C}^2`$ with the Hopf map yields $`\lvert B\rvert = 16/(1 + \rho^2)^2`$, $`X = 16\pi^2`$, $`Y = 32\pi^2`$, $`2\sqrt{X Y} = 32\sqrt{2}\,\pi^2`$; cutting off outside $`L \gg 1`$ and placing two disjoint copies gives*

```math
\limsup_{\beta \downarrow 0} \frac{W_{\mathrm{two}}}{\sqrt{\beta}} \le 64\sqrt{2}\,\pi^2 \le 893.2946176.
```

   *Hence at sufficiently small $`\beta > 0`$, **every** linked two-tube configuration in this class is strictly beaten by two separated $`H = 1`$ units (ruling out two independent round full-flux tubes as a free $`H = 2`$ optimum, without deciding whether an unconstrained single $`H = 2`$ map beats $`2\mu_1`$).*
2. *(Two-sided $`\lvert h\rvert^{3/4}`$ growth and infinitely many strict-binding partition records.) Composing a compact $`H = 1`$ template with an $`n`$-fold target cover supported on $`n`$ disjoint disks in a coordinate square away from $`e_1`$ (derivative $`O(\sqrt{n})`$, $`H = n^2`$) and rescaling to size $`\sqrt{\beta n}`$ establishes for $`0 < \beta \le \beta_0 < 1/2`$, $`0 < r < 1`$*

```math
c_{\beta_0}\sqrt{\beta}\,\lvert h\rvert^{3/4} \le I_h(\beta, r) \le C_{r, \beta_0}\sqrt{\beta}\,\lvert h\rvert^{3/4}
```

   *(and analogously $`c\lvert h\rvert^{3/4} \le \mu_h \le C\lvert h\rvert^{3/4}`$). Taking $`A_h = \mu_h`$ or $`I_h(\beta, r)`$, infinitely many $`n = 2^j`$ satisfy $`A_{2 n}/(2 A_n) \le 2^{-1/4} + \varepsilon`$, and taking the first minimizer $`h \ge n`$ on the tail of any strict record of $`A_n/n`$ produces infinitely many $`h > 0`$ satisfying strict binding against **every** non-trivial topological splitting:*

```math
A_h < A_{k_1} + \dots + A_{k_m}, \qquad \sum_{i=1}^m k_i = h, \quad m \ge 2, \quad k_i \in \mathbb{Z} \setminus \{0\}
```

   *(for $`\mu_h`$ and hence small $`\beta`$, this holds even against separated balls carrying arbitrary opposite momenta, whereas for fixed finite $`\beta`$ with $`A_h = I_h`$ it compares separated parts each having $`\mathbf{P} = 0`$; arbitrary finite $`\mathbf{Q}`$ transfers are allowed in both cases).*
3. *(Smoothed $`n`$-fold cover bound, forced adjacent-doubling alternative, and collar-collapse stability.) Composing any smooth compact map of charge $`h`$ with the polar-smoothed target map $`(f, \theta) \mapsto (\tilde{f}, n\theta)`$ (where $`\tilde{f} = f\chi(f/\varepsilon)`$ near $`e_1`$ and $`-e_1`$ preserves smoothness and $`e_1`$) sends $`H' = n^2 h`$, $`B' \to n B`$ in $`L^1 \cap L^2`$, $`X' \to n X`$, $`Y' \to n^2 Y`$, proving*

```math
\mu_{n^2 h} \le n^{3/2}\mu_h \qquad (n \ge 1, \; h \neq 0).
```

   *Setting $`b_h = \mu_{2 h}/(2\mu_h) > 0`$ immediately forces $`b_h b_{2 h} = \mu_{4 h}/(4\mu_h) \le 1/\sqrt{2}`$, and hence the unconditional adjacent-doubling strict-binding alternative:*

```math
\min(b_h, b_{2 h}) \le 2^{-1/4} < 1, \qquad 1 - 2^{-1/4} \ge 0.15910358.
```

   *In particular, at $`h = 1`$, either $`\mu_2`$ saves at least $`15.910358\%`$ over $`2\mu_1`$ or $`\mu_4`$ saves at least $`15.910358\%`$ over $`2\mu_2`$ (or both; unconditionally $`\mu_4 \le 2\sqrt{2}\,\mu_1 < 4\mu_1`$), persisting at sufficiently small $`\beta > 0`$ by Theorem 4.1(3). Finally, if outside disjoint balls a configuration stays within spherical cap radius $`\varepsilon`$ around $`e_1`$ (allowing arbitrary speeds and gradients on the collars), collapsing the cap via the flat-start area integral $`\tilde{s} = g(s)/g(1)`$, $`g(s) = \int_0^s\chi(v/\delta)\,dv`$ multiplies $`X, Y`$ by at most $`1 + O(\varepsilon^2)`$ and yields $`W \ge (1 - O(\varepsilon^2))\sqrt{l\beta}\sum_i \mu_{k_i}`$ (when the collapsed exterior has $`H = 0`$), extending strict binding beyond exact constancy between separated balls.*

### Tier II — Primary-JSON Verified Certificates (Package 264)

**Table 7.** Pairwise Gauss Linking Integrals for Linked ($`d = 1`$) and Separated ($`d = 4`$) Tori (`packet_264/raw/link.json`: $`\sigma_1 = +1`$, two regular colours $`s = 1/4, 1/2`$, angles $`0, \pi/3`$, showing all four pair contributions on $`n = 128`$, total $`H_{64}`$, $`H_{128}`$, and max mesh difference; max absolute deviation from exact integers $`2\sigma_2`$ or $`0`$ on $`n = 128`$ is $`\le 2.221 \times 10^{-16}`$).

| $`d`$ | $`\sigma_2`$ | Term 11 | Term 12 | Term 21 | Term 22 | $`H_{64}`$ | $`H_{128}`$ | Mesh Diff. |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `1` | `-1.42205576e-17` | `1` | `1` | `-1.558300623e-17` | `2` | `2` | `1.110223025e-16` |
| `1` | `-1` | `-1.42205576e-17` | `-1` | `-1` | `1.558300623e-17` | `-2` | `-2` | `1.110223025e-16` |
| `4` | `1` | `-1.42205576e-17` | `2.043672948e-18` | `2.724897264e-18` | `-1.37947924e-17` | `-2.179917811e-17` | `-2.324677978e-17` | `3.40612158e-18` |
| `4` | `-1` | `-1.42205576e-17` | `-1.362448632e-18` | `-2.724897264e-18` | `1.37947924e-17` | `-1.089958906e-17` | `-4.513111094e-18` | `2.810050304e-18` |

**Table 8.** Leading Open-Space Cost Comparison at $`H = 2`$ (`packet_264/raw/price.json` and `packet_264/raw/alternative.json`: scale-optimized $`\sqrt{\beta}`$-coefficient; `LINK` lists combined $`X, Y`$ of both tubes, while `ROUND` lists single-copy $`X = 16\pi^2, Y = 32\pi^2`$ and the pair coefficient $`64\sqrt{2}\,\pi^2 = 893.2946176`$, strictly below the uniform round-tube lower bound `897.7247278`; guaranteed adjacent-doubling saving $`1 - 2^{-1/4} = 15.910358\%`$; normal-disk degree on `n = 32, 64` is `1.00000000109` and `1`).

| Map | $`n`$ | $`X`$ | $`Y`$ | Pair Coeff. |
|---|---:|---:|---:|---:|
| `LINK` | `32` | `157.9136706` | `24021.04041` | `3895.253862` |
| `LINK` | `64` | `157.9136704` | `24021.04041` | `3895.25386` |
| `ROUND` | `24` | `157.9136704` | `315.8273408` | `893.2946176` |
| `ROUND` | `48` | `157.9136704` | `315.8273408` | `893.2946176` |

**Table 9.** Rotor-Compensation Shell Background Cost (`packet_264/raw/shell.json`: rate $`r = 1/3`$, radius $`R = 1`$; scales as $`R^3`$ with exact zero transverse $`\mathbf{Q}`$ and $`\mathbf{P}`$ by radial symmetry; fine $`\lvert Q_3\rvert \le 3.980 \times 10^{-13}`$).

| $`\beta`$ | $`c`$ | $`W_{32}`$ | $`W_{64}`$ | $`\min D`$ | Fine $`Q_3`$ Excess |
|---:|---:|---:|---:|---:|---:|
| `0` | `1.692153545` | `295.1116758` | `295.1116758` | `0.524669614` | `2.273736754e-13` |
| `0.0001` | `1.692153545` | `295.1149698` | `295.1149698` | `0.5246478181` | `2.273736754e-13` |
| `1e-06` | `1.692153545` | `295.1117087` | `295.1117087` | `0.5246693961` | `3.410605132e-13` |
| `1e-08` | `1.692153545` | `295.1116761` | `295.1116761` | `0.5246696118` | `3.97903932e-13` |

**Table 10.** Global Dilation of the Prepared Linked Configuration (`packet_264/raw/price.json` and `packet_264/raw/shell.json`: tube-only cost at $`n = 32, 64`$, total cost $`W_{\mathrm{tubes}} + W_{\mathrm{shell}} R^3`$ at $`n = 64`$, and total log-scale derivative $`\partial_{\log R} W_{\mathrm{total}}`$ at $`n = 64`$; each $`\beta > 0`$ block ends at the leading optimal radius $`R_* = \sqrt{\beta Y/X}`$, demonstrating positive-to-negative slope reversal at small $`R`$ for $`\beta > 0`$ vs. strictly positive collapse slope at $`\beta = 0`$).

| $`\beta`$ | $`R`$ | Tubes $`n = 32`$ | Tubes $`n = 64`$ | Total $`n = 64`$ | Slope $`n = 64`$ |
|---:|---:|---:|---:|---:|---:|
| `0` | `0.01` | `1.579145526` | `1.579145667` | `1.579440779` | `1.580047547` |
| `0` | `0.1` | `15.79721843` | `15.7972202` | `16.09233187` | `16.69295125` |
| `0` | `1` | `160.9031285` | `160.9025079` | `456.0141837` | `1051.057326` |
| `0.0001` | `0.01` | `241.7898962` | `241.7898964` | `241.7901915` | `-238.6300099` |
| `0.0001` | `0.1` | `39.82172375` | `39.82172552` | `40.11684049` | `-7.324616444` |
| `0.0001` | `1` | `163.3392955` | `163.338675` | `458.4536448` | `1048.698203` |
| `0.0001` | `0.1233349161` | `38.96726589` | `38.96727886` | `39.52094679` | `1.694235149` |
| `1e-06` | `0.01` | `3.981253032` | `3.981253174` | `3.981548286` | `-0.8220530275` |
| `1e-06` | `0.1` | `16.03746348` | `16.03746525` | `16.33257696` | `16.45277557` |
| `1e-06` | `1` | `160.9274902` | `160.9268695` | `456.0385783` | `1051.033734` |
| `1e-06` | `0.01233349161` | `3.895274156` | `3.895274409` | `3.895828071` | `0.001711508495` |
| `1e-08` | `0.01` | `1.603166601` | `1.603166742` | `1.603461854` | `1.556026542` |
| `1e-08` | `0.1` | `15.79962088` | `15.79962265` | `16.09473432` | `16.69054949` |
| `1e-08` | `1` | `160.9033721` | `160.9027515` | `456.0144276` | `1051.05709` |
| `1e-08` | `0.001233349161` | `0.3895254138` | `0.3895254126` | `0.3895259662` | `1.729442295e-06` |

**Table 11.** Barrier-Free Axial-Slide Contraction of Unlinked Rings (`packet_264/raw/price.json`: $`R = 1`$, two tubes minus the constant outer compensation shell, strictly decreasing across all four $`\beta`$ values to exact zero at $`\delta = 1.2`$, with worst coarse-vs-fine relative grid difference).

| $`\delta`$ | $`\beta = 0`$ | $`\beta = 10^{-4}`$ | $`\beta = 10^{-6}`$ | $`\beta = 10^{-8}`$ | Mesh Diff. |
|---:|---:|---:|---:|---:|---:|
| `0` | `160.9025079` | `163.338675` | `160.9268695` | `160.9027515` | `3.833447356e-06` |
| `0.1` | `160.102383` | `162.5141887` | `160.126501` | `160.1026242` | `3.843423099e-06` |
| `0.2` | `157.6769995` | `160.0157259` | `157.7003868` | `157.6772334` | `3.872896701e-06` |
| `0.3` | `153.5471079` | `155.7640531` | `153.5692774` | `153.5473296` | `3.920216195e-06` |
| `0.4` | `147.5646937` | `149.6111853` | `147.5851586` | `147.5648984` | `3.981499747e-06` |
| `0.5` | `139.480889` | `141.3083044` | `139.4991632` | `139.4810718` | `4.048354104e-06` |
| `0.6` | `128.8755022` | `130.4353027` | `128.8911002` | `128.8756582` | `4.103919212e-06` |
| `0.7` | `114.9792499` | `116.2230509` | `114.9916879` | `114.9793743` | `4.126138909e-06` |
| `0.8` | `96.04315529` | `96.92292186` | `96.05195296` | `96.04324327` | `4.311895594e-06` |
| `0.9` | `65.28857988` | `65.77084689` | `65.29340255` | `65.28862811` | `3.052775335e-06` |
| `1` | `31.30464064` | `31.48373089` | `31.30643154` | `31.30465855` | `3.95915452e-05` |
| `1.1` | `5.802681203` | `5.820024292` | `5.802854634` | `5.802682937` | `1.027788572e-06` |
| `1.2` | `0` | `0` | `0` | `0` | `0` |

---

<a id="p299"></a>
[Source 299](../studies/LXXX.md#p299) · [Contents](#main)

## 3. Quiet-Boundary Barrierless Hopf-Core Descent vs. Dynamical Retention and Virial Activity (Package 299)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Augmented $`2 \times 4`$ Minor Bounds, Exact Exterior Compensation Lemma, and Barrierless Fixed-Budget Core Descent at $`a = 0, \alpha = 0`$):**
*Work on open $`\mathbb{R}^3`$ at $`\alpha = 0`$ with quiet constant boundary $`N \to \mathbf{e}_3`$, $`B, \Pi \to 0`$ uniformly, finite $`E = \int e`$ and $`\int \lvert x\rvert e`$, and integrable $`\mathbf{q}`$ (or spherical-ball limit for $`\mathbf{Q}`$), carrying all `13` conserved slice budgets $`(E, \mathbf{P}, \mathbf{Q}, \mathbf{J}, \mathbf{K})`$.*

1. *(Augmented $`2 \times 4`$ minor inequalities and coordinated shrinking.) Adjoining the single computed column $`N \times \Pi`$ to $`B`$ produces a $`2 \times 4`$ matrix whose Frobenius norm squared is $`A = \lvert B\rvert^2 + \lvert\Pi\rvert^2`$ and whose sum of squared $`2 \times 2`$ minors is $`L^2 = \lvert\mathcal{B}\rvert^2 + \lvert S\rvert^2`$. Hence $`h^2 = 1 + A + L^2`$, $`A \ge 2 L`$, $`1 + L \le h \le 1 + A/2`$, pointwise $`e \ge \sqrt{\lvert S\rvert^2 + \lvert\mathcal{B}\rvert^2}`$, and globally $`E^2 - \lvert\mathbf{P}\rvert^2 \ge \bigl(\int\lvert\mathcal{B}\rvert\bigr)^2`$ (strictly $`E > \lvert\mathbf{P}\rvert`$ on every smooth map with $`H \neq 0`$). Under coordinated compression $`x = \lambda y`$, $`N_\lambda(x) = N(y)`$, $`\Pi_\lambda(x) = \Pi(y)/\lambda`$ ($`0 < \lambda \le 1`$), the Jacobian-weighted energy density $`g_\lambda = \lambda^3(\sqrt{1 + \lambda^{-2}A + \lambda^{-4}L^2} - 1)`$ obeys*

```math
g'_1 = \frac{3 + 2 A + L^2}{h} - 3 = e + \frac{2 + A - 2 h}{h} \ge e, \qquad \lambda g'_\lambda \ge g_\lambda, \qquad 0 \le g_\lambda \le \lambda e,
```

   *yielding $`E_\lambda \le \lambda E`$, $`\mathbf{P}_\lambda = \lambda\mathbf{P}`$, $`\mathbf{Q}_\lambda = \lambda^2\mathbf{Q}`$, $`\mathbf{J}_\lambda = \lambda^2\mathbf{J}`$, and $`g_\lambda/\lambda \to L`$ as $`\lambda \downarrow 0`$ while preserving $`H`$ by homotopy.*
2. *(Exact disjoint exterior compensation lemma.) Fix any excluded inner ball and any continuous family of target budget increments $`\delta(b, \mathbf{p}, \mathbf{q}, \mathbf{j}, \mathbf{c})`$ ($`0 \le \delta \le \delta_* \le 1`$) with strict causal margin $`b - \lvert\mathbf{p}\rvert \ge \gamma > 0`$ and finite limits at $`\delta = 0`$. Using compactly supported momentum-carrying profiles ($`(1, \beta_{\mathrm{ext}}\mathbf{n}, 0, \mathbf{z} \times \beta_{\mathrm{ext}}\mathbf{n}, \mathbf{z})`$, $`\beta_{\mathrm{ext}} \to 1`$) and axial-charge profiles ($`(1, \mathbf{0}, \pm D_L, \mathbf{0}, \mathbf{z})`$) placed across the six axis sites $`\mathbf{z} = \pm\mathbf{e}_j`$ at large radius $`R`$, augmented by two linear transverse-charge channels ($`u = 0`$) to attain full rank `13`, and forming `M` groups of `14` disjoint copies projected onto the kernel of the exact `13 × 14` tail differential (eliminating linear tail cross-terms identically), contraction mapping in $`C^1`$ ($`O(M^{-1/2}) + o_{R \to \infty; M}(1)`$) realizes all `13` increments **exactly** by a continuous smooth path supported in a single fixed exterior compact set (preserving $`H`$, with $`O(\sqrt{\delta})`$ norm increments and arbitrarily small local amplitude/first derivatives), even when the initial core has non-zero tails or degenerate constraint differential.*
3. *(Barrierless descent path and iso-energetic core stopping.) From **any** smooth $`H = 1`$ state in this class and any $`\lvert\mathbf{P}\rvert < b_* \le E`$ and $`0 < \lambda_* \ll 1`$, there exists a continuous path of smooth Cauchy data ($`0 \le \delta \le 1 - \lambda_*`$, $`\lambda = 1 - \delta`$, compactly supported deformation in one fixed compact set, annular tail cut-off $`\xi(r/A_0)`$ supported inside $`(A_0, 5 A_0)`$ ($`1`$ on $`[2 A_0, 4 A_0]`$, $`0`$ outside $`(A_0, 5 A_0)`$, leaving the initial tail untouched outside $`5 A_0`$ for the exterior compensation lemma) controlled by Hardy's bound $`\int_{r > A_0}\lvert N - \mathbf{e}_3\rvert^2/r\,dy \le C\int_{r > A_0} r\lvert\partial_r N\rvert^2\,dy`$) preserving $`(H, \mathbf{P}, \mathbf{Q}, \mathbf{J}, \mathbf{K})`$ identically with exact total energy*

```math
E_{\mathrm{all}}(\delta) = (1 - \delta)E + \delta b_*.
```

   *At the endpoint $`\delta = 1 - \lambda_*`$, the entire Hopf invariant $`H = 1`$ resides inside a ball of radius $`2 A_0\lambda_*`$ with $`\Pi \equiv 0`$ and energy $`O(\lambda_*)`$, separated from the topologically trivial exterior by an exact vacuum collar $`2\lambda_* A_0 \le \lvert x\rvert \le 4 A_0`$. Consequently,*

```math
\inf_{H=1,\mathbf{P},\mathbf{Q},\mathbf{J},\mathbf{K}} E = \lvert\mathbf{P}\rvert \quad (\text{unattained}), \qquad \left.\frac{d^2 E_{\mathrm{all}}}{d\varepsilon^2}\right|_0 = -2(E - b_*) < 0 \quad (\delta = \varepsilon^2,\; b_* < E),
```

   *excluding even local energy minima under unrestricted compact perturbations (while at $`b_* = E`$ all `13` conserved budgets remain identically constant along the path). This is a path in initial-data space, not a dynamical time trajectory; it does not apply under a fixed bounded variation domain or fixed exterior.*

**Theorem 3.2 (Dynamical Hopf Area-Density Bound, Corrected Virial-Activity Floor, and Immediate Contraction of a Stopped Core at $`a = 0, \alpha = 0`$):**
*Under unmodified $`\mathcal{L}_0`$ dynamics on open $`\mathbb{R}^3`$ ($`a = 0, \alpha = 0`$):*

1. *(Sharp-scaling Hopf area-density lower bound.) Suppose a core is surrounded by a constant-value collar of $`N`$ (extended constantly outside to define a local integer Hopf invariant $`H`$), with interior budgets $`(E_{\mathrm{in}}, \mathbf{P}_{\mathrm{in}})`$, area integral $`M = \int\lvert\mathcal{B}\rvert`$, and finite area-density supremum $`B_* = \|\mathcal{B}\|_\infty`$. Splitting the Biot–Savart kernel of $`16\pi^2 H = \int A_{\mathrm{pot}} \cdot \mathcal{B}`$ at $`R = (M/(2\pi B_*))^{1/3}`$ gives $`\|A_{\mathrm{pot}}\|_\infty \le B_* R + M/(4\pi R^2)`$, $`\lvert H\rvert \le C_H B_*^{2/3} M^{4/3}`$, and therefore*

```math
\sqrt{E_{\mathrm{in}}^2 - \lvert\mathbf{P}_{\mathrm{in}}\rvert^2} \ge M \ge C_H^{-3/4}\frac{\lvert H\rvert^{3/4}}{\sqrt{B_*}}, \qquad C_H = \frac{3}{32\pi^2 (2\pi)^{1/3}},
```

   *together with positive support volume $`\lvert\{\mathcal{B} \neq 0\}\rvert \ge C_H^{-3/4}\lvert H\rvert^{3/4}/B_*^{3/2}`$ and the general area-density lower bound $`B_* \ge C_H^{-3/2}\lvert H\rvert^{3/2}/(E_{\mathrm{in}}^2 - \lvert\mathbf{P}_{\mathrm{in}}\rvert^2)`$. Thus draining the interior energy of a localized $`H \neq 0`$ core requires $`B_* \to \infty`$ (and whenever $`E_{\mathrm{in}} = O(\lambda)`$ — in particular when rescaling a fixed static compact map by $`\lambda \downarrow 0`$, where $`M_\lambda = \lambda M_1`$, $`E_\lambda/\lambda \to M_1`$, and $`B_{*,\lambda} \sim \lambda^{-2}`$ — the $`B_*^{-1/2}`$ scaling of the bound is exact).*
2. *(Corrected virial-activity identity and mandatory internal kinetic activity.) Direct expansion of $`\mathrm{tr}\,T = 3 - (3 + 2\lvert B\rvert^2 + \lvert\mathcal{B}\rvert^2 - \lvert S\rvert^2)/h`$ and $`\Pi \cdot U = (\lvert\Pi\rvert^2 + \lvert S\rvert^2)/h`$ yields the exact pointwise identity (corrected in `packet_299/CORRECTION.md`, removing an erroneous $`\lvert\Pi\rvert^2/h`$ term from an intermediate draft):*

```math
2\Pi \cdot U = e + \mathrm{tr}\,T + \mathcal{R}, \qquad \mathcal{R} = \frac{2 + A - 2 h}{h} \ge 0.
```

   *On any moving window $`\Omega(t)`$ with center $`X(t)`$, velocity $`c = \dot{X}`$, relative coordinate $`y = x - X(t)`$, outward boundary normal speed $`v_b`$, and $`V = \int_\Omega y \cdot S`$,*

```math
2\int_\Omega \Pi \cdot U = E_\Omega + \dot{V} + c \cdot \mathbf{P}_\Omega + \oint_{\partial\Omega} y \cdot (T\nu - v_b S) + \int_\Omega \mathcal{R},
```

   *giving the finite-time stationary-ball gate $`2\langle\int_\Omega \Pi \cdot U\rangle \ge \langle E_\Omega\rangle - 2 R E_*/\tau - \langle\lvert\oint y \cdot T\nu\rvert\rangle`$ ($`\sup E_\Omega \le E_*`$). For any isolated globally smooth persistent remnant drifting uniformly at $`c = \mathbf{P}/E`$ with bounded $`V`$ and vanishing boundary stress flux,*

```math
2\liminf_{\tau \to \infty}\left\langle\int \Pi \cdot U\right\rangle \ge E + \frac{\lvert\mathbf{P}\rvert^2}{E} \qquad \Bigl(\ge E \text{ in rest frame, i.e., } \liminf\left\langle\int \Pi \cdot U\right\rangle \ge \frac{E}{2}\Bigr),
```

   *with equality in a resting periodic orbit requiring $`\mathcal{R} \equiv 0`$, i.e. $`B B^{\mathsf{T}} = (e - \lvert\Pi\rvert^2)I + \Pi\Pi^{\mathsf{T}}`$ on $`T_N S^2`$ and $`U = \Pi`$. For rigid resting isometries ($`N_t = \Omega \times N - (\omega \times x) \cdot \nabla N`$, $`\Omega \parallel \mathbf{e}_3`$, $`\mathbf{P} = 0`$), this reduces to $`\Omega \cdot \mathbf{Q} + \omega \cdot \mathbf{J} \ge E/2`$. Finally, releasing the stopped endpoint core ($`\Pi = 0`$, $`V(0) = 0`$, $`\mathbf{P}_{\mathrm{in}} = 0`$) inside its vacuum collar forces immediate energy-moment contraction $`\dot{V}(0) = -E_{\mathrm{in}} - \int\mathcal{R} < 0`$, excluding static persistence of $`\Pi = 0`$ on any open time interval.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 5–7)

*Table 5. Gaussian-grid convergence of the smooth compact $`H = +1`$ Hopf-map slice ($`f(r) = \pi\tanh(r/(1 - r^2))`$ on $`r < 1`$, $`\Pi = \Omega\mathbf{e}_3 \times N`$ at $`\Omega = 0.1, \lambda = 1, \theta = 1`$) across $`24 \times 20`$, $`48 \times 40`$, and $`96 \times 80`$ grids (`packet_299/raw/controls.json`, key `tests`, all `3` grids). Inter-grid discrepancy drops from $`8.413 \times 10^{-6}`$ (`24×20` vs. `48×40`) to $`3.649 \times 10^{-8}`$ (`48×40` vs. `96×80`); $`\lvert H - 1\rvert \le 6.412 \times 10^{-11}`$; pure-stdlib polar-vs-Cartesian energy/trace errors satisfy $`\le 8.398 \times 10^{-14}`$; the corrected virial identity of Theorem 3.2(2) holds to $`\le 4.855 \times 10^{-11}`$ (max across all `36` rows, and $`\le 4.118 \times 10^{-15}`$ on this moving row) while the rejected pre-correction formula fails strictly above $`3.418 \times 10^{-5}`$ across all `3` grids; the minimum available descent margin at $`b_* = (E + \lvert\mathbf{P}\rvert)/2`$ satisfies $`\ge 10.63`$ ($`10.63507596`$) with $`\min D = 1`$.*

| $`n`$ | $`m`$ | $`H`$ | $`E`$ | $`P_3`$ | $`Q_3`$ | $`J_3`$ | $`K_3`$ | $`M`$ | Margin | Old Virial Res. | Corrected Res. |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `24` | `20` | `1.00000000013` | `39.397387` | `-0.18728426` | `0.1028179964` | `0.1028179964` | `1.81604e-17` | `36.70846832` | `10.63517051` | `3.41859e-05` | `3.59435e-15` |
| `48` | `40` | `1` | `39.39748317` | `-0.1872842597` | `0.1028179966` | `0.1028179966` | `-1.16987e-18` | `36.70843977` | `10.63507553` | `3.45882e-05` | `3.42251e-15` |
| `96` | `80` | `1` | `39.39748347` | `-0.1872842597` | `0.1028179966` | `0.1028179966` | `4.57678e-17` | `36.70843933` | `10.63507596` | `3.44931e-05` | `4.11712e-15` |

*Table 6. Coordinated core-shrinking ($`\lambda \in \{1, 0.5, 0.01\}`$) and canonical-momentum turnoff ($`\theta = 0`$) budgets inside the $`H = +1`$ core prior to exterior replacement on the finest `96×80` grid (`packet_299/raw/controls.json`, key `tests[2]['rows']`, all `12` rows across $`\Omega \in \{0, 0.1, -0.1\}`$). Scaling identities $`M_\lambda = \lambda M_1`$, $`P_\lambda = \lambda\theta P_1`$, and $`Q_\lambda = J_\lambda = \lambda^2\theta Q_1`$ hold to $`\le 4.061 \times 10^{-17}`$, $`\le 2.165 \times 10^{-19}`$, and $`\le 1.695 \times 10^{-21}`$; at every $`\theta = 0`$ stopped core, $`\int\Pi \cdot U = 0`$ and $`\int\mathrm{tr}\,T < 0`$, confirming immediate moment contraction $`\dot{V}(0) < 0`$ in Theorem 3.2(2).*

| $`\Omega`$ | $`\lambda`$ | $`\theta`$ | $`E`$ | $`P_3`$ | $`Q_3`$ | $`M`$ | $`\int \mathrm{tr}\,T`$ | $`\int \Pi \cdot U`$ | $`\min D`$ |
|---|---|---|---|---|---|---|---|---|---|
| `0` | `1` | `1` | `39.39280999` | `0` | `0` | `36.70843933` | `-42.93322158` | `0` | `1` |
| `0` | `0.5` | `1` | `18.86386081` | `0` | `0` | `18.35421967` | `-19.61073764` | `0` | `1` |
| `0` | `0.01` | `1` | `0.3670995569` | `0` | `0` | `0.3670843933` | `-0.3671265768` | `0` | `1` |
| `0` | `0.01` | `0` | `0.3670995569` | `0` | `0` | `0.3670843933` | `-0.3671265768` | `0` | `1` |
| `0.1` | `1` | `1` | `39.39748347` | `-0.1872842597` | `0.1028179966` | `36.70843933` | `-42.91912178` | `0.009346182989` | `1` |
| `0.1` | `0.5` | `1` | `18.86621558` | `-0.09364212985` | `0.02570449915` | `18.35421967` | `-19.60365978` | `0.004709120023` | `1` |
| `0.1` | `0.01` | `1` | `0.367146805` | `-0.001872842597` | `1.028179966e-05` | `0.3670843933` | `-0.3669848497` | `9.448756762e-05` | `1` |
| `0.1` | `0.01` | `0` | `0.3670995569` | `0` | `0` | `0.3670843933` | `-0.3671265768` | `0` | `1` |
| `-0.1` | `1` | `1` | `39.39748347` | `0.1872842597` | `-0.1028179966` | `36.70843933` | `-42.91912178` | `0.009346182989` | `1` |
| `-0.1` | `0.5` | `1` | `18.86621558` | `0.09364212985` | `-0.02570449915` | `18.35421967` | `-19.60365978` | `0.004709120023` | `1` |
| `-0.1` | `0.01` | `1` | `0.367146805` | `0.001872842597` | `-1.028179966e-05` | `0.3670843933` | `-0.3669848497` | `9.448756762e-05` | `1` |
| `-0.1` | `0.01` | `0` | `0.3670995569` | `0` | `0` | `0.3670843933` | `-0.3671265768` | `0` | `1` |

*Table 7. Exact limiting `13 × 50` exterior compensation matrix reconstruction of Theorem 3.1(2) (`packet_299/raw/controls.json`, key `columns`, $`\beta_{\mathrm{ext}} = 0.9, D_L = 3`$, `6` axis sites $`\pm\mathbf{e}_j`$, `48` quadratic + `2` linear channels, all `13` budget components). Exact rational Gaussian elimination confirms the rank drop sequence `[13, 12, 7]` (full matrix, charge-pair omitted, single common site); all `48` quadratic weights are strictly positive with minimum weight $`\ge 9.421 \times 10^{-3}`$ (`0.0094212963`), and every target component is reconstructed within relative error $`\le 2.221 \times 10^{-16}`$.*

| Component | Target | Reconstructed $`(A w)_i`$ | Rel. Err. |
|---|---|---|---|
| $`E`$ | `1` | `1` | `2.22045e-16` |
| $`P_1`$ | `0.1` | `0.1` | `1.26162e-17` |
| $`P_2`$ | `-0.08` | `-0.08` | `0` |
| $`P_3`$ | `0.06` | `0.06` | `0` |
| $`Q_3`$ | `0.2` | `0.2` | `0` |
| $`J_1/R`$ | `0.01` | `0.01` | `6.87019e-18` |
| $`J_2/R`$ | `-0.02` | `-0.02` | `3.40142e-18` |
| $`J_3/R`$ | `0.01` | `0.01` | `5.15264e-18` |
| $`K_1/R`$ | `0.01` | `0.01` | `3.4351e-18` |
| $`K_2/R`$ | `0.01` | `0.01` | `1.71755e-18` |
| $`K_3/R`$ | `-0.01` | `-0.01` | `5.15264e-18` |
| $`Q_1`$ | `0.3` | `0.3` | `0` |
| $`Q_2`$ | `-0.1` | `-0.1` | `0` |

---

<a id="p359"></a>
[Source 359](../studies/XCV.md#p359) · [Contents](#main)

## 3. Package 359: Opposite Initial Accelerations of Linked Hopf Fibres, Meridian-Root Control, Concentration Growth, and Static Curvature Coincidence

### 3.1 Tier I — Exact Continuum Theorems (Package 359 `CORE.md`, `LINK.md`, `SIGN.md`, `ROOTS.md`, `STATIC.md`)

Take the single connected outer-truncated $`H = +1`$ Hopf map at scale $`\lambda > 0`$ ($`y = x/\lambda = (r\cos\phi, r\sin\phi, z)`$, $`d_0 = 1 + r^2 + z^2`$, $`Z_1 = 2 r e^{i\phi}/d_0`$, $`Z_2 = (2 z + i(r^2 + z^2 - 1))/d_0`$, $`N_1 + i N_2 = 2\bar Z_1 Z_2`$, $`a = N_3 = 8 r^2/d_0^2 - 1`$), flattened smoothly only outside $`\lvert y\rvert \ge K`$ (no interior cutout), so that on the core region $`B B^\top = L I_2`$, $`L = 16/(\lambda^2 d_0^2)`$, and $`l = \mathbf{b}/L = (2 r z, 2 r, 1 + z^2 - r^2)/d_0`$ in cylindrical orthonormal axes. Fix a compact polar cap near $`a = 1`$ (around the central ring $`r = 1, z = 0`$, where $`l_\phi > 0`$) and a smooth nonnegative amplitude $`u(r, z)\not\equiv 0`$ compactly supported in a small meridional disk at $`r > 0, z > 0, -1 < a < 1`$. Assign Cauchy velocity

```math
U = u(t_1\cos\theta + t_2\sin\theta), \qquad t_1 = \frac{e_3 \times N}{\lvert e_3 \times N\rvert}, \qquad t_2 = N \times t_1, \qquad \theta = m\phi + q a,
```

with integer $`m \ge 3`$ and colour-phase twist parameter $`q \in \mathbb{R}`$ (zero outside the rotated disk; no isolated spatial ballast). For a smooth nonnegative cap weight $`\chi(a)`$ equal to `1` on the colour image of $`\mathrm{supp}(u)`$ ($`C_\chi = \int_{S^2}\chi\,d\omega > 0`$), define the cap-averaged fibre radius, fibre length (in units of $`2\pi`$), and concentration functional

```math
R_\chi = \frac{1}{2\pi C_\chi}\int \chi(N)\,e_\phi\cdot\mathbf{b}\,dx, \qquad M_\chi = \frac{1}{2\pi C_\chi}\int \chi(N)\,L\,dx, \qquad Z_\chi = \int \chi(N)\,L^2\,dx,
```

along with the global fibre-length average $`M_1 = (8\pi^2)^{-1}\int L\,dx`$.

**Theorem 3.1 (Pointwise/Global Budget Degeneracy, Exact Affine Linked-Fibre Accelerations, and Concentration-vs-Expansion Separation).**
*For the connected $`H = +1`$ Cauchy family above ($`m \ge 3`$, $`u < \sqrt{1 + L}`$, $`c = 1 + L`$, $`s = \sqrt{1 - u^2/c} > 0`$):*

1. *(Pointwise degeneracy, zero global budgets, and optional zero virial acceleration.)* Pointwise on $`\mathbb{R}^3`$,
   ```math
   \sqrt{D} = c s, \qquad h = \frac{c}{s}, \qquad e = h - 1, \qquad \Pi = \frac{U}{s}, \qquad \mathrm{tr}\,T = \frac{L}{s} + 3 - (3 + 2 L) s
   ```
   are identically independent of $`q`$. Because $`m \ge 3`$, azimuthal harmonics $`\pm m`$ enforce exact vanishing of global momentum, angular momentum, $`SO(3)`$ charge, and initial virial slope,
   ```math
   P = 0, \qquad J = 0, \qquad Q = 0, \qquad I'(0) = 0,
   ```
   while the azimuthally averaged Cartesian stress tensor $`\langle T\rangle_\phi`$ — and hence the entire second-derivative matrix $`2 E^{-1}\int T\,dx`$ of central energy moments — is identically independent of $`q`$. Moreover, taking $`u = A f(r, z)/\lambda`$ at large finite $`K`$ and $`\lambda`$ gives $`\int (\mathrm{tr}\,T_u - \mathrm{tr}\,T_0)\,dx = \frac{3}{2} A^2\lambda\int f^2\,dy + O_A(\lambda^{-1})`$, yielding a unique amplitude $`A_* > 0`$ for which $`I''(0) = 0`$ simultaneously for all $`q`$. By the discrete symmetry $`\phi \mapsto \phi + \pi/m`$ paired with compensating target rotation, $`N`$ is preserved and $`U \mapsto -U`$, so every invariant size functional is time-even (giving $`I(t) = I(0) + O_q(t^4)`$ at $`A_*`$) and the beam axis is preserved.
2. *(Exact quasilinear affine fibre acceleration laws.)* Writing $`\mathbf{f} = (F_{01}, F_{02}, F_{03})`$ and $`p = \nabla_x a = B^\top\nabla_{S^2} a \perp l`$, the full Euler–Lagrange equation $`g^{\mu\nu}\nabla_\mu\partial_\nu N = 0`$ yields $`\mathbf{f}_t = q[u^2 p - (2/c)(B^\top U)((B^\top U)\cdot p)] + \mathbf{f}_{t,0}`$. Azimuthal averaging at fixed $`(r, z)`$ removes the phase shift $`q a`$ and gives the exact increment (valid for all finite $`q`$, without asymptotic limits)
   ```math
   \langle \mathbf{f}_t(q) - \mathbf{f}_t(0)\rangle_\phi = q\,\frac{u^2}{1 + L}\,p.
   ```
   Because the $`q`$-linear part of $`\mathrm{curl}\,\mathbf{f}`$ equals $`-q\,p \times B^\top U`$, which is strictly parallel to $`l`$, it drops out identically from the transverse tangent-turning term $`L^{-1}\lvert (I_3 - l l^\top)\mathrm{curl}\,\mathbf{f}\rvert^2`$ in $`M_\chi''`$. Using the exact Hopf projections $`\mathrm{curl}\,e_\phi\cdot p = -32 r z/(\lambda^2 d_0^3) < 0`$ and $`\mathrm{curl}\,l\cdot p = -64 r^2 z/(\lambda^2 d_0^4) < 0`$ on $`z > 0`$, the initial second time derivatives obey the exact affine laws
   ```math
   R_\chi''(q) = R_\chi''(0) - q A_{e_\phi}, \qquad M_\chi''(q) = M_\chi''(0) - q A_l, \qquad A_w = -\frac{1}{2\pi C_\chi}\int \chi\,\frac{u^2}{1 + L}\,\mathrm{curl}\,w\cdot p\,dx > 0
   ```
   for $`w \in \{e_\phi, l\}`$ (and likewise for the $`t^2`$ coefficient of $`M_1`$). Consequently, choosing $`q_* > \max_Y \lvert Y''(0)\rvert/A_Y`$ yields opposite initial accelerations of both fibre radius and length at $`q = \pm q_*`$ on a common short smooth interval; whenever the two roots $`q_R = R_\chi''(0)/A_{e_\phi}`$ and $`q_M = M_\chi''(0)/A_l`$ are distinct, any $`q`$ strictly between them splits the signs of $`R_\chi''`$ and $`M_\chi''`$ (giving $`R_\chi'' < 0 < M_\chi''`$ whenever $`q_R < q_M`$, as realized in the benchmark cap of Tables 5–6).
3. *(Concentration growth even under expansion.)* For $`Z(t) = \int L^2\,dx`$ (or $`Z_\chi`$), the parallel component of $`\mathrm{curl}\,\mathbf{f}`$ does contribute, yielding the exact quadratic identity
   ```math
   \frac{Z''(q) + Z''(-q)}{2} - Z''(0) = q^2\int u^2 L \lvert p\rvert^2\,dx > 0 \qquad (q \neq 0).
   ```
   Hence for sufficiently large finite $`\lvert q\rvert`$, both $`Z_\chi''(q) > 0`$ and the dimensionless product acceleration $`(Z_\chi M_\chi)''(q) > 0`$ become strictly positive even on the expanding ($`R_\chi'' > 0, M_\chi'' > 0`$) branch.

*Proof outline.* Direct computation from $`B B^\top = L I_2`$ gives eigenvalues $`s, 1/s`$ of $`\Lambda`$, proving Part (1). In the full PDE, $`g^{00} = -1/s^2`$, $`g^{0i} = (B^\top U)_i/(c s^2)`$, and $`\omega(J U, B_i) = -U\cdot B_i`$ reverse the sign of the quasilinear term; averaging $`\langle(B^\top U)(B^\top U)^\top\rangle_\phi = \frac{1}{2} u^2 L(I_3 - l l^\top)`$ reduces $`1 - L/c`$ to $`1/(1 + L)`$, proving Part (2). Squaring the parallel component $`-q\,p\times B^\top U`$ with $`p \perp l`$ yields $`2\langle\lvert p\times B^\top U\rvert^2\rangle_\phi = u^2 L\lvert p\rvert^2`$, proving Part (3). Full derivations are archived in `packet_359/CORE.md`, `LINK.md`, and `SIGN.md`. $`\square`$

**Theorem 3.2 (Direct Meridian-Intersection Control and Exact Static Curvature Coincidence).**

1. *(Direct meridian-root acceleration control.)* Tracking the intersection $`X(t, \phi) = (\lambda r, \lambda z)`$ of a fixed-colour fibre with the fixed azimuthal half-plane $`\phi = \mathrm{const}`$ via $`B_m V = -U`$ ($`B_m = (B_r, B_z)`$, $`\det B_m = -L l_\phi`$) without integration by parts gives
   ```math
   \Delta_q \langle X''\rangle_\phi = \frac{q u^2}{1 + L}\,B_m^{-1} J \nabla_{S^2} a = \frac{q u^2}{(1 + L) L l_\phi}(p_z, -p_r).
   ```
   Multiplying the radial component by the meridional colour Jacobian $`L l_\phi`$ reproduces $`q u^2 p_z/(1 + L)`$, matching Theorem 3.1(2) pointwise (and vanishing identically at $`z = 0`$).
2. *(Exact static curvature coincidence on every cap fibre.)* For the static Hopf start ($`U = 0`$ on the cap), writing $`d_0 = 2 r\cosh h`$ ($`\mathrm{sech}\,h = \sqrt{(1 + a)/2}`$ constant on each fibre), the fibre curvature vector is $`\kappa = (l\cdot\nabla_x) l = -2(y - z l)/(\lambda d_0)`$ with $`\lvert\kappa\rvert = 1/(\lambda\cosh h)`$. Conformal isotropy $`B_i\cdot B_j = L(\delta_{ij} - l_i l_j)`$ annihilates the transverse Hessian trace, so $`\nabla_t U = -B\kappa`$ and the normal fibre acceleration equals $`\kappa`$. Both the per-fibre length acceleration (in units of $`2\pi`$) and the fixed-azimuth radial acceleration $`\kappa_r - \kappa_\phi l_r/l_\phi = -2 r/(\lambda d_0)`$ equal $`-1/(\lambda\cosh h)`$ identically on every colour in the cap. Integrating over $`h \le h_c`$ ($`C_\chi = 4\pi\tanh^2 h_c`$) gives the exact common unnormalized static integral
   ```math
   \int_{h \le h_c} (\mathrm{static\ radius\ or\ length\ integrand})\,dx = -\frac{16\pi^2}{3\lambda}\bigl(1 - \mathrm{sech}^3 h_c\bigr).
   ```

*Proof outline.* Twice differentiating $`N(t,X(t),\phi)=\mathrm{const}`$ gives $`X''=-B_m^{-1}(\nabla_t U+2 V_i\nabla_i U+V_i V_j\nabla_i B_j)`$. In the parentheses the explicit twist term is $`-2q(1+L)^{-1}JU(U\cdot\nabla_{S^2}a)`$. In the co-rotating frame, $`\langle U U^\top\rangle_\phi=(u^2/2)I_2`$, so the average of this term is $`-\frac{q u^2}{1+L}J\nabla_{S^2}a`$. The remaining terms lose their phase shift on averaging. Applying $`-B_m^{-1}`$ gives the positive prefactor in Part (1). Part (2) evaluates $`\sum_{i=1,2}(\nabla_i B_i)\cdot B_k = 0`$ in an orthonormal transverse frame, uses $`g^{ij}`$ eigenvalues $`1, 1/c, 1/c`$, and integrates $`-\mathrm{sech}\,h`$ over the uniform variable $`(1 + a)/2 \in [\mathrm{sech}^2 h_c, 1]`$. Full derivations are archived in `packet_359/ROOTS.md` and `STATIC.md`. $`\square`$

### 3.2 Tier II — Verified Numerical Certificates (Package 359, Tables 4–6)

All `30` local azimuthal rings (`n ∈ {16, 32}`, `720` evaluations), all `3` static cap quadratures (`n ∈ {20, 40, 64}`), and the `n ∈ {20, 40}` active cap quadratures of `packet_359/raw/data.json` are independently recomputed from scratch in pure Python stdlib by `verify_paper_xcv.py` (with `n = 64` active cap audited directly against `raw/data.json`; baseline scale $`\lambda = 4`$, $`m = 3`$, $`h_c = 0.5`$, smooth bump $`u = 0.4 g_h g_b`$ supported on $`h \in [0.15, 0.4], b \in [0.4, 2.6]`$).

**Table 4.** Local azimuthal-ring verification (`n = 32`, $`\lambda = 4, m = 3`$) comparing direct meridian-root radial increment $`\Delta_q\langle X_r''\rangle_\phi L l_\phi`$ against flux-law radial increment $`\lambda r\,\Delta_q\langle a_R\rangle_\phi`$, length increment $`\Delta_q\langle a_L\rangle_\phi`$, and quadratic concentration increment $`\frac{1}{2}(Z''(q) + Z''(-q)) - Z''(0)`$ (`packet_359/raw/data.json`; pure-stdlib recomputation max residuals: local field/budget/metric identities $`\le 1.222 \times 10^{-15}`$, azimuthal flux law $`\le 1.639 \times 10^{-15}`$, meridian-root law $`\le 1.377 \times 10^{-15}`$, radius/length affine laws $`\le 5.065 \times 10^{-16}`$, zero quadratic tilt $`\le 1.805 \times 10^{-16}`$, quadratic concentration law $`\le 4.276 \times 10^{-15}`$, angular refinement `16 -> 32` $`\le 5.800 \times 10^{-16}`$).

| $`r`$ | $`z`$ | $`q`$ | Direct roots $`\times L l_\phi`$ | Flux law $`\times \lambda r`$ | Length increment | Quadratic concentration |
|---:|---:|---:|---:|---:|---:|---:|
| `1` | `0.22` | `-3` | `0.07937336577` | `0.07937336577` | `0.01937447905` | `0.01456441735` |
| `1` | `0.22` | `-21` | `0.5556135604` | `0.5556135604` | `0.1356213533` | `0.71365645` |
| `0.84` | `-0.14` | `-3` | `-0.02709528209` | `-0.02709528209` | `-0.007852794485` | `0.01562437272` |
| `0.84` | `-0.14` | `-21` | `-0.1896669746` | `-0.1896669746` | `-0.0549695614` | `0.7655942635` |
| `1.2` | `0` | `-3` | `-2.776e-17` | `0` | `1.735e-18` | `0.00154652551` |
| `1.2` | `0` | `-21` | `2.776e-17` | `0` | `0` | `0.07577974999` |

**Table 5.** Polar-cap ($`h \le 0.5`$, exact normalization $`2\pi C_\chi = 8\pi^2\tanh^2(0.5)`$) acceleration baselines $`R_\chi''(0), M_\chi''(0)`$, positive slopes $`A_{e_\phi}, A_l`$, and zero-crossing roots $`q_R, q_M`$ across Gauss–Legendre resolutions `n ∈ {20, 40, 64}` (`packet_359/raw/data.json`; max cap-area residual $`\le 4.645 \times 10^{-9}`$, static coincidence residual $`\le 3.751 \times 10^{-9}`$, `40 -> 64` integral refinement $`\le 5.939 \times 10^{-8}`$, relative root refinement $`\le 1.273 \times 10^{-7}`$).

| Nodes $`n`$ | $`R_\chi''(0)`$ | $`M_\chi''(0)`$ | $`A_{e_\phi}`$ | $`A_l`$ | Root $`q_R`$ | Root $`q_M`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `20` | `-0.2376167634` | `-0.09393354018` | `0.006854906776` | `0.006577276708` | `-34.66374835` | `-14.28152476` |
| `40` | `-0.2376167174` | `-0.09393475791` | `0.00685491379` | `0.006577283352` | `-34.66370616` | `-14.28169548` |
| `64` | `-0.2376167174` | `-0.09393476988` | `0.006854913791` | `0.006577283353` | `-34.66370616` | `-14.2816973` |

**Table 6.** Cap-averaged initial radius and length accelerations across four $`q`$ regimes — simultaneous expansion ($`-q_*`$, signs `+, +`), intermediate sign splitting ($`q_{\mathrm{mid}}`$, signs `-, +`), zero twist (`0`, signs `-, -`), and accelerated contraction ($`+q_*`$, signs `-, -`) — at identical $`H = +1`$, pointwise $`e, \mathrm{tr}\,T`$, and zero global budgets (`packet_359/raw/data.json`).

| Nodes $`n`$ | $`q`$ | Radius $`R_\chi''(q)`$ | Length $`M_\chi''(q)`$ |
|---:|---:|---:|---:|
| `20` | `-69.32741232` | `0.237616185` | `0.3620520341` |
| `20` | `-24.47270173` | `-0.06985867454` | `0.06703019088` |
| `20` | `0` | `-0.2376167634` | `-0.09393354018` |
| `20` | `69.32741232` | `-0.7128497119` | `-0.5499191144` |
| `40` | `-69.32741232` | `0.2376167173` | `0.362051277` |
| `40` | `-24.47270173` | `-0.06985845683` | `0.06702913574` |
| `40` | `0` | `-0.2376167174` | `-0.09393475791` |
| `40` | `69.32741232` | `-0.7128501521` | `-0.5499207928` |
| `64` | `-69.32741232` | `0.2376167174` | `0.3620512651` |
| `64` | `-24.47270173` | `-0.06985845682` | `0.0670291238` |
| `64` | `0` | `-0.2376167174` | `-0.09393476988` |
| `64` | `69.32741232` | `-0.7128501522` | `-0.5499208048` |

---

<a id="p448"></a>
[Source 448](../studies/CVII.md#p448) · [Contents](#main)

## 4. Package 448: Colour-Resolved Virial Balance, Concentrated Hopf Equipartition, Anisotropic Escape Cost, and Matched-Budget Opposite-Imbalance Preparations

### 4.1 Tier I — Exact Continuum Theorems (Package 448 `BALANCE.md`, `CORE.md`, `PRICE.md`, `PAIR.md`, `REJECTED.md`)

On open $`\mathbb{R}^3`$ with quiet infinity ($`a = 0`$), write $`Z = \mathrm{tr}\,R - 2 \ge 0`$, $`A = T^\top R T`$, $`s = d - 1`$, $`\rho = \lvert\mathcal{B}\rvert = \sqrt{\det(X X^\top)}`$, $`C = R(X X^\top - T T^\top) = s I_2 - (R - I_2)`$, and note the exact Hamiltonian identities (Paper XCV, Package `358`): $`h^2 = 1 + \lvert X\rvert^2 + \rho^2 + \lvert\Pi\rvert^2 + \lvert p\rvert^2`$, $`h d = 1 + \lvert X\rvert^2 + \rho^2`$, $`\mathrm{tr}\,R = (2 + \lvert X\rvert^2 + \lvert\Pi\rvert^2)/h`$, $`e T + X p = (R - I_2)T`$, and $`p_j T + X_i\Sigma_{ij} = (I_2 - R)X_j`$.

**Theorem 4.1 (Exact Colour-Resolved Virial Identity, Concentrated Equipartition, Lifetime Ceiling, and Anisotropic Escape Cost).**
1. *(Exact colour-weighted virial identity.)* For any compactly supported spatial cutoff $`\chi`$ and any smooth target function $`f`$ on $`S^2`$ with zero spherical mean ($`\langle f\rangle_\Omega = (4\pi)^{-1}\int_{S^2} f\,d\Omega = 0`$), let $`Y = \nabla\Delta_{S^2}^{-1} f`$ be the gradient of the unique zero-mean scalar potential solving $`\Delta_{S^2}u=f`$, so that $`\mathrm{div}_{S^2} Y = f`$ (generalizing the scalar distortion test $`Y = \nabla N_3`$ of Paper C, Package `394`). Setting $`E_f = \int\chi f e`$, $`G_f = \int\chi f\,x\cdot p`$, $`M_Y = \int\chi \Pi\cdot Y(N)`$, and $`L_f = \int f\,\partial_i\chi\,\Sigma_{ij} x_j + \int\chi\,x_j\,df((I_2 - R)X_j)`$, every smooth $`D > 0`$ solution satisfies identically
   ```math
   E_f = (G_f - 2M_Y)' - L_f + \int\chi\bigl(f Z + 2(R - I_2):\nabla Y\bigr) - 2\int\partial_i\chi\,R X_i\cdot Y,
   ```
   eliminating the scalar stress term $`s f`$ without adding dynamical variables.
2. *(Concentrated Hopf equipartition and $`O(r)`$ imbalance lifetime.)* Fix a stationary ball $`B_{2r}`$ ($`0 < r < 1`$, smooth $`0\le\chi = \chi_1(x/r)\le1`$ equal to `1` on $`B_r`$ and `0` outside $`B_{2r}`$) on which a smooth evolution satisfies $`\lvert X\rvert + \lvert\Pi\rvert \le C/r`$ on $`B_{2r}`$ and regular collar $`\lvert X\rvert + \lvert\Pi\rvert \le C`$ on $`r \le \lvert x\rvert \le 2r`$. Then for every fixed smooth $`f`$ on $`S^2`$ and time-average over duration $`\tau`$,
   ```math
   \bigl\lvert \overline{E_f} - \langle f\rangle_\Omega \overline{W}\bigr\rvert \le C_f r^2(1 + 1/\tau) \qquad (W(t) = \int\chi e).
   ```
   On a cycle of any period with exact return of the field and momentum on the ball and collar, repeated under the same bounds, the $`1/\tau`$ term drops and $`E_f(t) = \langle f\rangle_\Omega W(t) + O_f(r^2)`$ holds on **every slice**; if a slice has $`\lvert E_f - \langle f\rangle_\Omega W\rvert \ge \eta r`$ ($`\eta > 0`$ fixed), the bounds and smoothness cannot both persist longer than $`C_{f,\eta} r`$. When the map on $`\partial B_r`$ caps off in a small target cap to localized Hopf degree $`\lvert H_{\mathrm{in}}\rvert = 1`$, the Biot–Savart linking bound yields $`W \ge c r`$, so on such a repeated cycle $`E_f(t)/W(t) = \langle f\rangle_\Omega + O_f(r)`$, while the two cycle averages satisfy $`\overline{\int\chi f\,\rho^2/h} = \frac{1}{2}\langle f\rangle_\Omega \overline{W} + O_f(r^2)`$ and $`\overline{\int\chi f A} = \frac{1}{2}\langle f\rangle_\Omega \overline{W} + O_f(r^2)`$ and (for $`f \ge 0`$) the coarea length ceiling $`\overline{\int\chi f\rho} \le \frac{1}{\sqrt{2}}\langle f\rangle_\Omega \overline{W} + O_f(r^2)`$.
3. *(Anisotropic escape cost.)* Dropping the interior $`C/r`$ cap while keeping a regular collar on $`r \le \lvert x\rvert \le 2r`$ and exact cycle return with $`\overline{W} \gg r^2`$, sustaining a relative mean imbalance $`\lvert\overline{E_f} - \langle f\rangle_\Omega\overline{W}\rvert \ge \eta\overline{W}`$ forces $`\overline{\int\chi Z} \ge c\overline{W}`$, hence a positive fraction of cycle-averaged work must occur on events where simultaneously
   ```math
   h \ge c_1 \overline{W}/r^3, \qquad \lvert X\rvert^2 + \lvert\Pi\rvert^2 \ge c_2 h^2, \qquad \lambda_{\min}(X X^\top) \le C_3.
   ```
   For $`\overline{W} \ge c r`$, this demands $`\lvert X\rvert + \lvert\Pi\rvert \gtrsim r^{-2}`$ alongside a bounded smaller stretch (demonstrated on single slices by pure-momentum $`X = 0, \lvert\Pi\rvert = r^{-2}`$ with $`\mathrm{tr}\,C < 0`$ and 1D-gradient $`\Pi = 0, \lvert X\rvert = r^{-2}`$ with $`\mathrm{tr}\,C > 0`$, both achieving $`Z/e \to 1`$).

**Theorem 4.2 (Matched-Budget $`\lvert H\rvert = 1`$ Cauchy Pairs With Opposite Colour Imbalances).**
Strengthening Paper XCV (Package `360`), for all sufficiently small $`r > 0`$ there exist two smooth compactly supported $`D > 0`$ Cauchy preparations sharing the **same** $`\lvert H\rvert = 1`$ map $`N(x) = n(x/r)`$ (normalized via $`SL(3)`$ minimization so $`\int\rho_0 l l^\top = \frac{1}{3} I_3\int\rho_0`$) and differing only in $`\Pi`$ inside $`B_r`$, both obeying $`\lvert X\rvert + \lvert\Pi\rvert \le C/r`$, that match **exactly**: total work $`W = r(28/19)\int\rho_0`$, work centre, all six second moments of $`e`$, zero total momentum $`P = 0`$, angular momentum $`J = 0`$, and internal vector $`Q = 0`$, and zero initial first and second time derivatives of all six second moments ($`\int\Sigma_{ij} = 0`$) plus vanishing leading colour-weighted stress trace $`r^{-1}\int\chi f\,\mathrm{tr}\,\Sigma \to 0`$. Yet for a smooth zero-mean $`f`$ orthogonal to $`\rho_0(1, y_i, y_i y_j, l_i l_j)`$, the two preparations carry opposite colour imbalances
```math
\lim_{r \to 0}\frac{E_f}{r} = \pm \eta \int \rho_0 f(n)^2\,dy \neq 0, \qquad M_Y'(0) = -\tfrac{1}{2} E_f(0) + o(r),
```
constructed via positive three-speed weights $`(7/19, 6/19, 6/19) \pm \eta f(n)(5, -12, 7)`$ at $`\gamma \in \{1, 3/2, 2\}`$ and an invertible `16×16` logarithmic-amplitude Gram Jacobian. Neither preparation can remain in the regular $`C/r`$ regime longer than $`O(r)`$ (while no uniform lower lifespan is proved across the sequence). $`\square`$

### 4.2 Tier II — Verified Numerical Certificates (Package 448 `raw/data.json`, Tables 8–10)

**100%** of `price`, `weights`, and `pair`, together with deterministic complex-step `jets` and `scale` checks across all $`k \in \{0.2, 1, 3\}`$ and $`r \in \{1, 1/8, 1/64\}`$, are recomputed independently in pure Python stdlib; the PCG64 `120`-jet maxima in Table 8 and `scale` are audited directly against `packet_448/raw/data.json`.

**Table 8 (Package 448 — Complex-Step Verification of Local Conservation and Colour-Weighted Virial Identities (`jets`)).**
*Across `120` PCG64 jets (`40` per $`k`$), audit maxima (`packet_448/raw/data.json`): `R` $`\le 2.665 \times 10^{-15}`$, `continuity` $`\le 2.843 \times 10^{-14}`$, `force` $`\le 9.770 \times 10^{-15}`$, `transfer` $`\le 3.731 \times 10^{-13}`$, `colour` $`\le 1.876 \times 10^{-12}`$, `weighted` $`\le 3.407 \times 10^{-13}`$.*

| $`k`$ | `R` | `continuity` | `force` | `transfer` | `colour` | `weighted` |
|---:|---:|---:|---:|---:|---:|---:|
| `0.2` | `4.440892099e-16` | `4.440892099e-16` | `7.21644966e-16` | `1.249000903e-16` | `4.551914401e-15` | `7.528699886e-16` |
| `1` | `6.661338148e-16` | `1.998401444e-15` | `3.053113318e-15` | `3.719247132e-15` | `2.753353101e-14` | `3.136380045e-15` |
| `3` | `2.664535259e-15` | `2.842170943e-14` | `9.769962617e-15` | `3.730349363e-13` | `1.875832822e-12` | `3.40616424e-13` |

**Table 9 (Package 448 — Anisotropic Escape Channels ($`j = 0`$ Pure Momentum vs. $`j = 1`$ 1D Gradient) and Scaled Core Stress (`price`, `scale`)).**
*Both $`r^{-2}`$ channels drive $`r^2 e \to 1`$ and $`Z/e \to 1`$ while carrying opposite-sign traces $`\mathrm{tr}\,C = \mp r^{-4}/h`$. Scaled Hamiltonian/stress controls (`scale`, `9` rows) verify `cost` $`\le 4.974 \times 10^{-14}`$, `stress` $`\le 2.696 \times 10^{-13}`$, `bound` `0` (exact). Price audit maxima (`packet_448/raw/data.json`): `price energy` $`\le 2.221 \times 10^{-16}`$, `price trace` $`\le 6.367 \times 10^{-12}`$, `price ratio` $`\le 1.377 \times 10^{-14}`$.*

| $`r`$ | Channel $`j`$ | Scaled Cost $`r^2 e`$ | Ratio $`Z/e`$ | Trace $`\mathrm{tr}\,C`$ |
|---:|---:|---:|---:|---:|
| `0.25` | `0` | `0.9394512214` | `0.9376217138` | `-15.96884126` |
| `0.25` | `1` | `0.9394512214` | `0.9376217138` | `15.96884126` |
| `0.0625` | `0` | `0.9961013794` | `0.9960937798` | `-255.9980469` |
| `0.0625` | `1` | `0.9961013794` | `0.9960937798` | `255.9980469` |
| `0.015625` | `0` | `0.9997558892` | `0.9997558594` | `-4095.999878` |
| `0.015625` | `1` | `0.9997558892` | `0.9997558594` | `4095.999878` |

**Table 10 (Package 448 — Invertible `16×16` Moment-Matching Gram Matrix and Discrete Matched-Budget Opposite-Sign Pair (`weights`, `pair`)).**
*For all three tilts $`t \in \{-1/64, 0, 1/64\}`$, the `16×16` Gram matrix has full `rank = 16` with strictly positive minimum eigenvalue `small >= 0.5166650333` (nearest displayed value `0.5166650334`). The discrete `27`-point matched pair (`pair`, `size = 1`) achieves opposite colour signals `plus = 2.608159939` and `minus = -2.608159939` (`expected = 2.608159939`). Audit maxima (`packet_448/raw/data.json`): `mixture` $`\le 1.111 \times 10^{-16}`$, `average tensor` $`\le 2.221 \times 10^{-16}`$, `derivative` $`\le 3.895 \times 10^{-11}`$, `projection` $`\le 3.336 \times 10^{-13}`$, `budget` $`\le 5.685 \times 10^{-14}`$, `signal` $`\le 1.466 \times 10^{-13}`$.*

| Tilt $`t`$ | $`g = \langle\gamma\rangle`$ | $`\beta = \langle\gamma^{-1}\rangle`$ | Mean Stress Err | Deriv. Err | Gram Rank | Min Eigenvalue |
|---:|---:|---:|---:|---:|---:|---:|
| `-0.015625` | `1.458059211` | `0.7290296053` | `2.220446049e-16` | `3.894773393e-11` | `16` | `0.8979045289` |
| `0` | `1.473684211` | `0.7368421053` | `2.220446049e-16` | `3.894773393e-11` | `16` | `0.896627942` |
| `0.015625` | `1.489309211` | `0.7446546053` | `2.220446049e-16` | `3.894773393e-11` | `16` | `0.5166650334` |

---

<a id="p490"></a>
[Source 490](../studies/CXII.md#p490) · [Contents](#main)

## 6. Package 490: Two-Characteristic Transverse Compression, Sign-Order Rank Obstruction, and Iso-Budget Concentration

### 6.1 Tier I — Counter-Propagating Tube Compression, Rank Obstruction, and Exact Iso-Budget Preparation (Package 490 `RULE.md`, `PAIR.md`, `DATA.md`, `ENERGY.md`, `REJECTED.md`)

On the Package `488` embedded non-planar loop (`n = m = 101`, `b = 1/4000`, period $`2\pi\ell`$), launch counter-propagating fast transverse variations along the unit normal direction $`D_0(x) \parallel p(x) \times w(nx)`$ orthogonal to both characteristic tangents ($`P = D_0 D_0^\top`$, $`B(x) = P(x) W(x)`$): take $`W_* = W(v) + [U(u) - U(v)]/2`$ with $`U' = K q'(Kx) B(x) - P(x) C_K`$ ($`q`$ smooth $`2\pi`$-periodic zero-mean, $`C_K = O_N(K^{-N})`$ enforcing zero integral).

**Theorem 6.1 (Two-Characteristic Compression Law, Equal-Spectrum Sign-Order Bifurcation, and Global Smoothness Obstruction; `RULE.md`, `PAIR.md`).**
1. *Leading compression law and range threshold:* On compact fast-time intervals $`\tau = Kt/\ell`$, first sending $`r \downarrow 0`$ at fixed $`K`$ and then $`K \to \infty`$, with $`x=s/\ell`$ and $`X=Kx`$, the transverse matrix satisfies $`\det M_*/\det M(0,s)=\lambda+O(K^{-1})`$ by the rank-one determinant formula, since
```math
M_* = \bigl(I + P(x)(\lambda - 1)\bigr) M(0, s) + O(K^{-1}), \qquad \lambda(X, \tau) = 1 + \frac{q(X + \tau) - q(X - \tau)}{2}.
```
When $`\max q - \min q < 2`$, $`\lambda`$ stays strictly positive and the cross-section restores at $`\tau = \pi`$ (and velocity at $`\tau = 2\pi`$) to $`O(K^{-1})`$; when $`\max q - \min q > 2`$, $`\lambda`$ turns strictly negative before $`\tau = \pi`$.
2. *Equal-spectrum, equal-square sign pair `A` vs. `B`:* With $`\Delta = 2\pi/16`$, identical non-overlapping unit-integral middle-half bumps $`\zeta_j(X) = \zeta(X - j\Delta)`$, and $`f_i(X) = q_i'(X) = -a\sum_{j=0}^{15} \sigma_{ij}\zeta_j(X)`$ ($`a > 0`$) using the two 16-slot sign sequences
```text
A: + + + + + - - - + - - + - + - -
B: + + + + - + - - + + - - - - + -
```
both sequences have zero sum, identical cyclic autocorrelations `[16, 0, 0, 0, -4, 0, -4, 0, 0]` (hence identical Fourier power spectra for both $`f_i`$ and $`q_i`$), and identical pointwise squares $`f_A^2 \equiv f_B^2`$, yet antiderivative ranges `5a` vs. `4a`.
3. *Finite-time spatial-graph rank obstruction:* For every $`2/5 < a < 1/2`$, sequence `B` keeps $`\lambda \ge 1 - 2a > 0`$ (`>= 1/9` at `a = 4/9`), yielding an exact local smooth $`\mathcal{L}_0`$ tube solution for all sufficiently large $`K`$ and small $`r`$. By contrast, sequence `A` reaches $`\lambda = 1 - 5a/2 < 0`$ (`-1/9` at `a = 4/9`) on the full `1/32` phase plateau $`\lvert Kx - \tau_*\rvert < \Delta/4 \pmod{2\pi}`$ at $`\tau_* = 5\pi/16`$. By causal speed $`\le 1`$ along $`S^2`$ and local hyperbolic uniqueness of the inverse graph, **NO global smooth $`D > 0`$ solution** of $`\mathcal{L}_0`$ from these internal data can survive past $`t_* = 5\pi\ell/(16K)`$, regardless of exterior continuation.

**Theorem 6.2 (Exact Finite-Thickness Iso-Budget Preparation and Squared-Density Concentration Separation; `DATA.md`, `ENERGY.md`).**
1. *Exact matching of initial map, pointwise energy, and all Noether integrals:* Write $`A=d_x N`$ in orthonormal target tangent coordinates, $`V=Y_t+r M_t y`$ at launch, $`G = I + A A^\top`$, $`B_g = A^\top G^{-1} A`$, $`b = 1 - V^\top B_g V`$. With a smooth cutoff $`\chi(y)`$ equal to one on the protected disk and supported inside the linear tube, take $`d_* = D_0 - V (V^\top B_g D_0)/(V^\top B_g V)`$, $`R_*=(r/\ell)\chi(y)[D_0^\top M(0,s)y]d_*`$ and $`(\Pi_0,\Pi_*)=-\sqrt{\det G/b}\,G^{-1}A(V,R_*)`$. Then $`\Pi_0^\top G \Pi_* \equiv 0`$. Form $`H_{ij}=f_i(Kx)b_j^*`$ using an orthonormal basis $`b_j^*`$ of the span of the entries of $`PW`$ and the section integrals of $`-A^\top\Pi_*,X\times(-A^\top\Pi_*),N\times\Pi_*`$ with the spatial Jacobian. The paired initial momenta $`\Pi_i = \Pi_0 + K f_i(Kx) a_K(x, r) \Pi_*`$ with common envelope modulation $`a_K = 1 - \mathrm{proj}_{\mathrm{span}\,H} 1`$ ($`1 - a_K = O_N(K^{-N})`$) produce **identical initial map $`N`$, identical pointwise energy density $`e`$ and determinant $`D > 0`$, and identical total linear momentum, angular momentum, and all three $`SO(3)`$ internal charges** at every sufficiently large $`K`$ and small $`r > 0`$, while preserving the leading compression law of Theorem 6.1. Spectral equality concerns the fast scalar profiles before modulation.
2. *Squared-density separation without loss of smoothness:* For the inner colour disk tube, $`e\,d^3X = (1 + O_K(r))\,ds\,d\Omega`$ while $`d^3X = r^2 J_0(s)[\lambda + O(K^{-1}) + O_K(r)]\,ds\,d^2y`$, so average volume and total tube energy are unchanged to leading order in the iterated limit of Theorem 6.1, and $`I(t) = \int_{\mathrm{tube}(t)} e^2\,d^3X`$ obeys
```math
\lim_{K\to\infty}\lim_{r\to 0} \frac{I(\ell\tau/K)}{I(0)} = \frac{1}{2\pi}\int_0^{2\pi} \frac{dX}{1 + [q(X+\tau) - q(X-\tau)]/2}.
```
At subcritical $`a = (2/5)(1 - \delta)`$ ($`0 < \delta < 1`$), both tubes remain locally smooth over the stated fast-time window for large $`K`$ and then small $`r`$. In the limit $`r\downarrow0`$ followed by $`K\to\infty`$, both restore $`I(\pi)/I(0) = 1`$, yet at $`\tau_* = 5\pi/16`$ sequence `A` compresses `1/32` of inner-tube energy into volume fraction $`\delta/32`$, forcing $`(I_*/I_0)_A \ge 1/(32\delta)`$ vs. $`(I_*/I_0)_B \le 5/(1+4\delta)`$.

### 6.2 Tier II — Verified Numerical Certificates (Tables 15–16)

*Preserved diagnostic upgrade (`packet_490/TEST.md`):* An initial local algebra check placed both characteristic vectors in a single coordinate plane where third-axis products vanished identically; tilting the slope with coordinate verified both characteristic orthogonalities non-trivially (`p` $`\le 4.441 \times 10^{-16}`$, `w` $`\le 5.552 \times 10^{-16}`$).

**Table 15 (Package 490 — Equal-Spectrum 16-Slot Pair `A` vs. `B`: Rank Margins at $`a = 4/9`$ and Concentration $`I_*/I_0`$ at $`\delta = 1/256`$ (`shape`)).**
*For the leading compression law (`a = 4/9` in the supercritical test), confirms identical pointwise squares (`square` `0` (exact)), identical spectra (`spec` $`\le 8.882 \times 10^{-16}`$), exact return at $`\tau = \pi`$ (`back` `0` (exact)), exact `A` rank loss `lowA = -1/9` (`lowA` $`\le 1.721 \times 10^{-15}`$) vs. `B` positive margin `lowB = 1/3 >= boundB = 1/9` (`boundB` $`\le 1.166 \times 10^{-15}`$), and subcritical density separation `IA = 11.18551285 >= 8` vs. `IB = 1.276737867 <= 5/(1+4/256)` (`mean` $`\le 1.111 \times 10^{-16}`$, `grid IA` $`\le 8.089 \times 10^{-4}`$, `grid IB` $`\le 4.094 \times 10^{-7}`$, `packet_490/raw/data.json`).*

| $`k`$ | `spec` | `square` | `mean` | `lowA` | `lowB` | `boundB` | `plateau` | `IA` | `IB` | `back` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `128` | `8.881784197e-16` | `0` | `0` | `-0.1111111111` | `0.3333333333` | `0.1111111111` | `0.03271484375` | `11.18955601` | `1.276739911` | `0` |
| `256` | `8.881784197e-16` | `0` | `1.110223025e-16` | `-0.1111111111` | `0.3333333333` | `0.1111111111` | `0.03198242188` | `11.18632167` | `1.276738276` | `0` |
| `512` | `8.881784197e-16` | `0` | `0` | `-0.1111111111` | `0.3333333333` | `0.1111111111` | `0.03210449219` | `11.18551285` | `1.276737867` | `0` |

**Table 16 (Package 490 — Finite-Thickness Orthogonalization and Rapidly Decaying Envelope Modulation Controls (`ctrl`)).**
*As $`K = 8 \to 16 \to 32`$, the common modulation `fix` $`=\|a_K - 1\|_\infty`$ plunges super-algebraically from `0.0280959016` to `2.864375404e-14`, enforcing all linear Noether constraints (`final` $`\le 1.643 \times 10^{-17}`$), both characteristic orthogonalities (`p` $`\le 4.441 \times 10^{-16}`$, `w` $`\le 5.552 \times 10^{-16}`$), $`G`$-orthogonality (`orth` $`\le 4.052 \times 10^{-18}`$), and exact pointwise energy equality (`energy` $`\le 2.221 \times 10^{-16}`$), whereas omitting orthogonalization causes a `~1%` energy mismatch (`removed = 0.009939022737`).*

| $`K`$ | `init` | `fix` | `final` | `norm` | `p` | `w` | `orth` | `energy` | `removed` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `8` | `0.004002987885` | `0.0280959016` | `1.642312181e-17` | `7.527047722` | `3.330669074e-16` | `5.551115123e-16` | `3.045528128e-18` | `2.220446049e-16` | `0.00991586216` |
| `16` | `2.186646051e-06` | `1.563008259e-05` | `8.407639958e-18` | `7.333621132` | `4.440892099e-16` | `3.330669074e-16` | `3.15429699e-18` | `2.220446049e-16` | `0.009959280698` |
| `32` | `4.003741783e-15` | `2.864375404e-14` | `1.626058138e-17` | `7.336549853` | `3.330669074e-16` | `3.330669074e-16` | `4.051640099e-18` | `2.220446049e-16` | `0.009939022737` |

---

<a id="p554"></a>
[Source 554](../recent.md#p554) · [Contents](#main)

## 554. Can a single cover set a radius?

A tube with absolute linking number one admits initial compressions on the specified nonuniform exterior with integral constraints. Linking is unchanged under a smooth spatial rescaling. Holding additional integrals requires separate data adjustments. Compression of initial data supplies no persistent solution.

<a id="p568"></a>
[Source 568](../recent.md#p568) · [Contents](#main)

## 568. Which colours have a common path?

In a solid torus, the signed intersection number of a regular fibre with a meridian disk equals its longitudinal winding summed over components. If the side excludes a connected patch of values, this integer is constant over the patch. A separate free release joins, splits and rejoins paths for an open set of values. The latter construction selects no permanent body.

<a id="p569"></a>
[Source 569](../recent.md#p569) · [Contents](#main)

## 569. What returns after a field period?

In the degree-five construction, continuation around one field period permutes inverse images. Different value regions require two, three or five periods. Their common return uses the least common multiple, thirty. This is a count of periods. The canonical integral carries a separate normalization.

<a id="p656"></a>
[Source 656](../recent.md#p656) · [Contents](#main)

## 656. Can a mechanical tensor determine the linking integer?

A nonvanishing internal moment and an extendible far frame permit reconstruction. Use the tensor to reconstruct the plane data and lift the frame through the exterior. Test the necessity of the nonvanishing condition by allowing two simple zero curves. Equal tensor histories can then hide different parities.

The reconstruction requires the frame hypotheses everywhere used.

The table groups are `bundle`, `curve`, `fold`, `jets`. Run `python3 -IB -O repeat.py 656` from the survival directory. This checks the recorded calculation within the stated tolerances.

<a id="p657"></a>
[Source 657](../recent.md#p657) · [Contents](#main)

## 657. Does the local degree travel with work?

The minimum speed of a regular value can differ from the work velocity. Solve the linear constraint DN times velocity equals minus the time derivative using the least norm solution. Compare with current divided by work at the same event. Failure of the signal bound for a level velocity concerns an intersection of level sets.

An integer supplies no common material trajectory.

The table groups are `budgets`, `far`, `points`, `wall`. Run `python3 -IB -O repeat.py 657` from the survival directory. This checks the recorded calculation within the stated tolerances.

<a id="p659"></a>
[Source 659](../recent.md#p659) · [Contents](#main)

## 659. Can opposite local integers appear across a zero-work cut?

A constant initial map can lead to integers +1 and −1 on separate sides with total zero. Cap each ball through a direction missed on its boundary. To change the integer the boundary must at some instant cover the target. Its degree is zero since it extends inside. Almost every regular value must then be covered at least twice with opposite signs. Integrating the area bound costs at least 8π in surface work.

The cut can carry topological change with zero normal work. Equal initial budgets also allow a zero-output control.

The table groups are `rays`, `wall`. Run `python3 -IB -O repeat.py 659` from the survival directory. This checks the recorded calculation within the stated tolerances.

<a id="p660"></a>
[Source 660](../recent.md#p660) · [Contents](#main)

## 660. Do equal budgets predict the next acceleration?

Two separated outputs with equal marks and integrated budgets can accelerate differently. Differentiate the first moment twice. The second derivative samples the change of current. At a fixed separating plane compare traction with normal work flux. The former can be nonzero when the latter vanishes.

A late snapshot does not select an equation for a point centre.

The table groups are `disk`, `jet`, `pulse`. Run `python3 -IB -O repeat.py 660` from the survival directory. This checks the recorded calculation within the stated tolerances.

<a id="p661"></a>
[Source 661](../recent.md#p661) · [Contents](#main)

## 661. Can a zero-index probe read a remote sign?

A short transmitted arc sampled across the source can recover the integer in a controlled family. Retain both transverse components and their ordering on the arc. Compare the reconstructed winding with the source while reversing its orientation and keeping the probe index zero.

The method needs spatially resolved data and the stated probe regime.

The table groups are `jets`, `local`, `sweep`. Run `python3 -IB -O repeat.py 661` from the survival directory. This checks the recorded calculation within the stated tolerances.

<a id="p685"></a>
[Source 685](../recent.md#p685) · [Contents](#main)

## 685. Can one smooth angle produce arbitrary opposite integers?

For each prescribed integer k a constant map and compact variation of velocity direction at constant speed give k and −k after one far-field turn. On a transverse disk choose an axis map of degree −k with constant rim. Undo the background in the associated rotation through 2π. Its lifted history has index k. Approximate the path by short cycles of rotations of unit tangent speed. Reconstruct the initial angle from the characteristic problem and enlarge the transverse support to preserve the index under continuous dependence.

The compact initial angle is designed. Neither the integer nor its probability is selected dynamically.

The table groups are `pulses`, `rays`, `walls`. Run `python3 -IB -O repeat.py 685` from the survival directory. This checks the recorded calculation within the stated tolerances.

<a id="p686"></a>
[Source 686](../recent.md#p686) · [Contents](#main)

## 686. Does the sign of a local link determine three moment signs?

All sixteen strict sign choices for linking, two components of internal excess and one spatial moment occur at fixed direction of transport. Fix the coordinate axes and compare simultaneous signs on a common positive interval. Count the joint sign tuples rather than combining separate one-component examples.

The signs do not determine universal magnitudes or an interaction law.

The table groups are `cut`, `rays`, `signs`. Run `python3 -IB -O repeat.py 686` from the survival directory. This checks the recorded calculation within the stated tolerances.

<a id="p687"></a>
[Source 687](../recent.md#p687) · [Contents](#main)

## 687. Can an outgoing linked portion have a stationary centre?

A marked outer output can have zero impulse, nonzero internal moment and a stationary work centre for a radius-scale time. Exclude the inner counterpropagating band when computing the outer portion. Compare its centre with the radial second moment. Symmetry can hold the former fixed as the latter increases.

The outer portion expands. The time bound scales with its initial size.

The table groups are `angles`, `cap`, `transport`. Run `python3 -IB -O repeat.py 687` from the survival directory. This checks the recorded calculation within the stated tolerances.

<a id="p690"></a>
[Source 690](../recent.md#p690) · [Contents](#main)

## 690. Can the leading work loss vanish throughout an interval?

For the outgoing thin spherical band that condition forces zero integer and zero internal moment along each ray. Compare cancellation on an open interval with vanishing of a prescribed finite number of derivatives on one slice. The latter is possible with a different input for each order.

Cancellation at one time cannot be extrapolated to a lossless interval.

The table groups are `evolution`, `integral`, `mono`. Run `python3 -IB -O repeat.py 690` from the survival directory. This checks the recorded calculation within the stated tolerances.
