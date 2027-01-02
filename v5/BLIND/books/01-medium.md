# S2D-01 · Reference states and changes of frame · extended reading

### Reading through 1105 · Which frame carries a sign?

The two endpoint cones constrain preparation time from both ends (1103). A new steady rate cannot be inserted across an arbitrary smooth seam (1100).

Changing the remote data at one instant gives a new initial value problem. Time in such a branch must be reported separately.

In the four-tube comparison reversing the supplied rotation exchanges the outcomes of two orders. Each evolution starts separately. Continuation across a rate change remains open.

Studies 962–963 distinguish an arbitrarily long finite preparation from a single history that persists for all times. A larger transverse support can carry a larger cost.

For a nonconstant rigid translator of finite work with rotating limit 0 < a < 1 and uniform far-field falloff of the map and first derivatives, the moving branch requires 0 < v < √(1−a²). This bound supplies no preferred speed.

Use a rotating exterior of rate a about the third axis. Write U = R₃(−at)N and p = R₃(−at)Π. The cross product transforms by the same rotation. The first two components of U × p, combined as a complex number, must be multiplied by exp(iat) before summing in the fixed frame. For integrable transverse current with no boundary flux the full fixed-frame sum is constant.

An exact global return after T, up to spatial translation and a height reflection of sign σ, then requires (1 − σ exp(iaT)) C₀ = 0 for initial transverse sum C₀. This condition is empty at C₀ = 0. A moving aperture needs its own flux balance. A sign measured on an aperture cannot be promoted to a new conserved integral by changing frames. At one instant two currents can have matching centre speeds and opposite intrinsic moments. Fix a common origin before comparing their first moments.

An exterior rate labels the prepared data. Signed excess inside a moving region can change even after the uniform reference has returned. [Joint-origin test](../origin.md)

**[Transfer test](../transfer/README.md)** · Exchange two remote profiles. Check the local return of both rate and gradient in a separate reference history.

**Environment supplement.** The divergence of q(t,x)(t,x)/τ on a proper-time profile is q′ + 3q/τ. A constant laboratory rate and a conserved τ³q thus refer to different data and slicings. Identify the slice before transporting a scale. [Derivation and scope](../variation/README.md).

A constant exterior, a revolving exterior and a travelling exterior give different answers to the question of what is at rest. We first calculate their local spectra, then construct a stationary modulation in one moving frame and finish with the subtraction needed for two-region measurements.

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. [Short edition](../01-medium.md) · [All volumes](README.md) · [Notation](../base/CORE.md)

Start at [the common calculation](#input). Read the prerequisites in order or go to [the main argument](#main). The [selected studies](#details) keep their own notation, hypotheses and level of evidence. A study may compare actions. Its stronger premises apply only inside that comparison.

- [1.1 · Which uniform states solve the equation?](#s1.1)
- [1.2 · What does a change of frame preserve?](#s1.2)
- [1.3 · Do equal means imply equal response?](#s1.3)
- [1.4 · What is finite after subtraction?](#s1.4)
- [1.5 · Which time does a background select?](#s1.5)
- [1.6 · Which field has its own initial data?](#s1.6)
- [1.7 · When does translation measure the axial excess?](#s1.7)

[261](#p261) · [280](#p280) · [324](#p324) · [542](#p542) · [543](#p543) · [520](#p520) · [540](#p540) · [541](#p541) · [551](#p551) · [557](#p557) · [558](#p558) · [576](#p576) · [606](#p606) · [608](#p608) · [622](#p622)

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
- [1.1 · Which uniform states solve the equation?](#s1.1)
- [1.2 · What does a change of frame preserve?](#s1.2)
- [1.3 · Do equal means imply equal response?](#s1.3)
- [0.4 · When does a pattern persist?](#s0.4)
- [1.4 · What is finite after subtraction?](#s1.4)
- [0.6 · Which work pays for a return?](#s0.6)
- [1.5 · Which time does a background select?](#s1.5)
- [0.3 · Which features can be read from a map?](#s0.3)
- [1.6 · Which field has its own initial data?](#s1.6)
- [0.5 · Does a cycle set its own unit?](#s0.5)
- [10.3 · What follows a moving region?](#s10.3)
- [7.1 · How can a unit be constructed?](#s7.1)
- [8.1 · What is added by mutual linking?](#s8.1)
- [8.3 · When does a joined region remain joined?](#s8.3)
- [5.1 · How does a regular fibre move?](#s5.1)
- [6.3 · Can a ring appear and disappear?](#s6.3)
- [9.1 · What was actually created?](#s9.1)
- [9.6 · Which part of a two-input response belongs to the encounter?](#s9.6)
- [9.7 · Which differences survive a common reading?](#s9.7)
- [5.5 · Which part of a tube can survive a disturbance?](#s5.5)
- [6.6 · From a local birth to a measured ring](#s6.6)
- [7.2 · Can linking fix the size?](#s7.2)
- [8.2 · What follows from a strict energy inequality?](#s8.2)
- [8.6 · Does a lower cost imply a rigid carrier?](#s8.6)
- [6.7 · Does the radius approach the control from both sides?](#s6.7)
- [8.7 · What does a change of part or sign measure?](#s8.7)
- [10.8 · Can an early slice exclude later collection?](#s10.8)
- [4.2 · Can a return be unstable?](#s4.2)
- [4.5 · Can contraction resume after the direct pulse?](#s4.5)
- [4.6 · When does a slope change sign indefinitely?](#s4.6)
- [10.9 · Is repeated equality of the ledger sufficient?](#s10.9)
- [2.1 · Can a front propagate without a distinguished curve?](#s2.1)
- [2.4 · Can an outgoing front replenish the interior?](#s2.4)
- [9.3 · Can a probe register a departed disturbance?](#s9.3)
- [10.10 · Does an exterior signal record internal order?](#s10.10)
- [6.8 · What separates a recorded curve from a persistent object?](#s6.8)
- [6.9 · Can one smooth start meet all four tests?](#s6.9)
- [10.11 · How much of a returning state must be measured?](#s10.11)
- [8.9 · Can a fixed shape reach rest by slowing down?](#s8.9)
- [10.12 · Which return measurements resolve an internal sign?](#s10.12)
- [1.7 · When does translation measure the axial excess?](#s1.7)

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

<a id="s1.1"></a>
## 1.1 · Which uniform states solve the equation?

**Identity** · specified uniform great-circle reference with absolute rate below one.

Previous steps [0.2](#s0.2). Common results B, C.

Use $`h^2=\det A+\Pi^TA\Pi`$ from 0.2. Since $`A\ge I`$, $`e=h-1\ge0`$. Equality requires $`A=I,\Pi=0`$. On a connected region of equality all spatial derivatives vanish. With zero velocity this is a constant solution. Its direction is free until specified by the boundary.

For the uniform great circle with $`s=\sqrt{1-a^2}>0`$, introduce coordinates $`N=(\cos f\cos(at+\theta),\cos f\sin(at+\theta),\sin f)`$. The tangent metric is $`df^2+\cos^2 f\,d(at+\theta)^2`$. Through second order the graph determinant is
```math
D=s^2-2a\theta_t-\theta_t^2+|\nabla\theta|^2-f_t^2+s^2|\nabla f|^2+a^2 f^2+O(3).
```
The extra quadratic term from expanding the square root changes the coefficient of $`\theta_t^2`$ in $`2\mathcal L^{(2)}`$ from $`s^{-1}`$ to $`s^{-3}`$. Removing the linear total derivative and taking plane waves gives
```math
\omega_\theta^2=s^2|k|^2,\qquad \omega_f^2=s^2|k|^2+a^2.
```
Both high-frequency speeds tend to $`s`$. Only when $`a=0`$ do both frequencies vanish at $`k=0`$ on this family. This conclusion concerns perturbations in the indicated coordinates.

**Boundary.** No selection of a distant state.

Further arguments with their own hypotheses · [261](#p261)

<a id="s1.2"></a>
## 1.2 · What does a change of frame preserve?

**Construction** · translation invariance in two directions and work per area · great-circle restriction.

Previous steps [1.1](#s1.1). Common results B, C.

On a great circle of phase $`\phi`$ the equation becomes $`\partial_t(\phi_t/\sqrt D)=\partial_z(\phi_z/\sqrt D)`$, $`D=1+\phi_z^2-\phi_t^2`$. Choose $`\phi=t-\int_0^z w(u)\,du`$ with $`w>0`$ smooth and equal to $`k\in(0,1)`$ off a compact interval. Then $`D=w^2`$, the temporal term is stationary and the spatial quotient is identically $`-1`$. Thus an arbitrary such modulation persists in these coordinates. If one also wants equal phases on both sides, impose $`\int(w-k)\,dz=0`$ modulo $`2\pi`$.

For constant $`w=k`$, the longitudinal line element is $`-2k\,dt\,dz+(1+k^2)dz^2`$. Its speeds are $`0`$ and $`2k/(1+k^2)`$. The coordinate $`t'=(t-kz)/\sqrt{1-k^2}`$ gives a uniform rate $`\sqrt{1-k^2}`$ in the boosted frame. A stationary pattern here extends over the entire transverse plane. Its excess per area is not a localized three-dimensional rest energy.

**Boundary.** Only a per-area disturbance on an assigned exterior.

Further arguments with their own hypotheses · [280](#p280)

<a id="s1.3"></a>
## 1.3 · Do equal means imply equal response?

**Counterexample** · translation invariance in two directions and work per area · great-circle restriction.

Previous steps [1.2](#s1.2). Common results B, C.

A simple diagnostic of information lost by averaging comes from the same exact family. In an interval of length $`L`$ fix the mean of $`w`$ at $`k`$. The pointwise axial density is $`1/w`$. Its excess integral is
```math
\int(1/w-1/k)\,dz=\int\frac{(w-k)^2}{k^2w}\,dz.
```
The cancelled first moment does not cancel the second reading. Conversely, rearrange disjoint smooth bumps while preserving all values and their multiplicities. Every integral of a local function of $`w`$ is unchanged but the order sampled by a moving probe changes. A stability conclusion would require linearizing about the actual profile and specifying the allowed perturbations. Study 324 treats a distinct compensated preparation. No growth rate for the present example is inferred from it.

**Boundary.** An integral does not reconstruct an ordered profile.

Further arguments with their own hypotheses · [324](#p324) · [542](#p542) · [543](#p543)

<a id="s0.4"></a>
## 0.4 · When does a pattern persist?

**Identity** · moving boundaries, finite integrals and valid traces.

Previous steps [0.2](#s0.2). Common results C.

Let $`B(t)`$ move with normal speed $`v_n`$. The equation gives $`e_t+\partial_i S_i=0`$ with $`S_i=-\Pi\cdot G_i`$. Indeed differentiating $`\Pi\cdot V-\mathcal L`$ cancels $`\Pi\cdot\nabla_t V`$ and leaves $`\partial_i(V\cdot\Lambda G_i)`$. Integration on a moving domain then gives
```math
\frac d{dt}\int_{B(t)}e=-\int_{\partial B(t)}(S\cdot\nu-v_n e).
```
A translated window can report a constant value while work passes through both faces. Keep the two signed face readings and the motion of the window. A snapshot tests existence of data, a finite interval tests persistence and an estimate for nearby initial data tests stability. Each requires a different quantifier.

**Boundary.** A conserved total does not track the same material.

<a id="s1.4"></a>
## 1.4 · What is finite after subtraction?

**Identity** · moving boundaries, finite integrals and valid traces · same subtraction on both sides.

Previous steps [0.4](#s0.4). Common results C.

For a fixed rotation axis $`u`$, $`q=u\cdot(N\times\Pi)`$ and $`j_i=-u\cdot(N\times\Lambda G_i)`$ satisfy a local conservation law because $`(VV^T-\sum_iG_iG_i^T)\Lambda`$ is symmetric. Subtract another solution and multiply the charge law by a constant $`a`$. The resulting density and flux are $`w=\Delta e-a\Delta q`$ and $`F=\Delta S-a\Delta j`$. Replacing $`a`$ by a varying field produces the source $`-a_t\Delta q-\nabla a\cdot\Delta j`$. Even the constant subtraction only makes sense globally after checking the tails.

In 551 the mechanical flux vanishes, so the change of relative work in a fixed interval is $`a[\Delta j]_{\rm left}^{\rm right}`$. A nonzero change is possible with no mechanical energy crossing. The result for this open line has finite work per transverse area in a planar extension. Sections 9.4 and 10.2 give two checks on what can be inferred from this measurement.

**Boundary.** Separate convergence, and the connection between different exteriors, require proof.

Further arguments with their own hypotheses · [520](#p520) · [540](#p540) · [541](#p541) · [551](#p551)

<a id="s0.6"></a>
## 0.6 · Which work pays for a return?

Prior steps · [0.2](#s0.2)

Write $`c=\sqrt{1-a^2}`$ with $`0<a<1`$, $`G=d_x N`$, $`K=e_3\times N`$ and $`H^2=\det(I+GG^t)+|\Pi|^2+|G^t\Pi|^2`$ using two tangent coordinates. Then $`w=H-aK\cdot\Pi-c`$. Drop the nonnegative spatial terms and minimize over tangent momentum. The minimizer of the remaining expression is $`\Pi=aK/\sqrt{1-a^2|K|^2}`$. Consequently
```math
w\ge\sqrt{c^2+a^2 N_3^2}-c\ge(1-c)N_3^2 .
```
The second inequality is the chord bound for a concave function of $`N_3^2`$. A region B with root mean square height A needs $`W_B\ge(1-c)|B|A^2`$. At rate 0.6 and A=0.8 this requires 0.128 per unit volume. For a moving boundary add the transported density times its normal speed to the negative outward work flux. Use the flux of H minus a times the axial flux. As $`a\to0`$ this particular estimate loses its content.

**Limit.** A central peak cannot substitute for an integral over the original region.

<a id="s1.5"></a>
## 1.5 · Which time does a background select?

Prior steps · [0.6](#s0.6) · [1.1](#s1.1)

An imposed equatorial exterior has a signed rate a in radians per unit time. In turns use $`a/(2\pi)`$ and conjugate density $`2\pi q`$. Their product and the available work agree. Write $`c=\sqrt{1-a^2}`$, the quantity denoted by $`s`$ in §1.1. The two linear branches satisfy $`\omega^2=c^2|k|^2`$ and $`\omega^2=a^2+c^2|k|^2`$. Thus $`c/|a|`$ compares terms in the second dispersion relation. It diverges on approaching rest and cannot serve as a fixed calibration across exteriors. In particular a peak in a rotating experiment and a crossing of a spatially twisted initial state do not by themselves define successive stages of one history. Test the latter by evolving one common initial state and monitoring all spatial components of the phase gradient. An axial component alone can fall while a transverse component grows.

**Limit.** No common exterior or clock is selected by these examples.

Further arguments with their own hypotheses · [557](#p557) · [558](#p558) · [576](#p576)

<a id="s0.3"></a>
## 0.3 · Which features can be read from a map?

**Identity** · specified regular locus and rank.

Previous steps [0.1](#s0.1). Common results A.

The differential into the tangent plane has at most two independent columns after transposition. At rank two the implicit function theorem leaves one spatial parameter in dimension three. At constant rank one a regular value *within the image curve* can instead have a two-dimensional level. At a critical point neither count follows. For example $`N=(\cos at,\sin at,0)`$ has spatial rank zero although its values over a cycle span a plane. A non-equatorial small circle $`U(t-z)`$ has spatial rank one where $`U'\ne0`$ and its values can span all three ambient directions. Thus the span of many values and the differential rank at one point are different measurements. See [nine records](../records.md).

**Boundary.** The dimension of a critical level is undecided by rank alone.

<a id="s1.6"></a>
## 1.6 · Which field has its own initial data?

Prior steps · [0.3](#s0.3) · [1.3](#s1.3) · [1.4](#s1.4)

Start with a smooth map N and tangent momentum Π. On the regular branch the inverse gives the velocity. The induced metric and the oriented area $`F_{\mu\nu}=N\cdot(N_\mu\times N_\nu)`$ can then be read without prescribing another initial value. In a tangent frame write $`dN=e_1 u+e_2 v`$ with the orientation chosen consistently. Thus $`F=u\wedge v`$, $`F\wedge F=0`$ and $`dF=0`$ by pullback. With temporal components U and cyclic spatial components B this gives $`U\cdot B=0`$.

Averages of products need not be products of averages. For example, averaging the simple forms $`dt\wedge dx`$ and $`dy\wedge dz`$ gives a form whose square is nonzero. This is an algebraic example. Realization by a smooth map in a fixed window and the compactness result for a limiting spacetime measurement are separate assertions in 608.

Keep the centre convention fixed. For W=E−aQ the unnormalized first moment is $`M_W=M_E-aM_Q`$. When the denominators are nonzero, $`X_W-X_E=a(QX_E-M_Q)/W`$. Redistribution of the axial density can move the two readings in opposite directions. A single projected centre cannot define the motion of the entire map.

**Limit.** Coarse data can lose local constraints. A family of six independent readings does not establish six independent local variables.

Further arguments with their own hypotheses · [606](#p606) · [608](#p608)

<a id="s0.5"></a>
## 0.5 · Does a cycle set its own unit?

**Counterexample** · specified uniform great-circle reference with absolute rate below one · prescribed periods or a chosen cover.

Previous steps [0.2](#s0.2). Common results G.

Take a fixed periodic volume $`\mathcal V`$ and the uniform great circle of nonzero speed $`a`$, $`|a|<1`$. Set $`s=\sqrt{1-a^2}`$. Its period is $`T=2\pi/|a|`$, and the signed cycle count is $`\mathop{\mathrm{sgn}}\nolimits a`$. From the inverse above, $`\Pi=V/s`$ and $`E=\mathcal V(1/s-1)`$. Therefore
```math
\oint\!\!\int \Pi\cdot dN=2\pi\mathcal V |a|/s,\qquad
\oint\!\!\int \Pi\cdot dN-ET=T\mathcal V(1-s).
```
The latter also follows by integrating the Lagrangian directly. The first integral divided by $`2\pi`$ is $`\mathcal V |a|/s`$. It varies continuously at fixed positive winding. At $`a=0`$ the limiting action is zero but there is no completed turn of finite duration. Neither a change from radians to turns nor integer winding picks a least positive action.

**Boundary.** One signed turn does not set the action integral.

<a id="s10.3"></a>
## 10.3 · What follows a moving region?

**Identity** · differentiable critical family at fixed constraints.

Previous steps [1.4](#s1.4). Common results B.

Let $`F(v)`$ be the extremal value of $`W-vP`$ on a differentiable branch with exterior, action and constraints fixed. If the branch is critical with respect to the varied field, differentiating gives $`F'=-P`$. Consequently $`W'=vP'`$ and at zero $`W''=P'(0)`$ provided the derivatives exist. For a scalar component $`P(0)`$ need not vanish by this algebra. A constant offset drops out of the derivative. Matching values of $`W`$ and $`P`$ at a point does not fix a tangent slope.

For example two smooth curves $`F_i=F_0-P_0v-M_iv^2/2`$ obey the same identities with different slopes. They give a counterexample to inference from the identities alone. Existence of two solution branches in an actual variational class needs its own construction. Subtraction depending on the velocity adds further derivative terms. Study 320 specifies which quantity is kept fixed.

**Boundary.** A differentiable family must be proved or supplied.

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

<a id="s8.1"></a>
## 8.1 · What is added by mutual linking?

**Construction** · smooth compact disturbances of a constant exterior in three dimensions · specified regular locus and rank.

Previous steps [7.1](#s7.1). Common results G, J.

Place two compact representatives of 7.1 inside disjoint balls and set the exterior equal to their common constant. All derivatives match. At two generic regular target values, the two complete preimages split into links in the two balls. The cross linking vanishes since one link bounds a chain inside its own ball. Hence $`H=H_1+H_2`$. Local energy integrals add. Spatial separation inside this preparation can be changed without changing these sums. This gives no force law when the subsequent supports meet.

If the two components are instead framed tubes with mutually linked cores, the two ordered cross terms need not vanish. At unit transverse degrees their sum is $`2\,\mathrm{Lk}(C_1,C_2)`$ when the push-offs remain disjoint. Keeping the same self-framings is essential. Two disjoint supports need not fit into disjoint balls. A missing cross term would misidentify the class.

**Boundary.** Disjoint support and disjoint enclosing balls are different conditions.

<a id="s8.3"></a>
## 8.3 · When does a joined region remain joined?

**Identity** · persistent separation in a contractible chart.

Previous steps [8.1](#s8.1). Common results G.

Suppose each separating surface maps strictly inside a common open hemisphere about $`p`$. On that surface the normalized interpolation $`[(1-s)N+sp]/|(1-s)N+sp|`$ never has a zero because its dot product with $`p`$ stays positive. Use it in an attached collar to cap the interior. Two caps confined to this hemisphere are homotopic relative to the inner boundary. The local index is thereby well defined. While a smooth family of such separating surfaces persists, the capped maps furnish a homotopy and preserve that local index.

When the chosen cap fails, the certificate stops. Loss of that certificate is not a measured change of index. Try another admissible surface and record the time interval over which the continuation is justified. A common density level may form earlier than any topological rearrangement. In a discrete experiment a check on vertices alone must be supplemented by a valid spatial and temporal interpolation test.

**Boundary.** Failure of one separating cap is not an index measurement.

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

<a id="s6.3"></a>
## 6.3 · Can a ring appear and disappear?

**Identity** · specified regular locus and rank.

Previous steps [5.1](#s5.1). Common results B.

Follow a regular colour on a smooth space-time slab. If every spatial differential over that colour has rank two and the preimage stays in a compact interior, the normal velocity in 5.1 lifts time translation to a smooth vector field on the preimage. Its finite-time flow gives diffeomorphic fibres. A change of component count therefore requires failure of spatial regularity or a boundary event. It does not require $`D=0`$. For example the local chart $`(x^2+y^2-t,z)`$ has circles after $`t=0`$ and none before. Choosing small chart velocities keeps a positive determinant near the event. This is a kinematic illustration. Study 314 supplies a dynamical test.

**Boundary.** Local topology change need not cross a singularity of the evolution.

<a id="s9.1"></a>
## 9.1 · What was actually created?

**Identity** · persistent separation in a contractible chart · smooth data on D>0.

Previous steps [8.3](#s8.3), [6.3](#s6.3). Common results B.

Take a smooth solution from $`t_0`$ to $`t_1`$. For the root action the substitution $`\widehat N(t)=N(t_0+t_1-t)`$ gives $`\widehat\Pi=-\Pi`$ at the reversed time, unchanged $`D,e`$ and opposite $`S`$. This follows because $`V`$ changes sign while $`M`$ does not. Reversal of a prescribed moving exterior must also reverse that exterior. Reversing only the inner pulse generally produces different data.

If a reversed history begins with one connected preimage and ends with two capped components, it proves that such a separation is possible for prepared data. It does not show production from two unlinked remote waves. In particular $`H_{\rm total}=0`$ permits already separated local $`+1,-1`$ at the start. Inspect the initial restrictions and the regularity of the whole intervening history. Study 310 makes the saddle event explicit.

**Boundary.** Prepared separation is different from a general incident-wave threshold.

<a id="s9.6"></a>
## 9.6 · Which part of a two-input response belongs to the encounter?

Prior steps · [9.1](#s9.1) · [0.3](#s0.3)

For the same reference define a measurement M on each history at a common time, in common axes. Compute $`M_{AB}-M_A-M_B+M_0`$. An additive response cancels identically. A quadratic detector can give a nonzero result even for a linear field. For example $`|u+v|^2-|u|^2-|v|^2=2\Re(\bar u v)`$. Use the actual field differences and a detector control before inferring interaction. In a tandem window at time 15.84 the rear relative residual norm is 4.725 percent. Emission from the leading centre at 7.92 cannot cover the required distance to that window at unit speed. Initial tails and earlier interactions remain possible. A later directional test needs matched incoming perturbations and exposure times at the two receivers. One terminal ratio cannot supply them.

A stronger test uses the output of one encounter in a second encounter. In 579 the equatorial graph of 2.5 admits such a relay in open space. In transformed time s write $`p=u_s,\ l=\nabla u,\ R^2=1+|l|^2-p^2>0`$. For any unit direction v the density $`e'=(1+|l|^2)/R-1`$ and flux $`S'=-pl/R`$ obey
```math
e'-v\cdot S'=\frac{|l+vp|^2+(R-1)^2}{2R}.
```
Thus both choices of sign are nonnegative. Let $`E'_U`$ be the integral over the selected output and $`\rho_U`$ its integrated deficit in direction v divided by $`E'_U`$. Integrating the opposite sign on the complement gives $`(2-\rho_U)E'_U\le E'+v\cdot P`$. At zero total momentum a nearly perfectly directed output takes at most one half in the limit. The calculation uses one transformed time slice. The finite experiment still needs two more prepared inputs for the next encounter. The weak construction supplies no sustained amplification.

**Limit.** Equal initial totals alone cannot match the incident states.

<a id="s9.7"></a>
## 9.7 · Which differences survive a common reading?

Prior steps · [9.6](#s9.6) · [1.4](#s1.4)

Fix the exterior, the initial slice, the coordinates of the target and the incoming test. The Cauchy state is the pair $`(N,\Pi)`$. A list of integrals $`m`$ would be sufficient for the next measurement $`Y`$ if $`m(f)=m(g)`$ always implied $`Y(f)=Y(g)`$. This is a quantifiable requirement on the chosen class. A single pair of histories disproves it.

In 580 the pre-contact stress tensors agree pointwise, along with work, momentum and vector internal moment. The difference is read in the front and rear of a later probe. For a current with density q and flux j, integrate over two adjacent cells. An internal face contributes the same integral with opposite signs. The sum erases it. A weighted difference with weights +1 and −1 counts it twice. Account for the exterior faces as well. This explains how the observed distinction is compatible with a conserved total. Constructing the incoming data is an additional step in 580.

In a shared tangent frame write each nonzero outgoing component as $`z_i=r_i e^{i\theta_i}`$. Under a common rotation the complex products $`\bar z_i z_j`$ are unchanged. Knowledge of all $`r_i`$ and the products on a spanning tree reconstructs each phase difference by multiplying normalized edge products along a path. A single missing connection leaves an independent rotation of a component. An isolated zero has no phase. Intensities alone lose this test. The separated windows in 595 realize the ambiguity at the level of outgoing data. The slower mean term in 596 has different hypotheses.

A probe reading, the replenishment of an amplitude and the return of ordinary energy require three separate flux balances. In 583 even the same influx can accompany correction or doubling of a squared error.

**Limit.** An observable internal orientation need not stay in a compact region once the probe leaves.

<a id="s5.5"></a>
## 5.5 · Which part of a tube can survive a disturbance?

Prior steps · [5.1](#s5.1) · [0.3](#s0.3)

Let a solid torus be swept by meridian disks. Suppose the side wall misses a connected open target patch C. The degree of each disk at a value in C is constant as the disk moves around the torus, by homotopy invariance with the boundary excluded. For almost every regular value, the preimage inside is a finite collection of oriented closed curves. The sum of their winding numbers around the torus is their algebraic intersection with the disk. If the degree is one, at least one component has nonzero winding. This proof allows oppositely oriented components and exchange of identities.

A cap $`N_3>h`$ has area $`2\pi(1-h)`$, or fraction $`(1-h)/2`$ of the target. For h=0.77 this equals 0.115. It is an area fraction, independent of how much work the curves carry. When the wall meets the cap, stop the argument. To restore it check the boundary and degree again. A coarse counter returning zero on ambiguous samples cannot certify loss. In record 33 the per-sample sufficient test for the fixed cap gives 17, 24 and 27 of 46 observations at disk radii 4.1, 4.5 and 4.9, although the less restrictive flag is true 45 times for each.

**Limit.** Degree controls a sum over components while the wall excludes the chosen values.

<a id="s6.6"></a>
## 6.6 · From a local birth to a measured ring

Prior steps · [6.3](#s6.3) · [5.5](#s5.5)

Near the upper pole use $`u=N_1=x,\ v=N_2=x^2+y^2+z^2`$ at zero time with $`u_t=0,\ v_t=-b,\ 0<b<1`$. At the origin $`D=2(1-b^2)>0`$. Work in a small chart, taper the velocity first, then interpolate to the equatorial exterior and normalize away from zero. On the local smooth solution solve $`u=0`$ for x. The restricted v has a positive definite Hessian in y,z and minimum with time derivative −b. By the parameter Morse lemma the zero set changes from empty to a regular circle with leading radius $`\sqrt{bt}`$. The rank is two on the new curve. D need not vanish at this event.

In the separate repeated calculation, take $`u=N_1+iN_2`$ as a complex projection. Sum principal edge increments around each plaquette, then divide by $`2\pi`$. Orient the dual edges. On the original grid require one incoming and one outgoing edge at every occupied vertex, traverse each component and record its displacement on the cover. The stored summaries report no edge on eight samples through 6.3 and one closed component with zero box winding at 33 samples from 7.2 through 36. They cannot reconstruct unrecorded intermediate times. The independent analysis below rechecks the summaries.

At a sample let m be the minimum modulus at vertices and δ the smallest angular margin to π. Projection on each edge bisector bounds its distance from zero below by $`m\sin(\delta/2)`$. Moving all endpoints less than that preserves every winding. The minimum over 41 samples exceeds 0.00015526. This bounds detector sensitivity on the saved samples. It gives no dynamical stability estimate.

**Limit.** The local construction, the discrete samples and global persistence are different claims.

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

<a id="s8.2"></a>
## 8.2 · What follows from a strict energy inequality?

**Obstruction** · smooth compact disturbances of a constant exterior in three dimensions · freely dilatable compact static competitors · separate competitor class or action, never an input to a pure-root claim.

Previous steps [7.2](#s7.2), [8.1](#s8.1). Common results D.

Write $`I_h`$ for the infimum of static work among smooth compact perturbations with fixed constant exterior in linking class $`h`$. Gluing two near-minimizers gives $`I_{h+k}\le I_h+I_k`$. The infimum need not be attained. By shrinking any fixed number of compact units on the pure branch one obtains $`I_h=0`$ for every integer $`h`$ in this class. Positivity excludes strict binding by this *static infimum* criterion. In particular there is no quotient of positive static masses to compute from it.

For a different functional, a trial map with $`E_2<2E_1^{\rm trial}`$ proves only $`I_2<2E_1^{\rm trial}`$. To infer $`I_2<2I_1`$, one needs proof that the particular comparison profile has $`E_1^{\rm trial}=I_1`$, or an independent bound $`I_1>E_2/2`$. Attainment by some other profile alone does not suffice. Read the positive-correction comparison of 274 with that distinction. Dynamical confinement at fixed nonzero momenta is another problem.

**Boundary.** Strict static binding by positive infima fails in this class.

<a id="s8.6"></a>
## 8.6 · Does a lower cost imply a rigid carrier?

Prior steps · [0.6](#s0.6) · [8.2](#s8.2)

For positive longitudinal P compare the infimum $`I_a(P)`$ with the full-dispersal line $`cP`$. The strict gap excludes total dispersal in the stated class. Even a function $`dP`$ with $`0<d<c`$ would satisfy the strict comparison while remaining additive. A gap alone cannot exclude splitting into two nonzero momenta. Near the infimum a tracked window can carry a rank-two signal for the smooth lifetime. Rigid translation has an additional obstruction.

Let $`N=R_3(at)m(x,y,z-vt)`$ approach the rotating equator uniformly, with finite relative work, bounded derivatives and $`0<v<c`$. Write $`X=m_x,Y=m_y,Z=m_z,K=e_3\times m`$, $`A_0=I+ZZ^t-(aK-vZ)(aK-vZ)^t`$, $`d_0=\sqrt{\det A_0}`$. These matrices act on the two-dimensional tangent space. Assume $`n=m_3`$ satisfies $`n^2\le 1-v^2/c^2`$. The global longitude φ exists. Put $`p=\phi_z`$. After momentum minimization enlarge the transverse lengths by $`\sqrt b`$. The volume term becomes $`d_0\sqrt{(b+\lambda_1)(b+\lambda_2)}`$ with the nonnegative eigenvalues of $`A_0^{-1/2}(XX^t+YY^t)A_0^{-1/2}`$. Its derivative at one is at least $`d_0`$ by the arithmetic-geometric mean inequality. Subtract $`b(c+avp/c)`$ before the variation. The longitudinal derivative is a null term for compact variations. Cut off the dilation on expanding shells, whose errors vanish by finite excess and bounded slopes.

Stationarity now requires $`\int(d_0-c-avp/c)\le0`$. But
```math
d_0^2-(c+avp/c)^2=(c^2-v^2+a^2n^2)n_z^2/(1-n^2)+a^2n^2-2avn^2p+[1-v^2/c^2-(1-v^2)n^2]p^2 .
```
The quadratic has positive leading coefficient and discriminant $`4a^2n^2(n^2-1+v^2/c^2)\le0`$. Equality forces $`n_z=0`$ and hence n=0 at every point by the exterior condition. Then p=0 and the profile is constant. Thus a nonconstant rigid profile requires $`\max|m_3|>\sqrt{1-v^2/c^2}`$. For v=0 use $`d_0\ge c`$ directly without longitude, with equality only at n=0 and Z=0. This separate argument excludes the stationary case. Do not insert a fitted centroid speed as an exact translation velocity.

**Limit.** A continuously tracked region can change shape and velocity.

<a id="s6.7"></a>
## 6.7 · Does the radius approach the control from both sides?

Prior steps · [6.6](#s6.6) · [8.6](#s8.6)

In 34A the primary loop supplies a mean radius R. Compare perturbed solutions to the reference at matching times. Let T be the campaign's stated clean-time estimate. For each sign compute the largest remaining offset on the final fraction of the window, relative to the starting offset,
```math
M_\pm(f)=\frac{\max_{fT\le t_j\le T}|R_\pm(t_j)-R_0(t_j)|}{|R_\pm(0)-R_0(0)|}.
```
This is a retrospective diagnostic. The maximum prevents one accidental crossing from looking like persistent agreement. A common moving reference removes part of the unperturbed motion.

| a | Initial P | Samples for f=0.75 | Compressed | Expanded |
|---|---:|---|---:|---:|
| 0.60 | 600.704 | 21.6–28.8 | 0.07507 | 0.20587 |
| 0.25 | 450.574 | 35.1–45.0 | 0.09708 | 0.09369 |

For f=0.5 the two pairs are (0.16635, 0.34784) and (0.09708, 0.09369). The first experiment rescales the profile. The second moves the axis. The first preparation costs 7.3201 and 8.3497 above its reference on the coarse grid, 7.3311 and 8.3431 on the finer grid. This refinement concerns the initial cost alone. New initial axial charges in the first set are 376.616 and 23.153 against 231.304. The histories cannot converge globally to one identical state with these different conserved totals.

In the second comparison the campaign estimate T is about 45.636. The recorded endpoint 54 is excluded. Its section resolution diagnostic is zero on the compared low-momentum runs. The fitted frequency failed held-out validation and the proposed resonant forcing stage has no runs. With the supplied [diameters](../cuts.json) check the distinction directly. At the lower rate and smaller momentum, the density along the x diameter stays above half of its maximum between its two side peaks on 130 of 130 sampled cuts. On each of four half-axes measure the interval around the maximum of absolute height between the two 0.77 crossings by linear interpolation. Take the median. Under opposite thickness changes, widths 4.6014 and 5.6270 become 5.1378 and 4.8085, against a reference 5.1225 becoming 4.9705. Both cross the reference at levels 0.75 and 0.85 as well. A height interval and a connected high-work region need not yield the same thickness.

The evidence supports a finite reduction in radius offsets. Frequency, asymptotic attraction, convergence of the free trajectories and simultaneous recovery of thickness and local work are open. Use [the calculation](../survey.py) and [input rows](../observations.json).

**Limit.** The compared releases match initial longitudinal momentum. Their axial integrals and initial works differ.

<a id="s8.7"></a>
## 8.7 · What does a change of part or sign measure?

Prior steps · [8.3](#s8.3) · [9.7](#s9.7) · [6.7](#s6.7)

Take one fixed cube and measure a component of momentum $`P_A`$ for each subset A of the three prepared inputs. Use the same axis and the same background in all eight runs. Form
```math
 I=P_{123}-P_{12}-P_{13}-P_{23}+P_1+P_2+P_3-P_\varnothing.
```
Any contribution indexed by a proper subset B occurs with weight $`(1-1)^{3-|B|}=0`$. This cancellation also applies to the preparation and measurement rules. Changing those rules between runs spoils the interpretation. Project onto the unit component of input −17 perpendicular to the resultant direction 10. For the lower background rate, the signed change up to 36 is −67.734. The six outward faces independently give +67.477. The residual is −0.257. Over the final 6.3 time units it is −2.317. The full-interval closure is not a uniform error estimate.

Three loops become one, two and one again at both rates. In the higher-rate case stop before the first sampled violation at 37.8. The lower-rate changes occur at 14.4, 19.8 and 22.5. The count alone gives no correspondence from incoming to outgoing curves.

For two prepared groups reverse the transverse direction in either group while keeping the core polarities. Expand $`I(x,y)=A+Bx+Cy+Dxy`$ on two signs. Multiply by $`xy`$ and average over the four settings. This gives $`D=(I_{RR}+I_{LL}-I_{RL}-I_{LR})/4`$. For half the right minus left half-box momenta, the changes of D up to 33.3 are +1.05437 and −0.36817 at 0 and 90 degrees. Mid-plane and outer fluxes give +1.05815 and −0.36573. A change of sign with geometry is resolved in these records. The test removes independent group responses. It cannot isolate a term requiring all four members. Use [the recorded components](../intervals.json) and [the calculation](../outcomes.py).

**Limit.** A finite contrast can be generated by one interacting pair. Ring identity and autonomous binding are unresolved.

<a id="s10.8"></a>
## 10.8 · Can an early slice exclude later collection?

Prior steps · [10.3](#s10.3) · [8.7](#s8.7)

Let e, S and T be excess energy, momentum and spatial stress on the quiet branch. The current $`(e,S)`$ and the directional contraction $`(d,j)=(e-n\cdot S,S-Tn)`$ for a unit vector n are conserved and causal. The latter follows by contracting the stress tensor with a future null vector, using the energy-flux inequality in every inertial frame. Use a final ball B at time t=L and set $`s=n\cdot x-t-b`$. Intersect $`s>0`$ with the backwards expansion of B by radius L−t. The integral of d is nonincreasing there, since each smooth boundary moves inward at speed one and $`d+j\cdot\nu\ge0`$. Call its initial value $`D_*`$.

For $`h>0`$ take
```math
 \psi=\min\{1,s_+/h,\mathop{\mathrm{dist}}\nolimits(x+(L-t)n,B^c)^2/[2h(L-t)]\}.
```
Where $`e>0`$ put $`v=S/e`$. On the active branches $`(\partial_t+v\cdot\nabla)\psi\ge-(1-n\cdot v)/h`$, using $`|v-n|^2\le2(1-n\cdot v)`$. Integrate the energy law against this weight. The final forward part of B must contain at least $`(\int\psi(0)e(0)-LD_*/h)_+`$. If two such final regions have distance greater than the proposed diameter, any candidate misses at least the smaller of the two lower bounds.

A separate return test in 599 assumes zero momentum and a full cycle of duration T with energy E. For its normalized paired increments of work redistribution and oriented area, the sum of lengths obeys $`L_n\le\sqrt{I(ET-I)}\le ET/2`$. Here I is the canonical line integral. The second inequality follows by completing the square. For example, two simultaneous components of length 0.4 ET each pass separate half-budget comparisons but their vector length exceeds 0.56 ET. This last example is arithmetic alone.

**Limit.** The energy cap below uses finite total energy and a quiet exterior. Subtracting a rotating background need not preserve its inequalities.

<a id="s4.2"></a>
## 4.2 · Can a return be unstable?

**Construction** · specified uniform great-circle reference with absolute rate below one · translation invariance in two directions and work per area.

Previous steps [1.1](#s1.1). Common results B, C.

On a revolving background choose at $`t=0`$ the equatorial map and uniform momentum plus a small, compact transverse momentum $`\pm p(z)e_3`$ added to the same axial momentum. The two energies agree pointwise since $`A=I`$ and $`h=\sqrt{1+|\Pi|^2}`$. The change of vector charge is $`\mp p e_2`$. With $`\int p=0`$ all integrated excess charges agree. The transverse velocities are opposite. Therefore even matching the map and all these integrals does not select a future trace.

Here the two launches are reflection partners. They establish nonuniqueness of reconstruction from totals, without proving that one remains and the other escapes. Study 287 gives the stronger comparison in its planar class. A periodic oscillation in that class may be unstable when bending modes are admitted, as in 288. To test that change one must propagate a transverse variation over a full return and examine its multiplier.

**Boundary.** The example has reflection partners, with no long-time split proved here.

<a id="s4.5"></a>
## 4.5 · Can contraction resume after the direct pulse?

Prior steps · [0.6](#s0.6) · [4.2](#s4.2)

For a fixed region define the cumulative boundary inflow as the negative outward relative-work flux integrated over time. Subtract the initial stock and this inflow from the measured work. This residual should vanish while the regular balance applies. Repeat for nested regions. If an inward force resumes after the direct pulse, check whether the outer region lost the work that the inner region gained. A delayed response at a distant layer can bypass intermediate layers. Separate the contribution of every specified layer by inclusion and exclusion over preparations in which those layers are present or absent. A nonzero mixed term establishes dependence on them all. Its fraction of the total must still be measured. A new extremum or a repeated change of connection does not by itself identify a reservoir.

**Limit.** Recovery of a sign leaves the magnitude, support and next source to be checked.

<a id="s4.6"></a>
## 4.6 · When does a slope change sign indefinitely?

Prior steps · [4.5](#s4.5) · [1.1](#s1.1)

Use the decaying symmetric meridional line in the unit-characteristic coordinates of 585. On the constant density start $`T=at`$, $`X=az/\sqrt{1-a^2}`$. For a fixed old momentum the inner coordinate must first be recovered. The half angle obeys $`\theta_{TT}-\theta_{XX}=-\sin\theta\cos\theta`$. Write $`d=\sin\theta`$, $`C=\cos\theta`$, $`g(f)=f_T^2+f_X^2+\sin^2 f`$ and $`G=\int g(\theta)dX`$. Multiplication by $`2\theta_T`$ gives $`\partial_T g=2\partial_X(\theta_X\theta_T)`$.

**Select the reference before reading the turns.** Take the isolated decaying line of 585 at $`0<\kappa<1`$, $`\Omega^2=1-\kappa^2`$. With the usual three Pauli matrices the auxiliary system is
```math
 2p_X=(i\theta_T\sigma_1+i\Omega d\sigma_2+\kappa C\sigma_3)p,\quad
 2p_T=(i\theta_X\sigma_1-\kappa d\sigma_2-i\Omega C\sigma_3)p.
```
At the initial time match the subspaces decaying at opposite ends by a zero of their two-column determinant. Isolation and persistence of that root are hypotheses here. The normalized real coordinates $`(x,y,z)=p^\dagger\sigma p/(p^\dagger p)`$ have unit length. The third coordinate tends to +1 on the left and −1 on the right. It is unrelated to the original longitudinal coordinate.

**Subtract a square.** Set $`A=-2\arctan(\kappa x/\Omega)`$, $`e=\theta-A`$, $`V=\Omega C-\kappa dx`$, $`U=\Omega d+\kappa Cx`$, $`D_0=\Omega^2+\kappa^2 x^2`$. The system gives $`x_X=-zU`$, $`x_T=-yV`$ and $`z_X=xU-\theta_T y+\kappa C y^2`$. Differentiating A and subtracting the squares gives
```math
 g(\theta)-g(e)=-4\kappa\partial_X(z\Omega V/D_0),\qquad
 \mathcal R=G-8\kappa=\int g(e)dX\ge0.
```
The two boundary values of the quantity differentiated are +1 and −1. Integrate $`e_X^2+\sin^2 e\ge2|\partial_X\cos e|`$ on both sides of any point. Then $`1-\cos e\le\mathcal R/4`$. For $`\mathcal R<4`$ continuity from either end fixes the nearby branch, $`|e|\le b=\arccos(1-\mathcal R/4)`$.

**Count actual changes of sign.** Symmetry keeps $`z(0,T)=0`$. Write $`x+iy=e^{i\beta}`$ at the centre. The system gives $`\beta'=\Omega\cos e+\kappa\cos\beta\sin e`$, hence
```math
 |\beta'-\Omega|\le\Delta=\Omega\mathcal R/4+\kappa\sqrt{\mathcal R/2}.
```
If $`\Delta<\Omega`$, each successive half turn takes between $`\pi/(\Omega+\Delta)`$ and $`\pi/(\Omega-\Delta)`$ in T. One turn is $`2\pi`$ radians. If also $`b<\min(2\arcsin\kappa,\pi-2\arcsin\kappa)`$, the slope $`N_{3,X}=-\sin\theta`$ at the centre has opposite signs at successive readings. The argument gives neither a fixed phase offset nor decay of the residual. In [the four numerical examples](../intervals.json), the fixed positive perturbation gives the interval 3.92015 to 3.93387 in T. The FP64 inputs are illustrative, without interval certification.

**Limit.** The argument requires the symmetric line and an isolated root. It does not extend through transverse contact in a finite three-dimensional realization.

<a id="s10.9"></a>
## 10.9 · Is repeated equality of the ledger sufficient?

Prior steps · [10.8](#s10.8) · [4.6](#s4.6) · [9.7](#s9.7)

With $`W=E-aQ`$, matching E and Q matches W exactly. A fourth column adds no independent constraint. For the rotating construction of 600 a finite number of simultaneous matches of E, Q, J and W inside a ball is compatible with alternating derivatives and compensating changes outside. One way to see the interpolation issue is to write a scalar difference proportional to $`\prod_{j=0}^k(t-j\tau)`$. It vanishes at every sampled time, but the derivatives there are proportional to $`(-1)^{k-j}j!(k-j)!\tau^k`$. This polynomial illustrates the logical gap. Its realization in the field requires the rank and data construction of 600. The order of the excursion is $`\tau^{k+1}`$ for fixed k and small step. Increasing k changes the preparation.

The stronger test keeps one preparation fixed. Follow the same connected region with a buffer and measure the field and its canonical momentum modulo one permitted symmetry. Record the outward flux and the change of current inside nested windows. Remove each part in matched controls and repeat the same later probe. In 597, even restoring signs and nonlinear transfer coexist with escape from every bounded moving ball. In 587 the indefinite alternation depends on a symmetric line. Neither result decides the unrestricted three-dimensional case.

**Limit.** A failure of this inference does not rule out a localized relative cycle. No complete three-dimensional example passes all tests here.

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

<a id="s2.4"></a>
## 2.4 · Can an outgoing front replenish the interior?

**Counterexample** · great-circle restriction · translation invariance in two directions and work per area.

Previous steps [2.1](#s2.1). Common results B.

Take two pulses on the same null coordinate with disjoint supports. Their support intervals translate together and the gap between them never closes. They cannot produce an incoming front by this mechanism. For a counterpropagating control on a great circle choose $`\phi=F(t-z)+G(t+z)`$. Then $`D=1-4F'G'`$. On overlap the nonlinear residual after multiplication by $`D^{3/2}`$ is $`4[(F')^2G''+(G')^2F'']`$. Even admissible overlapping data generally do not evolve as a linear superposition.

To claim inward replenishment integrate the signed flux through a specified surface. Distinguish an inward crossing generated after emission from an incoming branch already present in the data. A radial outgoing shell (376) and a periodic multiplet (550) have different geometries and different contact mechanisms.

**Boundary.** A nonlinear residual does not predict an outgoing component.

<a id="s9.3"></a>
## 9.3 · Can a probe register a departed disturbance?

**Reduction** · ordered small probe transport.

Previous steps [2.4](#s2.4). Common results B.

A probe can distinguish histories even when their net accumulated input vanishes. For linearized transport let two short steps act by $`e^{\epsilon A}`$ and $`e^{\epsilon B}`$ on a column. Multiply their power series around the closed rectangle
```math
e^{\epsilon A}e^{\epsilon B}e^{-\epsilon A}e^{-\epsilon B}=I+\epsilon^2(AB-BA)+O(\epsilon^3).
```
For $`A_{12}=1,B_{21}=1`$ with other entries zero, the commutator is $`\mathop{\mathrm{diag}}\nolimits(1,-1)`$. Reversing traversal reverses the second-order term. The individual first-order inputs sum to zero. This finite-dimensional calculation identifies the order to look for. Realization by two actual histories and the bounds on the probe require 337. It would be invalid to count the changed probe itself as proof of remaining work at the encounter.

**Boundary.** The matrix calculation alone does not realize a scattering experiment.

<a id="s10.10"></a>
## 10.10 · Does an exterior signal record internal order?

Prior steps · [9.3](#s9.3) · [9.6](#s9.6) · [1.6](#s1.6)

In the radial test begin with matching exterior data. Use the same incoming direction at relative angle β and compare two signs of internal motion. Read the selected component after both direct passages and before a reflected contribution can arrive. For common amplitude h the difference has leading term $`h^3\sin(2\beta)\mathcal K`$ with remainder $`O(h^5)`$. Reversing β changes the leading sign. Halving h divides the leading difference by eight at a nonzero reading. A cancellation at one position is compatible with a nontrivial source. Moving the probe and comparing a family of readings is stronger.

In the ordered-path test transport tangent axes along the first four paths. Opposite orders generate opposite signed areas in the developed plane. A separate path crosses all four and then the distant receiver. For the selected shapes the leading signed curvatures at that receiver are $`\mp4\pi^3\delta^3+O(\delta^4)`$. Taking half their difference and dividing by the signed leading term gives a unit limit with an order-δ correction. Removing the first paths and retracing the crossing path are distinct controls. Reuse of the crossing path is possible in the construction, while the receiver does not transfer the imprint by a complete crossing of its two halves.

**Limit.** The radial and ordered-path preparations are distinct. Neither result proves that every receiver can regenerate the recorded signal.

<a id="s6.8"></a>
## 6.8 · What separates a recorded curve from a persistent object?

Prior steps · [6.6](#s6.6) · [6.7](#s6.7) · [8.7](#s8.7)

**Procedure.** Follow the work distribution and the regular preimages separately. Check admissibility first. Record the signed loop list and mutual linking matrix at each available instant. A sign on a loop labels a local choice of pole. A regional index instead requires a closed map, for example by verifying a cap on each enclosing surface, closing without crossing the chosen values, and computing the linking of distinct regular preimages in that closure. A zero total can hide opposite regional indices.

**Observation.** In record 50.2 the counts at times 19.2, 20, 20.8, 21.6 are 0, 2, 3, 0. The nonempty sign lists are (+,−) and (−,+,+). All reported mutual links and the mixed sum vanish. At mesh spacing one the shortest reported length 8.16 gives a circumference-equivalent radius of only 1.30 mesh steps. This number is a resolution warning even for a closed trace. It says nothing about local curvature bounds.

**Decision.** Require the same incoming history, tracked outgoing work, disjoint closures and refinement at fixed physical scales before assigning separate indices. Require stability against a change of input before assigning an independently selected size. Exclude stopped or flagged histories from claims covering a full interval. In batch 51 a record completed its time window despite a failed spectral test.

**Limit.** Stored time slices give neither continuous certification between slices nor a topological index for each enclosed region.

<a id="s6.9"></a>
## 6.9 · Can one smooth start meet all four tests?

Prior steps · [0.2](#s0.2) · [6.6](#s6.6) · [6.8](#s6.8)

Take the zero-correction regular equation. Set $`a=1/4,\ b=\sqrt{1-a^2}`$, $`N=(\cos\theta\cos\phi,\cos\theta\sin\phi,\sin\theta)`$. At time zero use
```math
\theta=.95\exp[-((\rho/9.5)^2+(z/2.3)^2)/2],\qquad
\phi=.62 z\exp[-((\rho/13.5)^2+(z/3.6)^2)/2].
```
The angles are in radians. All widths, the axis and the exterior are choices of data. No target pole occurs. In the moving orthonormal basis put $`X_i=(\theta_i,\cos\theta\,\phi_i)`$, $`K=(0,\cos\theta)`$, $`B=I+X^tX=\left(\begin{smallmatrix}d&f\\f&e\end{smallmatrix}\right)`$, $`C=\det B`$.
Taking the determinant first in the spatial block gives $`D=C(1-V^t B^{-1}V)`$. Differentiating $`1-\sqrt D`$ in V gives $`\Pi=CB^{-1}V/\sqrt D`$. Thus $`H=\sqrt{C+\Pi^tB\Pi}`$, $`w=H-aK\cdot\Pi-b`$ and $`S_z=-X_z\cdot\Pi`$.

At fixed position data maximize $`bS_z-w=b+\Pi\cdot Y-H`$ with $`Y=aK-bX_z`$. Cauchy applied to $`a,b`$ gives $`(l\cdot Y)^2\le(l\cdot K)^2+(l\cdot X_z)^2<l^tBl`$ for nonzero l at every finite point. Complete the square in $`\Pi_0+f\Pi_1/d`$. With $`x=Y_1-fY_0/d,\ H_0=C(1-Y_0^2/d)`$ the unrestricted optimum is $`b-\sqrt{H_0-dx^2}`$. Restricting $`\Pi_1\ge0`$ replaces x by its positive part. Neither total momentum nor total axial moment is held fixed in this optimization.

Prepare the strict smooth variant $`g=(x+\sqrt{x^2+\delta^2(a-x)^2})/2`$, $`V=(Y_0,g+fY_0/d)`$. Then
```math
D_g=H_0-dg^2,\quad K\cdot\Pi=\cos\theta\,dg/\sqrt{D_g},\qquad bS_z-w=b-(H_0-dxg)/\sqrt{D_g}.
```
Since g is strictly positive even at x=0, motion cannot vanish on this starting slice where the determinant is positive. Positivity concerns the full axial density. Integrate with $`2\pi\rho\,d\rho\,dz`$. For $`\delta=.08`$ the interval calculation gives $`D_g>.7898`$ and $`0.9470487<bP_z-W<0.9470509`$. The choice .16 reverses the latter sign. Inspect the interval assumptions and the independent Cartesian check in the accompanying calculation guide.

Under free evolution the first sampled polar circle occurs at 7.2 after a sample without one at 6.3, for both signs. The fine positive case already has a zero of velocity near .143. Local winding +1 at a circle and nonzero initial velocity do not establish persistent motion everywhere. Compare the derivative of the contour with the inverse-Jacobian velocity and then with work transport. The latter differs appreciably.

On open smooth slices use the norm P of the integrated momentum, adding the gradient of a smooth extension of the exterior longitude times a/b inside the integral when required for convergence. The Gaussian data have integrable uncorrected momentum. Then $`P\ge P_z`$. Study 618 bounds concentration and spans of closed fibres for a positive area of values under a strict invariant gap with uniform exterior decay. Such fibres may already exist away from the pole at the start. No conclusion from this estimate alone assigns them a pole, a fixed label or a thickness. The compact-start test of 617 uses different hypotheses. Study 619 further distinguishes a cubic saving in cost from a fifth-order precision requirement for a quadratic speed test.

### Why the pole is not selected by the gap

Here is the route of the estimate in 618. Use $`\mathcal B_j=N\cdot(\partial_kN\times\partial_lN)`$ in cyclic order, distinct from the matrix B above. On the smooth branch $`w+b\ge b\sqrt C`$ by minimization over momentum and $`C=1+|X|^2+|\mathcal B|^2\ge(1+|\mathcal B|)^2`$. Thus $`\int|\mathcal B|\le W/b`$. Orient z along the compensated momentum and write $`\lambda=K\cdot dN-df`$ for the exterior-corrected spatial form. The local inequality $`w-bp_z\ge a\lambda_z`$ gives $`\int\lambda_z\le-(bP-W)/a`$. The spatial curl of this form is $`2N_3\mathcal B`$.

Two analytical inputs in this route are important. The localization estimate in 565 extracts a radial disk test $`|\int\psi N_3\mathcal B_j|\ge\eta>0`$ in some bounded window from a uniform strict gap and a work bound. A nonzero global integral alone would not give this uniform conclusion. Next use disks normal to j at height s with radius r. Let k be the integer degree of the disk map at y off its rim. Integrating by parts in r gives
```math
\int\psi N_3\mathcal B_j=-\int\partial_r\psi(s,r)\int_{S^2} y_3 k(s,r,y)\,d\Omega\,ds\,dr .
```
The bounded variation estimate of 618 in the joint variables $`(s,r,y)`$ excludes unbounded multiplicity on vanishing measure. The resulting disk lemma gives a positive area of values away from the equator and a positive measure of disk parameters with a common nonzero degree. These two input lemmas are cited here, not proved by the numerical examples.

To see why this implies a whole line, use coarea. The integral of the total length over target values is at most $`W/b`$. On a subset of positive area the length is therefore bounded by some M. Regular fibres there are compact since the exterior misses those values. For any one closed component C, intersections of the full plane cancel algebraically. Integrate absolute multiplicity first over heights, and alternatively over radii using the side of the cylinder. Each projection costs at most the length. Hence
```math
\int |k_C|\,ds\,dr\le\mathop{\mathrm{length}}\nolimits(C)\min(\mathop{\mathrm{osc}}\nolimits_C s,\mathop{\mathrm{osc}}\nolimits_C r).
```
If the common degree covers parameter measure at least σ then some contributing component has both spans at least σ/M. It intersects a test disk and has length at most M, so the entire component lies in an enlarged bounded region. This is a slice estimate. The selected values, window and components may change. It neither singles out the north pole nor produces a minimum thickness.

**Limit.** The time history is a meridional calculation. Closed lines in the open-domain estimate need not be the same polar circle.

<a id="s10.11"></a>
## 10.11 · How much of a returning state must be measured?

Prior steps · [10.9](#s10.9) · [10.10](#s10.10) · [6.9](#s6.9)

Measure the state as the pair of the map and its conjugate momentum. After removing exterior rotation compare both fields under a single spatial displacement and rotation. In 620 the restriction to a moving ball returns for the base history. The first variation can escape the ball completely while a quadratic correction survives readjustment of the return. In 621 an exact global match would extend by uniqueness to repeated matches. The transverse weighted edge estimate for a smooth compact disturbance excludes such a nontrivial match, including translation along the rotation axis. The infinitesimal test uses the variational equation shared by time and symmetry derivatives. Read the edge argument under its full smoothness hypotheses. A Gaussian tail lies outside compact support. Its finite-time contour data cannot be rejected by that argument, nor can a repeated radius alone demonstrate global recurrence.

**Limit.** Exact global recurrence for a smooth compact disturbance is excluded in the stated class. Noncompact tails, tolerance tests and local returns remain distinct.

<a id="s8.9"></a>
## 8.9 · Can a fixed shape reach rest by slowing down?

Prior steps · [1.4](#s1.4) · [6.6](#s6.6) · [10.3](#s10.3)

Let X have rows of spatial derivatives in the tangent plane and let $`\pi`$ be the canonical momentum. Put $`U=\mathrm{tr}(X^tX),\ l=\det(X^tX),\ S=-X\pi,\ q=(e_3\times N)\cdot\pi`$.
Then $`H^2=1+U+l+|\pi|^2+|S|^2,\ w=H-aq-b`$. Differentiating H at fixed momentum gives the positive semidefinite tensor $`C_{ij}=H_{X_i}\cdot X_j`$, with trace $`(U+2l+|S|^2)/H`$. Expand the square to obtain
```math
 \xi=2w-\mathrm{tr}C=
 [w^2-l+|\pi|^2-q^2+(bq-a)^2]/H\ge0.
```
Indeed minimizing $`H-aq`$ over momentum gives $`\sqrt{\det(I-a^2kk^t+X^tX)}`$ with $`k=e_3\times N`$. For two positive semidefinite matrices in dimension two, the square root of the determinant of their sum is at least the sum of the two square roots. The first is at least b, so $`w\ge\sqrt l`$.

Put $`m=R_3(-at)N,\ \pi_0=R_3(-at)\pi-(a/b)e_2,\ S^*=-\nabla m\cdot\pi_0,\ i_v=\pi_0\cdot(\partial_t+v\cdot\nabla)m`$. The compensated stress is $`T^*_{ij}=C_{ij}+\delta_{ij}(i_v+v\cdot S^*-w)`$. Integrating the momentum balance with weight $`x-vt`$ and taking the trace gives
```math
 \dot{\mathcal V}=3I+2v\cdot P^*-W-\Xi ,
\quad I=\int i_v,\quad P^*=\int S^*,\quad\Xi=\int\xi .
```
For a finite moving volume subtract the surface term with integrand $`(x-vt)_j (T^*_{ij}-v_i S^*_j)n_i`$. Neglecting it in an arbitrary periodic box is unjustified.

If the averaged growth and surface term vanish, the transverse projection gives $`\langle I\rangle+v\cdot P^*\le W`$, while the trace gives $`3\langle I\rangle+2v\cdot P^*\ge W`$. For a rigidly translating profile after background removal, $`I=0`$. Hence $`W/2\le v\cdot P^*\le W`$. With bounded momentum and work bounded away from zero this class cannot continue to rest. At rest an internally changing state instead requires $`W/3\le\langle I\rangle\le W`$.

**Limit.** The argument requires localization and a vanishing averaged boundary term. A time-dependent internal motion contributes to the balance.

<a id="s10.12"></a>
## 10.12 · Which return measurements resolve an internal sign?

Prior steps · [0.5](#s0.5) · [10.11](#s10.11) · [8.9](#s8.9)

Fix a nonzero exterior rate a. In the rotating frame assume a smooth family of full returns of map and momentum up to translation L and spatial rotation Θ about a common axis through the chosen origin. Set $`W=E-aQ`$ with E and Q the integrated laboratory excess and axial excess under the same subtraction. Use $`A=\int_0^\tau\!\int(\sqrt D-b)\,dx\,dt`$, the negative of the subtracted Lagrangian integral. This is distinct from the integral of conjugate momentum along a cycle.

On a solution the interior first variation vanishes. Variation of the starting pair cancels between matched endpoints. At the final time the displacement at fixed time contains $`-m_t\,\delta\tau`$ and the negative spatial generators of the matching motion. In the variation of A the first combines with the upper limit to give $`W\,\delta\tau`$. The two generators contribute $`-P\,\delta L-J\,\delta\Theta`$, where P and J are the axial momentum and spatial angular momentum. Denote the remaining side contribution by B. Therefore
```math
 \delta A=W\delta\tau-P\delta L-J\delta\Theta+B,\qquad
 aQ\delta\tau=E\delta\tau-P\delta L-J\delta\Theta-\delta A+B.
```
If duration is constant, this gives a compatibility condition without determining Q. A shift in the time origin does not vary the duration. Independent variations with nonzero duration derivative must agree.

Study 622 uses a normalized annular average on radii 8 through 12 with a=0.4. The phase has coefficients $`(\omega,m,k)=\pm(0.72,2,0.14)`$ in time, azimuth and z. Sign reversal preserves mechanical quadratic data, but subtraction of the background shifts both signed readings. Direct Q values are 0.541894 and −1.414765. Vary duration, displacement and frequency, then vary the axial slope too. In the last test the moving ends contribute B. Omitting B can reverse the inferred sign. Use the independent integral and centred differences in s622.py to test this at three radial orders.

**Limit.** A full return is assumed. The annular calculation tests the boundary formula. It gives no existence result for a free localized branch.

<a id="s1.7"></a>
## 1.7 · When does translation measure the axial excess?

Prior steps · [1.4](#s1.4) · [10.12](#s10.12)

Let the integrated excess of laboratory energy be E. Suppose the longitudinal first moment exists, the boundary term vanishes and a complete return translates the field by L in time τ, allowing rotation about the same axis. By the energy balance its first moment changes by $`P\tau`$ for the conserved longitudinal momentum P. By translation it changes by $`EL`$. Thus $`P=Ev`$ for $`v=L/\tau`$. If the family continues differentiably through rest at fixed a, with sufficiently rapid decay, then
```math
 M_\parallel=(\partial_v P)_0=E_0=W_0+aQ_0 .
```
A speed inferred from one instantaneous work centroid need not be v. The carrier may exchange work with its exterior and the two moments may move differently.

For fixed nonzero a, if all states also share one ratio $`W_0/M_\parallel=c`$, then $`Q_0/M_\parallel=(1-c)/a`$. Hence different positive masses and equal nonzero absolute moments cannot coexist with those assumptions. This is an exclusion of a joint hypothesis. No universal ratio has been derived. At a=0 the identity cannot read the sign.

When the longitudinal boundary contribution is nonzero write $`P^*(v)=vE^*(v)+B_{\rm tail}(v)`$. Differentiating adds $`B'_{\rm tail}(0)`$ even if the boundary value itself vanishes at rest. The compensated and uncorrected momenta must be distinguished. Never combine a derivative from one exterior with a return on another.

**Limit.** Differentiability through rest, finite first moments or justified cutoffs and full compatible recurrence are hypotheses. No such family is constructed by this identity.

Further arguments with their own hypotheses · [622](#p622)

<a id="details"></a>
## Selected studies

These are excerpts from the local treatments. For the notation preceding an excerpt, follow its source link. Numbers refer to the study sequence. Omitted material remains omitted. Where the argument depends on a missing table or a separate calculation the excerpt cannot certify that step.

<a id="p261"></a>
[Source 261](../studies/LXX.md#p261) · [Contents](#main)

## 5. Neighbour-Gradient Comparison Laws, Global Helical Budget Minimizers, Characteristic Energy-Slope Cusps, and Moving Degree-Two Concentration (Package 261)

### 5.1 Tier I · Exact Continuum Theorems

**Theorem 5.1 (Local Neighbour-Gradient Comparison Dichotomy, Global Helical Minimizers under $`(Q, P)`$ Budgets, and Integral Orbital Stability).**

1. **Local ensemble-dependent angular preference and exact Legendre dual.** *Holding $`N_x, N_y`$ fixed ($`C = I_2 + N_x N_x^t + N_y N_y^t`$, $`S = \det C`$) and varying $`w = N_z`$ via $`y = C^{-1/2} w`$, $`v = C^{-1/2} N_t`$, $`p = C^{1/2}\Pi`$, we have $`D = S[1 + \lvert y\rvert^2 - v^t B v]`$ ($`B = (1 + \lvert y\rvert^2) I_2 - y y^t`$) and $`e + F_\alpha(1) = l A/\sqrt{D} + \beta(2A - D)`$ ($`A = S(1 + \lvert y\rvert^2)`$). All three local comparisons are even in $`y`$ and yield opposite angular preferences depending on what is held fixed:*
   - *At fixed velocity $`v`$ and $`\lvert y\rvert`$: canonical energy $`e`$ decreases with $`D`$, so $`y \parallel v`$ ($`w \parallel N_t`$) minimizes $`e`$ (and $`\partial_{\lvert y\rvert^2} e\rvert_0 = \frac{l\sqrt{S}(1 - 2\lvert v\rvert^2)}{2(1 - \lvert v\rvert^2)^{3/2}} + \beta S`$ turns negative as $`\lvert v\rvert \to 1`$, at the expense of changing $`\Pi`$), whereas the fixed-rate Routhian cost $`R = e - \Pi \cdot N_t = F_\alpha(D) - F_\alpha(1)`$ is minimized at $`y \perp v`$ for $`\lvert v\rvert < 1`$.*
   - *At fixed conjugate momentum $`p`$: exact scalar Legendre duality gives*

```math
e + F_\alpha(1) = \min_{h > 2\beta S} \frac{1}{2}\left[h(1 + \lvert y\rvert^2) + \frac{l^2 S}{h - 2\beta S} + \frac{\lvert p\rvert^2 + (p \cdot y)^2}{h(1 + \lvert y\rvert^2)}\right],
```

*which is strictly minimized in angle at $`y \perp p`$ ($`\Pi \cdot w = 0`$) and strictly increasing in $`\lvert y\rvert^2`$ along every direction (selecting zero optimal non-zero gradient magnitude). Moreover, arbitrary pointwise flips of columns must obey the Cartan structure equations $`da = \omega \wedge b`$, $`db = -\omega \wedge a`$, $`d\omega = -a \wedge b`$ to integrate to a single smooth $`S^2`$ field.*
2. **Global helical budget minimizers and integral orbital stability.** *On a fixed flat $`T^3`$ with prescribed volume-averaged Noether charge $`\langle N \times \Pi\rangle = q e_3`$ ($`q > 0`$) and momentum $`\langle -\Pi \cdot \nabla N\rangle = p e_z`$ ($`K = e_3 \times N`$), every $`(v, a)`$ with $`v^2 + a^2 < 1`$ obeys the supporting inequality $`e - v p_z - a q_3 \ge F_\alpha(D_*) - F_\alpha(1) \ge F_\alpha(1 - a^2/(1 - v^2)) - F_\alpha(1)`$ ($`u_* = -v N_z + a K`$). Inside $`\lvert p\rvert < q^2`$, setting $`k = p/q`$ uniquely determines $`\omega \in (\lvert k\rvert, \sqrt{1 + k^2})`$ by $`2 F'_\alpha(b)\omega = q`$ ($`b = 1 + k^2 - \omega^2 > 0`$, $`v = k/\omega`$, $`a = \omega - v k`$). Whenever $`k L_z \in 2\pi\mathbb{Z}`$, the exact equatorial helix*

```math
N = (\cos(\omega t - kz + \phi), \sin(\omega t - kz + \phi), 0), \qquad e_{\mathrm{hel}} = \omega q + F_\alpha(b) - F_\alpha(1),
```

*is the unique (up to global phase) global energy minimizer across all smooth fields (including out-of-plane and transverse variations), with coercive excess density $`G \ge c \min(H^2, H)`$ ($`H = \lvert N_3\rvert + \lvert N_x\rvert + \lvert N_y\rvert + \lvert N_z + k K\rvert + \lvert N_t - \omega K\rvert`$) providing integral orbital stability along smooth evolution (and $`L^2`$ gradient control at $`\beta > 0`$). For incommensurate $`\mathrm{dist}(k L_z, 2\pi\mathbb{Z}) > 0`$, $`2\lvert\sin(k L_z/2)\rvert\langle\lvert K\rvert\rangle \le L_z\langle\lvert N_z + k K\rvert\rangle`$ forces a strictly positive gap above $`e_{\mathrm{hel}}`$. On $`\lvert p\rvert = q^2 > 0`$ and $`\lvert p\rvert > q^2`$, the null bound $`E = \lvert P_z\rvert`$ is attained (on great or constant-latitude small circles when commensurate, subject to the periodic Poincaré bound $`\lvert q\rvert \le L_z \lvert p\rvert / (2\pi)`$).*

*Proof sketch.* Part 1 differentiates $`D = S[1 + \lvert y\rvert^2 - v^t B v]`$ and justifies the scalar dual by strict convexity and endpoint growth in $`h > 2\beta S`$ ($`D = l^2 S^2 / (h - 2\beta S)^2 > 0`$). Part 2 completes the square in $`D_*`$ ($`1 - \frac{a^2}{1 - v^2} K K^t + N_x N_x^t + N_y N_y^t + (1 - v^2)(N_z + \frac{a v}{1 - v^2} K)(N_z + \frac{a v}{1 - v^2} K)^t`$) and bounds the non-negative excess $`G`$ near and away from the helical locus. $`\square`$

---

**Theorem 5.2 (Exact One-Sided Characteristic Energy-Slope Cusp and Moving Degree-Two Concentration Scaling).**

1. **Exact one-sided characteristic cusp slopes.** *At any fixed commensurate helix $`(k, \omega, q, p_0 = k q)`$ ($`\omega > \lvert k\rvert`$, $`b = 1 + k^2 - \omega^2 > 0`$) on a fixed $`T^3`$, the infimum $`\mathcal{E}(p, q)`$ of mean energy over all smooth fields with budgets $`(q e_3, p e_z)`$ (without planar or derivative restrictions) has exact one-sided derivatives at $`p_0`$:*

```math
\mathcal{E}(p_0 + \delta, q) = e_{\mathrm{hel}} + v_\pm \delta + o(\lvert\delta\rvert), \qquad
v_\pm = \frac{k\omega \pm \sqrt{b}}{1 + k^2}, \qquad \pm\delta > 0.
```

*Both at $`\alpha = 0`$ and $`\alpha > 0`$, the cusp slopes $`v_\pm`$ strictly bracket the smooth continuous-envelope slope $`k/\omega`$ (and can share the same sign, so a slope cusp does not imply a local minimum in $`p`$) and coincide identically with the two characteristic speeds of the linearized latitude cone around the helix — strictly narrower than the longitudinal phase cone $`c_\psi^2 = (l/\sqrt{b} + 2\beta)/(l/b^{3/2} + 2\beta) > b`$ in the resting rotor frame (before boosting both pairs by $`k/\omega`$) at $`\beta > 0`$. Upper attainment is realized by axial latitude waves $`d = \varepsilon_1 \cos(n z)`$, $`d_t = -v_\pm d_z`$ with exact $`q`$-compensated frequency $`\Omega = \omega + O_n(\varepsilon_1^2)`$ and exact finite-$`n`$ slope*

```math
\frac{\langle e\rangle - e_{\mathrm{hel}}}{\delta} = v_\pm \pm \frac{\omega^2 - k^2}{2\sqrt{b}\,n^2} + O_n(\varepsilon_1^2)
```

*(taking $`\varepsilon_1 \to 0`$ first, then $`n \to \infty`$; does not assert that finite-$`\delta`$ minimizers are single-$`n`$ waves).*
2. **Moving degree-two concentration scaling.** *Keep the commensurate helical parameters $`k`$ and $`\omega > \lvert k\rvert`$ fixed as $`\beta \downarrow 0`$ ($`q = 2 F'_\alpha(b)\omega`$, $`p = k q`$) on a fixed torus of transverse area $`A`$, and restrict to smooth maps of transverse degree $`d = 2`$. Then*

```math
\inf_{d = 2,\; \mathbf{q} = q e_3,\; \mathbf{p} = p e_z} \langle e\rangle - e_{\mathrm{hel}} - \frac{8\pi}{A} = \Theta(\sqrt\beta) \qquad (\beta \downarrow 0),
```

*(with zero infimum unattained smoothly at $`\beta = 0`$), shifting the small-$`\beta`$ excess from the static $`\Theta(\beta)`$ order of Theorem 4.1 to $`\Theta(\sqrt\beta)`$. Any near-optimal family concentrates out-of-equator excursions ($`\lvert N_3\rvert > 1/2`$) into volume fraction $`\Theta(\sqrt\beta)`$ with $`\langle N_3^2\rangle = O(\sqrt\beta)`$ and $`\langle j^2\rangle = O(\beta^{-1/2})`$.*

*Proof sketch.* Part 1 (lower bound without derivative restrictions): for any $`v \in (v_-, v_+)`$ ($`a = \omega - k v`$, $`1 - v^2 - a^2 > 0`$), periodic divergence inversion and the 3D Sobolev inequality $`W^{1,1} \to L^{3/2}`$ bound $`\langle\rho^2\rangle \le C\varepsilon`$ and $`\|\rho^2\|_{3/2} \le C\varepsilon`$ ($`\rho = \lvert m - e_1\rvert`$, $`\varepsilon = \langle G\rangle`$ at $`v_0 = k/\omega`$). Subtracting the global $`\gamma`$-Lipschitz McShane extension $`\Phi(m) = \inf_{p \in B}[B_v p_2 + \gamma\,\mathrm{dist}_v(m, p)]`$ ($`\gamma < 1`$) in the determinant-induced sphere metric $`A = (1 - v^2) I_2 - a^2 (J K_m)(J K_m)^t`$ controls large gradients even at $`\beta = 0`$, yielding $`\langle e\rangle - e_{\mathrm{hel}} - v\delta \ge -o(\varepsilon)`$ before letting $`v \to v_\pm`$. Part 2 (lower bound): with $`C_{\mathrm{hel}} = I_2 - (\omega^2 - k^2) K K^{\mathsf{T}}`$ and $`c = \sqrt{\det C_{\mathrm{hel}}} = \sqrt{b + (\omega^2 - k^2) N_3^2}`$, $`D_* \ge (c + \lvert j\rvert)^2`$ combined with $`\int_X \lvert N_3 j\rvert \ge 4\pi`$ and Young/Cauchy–Schwarz gives $`c_1\langle N_3^2\rangle + \frac{1}{2}\beta\langle j^2\rangle \ge c'\sqrt\beta`$. Part 2 (upper bound): pulling back a fixed-disk stereographic degree-2 map $`m_\lambda`$ by the target-conformal diffeomorphism $`\Psi`$ adapted to $`C_{\mathrm{hel}}`$, namely $`d\theta^2 + \frac{\cos^2\theta}{1 - (\omega^2 - k^2)\cos^2\theta}\,d\phi^2`$, achieves $`\sqrt{D} = j_{\mathrm{new}} + c`$ on the core, eliminates the cut-off tail defect, matches $`q`$ exactly by $`\Omega - \omega = O(\lambda^2 + \beta)`$, and optimizes at $`\lambda = \beta^{1/4}`$. $`\square`$

---

### 5.2 Tier II · Primary-JSON Verified Numerical Certificates (Tables 15–16)

**Table 15.** Local neighbour-gradient comparison across fixed velocity $`e`$, fixed conjugate momentum $`H`$, and fixed-rate cost $`R = e - \Pi \cdot N_t`$ (`packet_261/raw/local.json`, ambient columns $`Z = ((0.3, -0.4), (0.6, 0.1))`$, $`\lvert y\rvert = 0.4`$; confirms $`e_\parallel < e_\perp`$, $`H_\perp < H_\parallel`$, $`R_\perp < R_\parallel`$, and $`e_\parallel < e_0`$ at $`v = 0.9`$).

| $`\alpha`$ | $`v`$ | $`e_0`$ | $`e_\parallel`$ | $`e_\perp`$ | $`H_\parallel`$ | $`H_\perp`$ | $`R_\parallel`$ | $`R_\perp`$ | $`\min D`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.6 | 0.6263936332 | 0.687441199 | 0.7516795512 | 0.7516795512 | 0.7076358658 | 0.163752551 | 0.1210749128 | 1.25680896 |
| 0 | 0.9 | 1.984962311 | 1.551171294 | 2.214902798 | 2.214902798 | 2.029994059 | -0.2302500406 | -0.3891684684 | 0.37311516 |
| 0.003095 | 0.6 | 0.6265460677 | 0.6880512406 | 0.7521943436 | 0.7518833286 | 0.7078454338 | 0.1638350326 | 0.1211200037 | 1.25680896 |
| 0.003095 | 0.9 | 1.979100222 | 1.548811019 | 2.209134165 | 2.208434289 | 2.024032283 | -0.2300869683 | -0.3887026078 | 0.37311516 |
| 0.04 | 0.6 | 0.6282290677 | 0.6947865916 | 0.7578780674 | 0.7541398893 | 0.7101707169 | 0.1647456954 | 0.1216178437 | 1.25680896 |
| 0.04 | 0.9 | 1.914378029 | 1.52275168 | 2.145443807 | 2.137019293 | 1.95821853 | -0.2282865191 | -0.3835591315 | 0.37311516 |

**Table 16.** One-sided characteristic cusp slopes and finite-$`n`$ convergence at $`k = 1`$, $`b = 0.64`$ (`packet_261/raw/cusp.json`; amplitude-extrapolated $`t \in \{0.02, 0.01\}`$ on $`N = 32`$ points/harmonic; all 144 rows across $`k = \pm 1`$ verified in `verify_paper_lxx.py`, with symmetric $`k = -1`$ slopes $`-v_\mp`$ and max inter-grid slope difference $`\le 1.328 \times 10^{-11}`$, max analytical deviation $`\le 2.746 \times 10^{-10}`$).

| $`\alpha`$ | Sign | $`n`$ | $`\min D`$ | Edge $`v_\pm`$ | Formula $`v_\pm \pm \frac{\omega^2 - k^2}{2\sqrt{b}\,n^2}`$ | Extrapolated Slope | Max Grid Diff |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | -1 | 4 | 0.6400332039 | 0.1830951895 | 0.1690326895 | 0.1690326897 | 3.690436845e-12 |
| 0 | -1 | 16 | 0.6400364712 | 0.1830951895 | 0.1822162832 | 0.1822162834 | 7.058520435e-13 |
| 0 | -1 | 64 | 0.6400366754 | 0.1830951895 | 0.1830402578 | 0.183040258 | 0 |
| 0 | 1 | 4 | 0.6400033478 | 0.9830951895 | 0.9971576895 | 0.9971576895 | 3.321232178e-12 |
| 0 | 1 | 16 | 0.6400066149 | 0.9830951895 | 0.9839740957 | 0.9839740958 | 4.440892099e-12 |
| 0 | 1 | 64 | 0.6400068191 | 0.9830951895 | 0.9831501211 | 0.9831501212 | 1.496580637e-13 |
| 0.003095 | -1 | 4 | 0.6400333193 | 0.1830951895 | 0.1690326895 | 0.1690326897 | 1.327679633e-11 |
| 0.003095 | -1 | 16 | 0.640036594 | 0.1830951895 | 0.1822162832 | 0.1822162834 | 1.252953297e-11 |
| 0.003095 | -1 | 64 | 0.6400367987 | 0.1830951895 | 0.1830402578 | 0.183040258 | 2.81885626e-12 |
| 0.003095 | 1 | 4 | 0.6400033628 | 0.9830951895 | 0.9971576895 | 0.9971576895 | 3.108624469e-15 |
| 0.003095 | 1 | 16 | 0.6400066374 | 0.9830951895 | 0.9839740957 | 0.9839740958 | 9.177769655e-12 |
| 0.003095 | 1 | 64 | 0.6400068421 | 0.9830951895 | 0.9831501211 | 0.9831501212 | 8.892775405e-12 |
| 0.04 | -1 | 4 | 0.6400346679 | 0.1830951895 | 0.1690326895 | 0.1690326898 | 3.745947996e-12 |
| 0.04 | -1 | 16 | 0.6400380296 | 0.1830951895 | 0.1822162832 | 0.1822162834 | 7.373046618e-12 |
| 0.04 | -1 | 64 | 0.6400382397 | 0.1830951895 | 0.1830402578 | 0.183040258 | 7.365608123e-12 |
| 0.04 | 1 | 4 | 0.6400035385 | 0.9830951895 | 0.9971576895 | 0.9971576895 | 4.546141241e-12 |
| 0.04 | 1 | 16 | 0.6400069 | 0.9830951895 | 0.9839740957 | 0.9839740958 | 9.159895065e-12 |
| 0.04 | 1 | 64 | 0.6400071101 | 0.9830951895 | 0.9831501211 | 0.9831501212 | 4.203859483e-12 |

---

<a id="p280"></a>
[Source 280](../studies/LXXV.md#p280) · [Contents](#main)

## 4. Dispersionless Background Arrest, Fixed-Budget Sign Asymmetry, Dual-Polarization Readout, and Volume / Positive $`\alpha`$ Obstructions (Package 280)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Exact Dispersionless Background Arrest, Hodograph Split, Sharp Fixed-Budget Infimum, and Dual-Polarization Probe Readout at $`\alpha = 0`$):**
*Let $`\alpha = 0`$ on the equatorial great circle $`N = (\cos\phi, \sin\phi, 0)`$ with $`u_\phi = \phi_t`$, $`w_\phi = -\phi_z`$, $`r_\phi = \sqrt{1 + w_\phi^2 - u_\phi^2} > 0`$, $`q_\phi = u_\phi/r_\phi`$, $`j_\phi = w_\phi/r_\phi`$, $`p_\phi = S_z = q_\phi w_\phi`$, $`h_{\mathrm{bg}} = e + 1 = \sqrt{(1 + q_\phi^2)(1 + w_\phi^2)}`$, and moving rotor background $`\phi_0 = t - k_{\mathrm{bg}} z`$ ($`0 < k_{\mathrm{bg}} < 1`$, rest-frame rate $`\sqrt{1 - k_{\mathrm{bg}}^2}`$, background values $`(r_0, q_0, j_0, p_0, h_0) = (k_{\mathrm{bg}}, 1/k_{\mathrm{bg}}, 1, 1, k_{\mathrm{bg}} + 1/k_{\mathrm{bg}})`$). Denote by $`E, Q, P, \Theta_{\mathrm{sl}}`$ the spatial integrals of $`h_{\mathrm{bg}} - h_0`$, $`q_\phi - 1/k_{\mathrm{bg}}`$, $`p_\phi - 1`$, $`w_\phi - k_{\mathrm{bg}}`$ per unit transverse area, and set $`v_{\mathrm{esc}} = 2 k_{\mathrm{bg}}/(1 + k_{\mathrm{bg}}^2)`$, $`\gamma_{\mathrm{bg}} = (1 - k_{\mathrm{bg}}^2)/(1 + k_{\mathrm{bg}}^2)`$, and co-moving generator work $`\mathcal{B}_{\mathrm{bg}} = E - k_{\mathrm{bg}} P - (1 - k_{\mathrm{bg}}^2) Q`$. Then:*

1. *(Exact dispersionless arrest and hodograph separation.) Every smooth profile $`w_\phi(z) > 0`$ with compactly supported $`w_\phi - k_{\mathrm{bg}}`$ defines an exact dispersionless arrested solution $`\phi = t - k_{\mathrm{bg}} z - \int_{ -\infty}^z (w_\phi - k_{\mathrm{bg}})\,dz'`$ with $`r_\phi = w_\phi`$, $`q_\phi = 1/w_\phi`$, $`j_\phi = p_\phi = 1`$, $`h_{\mathrm{bg}} = w_\phi + 1/w_\phi`$ (background current continues flowing through the stationary profile). For any smooth compactly supported equatorial Cauchy data with energy coordinate $`d\sigma = h_{\mathrm{bg}}\,dz`$ and unit tangents $`F' = (1 + p_\phi, q_\phi - w_\phi)/h_{\mathrm{bg}}`$, $`G' = (1 - p_\phi, -q_\phi - w_\phi)/h_{\mathrm{bg}}`$ satisfying $`\min F'_z + \min G'_z > 0`$, the exact global smooth graph solution*

```math
(z, \phi)(t, \sigma) = \tfrac{1}{2}\bigl[F(\sigma + t) + G(\sigma - t)\bigr]
```

   *splits cleanly after finite time into stationary $`F`$ (velocity $`0`$) and escaping $`G`$ (velocity $`v_{\mathrm{esc}}`$) separated by a flat background-density plateau, with exact branch budgets*

```math
Q_F = \tfrac{1}{2}\bigl(E + Q - \Theta_{\mathrm{sl}} - P/k_{\mathrm{bg}}\bigr), \qquad \Theta_F = \tfrac{1}{2}\bigl(E - Q + \Theta_{\mathrm{sl}} - k_{\mathrm{bg}} P\bigr), \qquad E_F = E - \tfrac{1}{2}\bigl(k_{\mathrm{bg}} + 1/k_{\mathrm{bg}}\bigr) P, \qquad P_F = 0,
```

   *and $`G`$-budgets by subtraction ($`E_G = P/v_{\mathrm{esc}}`$). In particular, from neutral initial data $`q_\phi \equiv 1/k_{\mathrm{bg}}`$, $`w_\phi = k_{\mathrm{bg}} + a b'(z/L)`$ ($`Q = P = \Theta_{\mathrm{sl}} = 0`$, $`E > 0`$ by strict convexity of $`h_{\mathrm{bg}}`$ in $`w_\phi`$):*

```math
(E_F, Q_F, \Theta_F, P_F) = (E, E/2, E/2, 0), \qquad (E_G, Q_G, \Theta_G, P_G) = (0, -E/2, -E/2, 0),
```

   *with strictly positive co-moving generator work $`\mathcal{B}_F = (1 + k_{\mathrm{bg}}^2) E/2`$ and $`\mathcal{B}_G = (1 - k_{\mathrm{bg}}^2) E/2`$; a negative stationary charge $`Q_F < 0`$ from $`Q = P = \Theta_{\mathrm{sl}} = 0, E > 0`$ is impossible. Requiring exact identical return of $`(N, \Pi)`$ on the intermediate plateau is equivalent to $`\Theta_F = 2\pi n`$, giving $`E = 4\pi n, Q_F = 2\pi n`$ ($`n = 1, 2, \dots`$, achieved by length rescaling $`L`$, not selected by the PDE).*
2. *(Sharp fixed-budget infimum and sign asymmetry.) Across all smooth equatorial data on arbitrarily long intervals (and extending to free latitude $`K = e_3 \times N`$, $`a_{\mathrm{lat}} = \lvert K\rvert`$, $`N_z = -w_\phi K + \lambda_{\mathrm{lat}} e_f`$ with unit meridional tangent $`e_f`$, and transverse derivatives in the neighbourhood $`0 < w_\phi < 1`$, $`0 < \gamma_{\mathrm{bg}} w_\phi < v_{\mathrm{esc}}`$ via the corrected tangent-determinant formula $`(b - c w_\phi)^2 + (1 - a_{\mathrm{lat}}^2)\{1 - (b - c w_\phi)^2 + c^2 \lambda_{\mathrm{lat}}^2\}`$ for both supporting planes $`(b, c) \in \{(0, 1), (v_{\mathrm{esc}}, \gamma_{\mathrm{bg}})\}`$),*

```math
E_{\inf}(Q, P, \Theta_{\mathrm{sl}}) = \max\bigl\{Q + \Theta_{\mathrm{sl}},\; v_{\mathrm{esc}} P + \gamma_{\mathrm{bg}}(Q - \Theta_{\mathrm{sl}})\bigr\},
```

   *with sharpness proved by small-amplitude covariance competitors using $`B_{\mathrm{cov}} = P - k_{\mathrm{bg}} Q - \Theta_{\mathrm{sl}}/k_{\mathrm{bg}} = \int (q_\phi - 1/k_{\mathrm{bg}})(w_\phi - k_{\mathrm{bg}})\,dz`$. At $`P = \Theta_{\mathrm{sl}} = 0`$ and $`q_* > 0`$, the two signs are sharply asymmetric: $`Q = +q_*`$ yields $`E_{\inf} = q_*`$, $`\mathcal{B}_{\inf} = k_{\mathrm{bg}}^2 q_*`$ (attained by a continuous stationary family), whereas $`Q = -q_*`$ yields $`E_{\inf} = -\gamma_{\mathrm{bg}} q_*`$, $`\mathcal{B}_{\inf} = \gamma_{\mathrm{bg}} k_{\mathrm{bg}}^2 q_*`$ (unattained in the equator because equality would force $`P = v_{\mathrm{esc}} E`$). For $`Q = 2\pi, P = 0`$, the $`\Theta_{\mathrm{sl}} = 0`$ stationary profile has $`E = 2\pi`$ — half the lab excess energy of the $`E_F = 4\pi, \Theta_F = 2\pi`$ neutral-start remnant.*
3. *(Dual-polarization linear probe transmission.) On any stationary profile with $`0 < w_\phi < 1`$, equatorial phase ($`\psi`$) and latitude ($`f`$) linear fluctuations decouple by latitude reflection with quadratic Lagrangian $`\mathcal{L}_2 = \tfrac{1}{2}(A y_t^2 + 2 B y_t y_z - C_0 y^2 - C_1 \lvert\nabla_\perp y\rvert^2)`$ (zero $`y_z^2`$ coefficient from the inverse induced metric). Every probe of frequency $`\nu_{\mathrm{pr}} \neq 0`$ and transverse wavevector $`p_\perp`$ transmits strictly rightward ($`+z`$) with full amplitude recovery and phase shift relative to the uniform background*

```math
\Phi_{\mathrm{pr}} = \frac{1}{2}\left[\nu_{\mathrm{pr}} E_F - \frac{\lvert p_\perp\rvert^2 \Theta_F + \mathbf{1}_f (Q_F - \Theta_F)}{\nu_{\mathrm{pr}}}\right].
```

   *On the neutral-start arrested remnant ($`Q_F = \Theta_F = E/2`$), **both linear polarizations receive the identical phase shift** $`\Phi_{\mathrm{pr}} = \tfrac{E}{2}(\nu_{\mathrm{pr}} - \lvert p_\perp\rvert^2/(2\nu_{\mathrm{pr}}))`$ at every $`\nu_{\mathrm{pr}} \neq 0`$ and $`p_\perp`$ (on-axis group delay $`E/2 = Q_F`$), whereas a $`\Theta_{\mathrm{sl}} = 0`$ prepared state of equal $`Q`$ splits latitude minus phase by $`-Q/(2\nu_{\mathrm{pr}})`$.*

**Theorem 4.2 (Volume-Confinement Virial Obstruction at $`\alpha = 0`$, Positive $`\alpha`$ Shock Steepening, and Corotating Axial-Tail Exclusion):**

1. *(Longitudinal-stress virial obstruction at $`\alpha = 0`$.) On $`X \times \mathbb{R}_z`$ or open $`\mathbb{R}^3`$ at $`\alpha = 0`$, let $`H_{\mathrm{vir}} = I_2 - U U^{\mathsf{T}} + X_x X_x^{\mathsf{T}} + X_y X_y^{\mathsf{T}}`$ ($`U = N_t, X_i = N_i`$) and $`A_{\mathrm{vir}} = \det H_{\mathrm{vir}}`$, so $`T_{zz} = 1 - A_{\mathrm{vir}}/\sqrt{D}`$. For any smooth solution with $`D > 0`$, stationary or $`T`$-periodic stress-energy tensor, integrable stress deviation from the background over a period, and $`\lvert N_t\rvert \le 1`$ everywhere (including all corotating equilibria $`N = R_3(t) m(x, y, z)`$ of arbitrary amplitude), multiplying $`\partial_t S_z + \partial_j(T_{jz} - \delta_{jz}) = 0`$ by cut-off $`z`$ gives $`\int A_{\mathrm{vir}}/\sqrt{D} = 0`$, hence $`A_{\mathrm{vir}} \equiv 0`$. Writing $`X_i = b_i V`$ ($`V = N \times U`$, $`U_i = h_i V`$, $`U_t = -N + \kappa V`$) gives $`\partial_t \lvert b\rvert^2 = 0`$, $`b_x h_y = b_y h_x`$, and simultaneously $`\kappa b_i = 0, \partial_i \kappa = b_i`$ on $`\{\lvert b\rvert > 0\}`$, forcing $`X_x = X_y \equiv 0`$ **everywhere** (exact background on open $`\mathbb{R}^3`$ up to global $`SO(3)`$ rotation unless asymptotic field localization is imposed). On the cylinder, additionally assuming uniform-in-period approach to background up to second derivatives at one end and $`c < 0`$ ($`N_z = c U + d V`$) uses the sphere curvature balance*

```math
\partial_z\bigl(\kappa^2/2\bigr) + \frac{h_{\mathrm{bg}}}{2} \partial_t\bigl(\kappa^2/2\bigr) = \kappa d = c_t
```

   *to force period-averaged $`\kappa^2 \equiv 0`$, hence $`\kappa \equiv 0, d \equiv 0`$, returning strictly to the fixed equatorial great circle and arrested profile $`N_z = c(z) N_t`$. If $`\lvert N_t\rvert \le 1`$ is dropped, $`A_{\mathrm{vir}} > 0`$ somewhere necessitates $`U^{\mathsf{T}}(I + \sum_i X_i X_i^{\mathsf{T}})^{-1} U > 1`$ elsewhere.*
2. *(Positive $`\alpha`$ shock steepening.) For $`\alpha > 0`$ and $`0 < k_{\mathrm{bg}} < 1`$, $`u_\phi = 1`$ gives a strictly negative slow characteristic speed; retuning to zero slow group speed requires the unique root $`r_0 \in (0, k_{\mathrm{bg}})`$ of $`k_{\mathrm{bg}}^2 = r_0^2(1 + 2\alpha r_0)`$ and super-unit lab rate $`\Omega_{\mathrm{cr}} = \sqrt{1 + 2\alpha r_0^3} > 1`$ (rest-frame rate $`\sqrt{1 - r_0^2} < 1`$, $`D = r_0^2 > 0`$). Along the equatorial simple-wave branch $`(w_\phi - u_\phi c)^2 = (1 - c^2) r_\phi^2 (1 + 2\alpha r_\phi)`$,*

```math
c'(k_{\mathrm{bg}}) = -\frac{3\alpha r_0}{\Omega_{\mathrm{cr}}} < 0,
```

   *so every non-constant small smooth compactly supported slow simple wave steepens to gradient blow-up in exact finite time $`t_* = -1/\min_x[c'(w_*(x)) w_*'(x)] = O(1/\alpha)`$ while preserving $`D > 0`$ up to $`t_*`$ (simple waves have $`\int (q_\phi - q_0)(w_\phi - k_{\mathrm{bg}}) < 0`$ and are distinct from zero-excess neutral starts).*
3. *(Corotating axial-tail exclusion at $`\alpha > 0`$.) For any $`\alpha > 0`$, $`0 < k_{\mathrm{bg}} < 1`$, and $`1 \le \Omega < \sqrt{1 + k_{\mathrm{bg}}^2}`$, any smooth corotating axial profile $`(\phi = \Omega t - \theta(z), f(z))`$ approaching the background in first derivatives at one end obeys the two exact first integrals $`G_\alpha(r) a_{\mathrm{lat}}^2 w = J`$ and $`G_\alpha(r) g_{\mathrm{cr}} = \beta(r^2 - r_0^2) + G_\alpha(r_0) g_0`$ ($`G_\alpha(r) = l_\alpha/r + 2\beta`$, $`a_{\mathrm{lat}}^2 = \cos^2 f`$, $`g_{\mathrm{cr}} = 1 - \Omega^2 a_{\mathrm{lat}}^2`$). On the critical tuning $`\Omega = \Omega_{\mathrm{cr}}`$ ($`g_0 = -2\alpha r_0^3 < 0`$), $`g_{\mathrm{cr}} - g_0 = \beta(r - r_0)^2(r + 2 r_0)/(r G_\alpha(r)) \ge 0`$ and*

```math
g_{\mathrm{cr}} f'^2 = r^2 - g_{\mathrm{cr}} - \frac{J^2}{G_\alpha(r)^2 a_{\mathrm{lat}}^2} = \left(1 - \frac{k_{\mathrm{bg}}^2}{\Omega^2}\right)(g_{\mathrm{cr}} - g_0) + O\bigl(\lvert r - r_0\rvert^3\bigr)
```

   *(with remainder $`O((g_{\mathrm{cr}} - g_0)^2)`$ at non-critical $`1 \le \Omega < \sqrt{1 + k_{\mathrm{bg}}^2}`$). For $`\Omega > 1`$, the left-hand side is non-positive while the right-hand side is strictly positive for small $`r \neq r_0`$; for $`\Omega = 1`$, a punctured tail forces $`f'^2 \to 1 - k_{\mathrm{bg}}^2 > 0`$, contradicting approach to the background first derivative. Thus the entire corotating axial profile — even allowing arbitrarily large core excursions — coincides identically with the background up to a constant phase.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 9–14)

*Table 9. Exact hodograph arrest-and-escape evolution at $`\alpha = 0`$, $`L = 1`$ (`packet_280/raw/graph.json`, `8` rows across $`N \in \{96, 160\}`$, $`k_{\mathrm{bg}} \in \{0.5, 0.75\}`$, $`a \in \{0.04, 0.06\}`$). Across all four time slices $`t \in \{0, 1, 6, 9\}`$, maximum budget conservation error is $`\le 2.209 \times 10^{-14}`$, stationary current and flux excesses are $`\le 1.777 \times 10^{-15}`$ and $`\le 1.111 \times 10^{-15}`$, characteristic speed error is $`\le 4.441 \times 10^{-16}`$, and the full-turn scale $`L_{\mathrm{turn}}`$ ($`E_F = 4\pi, Q_F = \Theta_F = 2\pi`$) contrasts with the half-energy zero-slope scale $`L_{\mathrm{other}}`$ ($`E = Q = 2\pi, \Theta_{\mathrm{sl}} = 0`$, same $`Q, P = 0`$).*

| $`N`$ | $`k_{\mathrm{bg}}`$ | $`a`$ | $`E`$ | $`Q_F`$ | $`Q_G`$ | $`\mathcal{B}_F`$ | $`\mathcal{B}_G`$ | $`\min J`$ | $`\min D`$ | Max Slice Err. | $`L_{\mathrm{turn}}`$ ($`\Theta_F=2\pi`$) | $`L_{\mathrm{other}}`$ ($`\Theta_{\mathrm{sl}}=0`$) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `96` | `0.5` | `0.04` | `0.0038738619531` | `0.0019369309765` | `-0.0019369309765` | `0.0024211637207` | `0.0014526982324` | `0.34397143306` | `0.20647845138` | `1.5999282922e-14` | `3243.8870477` | `158.86732662` |
| `96` | `0.5` | `0.06` | `0.008716106599` | `0.0043580532995` | `-0.0043580532995` | `0.0054475666244` | `0.0032685399746` | `0.31558989672` | `0.18563243923` | `2.2089315487e-14` | `1441.7412719` | `68.743736117` |
| `96` | `0.75` | `0.04` | `0.0020674113116` | `0.0010337056558` | `-0.0010337056558` | `0.0016151650872` | `0.00045224622442` | `0.44447149003` | `0.49393833674` | `8.0200682277e-15` | `6078.311821` | `542.42494741` |
| `96` | `0.75` | `0.06` | `0.0046554360203` | `0.0023277180102` | `-0.0023277180102` | `0.0036370593909` | `0.0010183766294` | `0.42663449912` | `0.45988564421` | `3.1693397906e-15` | `2699.2897248` | `238.30098993` |
| `160` | `0.5` | `0.04` | `0.0038738619531` | `0.0019369309765` | `-0.0019369309765` | `0.0024211637207` | `0.0014526982324` | `0.34396759286` | `0.20646629921` | `1.5522305663e-14` | `3243.8870477` | `158.86732662` |
| `160` | `0.5` | `0.06` | `0.008716106599` | `0.0043580532995` | `-0.0043580532995` | `0.0054475666244` | `0.0032685399746` | `0.31558408606` | `0.18562701749` | `2.1184443089e-14` | `1441.7412719` | `68.743736117` |
| `160` | `0.75` | `0.04` | `0.0020674113116` | `0.0010337056558` | `-0.0010337056558` | `0.0016151650872` | `0.00045224622442` | `0.44446907208` | `0.49392132336` | `7.7160500211e-15` | `6078.311821` | `542.42494741` |
| `160` | `0.75` | `0.06` | `0.0046554360203` | `0.0023277180102` | `-0.0023277180102` | `0.0036370593909` | `0.0010183766294` | `0.42663085191` | `0.45988308756` | `3.0435723386e-15` | `2699.2897248` | `238.30098993` |

*Table 10. Dual-polarization linear probe transmission phase shifts on the neutral-start arrested remnant at $`N = 160, L = 1`$ (`packet_280/raw/graph.json`, `16` rows). Phase and latitude shifts coincide to $`\le 1.046 \times 10^{-15}`$ across all frequencies and oblique wavevectors, whereas the non-neutral control ($`Q_F \neq \Theta_F`$) exhibits the exact polarization splitting $`-(Q - \Theta_{\mathrm{sl}})/(2\nu_{\mathrm{pr}})`$.*

| $`k_{\mathrm{bg}}`$ | $`a`$ | $`\nu_{\mathrm{pr}}`$ | $`p_\perp`$ | $`\Phi_\psi`$ (Phase) | $`\Phi_f`$ (Latitude) | $`\lvert\Phi_f - \Phi_\psi\rvert`$ | Control $`\Phi_f^{\mathrm{ctrl}} - \Phi_\psi^{\mathrm{ctrl}}`$ |
|---|---|---|---|---|---|---|---|
| `0.5` | `0.04` | `0.4` | `0` | `0.00077477239062` | `0.00077477239062` | `8.6909646146e-16` | `0.54817044834` |
| `0.5` | `0.04` | `0.4` | `0.8` | `-0.00077477239062` | `-0.00077477239062` | `9.6103680569e-16` | `0.54817044834` |
| `0.5` | `0.04` | `1.7` | `0` | `0.0032927826601` | `0.0032927826601` | `1.9255430583e-16` | `0.12898128196` |
| `0.5` | `0.04` | `1.7` | `0.8` | `0.0029281838881` | `0.0029281838881` | `1.9081958236e-16` | `0.12898128196` |
| `0.5` | `0.06` | `0.4` | `0` | `0.0017432213198` | `0.0017432213198` | `6.6266436782e-16` | `0.54817044834` |
| `0.5` | `0.06` | `0.4` | `0.8` | `-0.0017432213198` | `-0.0017432213198` | `8.1532003371e-16` | `0.54817044834` |
| `0.5` | `0.06` | `1.7` | `0` | `0.0074086906091` | `0.0074086906091` | `1.6306400674e-16` | `0.12898128196` |
| `0.5` | `0.06` | `1.7` | `0.8` | `0.0065883511645` | `0.0065883511645` | `1.9081958236e-16` | `0.12898128196` |
| `0.75` | `0.04` | `0.4` | `0` | `0.00041348226233` | `0.00041348226233` | `7.2511441296e-16` | `0.3181805326` |
| `0.75` | `0.04` | `0.4` | `0.8` | `-0.00041348226233` | `-0.00041348226233` | `7.4940054162e-16` | `0.3181805326` |
| `0.75` | `0.04` | `1.7` | `0` | `0.0017572996149` | `0.0017572996149` | `2.4112656316e-16` | `0.074866007671` |
| `0.75` | `0.04` | `1.7` | `0.8` | `0.0015627197267` | `0.0015627197267` | `3.3089850304e-16` | `0.074866007671` |
| `0.75` | `0.06` | `0.4` | `0` | `0.00093108720407` | `0.00093108720407` | `7.1253766776e-16` | `0.3181805326` |
| `0.75` | `0.06` | `0.4` | `0.8` | `-0.00093108720407` | `-0.00093108720407` | `7.6501305291e-16` | `0.3181805326` |
| `0.75` | `0.06` | `1.7` | `0` | `0.0039571206173` | `0.0039571206173` | `2.8102520311e-16` | `0.074866007671` |
| `0.75` | `0.06` | `1.7` | `0.8` | `0.003518961933` | `0.003518961933` | `3.1398494915e-16` | `0.074866007671` |

*Table 11. Sharpness of the fixed-budget infimum $`E_{\inf}(Q, 0, 0)`$ and co-moving work $`\mathcal{B}_{\inf}`$ for $`Q = \pm 1`$ at $`N = 160`$ (`packet_280/raw/price.json`, `12` rows; $`N = 96`$ agrees to $`\le 4.950 \times 10^{-13}`$ and is verified in `verify_paper_lxxv.py`). As interval scale $`L`$ increases from $`256`$ to $`4096`$, every excess strictly decreases toward the analytic infimum, confirming the negative lab-energy infimum $`-\gamma_{\mathrm{bg}}`$ ($`-0.6`$ at $`k_{\mathrm{bg}} = 0.5`$, $`-0.28`$ at $`k_{\mathrm{bg}} = 0.75`$) with strictly positive co-moving work $`\mathcal{B}_{\inf}`$.*

| $`N`$ | $`k_{\mathrm{bg}}`$ | $`Q`$ | $`L`$ | $`E`$ | $`E_{\inf}`$ | $`\mathcal{B}_{\mathrm{bg}}`$ | $`\mathcal{B}_{\inf}`$ |
|---|---|---|---|---|---|---|---|
| `160` | `0.5` | `1` | `256` | `1.0003379473` | `1` | `0.25033794734` | `0.25` |
| `160` | `0.5` | `1` | `1024` | `1.0000844808` | `1` | `0.25008448084` | `0.25` |
| `160` | `0.5` | `1` | `4096` | `1.0000211198` | `1` | `0.25002111984` | `0.25` |
| `160` | `0.5` | `-1` | `256` | `-0.5997936898` | `-0.6` | `0.1502063102` | `0.15` |
| `160` | `0.5` | `-1` | `1024` | `-0.59994847328` | `-0.6` | `0.15005152672` | `0.15` |
| `160` | `0.5` | `-1` | `4096` | `-0.59998712149` | `-0.6` | `0.15001287851` | `0.15` |
| `160` | `0.75` | `1` | `256` | `1.0009120498` | `1` | `0.56341204977` | `0.5625` |
| `160` | `0.75` | `1` | `1024` | `1.0002280728` | `1` | `0.56272807278` | `0.5625` |
| `160` | `0.75` | `1` | `4096` | `1.000057022` | `1` | `0.56255702197` | `0.5625` |
| `160` | `0.75` | `-1` | `256` | `-0.27959979638` | `-0.28` | `0.15790020362` | `0.1575` |
| `160` | `0.75` | `-1` | `1024` | `-0.27990005541` | `-0.28` | `0.15759994459` | `0.1575` |
| `160` | `0.75` | `-1` | `4096` | `-0.27997502049` | `-0.28` | `0.15752497951` | `0.1575` |

*Table 12. Pointwise free-latitude and transverse tangent-determinant jet audit at $`\alpha = 0`$ (`packet_280/raw/jets.json`, all `24` rows, with $`K = e_3 \times N`$, $`N_z = -w_\phi K + \lambda_{\mathrm{lat}} e_f`$), independently verifying the full determinant $`D > 0`$, the virial identity $`T_{zz} = 1 - A_{\mathrm{vir}}/\sqrt{D}`$, and the corrected free-latitude lower bounds $`e + 1 - b S_z - c q_3 \ge \sqrt{D(c K - b N_z)} \ge \lvert b - c w_\phi\rvert`$ across both supporting planes $`(b, c) \in \{(0, 1), (v_{\mathrm{esc}}, \gamma_{\mathrm{bg}})\}`$.*

| $`k_{\mathrm{bg}}`$ | Lat. | $`l_{\mathrm{t}}`$ | $`w_\phi`$ | $`D`$ | $`e`$ | $`S_z`$ | $`q_3`$ | $`T_{zz}`$ |
|---|---|---|---|---|---|---|---|---|
| `0.5` | `0` | `0` | `0.45` | `0.2025` | `1.6722222222` | `1` | `2.2222222222` | `1` |
| `0.5` | `0` | `0` | `0.5` | `0.25` | `1.5` | `1` | `2` | `1` |
| `0.5` | `0` | `0` | `0.55` | `0.3025` | `1.3681818182` | `1` | `1.8181818182` | `1` |
| `0.5` | `0` | `0.1` | `0.45` | `0.22426875` | `1.7299541965` | `0.98533434683` | `2.2441233905` | `0.96336340548` |
| `0.5` | `0` | `0.1` | `0.5` | `0.273425` | `1.5676009781` | `0.99282738551` | `2.0328912854` | `0.96681969539` |
| `0.5` | `0` | `0.1` | `0.55` | `0.32781875` | `1.4410336457` | `0.99846375773` | `1.8570281898` | `0.96969721223` |
| `0.5` | `0.15` | `0` | `0.45` | `0.22030957496` | `1.5523021769` | `0.93731881901` | `2.0829307089` | `0.95242200057` |
| `0.5` | `0.15` | `0` | `0.5` | `0.26674881658` | `1.4094321779` | `0.94647743161` | `1.8929548632` | `0.95676140113` |
| `0.5` | `0.15` | `0` | `0.55` | `0.31807639942` | `1.2974903665` | `0.95342925875` | `1.7335077432` | `0.96040346898` |
| `0.5` | `0.15` | `0.1` | `0.45` | `0.2428762665` | `1.6127452476` | `0.92546641687` | `2.1082887129` | `0.91811479602` |
| `0.5` | `0.15` | `0.1` | `0.5` | `0.29093477114` | `1.4774368537` | `0.94078633535` | `1.9267570606` | `0.92518302242` |
| `0.5` | `0.15` | `0.1` | `0.55` | `0.34411381322` | `1.3696836891` | `0.95258312668` | `1.772049493` | `0.93120657671` |
| `0.75` | `0` | `0` | `0.7` | `0.49` | `1.1285714286` | `1` | `1.4285714286` | `1` |
| `0.75` | `0` | `0` | `0.75` | `0.5625` | `1.0833333333` | `1` | `1.3333333333` | `1` |
| `0.75` | `0` | `0` | `0.8` | `0.64` | `1.05` | `1` | `1.25` | `1` |
| `0.75` | `0` | `0.1` | `0.7` | `0.522425` | `1.2056207004` | `1.00893796` | `1.4720740341` | `0.97599578525` |
| `0.75` | `0` | `0.1` | `0.75` | `0.59776875` | `1.1602716996` | `1.0111490416` | `1.3765026606` | `0.97755948211` |
| `0.75` | `0` | `0.1` | `0.8` | `0.67835` | `1.1265873541` | `1.0129670737` | `1.2924648806` | `0.97893446155` |
| `0.75` | `0.15` | `0` | `0.7` | `0.50138919527` | `1.088803348` | `0.96650045712` | `1.3807149387` | `0.96846191076` |
| `0.75` | `0.15` | `0` | `0.75` | `0.572270143` | `1.0488675804` | `0.96928664397` | `1.292382192` | `0.97047959448` |
| `0.75` | `0.15` | `0` | `0.8` | `0.64803943196` | `1.0194901541` | `0.97158495213` | `1.2144811902` | `0.9722589978` |
| `0.75` | `0.15` | `0.1` | `0.7` | `0.53437416404` | `1.1645018973` | `0.97516296598` | `1.4230180564` | `0.94479540247` |
| `0.75` | `0.15` | `0.1` | `0.75` | `0.60803535584` | `1.124479831` | `0.98004365254` | `1.3343530462` | `0.94824723501` |
| `0.75` | `0.15` | `0.1` | `0.8` | `0.68681708507` | `1.0948049099` | `0.98408758323` | `1.255788871` | `0.95130577823` |

*Table 13. Positive $`\alpha`$ retuned critical background rate $`\Omega_{\mathrm{cr}}`$, slow characteristic slope $`c'(k_{\mathrm{bg}})`$, and finite-time shock steepening $`t_*`$ (`packet_280/raw/shock.json`, all `8` rows). Retuned speed vanishes to $`\lvert c(k_{\mathrm{bg}})\rvert \le 2.091 \times 10^{-15}`$, while $`N = 256`$ vs $`512`$ shock times agree to true relative difference $`\le 2.837 \times 10^{-5}`$ with $`D > 0`$ preserved up to $`t_*`$.*

| $`N`$ | $`k_{\mathrm{bg}}`$ | $`\alpha`$ | $`\Omega_{\mathrm{cr}}`$ | Old Speed ($`u=1`$) | Retuned $`c(k_{\mathrm{bg}})`$ | Slope $`c'(k_{\mathrm{bg}})`$ | Shock Time $`t_*`$ | $`\min D`$ |
|---|---|---|---|---|---|---|---|---|
| `256` | `0.5` | `0.003095` | `1.0003850145` | `-0.00077300262134` | `2.6628945386e-16` | `-0.004633559401` | `2435.2950578` | `0.24922982279` |
| `256` | `0.5` | `0.04` | `1.0047084341` | `-0.0098770785816` | `-2.6445655363e-16` | `-0.058580594441` | `192.53485252` | `0.24056096241` |
| `256` | `0.75` | `0.003095` | `1.0012958442` | `-0.0017377865113` | `-2.1280960887e-16` | `-0.0069386870525` | `1637.5410051` | `0.55990663248` |
| `256` | `0.75` | `0.04` | `1.0153811585` | `-0.021985616592` | `2.0901608906e-15` | `-0.086159710439` | `131.86017669` | `0.53150110293` |
| `512` | `0.5` | `0.003095` | `1.0003850145` | `-0.00077300262134` | `2.6628945386e-16` | `-0.004633559401` | `2435.2259877` | `0.24922982279` |
| `512` | `0.5` | `0.04` | `1.0047084341` | `-0.0098770785816` | `-2.6445655363e-16` | `-0.058580594441` | `192.53075845` | `0.24056096241` |
| `512` | `0.75` | `0.003095` | `1.0012958442` | `-0.0017377865113` | `-2.1280960887e-16` | `-0.0069386870525` | `1637.5389693` | `0.55990663248` |
| `512` | `0.75` | `0.04` | `1.0153811585` | `-0.021985616592` | `2.0901608906e-15` | `-0.086159710439` | `131.85979538` | `0.53150110293` |

*Table 14. Formal 60-digit sign-incompatibility audit of the corotating axial-tail obstruction at $`\alpha > 0`$ (`packet_280/raw/tail.json`, all `24` rows, verified in pure-stdlib `decimal.Decimal` at 60-digit precision to $`< 10^{-32}`$ against the verbatim decimal strings). Across every row, $`g_{\mathrm{cr}} < 0`$ while $`H_{\mathrm{tail}} > 0`$ (so no real $`f'^2`$ exists), and at $`\lvert r/r_0 - 1\rvert = 10^{-4}`$ the ratio $`H_{\mathrm{tail}}/(g_{\mathrm{cr}} - g_0)`$ matches the analytic limit $`1 - k_{\mathrm{bg}}^2/\Omega_{\mathrm{cr}}^2`$ to $`\le 4.535 \times 10^{-5}`$.*

| $`k_{\mathrm{bg}}`$ | $`\alpha`$ | $`r/r_0 - 1`$ | $`g_{\mathrm{cr}}`$ | RHS $`H_{\mathrm{tail}}`$ | Ratio $`H_{\mathrm{tail}}/(g_{\mathrm{cr}} - g_0)`$ | Analytic Limit $`1 - k_{\mathrm{bg}}^2/\Omega_{\mathrm{cr}}^2`$ |
|---|---|---|---|---|---|---|
| `0.5` | `0.003095` | `-0.01` | `-0.00077006241722` | `8.5918239858e-08` | `0.74847989136` | `0.75019239612` |
| `0.5` | `0.003095` | `-0.001` | `-0.00077017605621` | `8.6352404435e-10` | `0.75002538862` | `0.75019239612` |
| `0.5` | `0.003095` | `-0.0001` | `-0.00077017719602` | `8.6395394537e-12` | `0.75017573773` | `0.75019239612` |
| `0.5` | `0.003095` | `0.01` | `-0.00077006165652` | `8.6872502192e-08` | `0.75181077859` | `0.75019239612` |
| `0.5` | `0.003095` | `0.001` | `-0.00077017605545` | `8.6447832498e-10` | `0.75035846241` | `0.75019239612` |
| `0.5` | `0.003095` | `0.0001` | `-0.00077017719602` | `8.6404937345e-12` | `0.7502090451` | `0.75019239612` |
| `0.5` | `0.04` | `-0.01` | `-0.0094376792247` | `1.0196516935e-06` | `0.7506436043` | `0.75233769382` |
| `0.5` | `0.04` | `-0.001` | `-0.0094390239747` | `1.0244555098e-08` | `0.75217236818` | `0.75233769382` |
| `0.5` | `0.04` | `-0.0001` | `-0.0094390374584` | `1.0249308918e-10` | `0.75232120201` | `0.75233769382` |
| `0.5` | `0.04` | `0.01` | `-0.0094376711708` | `1.0302032539e-06` | `0.75394124002` | `0.75233769382` |
| `0.5` | `0.04` | `0.001` | `-0.0094390239666` | `1.0255106782e-08` | `0.75250211403` | `0.75233769382` |
| `0.5` | `0.04` | `0.0001` | `-0.0094390374584` | `1.0250364087e-10` | `0.75235417658` | `0.75233769382` |
| `0.75` | `0.003095` | `-0.01` | `-0.0025929815798` | `1.7112926456e-07` | `0.44341044139` | `0.43895499589` |
| `0.75` | `0.003095` | `-0.001` | `-0.0025933636477` | `1.7008778751e-09` | `0.4394075423` | `0.43895499589` |
| `0.75` | `0.003095` | `-0.0001` | `-0.0025933674798` | `1.6998044904e-11` | `0.43900032048` | `0.43895499589` |
| `0.75` | `0.003095` | `0.01` | `-0.0025929790341` | `1.6873593201e-07` | `0.4343441182` | `0.43895499589` |
| `0.75` | `0.003095` | `0.001` | `-0.0025933636452` | `1.6984846805e-09` | `0.43850089516` | `0.43895499589` |
| `0.75` | `0.003095` | `0.0001` | `-0.0025933674798` | `1.6995651711e-11` | `0.43890965575` | `0.43895499589` |
| `0.75` | `0.04` | `-0.01` | `-0.030994515717` | `2.008211051e-06` | `0.45835383839` | `0.45441260743` |
| `0.75` | `0.04` | `-0.001` | `-0.030998853149` | `1.997704194e-08` | `0.45481302295` | `0.45441260743` |
| `0.75` | `0.04` | `-0.0001` | `-0.030998896633` | `1.9966215783e-10` | `0.45445271183` | `0.45441260743` |
| `0.75` | `0.04` | `0.01` | `-0.030994491269` | `1.9840730692e-06` | `0.45033172891` | `0.45441260743` |
| `0.75` | `0.04` | `0.001` | `-0.030998853125` | `1.9952904863e-08` | `0.45401079544` | `0.45441260743` |
| `0.75` | `0.04` | `0.0001` | `-0.030998896633` | `1.9963802076e-10` | `0.45437248906` | `0.45441260743` |

---

<a id="p324"></a>
[Source 324](../studies/LXXXVI.md#p324) · [Contents](#main)

## 4. Exact Energy-Coordinate Return Map, Neutral-Background Transverse Instability, and One-Way Protection (Package 324)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Exact Energy-Coordinate Return Map, Universal Small $`k`$ Transverse Phase Instability, and Nonlinear Fixed-Budget Exit):**
*Consider a smooth 1+1 equatorial periodic solution $`N = (\cos\phi(t, z), \sin\phi(t, z), 0)`$ of unmodified $`\mathcal{L}_0`$ with spatial period $`L > 0`$, zero phase winding, $`d^2 = 1 + \phi_z^2 - \phi_t^2 > 0`$, canonical momentum $`p = \phi_t/d`$, $`\rho = \sqrt{(1 + p^2)(1 + \phi_z^2)}`$, and period-integrated budgets $`\mathcal{E} = \int_0^L \rho\,dz`$, $`P = -\int_0^L p\phi_z\,dz`$, $`Q = \int_0^L p\,dz = 0`$ (with no small-amplitude assumption).*

1. *(Exact energy-coordinate unfolding and unipotent monodromy with nilpotent part $`N_0`$, $`\mathrm{rank}\,N_0 \le 3`$.) Setting $`\sigma_z = \rho`$, $`\sigma_t = -S = p\phi_z`$ and inverting to $`(Z(t, \sigma), \Phi(t, \sigma))`$ yields orthogonal columns $`(Z_\sigma, \Phi_\sigma) = (1, \phi_z)/\rho`$ and $`(Z_t, \Phi_t) = (S, p)/\rho`$ whose squared norms sum to `1` ($`(1 + \phi_z^2 + S^2 + p^2)/\rho^2 = 1`$), satisfying the exact linear wave equations $`Z_{tt} = Z_{\sigma\sigma}`$ and $`\Phi_{tt} = \Phi_{\sigma\sigma}`$. Hence*

```math
(Z, \Phi) = \frac{1}{2}\bigl(A(\sigma + t) + B(\sigma - t)\bigr), \qquad A' = (c_+, f_+), \qquad B' = (c_-, f_-), \qquad c_\pm^2 + f_\pm^2 = 1,
```

   *with $`\mathcal{E}`$-periodic derivatives of period increments $`(L + P, Q)`$ and $`(L - P, -Q)`$ and smooth-graph condition $`c_+(u) + c_-(w) > 0`$ for all $`(u, w)`$. By compactness, the positive margin persists on all nearby smooth zero-winding equatorial Cauchy data $`X = (\phi, p)`$ (with unconstrained $`Q(X)`$ and $`P(X)`$); returning to physical coordinates gives the exact nonlinear return identity*

```math
\mathrm{Flow}_{\mathcal{E}(X)} X(z) = X\bigl(z - P(X)\bigr) + \bigl(Q(X), 0\bigr).
```

   *Differentiating across nearby zero-winding data at fixed return period $`T = \mathcal{E}`$ (including the inverse shift by $`P`$ when $`P \neq 0`$) gives the exact $`k = 0`$ linearized monodromy on $`H^1_{\mathrm{per}} \times L^2_{\mathrm{per}}`$:*

```math
M_0 = I + N_0, \qquad N_0 = -e\,d\mathcal{E} + r\,dP + h\,dQ, \qquad N_0^2 = 0,
```

   *where $`e = X_t`$, $`r = -X_z`$, $`h = (1, 0)`$ at $`t = 0`$. In particular, zero-phase data $`\phi(0, z) = 0`$, $`\phi_t(0, z) = V(z)`$ ($`\lvert V\rvert \le a < 1`$) obey $`T = \int_0^L (1 - V^2)^{-1/2}\,dz`$ and $`1 - a^2 \le D \le (1 - a^2)^{-1}`$ uniformly in time.*
2. *(Universal small $`k`$ transverse phase instability.) Expanding $`N = (\sqrt{1 - \zeta^2}\cos(\phi + \xi), \sqrt{1 - \zeta^2}\sin(\phi + \xi), \zeta)`$ around the equatorial background decouples the two polarizations in the second-order action:*

```math
\mathcal{L}_2 = -\frac{1}{2d} g^{\mu\nu}\xi_\mu\xi_\nu - \frac{d}{2} g^{\mu\nu}\bigl(\zeta_\mu\zeta_\nu - \phi_\mu\phi_\nu\zeta^2\bigr).
```

   *On a transverse $`\cos(kx)`$ mode, the canonical phase system acquires only the regularity-gaining term $`(\delta p)_t\rvert_{\mathrm{add}} = -k^2 \xi/d`$, making the full infinite-dimensional monodromy $`M(k) = I + E S D + k^2 B(k)`$ — where $`E = (e, r, h)`$, $`D = (d\mathcal{E}, dP, dQ)^{\mathsf{T}}`$, $`S = \mathrm{diag}(-1, 1, 1)`$, and $`DE = 0`$ — operator-norm analytic in $`k^2`$ on $`H^m \times H^{m-1}`$ ($`m \ge 1`$), with $`D B(0) E = -G`$ where $`G_{ij} = \int_0^T\!\!\int_0^L (w_i w_j/d)\,dz\,dt`$ and $`w = (\phi_t, -\phi_z, 1)`$. Reducing the full spectral problem $`(M(k) - (1 + \lvert k\rvert\lambda))Y = 0`$ without truncating longitudinal modes gives $`\det[I + G S/\lambda^2 + O(\lvert k\rvert)] = 0`$, and exact torus averaging yields $`G_{11} = G_{22} = (T^2 - L^2 + P^2)/2`$, $`G_{12} = T P`$, $`G_{13} = T Q = 0`$. Therefore, on **every** nontrivial $`P = Q = 0`$ background, for all sufficiently small $`k \neq 0`$ there exists a simple real Floquet multiplier $`> 1`$ (preserving half-period sign-flip involution when present) with universal laboratory growth rate*

```math
\sigma(k) = \lvert k\rvert\sqrt{\frac{1}{2}\left(1 - \frac{L^2}{\mathcal{E}^2}\right)} + O(k^2).
```

   *When $`P \neq 0`$, $`Q = 0`$, zero winding, and both counterpropagating waves vary ($`L + \lvert P\rvert < T`$), $`G^{1/2} S G^{1/2}`$ retains one negative eigenvalue and exponential growth persists in the co-returning frame; under half-period involution ($`G_{23} = 0`$),*

```math
\frac{\sigma(k)}{\lvert k\rvert} \longrightarrow \frac{\bigl[(T^2 - (L + P)^2)(T^2 - (L - P)^2)\bigr]^{1/4}}{\sqrt{2}\,T}.
```

3. *(Fixed-budget initial preparation and nonlinear orbital exit.) For any non-constant half-period-anti-symmetric zero-phase profile $`V(z)`$, the preparation*

```math
\phi(0, x, z) = \varepsilon V(z)\cos(kx), \qquad p(0, x, z) = c(\varepsilon)\frac{V(z)}{\sqrt{1 - V(z)^2}}
```

   *uniquely determines $`c(\varepsilon) = 1 + O(\varepsilon^2)`$ at exact $`\Delta E = 0`$ with exact $`Q = P_x = P_z = 0`$ and growing-mode spectral projection tending to $`e/2`$ as $`k \to 0`$. Furthermore, on any fixed sufficiently wide torus, constructing an order $`J`$ formal exponential solution $`X_{\mathrm{app}} = X_0(t) + \sum_{j=1}^J \delta^j e^{j\mu t} U_j(t, x, z)`$ on $`t \le 0`$ (resolving arbitrary resonances via finite-order Laurent poles of the compactly perturbed resolvent $`(e^{\nu T} - M(mk))^{-1}`$ with residual $`\le C_J \delta^{J+1}(1 + \lvert t\rvert)^{m_J} e^{(J+1)\mu t}`$), restoring exact $`(\mathcal{E}, \mathbf{P}, \mathbf{Q})`$ at $`t = -nT`$ by the implicit function theorem, and closing quasilinear strictly hyperbolic energy estimates in $`H^{s+1} \times H^s`$ ($`s \ge 5`$) with $`(J + 1)\mu > C`$ yields smooth equatorial initial data arbitrarily close to $`X_0`$ in any fixed high Sobolev norm with **identical** $`(\mathcal{E}, \mathbf{P}, \mathbf{Q})`$ (and half-period symmetry) whose smooth solutions exit a fixed positive $`L^2`$ neighborhood of **all** $`x`$-homogeneous maps in finite time.*

**Theorem 4.2 (One-Way Saturation Protection versus Infinite-Rank Symmetry-Preserving Latitude Instability):**
*Work in the equatorial periodic setting of Theorem 4.1.*

1. *(One-way spectral stability and nonlinear orbital protection.) Every smooth non-constant $`L/2`$-anti-periodic one-way wave $`\phi = F(t - z)`$ has $`d = 1`$, $`Q = 0`$, and mandatory positive momentum $`P_z = \mathcal{E} - L = \int_0^L F'^2\,du > 0`$ per unit transverse area. Both linear polarizations obey the same operator $`-4\partial_u\partial_w - 4F'(u)^2\partial_w^2 + \Delta_\perp`$, which straightens via $`w' = w - \int_0^u(F'^2 - c)\,d\xi`$ ($`c = \overline{F'^2}`$) to constant-coefficient dispersion*

```math
\Omega = \frac{c l \pm \sqrt{l^2 + (1 + c)\lvert k\rvert^2}}{1 + c},
```

   *purely real for all $`(l, k)`$ (zero exponential growth). Nonlinearly on full $`S^2`$, the exact pointwise identity*

```math
\rho^2 - (1 + S_z)^2 = \lvert\Pi + L_z\rvert^2 + \lvert L_\perp\rvert^2 + \det(L L^{\mathsf{T}}) + \lvert S_\perp\rvert^2 \ge 0
```

   *makes $`\int(\rho - 1 - S_z) \ge 0`$ a conserved Lyapunov defect vanishing if and only if $`N_t = -N_z`$, forbidding transverse escape out of the one-way class at fixed background energy and momentum (while leaving only constants at $`P_z = 0`$) and bounding the $`1/(2\rho)`$-weighted integral of the right-hand side by any small positive excess throughout smooth time.*
2. *(Second polarization preserving half-period anti-symmetry.) On a nontrivial ($`p_0 \not\equiv 0`$), even, half-period-anti-symmetric zero-phase background $`p_0(\sigma) = V(Z(0, \sigma))`$ with $`A' = p_0`$, $`A(0) = 0`$, $`p_\pm = p_0(\sigma \pm t)`$, $`c_\pm = \sqrt{1 - p_\pm^2}`$, and $`h = (1 + c_+ c_- - p_+ p_-)/2`$, latitude perturbations satisfy*

```math
\zeta_{tt} - \zeta_{\sigma\sigma} + \bigl(p_+ p_- + k^2 h\bigr)\zeta = 0,
```

   *whose exact $`k = 0`$ Riemann-function monodromy in physical derivatives is $`M(0) = \bigl(\begin{smallmatrix} 1 & S \\ B & 1\end{smallmatrix}\bigr)`$ with integral kernels $`S(\sigma, x) = I_0(A(\sigma) - A(x))`$ and $`B(\sigma, x) = -p_0(\sigma)p_0(x) I_1(A(\sigma) - A(x))/(A(\sigma) - A(x))`$. Restricted to the half-period-preserving odd even-harmonic sector ($`\sigma`$-odd, $`T/2`$-periodic), $`S = 0`$ identically while*

```math
(f, B f) = \frac{1}{\pi}\int_{-1}^1 \sqrt{1 - u^2}\left(\int_0^T f(x) p_0(x)\sinh\bigl(u A(x)\bigr)\,dx\right)^2 du \ge 0
```

   *has **infinite rank** and the $`k^2`$ Wronskian block $`(g, G f) = \int_0^T\!\!\int_0^T h\,Y_g Y_f\,d\sigma\,dt`$ is strictly positive. Rescaling to $`(\zeta/\lvert k\rvert, \zeta_t)`$ yields $`M_{\mathrm{sc}}(k) = I + \lvert k\rvert\bigl(\begin{smallmatrix} 0 & G \\ B & 0\end{smallmatrix}\bigr) + O(k^2)`$; for any fixed finite subset of positive real eigenvalues $`\nu_j`$ of the self-adjoint operator $`B^{1/2} G B^{1/2}`$ (counting multiplicity), at all sufficiently small $`k \neq 0`$ there exist period $`T`$ Floquet multipliers $`\lambda`$ with $`\lvert\lambda\rvert > 1`$ (not necessarily purely real when $`\nu_j`$ is degenerate) obeying $`\log\lvert\lambda\rvert/\lvert k\rvert \to \sqrt{\nu_j}`$ as $`k \to 0`$ while preserving half-period anti-symmetry. Independently, the phase variable $`\psi = \xi/d`$ obeys the non-degenerate conformal equation $`\psi_{tt} - \psi_{\sigma\sigma} + (k^2 h + 2\theta'(\xi_+)\theta'(\xi_-)/h)\psi = 0`$ ($`\theta = \arcsin p_0`$), confirming the distinct mechanism of the phase channel.*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 324)

All numerical certificates for Package 324 are verified directly against `packet_324/raw/controls.json` (four profiles: `short` $`L = 16, \beta = 2`$, `screen` $`L = 32, \beta = 6`$ with $`V(z) = \frac{1}{4}\tanh(\beta\cos(2\pi z/L))`$, `cos` $`p_0(r) = \frac{1}{4}\cos(2\pi r)`$ at $`T = 12`$, and `skew` $`f_+ = 0.4\cos(2\pi r)`$, $`f_- = -0.21\cos(2\pi r + 0.4) + 0.04\sin(6\pi r)`$ with $`P \neq 0`$), `packet_324/raw/screen.json` (finite-cell $`L = 32`$, $`k = 2\pi/32`$ Floquet monodromy across all four symmetry sectors at $`m \in \{12, 24, 32\}`$ modes using sixth-order symplectic composition), and `packet_324/raw/trace.json` (independent periodic Fourier-collocation RK4 propagation of the mixed latitude probe $`\zeta(0) = \cos(2\pi z/32 + 0.5)`$ at $`n \in \{128, 192\}`$ nodes).

*Table 7. Exact energy-coordinate return parameters, Gram-matrix entries, and universal small $`k`$ phase growth slope across four equatorial counterwave profiles (`packet_324/raw/controls.json`, `pairs`): zero winding error $`\le 1.276 \times 10^{-16}`$, $`\lvert Q\rvert \le 1.683 \times 10^{-14}`$, exact $`P = 0`$ on neutral profiles, period $`L`$ match $`\le 3.290 \times 10^{-11}`$, Gram-matrix identity error $`\le 5.968 \times 10^{-16}`$, formula-vs-Gram slope error $`\le 6.384 \times 10^{-16}`$, and `128`-vs-`256` slope mesh difference $`\le 2.767 \times 10^{-12}`$.*

| Profile | $`n`$ | $`L`$ | $`T`$ | $`P`$ | $`\min D`$ | $`\max D`$ | $`G_{11}/T^2`$ | $`G_{12}/T^2`$ | Formula Slope | Gram Slope |
|---|---|---|---|---|---|---|---|---|---|---|
| `short` | `128` | `16` | `16.33436855` | `0` | `0.9419156766` | `1.061666161` | `0.02026073072` | `-2.168404345e-19` | `0.1423401936` | `0.1423401936` |
| `short` | `256` | `16` | `16.33436855` | `0` | `0.9419156766` | `1.061666161` | `0.02026073072` | `0` | `0.1423401936` | `0.1423401936` |
| `screen` | `128` | `32` | `32.93485915` | `0` | `0.937501536` | `1.066664919` | `0.02798223963` | `0` | `0.1672789276` | `0.1672789276` |
| `screen` | `256` | `32` | `32.93485915` | `0` | `0.937501536` | `1.066664919` | `0.02798223963` | `-5.421010862e-20` | `0.1672789276` | `0.1672789276` |
| `cos` | `128` | `11.81024348` | `12` | `0` | `0.9375` | `1.066666667` | `0.01568801736` | `1.084202172e-19` | `0.1252518158` | `0.1252518158` |
| `cos` | `256` | `11.81024348` | `12` | `0` | `0.9375` | `1.066666667` | `0.01568801736` | `0` | `0.1252518158` | `0.1252518158` |
| `skew` | `128` | `11.68294682` | `12` | `-0.1784003446` | `0.8997841865` | `1.111377611` | `0.02618257026` | `-0.01486669539` | `0.146807547` | `0.146807547` |
| `skew` | `256` | `11.68294682` | `12` | `-0.1784003446` | `0.8997808675` | `1.111381711` | `0.02618257026` | `-0.01486669539` | `0.146807547` | `0.146807547` |

*Table 8. Exact fixed-budget transverse-phase initial preparation of Theorem 4.1(3) at $`\varepsilon = 0.03`$, $`kT = 0.1`$ (`packet_324/raw/controls.json`, `budget`): exact $`\Delta E_{\mathrm{post}} = 0`$, $`\lvert Q\rvert \le 3.192 \times 10^{-16}`$, $`\lvert P_x\rvert \le 6.777 \times 10^{-21}`$, $`\lvert P_z\rvert \le 2.160 \times 10^{-20}`$, and $`\min D > 0.937`$.*

| Profile | $`n`$ | $`T`$ | $`c(\varepsilon)`$ | $`\Delta E_{\mathrm{pre}}`$ | $`\Delta E_{\mathrm{post}}`$ | $`Q`$ | $`P_x`$ | $`P_z`$ | $`\min D`$ |
|---|---|---|---|---|---|---|---|---|---|
| `short` | `64` | `16.33436855` | `0.9999571204` | `2.831336818e-05` | `0` | `-1.0407895e-16` | `6.775973e-21` | `-7.6759069e-21` | `0.9419203684` |
| `short` | `128` | `16.33436855` | `0.9999571204` | `2.831336818e-05` | `0` | `-1.7346491e-16` | `-6.775973e-21` | `3.4384424e-21` | `0.9419203684` |
| `screen` | `64` | `32.934859` | `0.9999759585` | `4.426548511e-05` | `0` | `-3.0530399e-16` | `-6.7761007e-21` | `2.1598821e-20` | `0.9375043533` |
| `screen` | `128` | `32.93485915` | `0.9999759609` | `4.426105294e-05` | `0` | `-3.1918145e-16` | `6.7761007e-21` | `1.0058274e-21` | `0.937504353` |

*Table 9. Small-wavenumber Floquet growth-rate convergence across `phase`, `odd`-latitude, and `even`-latitude sectors (`packet_324/raw/controls.json`, `spec`, `36` spectra total at $`m \in \{8, 14\}`$ modes): symplectic error $`\le 2.025 \times 10^{-13}`$, unit-determinant error $`\le 7.821 \times 10^{-13}`$, reciprocal-eigenvalue error $`\le 2.302 \times 10^{-13}`$, inter-grid slope difference $`\le 4.204 \times 10^{-6}`$, and phase-sector convergence to the analytical Table 7 slope at $`kT = 0.04`$ within $`4.045 \times 10^{-5}`$ (with strictly positive growth also confirmed in the half-period-preserving `even` latitude sector).*

| Profile | Sector | $`kT`$ | $`g_0(8)`$ | $`g_0(14)`$ | $`g/(kT)`$ (`8`) | $`g/(kT)`$ (`14`) | Mesh Diff. |
|---|---|---|---|---|---|---|---|
| `short` | `phase` | `0.1` | `2.829271e-05` | `3.0943454e-06` | `0.1421236571` | `0.1421233767` | `2.8040794e-07` |
| `short` | `phase` | `0.04` | `2.829271e-05` | `3.0943454e-06` | `0.1423072991` | `0.1423055398` | `1.7592682e-06` |
| `short` | `odd` | `0.1` | `6.0101809e-05` | `7.5235426e-06` | `0.264301973` | `0.2643013009` | `6.7211346e-07` |
| `short` | `odd` | `0.04` | `6.0101809e-05` | `7.5235426e-06` | `0.2644260529` | `0.2644218489` | `4.203973e-06` |
| `short` | `even` | `0.1` | `1.0447902e-05` | `1.3107783e-06` | `0.02578190788` | `0.02578170672` | `2.0115683e-07` |
| `short` | `even` | `0.04` | `1.0447902e-05` | `1.3107783e-06` | `0.0260284583` | `0.02602717433` | `1.2839679e-06` |
| `cos` | `phase` | `0.1` | `4.1550739e-06` | `5.1890949e-07` | `0.1249988297` | `0.1249988229` | `6.7447481e-09` |
| `cos` | `phase` | `0.04` | `4.1550739e-06` | `5.1890949e-07` | `0.1252114099` | `0.1252113676` | `4.2361795e-08` |
| `cos` | `odd` | `0.1` | `9.6921255e-06` | `1.2122731e-06` | `0.1700428214` | `0.1700427944` | `2.7066669e-08` |
| `cos` | `odd` | `0.04` | `9.6921255e-06` | `1.2122731e-06` | `0.170210707` | `0.1702105373` | `1.6964546e-07` |
| `cos` | `even` | `0.1` | `1.1992585e-06` | `1.5016607e-07` | `0.009195770646` | `0.009195765315` | `5.3311425e-09` |
| `cos` | `even` | `0.04` | `1.1992585e-06` | `1.5016607e-07` | `0.009872218794` | `0.009872176185` | `4.2608852e-08` |

*Table 10. Finite-cell ($`L = 32`$, $`k = 2\pi/32`$, $`kT \approx 6.4668`$) Floquet monodromy classification across all four symmetry sectors (`packet_324/raw/screen.json`, `24` spectra total): at this finite transverse wavenumber, `phase`, `even`, and `cosine` stay on the unit circle while the `odd` latitude sector carries a simple isolated real multiplier $`\lambda \approx 5.734218606`$ (24-vs-32 mode mesh diff $`\le 3.970 \times 10^{-10}`$, spectral projector error $`\le 9.771 \times 10^{-15}`$, eigenvalue match $`\le 8.882 \times 10^{-16}`$, projection amplitude mesh diff $`\le 1.677 \times 10^{-10}`$).*

| Sector | Modes $`m`$ | Steps | $`g_0`$ | $`g`$ | $`\max\lvert\lambda\rvert`$ | Sympl. Err. |
|---|---|---|---|---|---|---|
| `phase` | `12` | `144` | `0.0011171474` | `3.375077995e-14` | `1` | `4.7397947e-14` |
| `phase` | `24` | `288` | `2.77881e-05` | `6.927791674e-14` | `1` | `9.9323535e-14` |
| `phase` | `32` | `384` | `1.0767314e-05` | `1.021405183e-13` | `1` | `2.0233488e-13` |
| `odd` | `12` | `144` | `0.0019309355` | `1.746451593` | `5.734219189` | `4.6414587e-14` |
| `odd` | `24` | `288` | `0.00013351318` | `1.746451492` | `5.734218608` | `1.0471318e-13` |
| `odd` | `32` | `384` | `5.6382004e-05` | `1.746451491` | `5.734218606` | `2.0147327e-13` |
| `even` | `12` | `144` | `0.00035016487` | `2.420286194e-14` | `1` | `4.6930851e-14` |
| `even` | `24` | `288` | `3.7657604e-05` | `6.883382753e-14` | `1` | `8.6134133e-14` |
| `even` | `32` | `384` | `1.5910689e-05` | `1.09023901e-13` | `1` | `1.7584933e-13` |
| `cosine` | `12` | `144` | `2.553513e-14` | `3.397282455e-14` | `1` | `4.6807931e-14` |
| `cosine` | `24` | `288` | `5.3956839e-14` | `6.683542608e-14` | `1` | `1.0317328e-13` |
| `cosine` | `32` | `384` | `8.0158102e-14` | `1.034727859e-13` | `1` | `1.9903204e-13` |

*Table 11. Independent periodic Fourier-collocation RK4 propagation of the mixed latitude probe $`\zeta(0, z) = \cos(2\pi z/32 + 0.5)`$ on the $`L = 32`$ `screen` cell (`packet_324/raw/trace.json`) cross-checked against the exact `odd` + `cosine` Floquet-sector propagation from `packet_324/raw/screen.json` at $`t = T`$ and $`t = 2T`$ (time error $`\le 5.685 \times 10^{-14}`$, baseline norm error $`\le 7.106 \times 10^{-15}`$, two-method agreement within $`6.098 \times 10^{-7}`$, and `128`-vs-`192` collocation mesh difference $`\le 4.895 \times 10^{-7}`$; intermediate time $`t = 20`$ is not a return period, so `Floquet Ref.` applies at $`T, 2T`$ only).*

| Nodes $`n`$ | $`t`$ | Steps | $`\Delta u`$ | $`\min J`$ | RK4 Gain | Floquet Ref. | Method Diff. |
|---|---|---|---|---|---|---|---|
| `128` | `20` | `467` | `0.001300341145` | `0.9682466298` | `1.392862783` | — | — |
| `128` | `32.93485915` | `302` | `0.001300465845` | `0.9682466298` | `1.59012179` | `1.590121791` | `-9.9552011e-10` |
| `128` | `65.86971831` | `768` | `0.001302083333` | `0.9682466298` | `7.775653711` | `7.775654321` | `-6.0979716e-07` |
| `192` | `20` | `700` | `0.0008675133067` | `0.9682466298` | `1.392862781` | — | — |
| `192` | `32.93485915` | `453` | `0.0008669772303` | `0.9682466298` | `1.590121791` | `1.590121791` | `-1.9405255e-10` |
| `192` | `65.86971831` | `1152` | `0.0008680555556` | `0.9682466298` | `7.775654201` | `7.775654321` | `-1.2034454e-07` |

---

<a id="p542"></a>
[Source 542](../continuation.md#p542) · [Contents](#main)

## 542. Mean stress does not determine the history

Weight the first-jet law by work density $`e`$. Physical cancellation averages $`T/e`$ against this measure wherever $`e>0`$. Averaging $`T`$ instead retains an extra factor of $`e`$. Jets with one fixed map value and nonzero derivatives expose the missing compatibility condition. A smooth constant map has zero derivative. Even smooth kinematics and both global budgets do not enforce the field equation. In the equal-stretch torus class the direction of winding need not be recovered from the distribution. Transfer to an open domain requires a separate estimate.

<a id="p543"></a>
[Source 543](../continuation.md#p543) · [Contents](#main)

## 543. Two limits on growing sections

Use one fixed time translation to bound the work on future hyperboloids. The sixth-power estimate relative to a common point gives a mean distance bounded by $`C(\mathcal E^3+\mathcal E^{3/2})^{1/6}\tau^{-1/2}`$ by Hölder and the volume lower bound for fixed label radius. This tends to zero without forcing the derivative measure to vanish. On compact strips in $`u=t-r`$ the work has a weak limit. Control of its total mass needs tightness toward $`u=\infty`$.

<a id="p520"></a>
[Source 520](../studies/CXVI.md#p520) · [Contents](#main)

## 4. Package 520: Joint Rotor-Background Currents, Sharp Flux-Work Bounds, and Dipole-Tail Surface Obstructions

### 4.1 Tier I — Exact Jet Projection, Sharp Flux Gap, Repeat Laws, and Dipole Obstruction (`JET.md`, `EDGE.md`, `RETURN.md`, `TAIL.md`)

Over the uniform equatorial rotor background $`N_1 + i N_2 = e^{iat}, N_3 = 0`$ ($`\lvert a\rvert < 1, b = \sqrt{1-a^2}, H_0 = 1/b, q_0 = a/b`$), define $`u = H - H_0`$, $`r = q - q_0`$, available work density $`w = u - a r = H - a q - b \ge 0`$, and available flux $`F = S - a j`$ where $`H j = q S - X^\top (\mathrm{adj}\,C) K`$ ($`K = e_3 \times N`$).

**Theorem 4.1 (Exact Directional Jet Admissibility and Sharp Available-Flux Ceilings; `JET.md`, `EDGE.md`).**
1. *Exact directional projection:* For any unit vector $`n \in S^2`$, a quadruple $`(H > 0, q, s = S_n, l = j_n)`$ is realized by a single smooth jet $`(N, X, \Pi)`$ if and only if there exists $`d \in [1, H - \lvert s\rvert]`$ satisfying both paired inequalities
```math
H^2 \ge (s + d)^2 + \left(q + \frac{q s - H l}{d}\right)^2, \qquad
H^2 \ge (s - d)^2 + \left(q - \frac{q s - H l}{d}\right)^2.
```
Recovery is constructive on the equator with $`K = e_1`$; conversely, $`(H, q, s, l) = (2, 3/4, 0, 3/4)`$ satisfies both individual directional inequalities yet fails the paired test across all $`d \in [1, 2]`$ with margin $`\min(1 + (7/4)^2, 9/4 + 9/4) - 4 = 1/16 = 0.0625 > 0`$.
2. *Exact flux-work gap and sharp limits:* In this directional reduction only, let $`Y=X|_{n^\perp},\ M=I+YY^\top,\ d=\sqrt{\det M},\ Z=M^{-1/2}X_n,\ p=M^{1/2}\Pi/d,\ k=M^{-1/2}K,\ \sigma=s/d,\ h_*=H/d`$. Writing $`G = H - s`$, $`g = G/d \ge 1`$, and $`B = (g p + Z)/h_*`$, the exact identity
```math
G^2 - (q - l)^2 = d^2\left[1 + (g^2 - 1)\frac{\lvert Z\rvert^2 + \sigma^2}{h_*^2} + \lvert B\rvert^2 - (k\cdot B)^2\right]
```
implies $`w - F_n \ge \sqrt{1 + (q-l)^2} - a(q-l) - b \ge 0`$ (strict whenever $`a \neq 0, w > 0`$). For every $`0 < \lvert a\rvert < 1`$, there exists $`c(a) > 0`$ such that $`w - \lvert F\rvert \ge c(a) w/(1+w)`$, with sharp endpoint asymptotics
```math
\limsup_{w \to 0} \frac{\lvert F\rvert}{w} = b, \qquad \liminf_{w \to \infty} (w - \lvert F\rvert) = 1 - b.
```
Moreover, for any $`W_* > 0`$, two-copy antisymmetrized compact smooth Cauchy data achieve $`\int r = \int j = 0`$, zero first moments of $`u, r, S, j`$, $`\int w = W_*`$, and $`\int S/W_* \to e_z`$ via increasing gradients (showing that unit speed cannot be uniformly bounded below `1` without amplitude control).

**Theorem 4.2 (Necessary Relative-Repeat Balance Laws and Smooth Dipole-Tail Obstruction; `RETURN.md`, `TAIL.md`).**
1. *Global repeat laws:* If a smooth free solution on $`\mathbb{R}^3`$ repeats $`(N, \Pi)`$ over $`[0, T]`$ up to translation $`v T`$ and a target rotation compatible with the rotor ($`R_3(aT)`$ for $`a \neq 0`$) with $`0 < W = \int w < \infty`$, then without requiring finiteness of first moments,
```math
\left\langle \int F \right\rangle = v W, \qquad 1 - \lvert v\rvert \ge \frac{c(a)}{W} \left\langle \int \frac{w}{1+w} \right\rangle \quad (a \neq 0),
```
and $`\lvert v\rvert < 1`$ also at $`a = 0`$. When the integrals exist and the separate $`u`$ and $`r`$ boundary terms vanish, $`P = v E`$ and $`\langle\int j\rangle = v Q`$; for a repeating conserved density and flux $`(c,f)`$ such as $`(w,F)`$ with finite spacetime $`L^1`$ norms and integrable absolute first moments, $`\mathrm{sym}\langle\int y \otimes (f - v c)\rangle = 0`$ ($`y = x - vt`$), and, assuming these moments for the work pair, the antisymmetric combined angular momentum $`\Lambda = \langle\int z \times F\rangle`$ ($`z = y - W^{-1}\langle\int y w\rangle`$) obeys the following for a unit axis $`e`$ with finite $`I_e`$ (omit the rotation term if $`I_e=0`$)
```math
\frac{(e\cdot\Lambda)^2}{I_e W} + \lvert v\rvert^2 \le \frac{1}{W} \left\langle \int_{w>0} \frac{\lvert F\rvert^2}{w} \right\rangle \le 1, \qquad I_e = \left\langle \int \lvert e \times z\rvert^2 w \right\rangle.
```
2. *Dipole-tail surface obstruction:* Smooth equatorial data with $`\Pi = q_0 K`$ and harmonic exterior phase $`\theta(x) = \ell\cdot x / \lvert x\rvert^3`$ outside a ball have $`r = 0`$, $`u = w = O(\lvert x\rvert^{-6})`$, $`F = O(\lvert x\rvert^{-9})`$, and vanishing unweighted boundary fluxes, yet nonvanishing coordinate-weighted spherical surface integrals
```math
\lim_{R\to\infty} \int_{\partial B_R} x_i j\cdot n\,dA = \frac{8\pi}{3 b}\ell_i, \qquad \lim_{R\to\infty} \int_{\partial B_R} x_i S\cdot n\,dA = \frac{8\pi a}{3 b}\ell_i,
```
which match the exact discrepancy between spherical-exhaustion momentum $`P = -4\pi a\ell/(3b)`$ and $`\int x u_t = -4\pi a\ell/b`$ and persist on any fixed short smooth time interval by local hyperbolic energy estimates ($`O_T(R^{-6})`$ derivative difference).

### 4.2 Tier II — Independent Pure-Stdlib Recomputations and Tables 11–14

All `256` deterministic 3+1 jets, the exact feasibility/infeasibility controls, all `12` aligned weak/strong jets, and all `8` Gauss–Legendre dipole surface evaluations are independently recomputed from scratch in pure Python stdlib inside `verify_paper_cxvi.py`. Every registered ceiling passed with zero threshold changes: `jet_matrix` $`\le 8.793 \times 10^{-15}`$, `jet_identity` $`\le 1.225 \times 10^{-15}`$, `tail_grid` $`\le 4.797 \times 10^{-14}`$, `tail_green` $`\le 3.908 \times 10^{-14}`$, `tail_w_32` $`\le 8.193 \times 10^{-9}`$, and `weak_ratio_err` $`\le 8.791 \times 10^{-8}`$. All `9` audit mutations were rejected.

**Table 11 (Package 520 — Summary of `256` Deterministic Jet Tests and Dipole Tail-Surface Controls).**

Worst-case Legendre-matrix and exact-identity residuals alongside minimum admissibility margins (`gap`, `cone`, `D`) across all `256` deterministic 3+1 jets, paired with dipole surface quadrature convergence (`grid`, `green`).

| `matrix` | `identity` | `gap` | `cone` | `D` | `grid` | `green` |
|---:|---:|---:|---:|---:|---:|---:|
| `8.79203360535e-15` | `1.22461860103e-15` | `0.00619356296062` | `0.00423098322089` | `0.231171758822` | `4.79616346638e-14` | `3.90798504668e-14` |

**Table 12 (Package 520 — Small-Amplitude Aligned Rotor Jets Approaching the Weak Speed Ceiling $`b = 0.8`$ at $`a = 0.6`$).**

Weak aligned perturbations $`x = -b^2\epsilon, p = a/b + \epsilon`$ for $`\epsilon \in \{1/16, 1/64, 1/256, 1/1024\}`$ at $`a = 0.6, b = 0.8`$: `ratio` $`= \lvert F\rvert/w`$ exceeds `0.8` slightly at finite amplitude (`0.800359268323`) and converges to `0.8` as $`w \to 0`$ (`0.800000087902`).

| $`a`$ | `x` | `p` | `w` | `F` | `ratio` | `loss` |
|---:|---:|---:|---:|---:|---:|---:|
| `0.6` | `-0.04` | `0.8125` | `0.00200087243088` | `0.00160141679479` | `0.800359268323` | `0.000399455636092` |
| `0.6` | `-0.01` | `0.765625` | `0.000125003489108` | `0.000100005603505` | `0.800022497122` | `2.49978856028e-05` |
| `0.6` | `-0.0025` | `0.75390625` | `7.81251370696e-06` | `6.25002195196e-06` | `0.800001406255` | `1.562491755e-06` |
| `0.6` | `-0.000625` | `0.7509765625` | `4.88281303612e-07` | `3.9062508581e-07` | `0.800000087902` | `9.76562178017e-08` |

**Table 13 (Package 520 — Large-Amplitude Aligned Rotor Jets and Vacuum Travelling Waves Approaching Unit Ratio).**

Aligned jets $`x = -p, p \in \{1, 4, 16, 64\}`$ at active rotor $`a = 0.6`$ (constant directional deficit `loss` $`= w - F = 1 - b = 0.2`$, `ratio` reaching `0.999950712209`) contrasted with vacuum $`a = 0`$ (`loss = 0`, `ratio = 1` identically).

| $`a`$ | `x` | `p` | `w` | `F` | `ratio` | `loss` |
|---:|---:|---:|---:|---:|---:|---:|
| `0.6` | `-1` | `1` | `0.6` | `0.4` | `0.666666666667` | `0.2` |
| `0.6` | `-4` | `4` | `13.8` | `13.6` | `0.985507246377` | `0.2` |
| `0.6` | `-16` | `16` | `246.6` | `246.4` | `0.999188969992` | `0.2` |
| `0.6` | `-64` | `64` | `4057.8` | `4057.6` | `0.999950712209` | `0.2` |
| `0` | `-1` | `1` | `1` | `1` | `1` | `0` |
| `0` | `-4` | `4` | `16` | `16` | `1` | `0` |
| `0` | `-16` | `16` | `256` | `256` | `1` | `0` |
| `0` | `-64` | `64` | `4096` | `4096` | `1` | `0` |

**Table 14 (Package 520 — Coordinate-Weighted Dipole Surface Integrals and Green Balance Across Grids and Radii).**

Gauss–Legendre spherical surface integrals (`n = 16, 32; R = 4, 8, 16, 32`) for the smooth harmonic phase dipole $`\theta(x) = z/\lvert x\rvert^3`$ at $`a = 0.6, b = 0.8`$: `u` $`= 2\pi = 6.28318530718`$, `r` $`\to 10\pi/3 = 10.471975512`$, available-flux surface term `w` $`= O(R^{-6})`$ (`8.19234056361e-09` at `R = 32`), spherical momentum `P` $`= -\pi = -3.14159265359`$, and exact Green balance `green = balance` $`= -3\pi = -9.42477796077`$.

| `n` | $`R`$ | `u` | `r` | `w` | `P` | `green` | `balance` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `16` | `4` | `6.28318530718` | `10.4683982017` | `0.00214638615085` | `-3.14159265359` | `-9.42477796077` | `-9.42477796077` |
| `16` | `8` | `6.28318530718` | `10.4719195861` | `3.35555397664e-05` | `-3.14159265359` | `-9.42477796077` | `-9.42477796077` |
| `16` | `16` | `6.28318530718` | `10.4719746381` | `5.24309768575e-07` | `-3.14159265359` | `-9.42477796077` | `-9.42477796077` |
| `16` | `32` | `6.28318530718` | `10.4719754983` | `8.19234054938e-09` | `-3.14159265359` | `-9.42477796077` | `-9.42477796077` |
| `32` | `4` | `6.28318530718` | `10.4683982017` | `0.00214638615085` | `-3.14159265359` | `-9.42477796077` | `-9.42477796077` |
| `32` | `8` | `6.28318530718` | `10.4719195861` | `3.35555397662e-05` | `-3.14159265359` | `-9.42477796077` | `-9.42477796077` |
| `32` | `16` | `6.28318530718` | `10.4719746381` | `5.24309767991e-07` | `-3.14159265359` | `-9.42477796077` | `-9.42477796077` |
| `32` | `32` | `6.28318530718` | `10.4719754983` | `8.19234056361e-09` | `-3.14159265359` | `-9.42477796077` | `-9.42477796077` |

### 4.3 Tier III — Exclusions & Scope Boundaries (`packet_520/REJECTED.md`, `OPEN.md`)

- Separate directional inequalities do not guarantee joint jet realizability; neither $`b`$ nor any uniform constant below `1` bounds $`\lvert F\rvert/w`$ without an amplitude ceiling (finite-amplitude weak jets at `a = 0.6` already exceed `0.8`).
- Finite available work and $`L^1`$ integrability of first moments of $`u, r`$ do not eliminate the coordinate-weighted boundary terms in the separate first-moment balances; no dynamical existence of a translating repeating orbit is established (`OPEN-520.1`–`OPEN-520.4`).

---

<a id="p540"></a>
[Source 540](../studies/CXVIII.md#p540) · [Contents](#main)

## 8. Package 540: Stationary Null-Threshold Rotating Exteriors, Nonlinear Angular Bifurcation, and Global Core Obstructions

### 8.1 Tier I — Coupled Nonlinear Angular PDE, Integral Convergence Criteria, Global Stress Obstruction, and Sub-Null Limit (`LAW.md`, `ANGULAR.md`, `TAIL.md`, `CORE.md`, `LIMIT.md`, `UNIT.md`)

For exact stationary rotating solutions $`N(t, x) = R_3(at)N(0, x)`$ ($`U_0 = a e_3 \times N`$, $`R = \sqrt{D} \ge b = \sqrt{1 - a^2} > 0`$, $`0<a<1,\ 0 \le k \le a`$, $`d = \sqrt{b^2 + k^2}`$) converging uniformly at infinity to the helical background $`\theta_0 = at - kz`$ ($`N_3 = u`$, $`N_1 + i N_2 = \sqrt{1 - u^2}\,e^{i(\theta_0 + v)}`$, $`p = -k e_z + \nabla v`$, $`l = \nabla u`$), the stationary exterior PDE is the Euler–Lagrange system of $`\int R\,dx`$: $`\mathrm{div}\,R_l = R_u`$, $`\mathrm{div}\,R_p = 0`$, with exact temporal oriented area $`F_{ti} = a\partial_i u`$. Here $`u,v\to0`$ on the exterior lift, $`A=1-u^2`$ and $`R^2=1+A(|p|^2-a^2)+|l|^2/A+|l\times p|^2-a^2|l|^2`$. Deviations subtract $`(h_0,S_0,\mathbf q_0)=((1+k^2)/d,(ak/d)e_z,(a/d)e_3)`$, with the unit included in $`h`$.

**Theorem 8.1 (Null-Threshold Nonlinear Angular System, Sign-Changing Bifurcation with Nonzero Flux, and Integral Convergence Classification; `LAW.md`, `ANGULAR.md`, `TAIL.md`).**
1. *Nonlinear angular criterion at $`k = a`$:* Under the budget $`W = \int(h - 1 - S_z) < \infty`$ and the following far-field expansion for some $`\delta>0`$ (each of up to three spatial derivatives gains one inverse power) $`(u, v) = s^{-1}(U, V)(\nu) + O_3(s^{-1-\delta})`$ ($`y = (x_1, x_2, z/b)`$, $`s = \lvert y\rvert`$, $`\nu = y/s`$, $`t_* = \nu_3`$, $`c = a/b`$, $`X = \nabla_{S^2} t_*\cdot\nabla_{S^2}`$), the leading sphere pair obeys the coupled nonlinear angular PDE
```math
\Delta_{S^2} V = -c(X - 2t_*)U^2, \qquad \Delta_{S^2} U = 2c U(X - t_*)V,
```
and EVERY smooth solution $`(U, V)`$ on $`S^2`$ is realized by a genuine smooth nonlinear full-root exterior solution (constructed via weighted cylindrical contraction on $`\tau = \log s`$). Any nontrivial $`U`$ MUST change sign (since constant-sign $`U`$ yields $`0 \le \int\lvert\nabla\log\lvert U\rvert\rvert^2 = -c^2\int(1 - t_*^2)U^2 < 0`$). Nevertheless, axisymmetric bifurcation where the simple second axisymmetric eigenvalue of $`\Delta_{S^2}+\lambda t_*`$ crosses zero at $`\lambda=\lambda_*>0`$ constructs smooth sign-changing exteriors with **nonzero** asymptotic area flux $`\Phi_\infty = -ab\int_{S^2} U(\nu)(1 - a^2 t_*^2)^{-1}\,d\Omega_\nu \neq 0`$ for every $`a \in (0, 1)`$ outside a discrete set of zeros.
2. *Spherical vs. absolute integral convergence:* At $`k = a`$ with finite $`W`$ and the expansion in part 1, limits over expanding Euclidean balls of the integrals of all components of $`(\delta h,\delta S,\delta\mathbf q)`$ exist if and only if $`u \in L^2`$ (forcing $`U = 0`$, $`V = C`$, $`\Phi_\infty = 0`$; every $`C \in \mathbb{R}`$ is realized by an exact rotated equatorial minimal graph). Absolute $`L^1`$ convergence of all components holds if and only if $`u \in L^1`$ and both phase monopole $`m_0 = -4\pi b C`$ and dipole $`d_1 = \int P - \int x f_0`$ vanish (realized by exterior nonlinear quadrupoles $`O_3(s^{-3})`$). For the moments use $`M=\mathrm{diag}(1,1,b^2)`$, $`\delta J=R_p+a e_z`$, $`P=M\nabla v-\delta J`$ and $`f_0=\mathrm{div}\,\delta J`$. Extend the exterior phase and current deviation by smooth cutoffs inside, retaining the true current for a global solution.

**Theorem 8.2 (Global Core Stress Obstructions and Sub-Null Exponential Decay; `CORE.md`, `LIMIT.md`, `UNIT.md`).**
1. *Pointwise nonnegative stress combination and global core obstructions:* For every smooth stationary jet ($`0<a<1,\ 0 \le k \le a`$, $`\gamma = d^2/b^2`$),
```math
\mathcal{P} = -\frac{1}{2}\delta(T_{11} + T_{22}) - \gamma\delta T_{zz} \ge 0,
```
with equality only on the equatorial background jet up to a constant phase. Use the expansion in Theorem 8.1 at $`k=a`$ and $`u,v=O_3(r^{-1})`$ at $`k<a`$. Consequently, for ANY smooth global stationary rotating solution on all of $`\mathbb{R}^3`$ (arbitrary core amplitude):
   - Under absolute convergence, ONLY the background exists ($`\mathcal{P} \equiv 0`$).
   - Under spherical convergence, $`m_0 = 0`$ (eliminating all $`1/r`$ field terms!) and $`\int_{\mathbb{R}^3}\mathcal{P}\,dx = -(kd/b^2)(d_1)_z`$, excluding all nontrivial cores at $`k = 0`$ and forcing strictly negative longitudinal dipole $`(d_1)_z < 0`$ for nontrivial solutions at $`k > 0`$ (existence of a large core with $`(d_1)_z < 0`$ is NOT claimed). Globally, $`d_1=\int(M_k\nabla v-d\,\delta J)`$ with $`M_k=\mathrm{diag}(1,1,b^2/d^2)`$ and $`\delta J=J+(k/d)e_z`$, using the true axial current $`J`$ (equal to $`R_p`$ on the tail) and a cutoff phase.
   - At $`k=a`$ under finite $`W`$ and the expansion of Theorem 8.1, zero core axial flux forces $`b\int_{S^2}(-V + c t_* U^2)\,d\Omega = 0`$, excluding the $`\lambda_*`$ bifurcation branch from smooth core continuation; moreover, a virial/scaling system excludes all sufficiently small global cores ($`\sup(\lvert u\rvert + \lvert\nabla u\rvert + \lvert\nabla v\rvert)`$ small relative to $`a`$).
2. *Sub-null exponential decay ($`0 \le k < a`$) and pre-run flux normalization:* For every fixed $`k < a`$ with $`u,v=O_3(r^{-1})`$, $`u`$ obeys an elliptic equation with positive mass $`\mu^2 = a^2 - k^2`$, forcing exponential decay of $`u`$ and finite $`W_k = \int[\delta h - (k/a)\delta S_z - ((a^2 - k^2)/a)\delta q_3]`$ with $`\Phi_\infty = 0`$, while the limit $`k \uparrow a`$ is nonuniform ($`1/\mu \to \infty`$). Pre-run note `UNIT.md` distinguished the normalized flux $`d\,\Phi_J \to -4\pi b C_*`$ from the raw flux $`\Phi_J=\int_{\partial B_r}\delta J\cdot n\,dS \to -4\pi b C_*/d`$ on rotated minimal graphs for $`k < a`$.

### 8.2 Tier II — Verified Stationary Jet, Far-Field, Rotated-Graph, and Bifurcation Certificates (Tables 32–36)

Primary JSON certificate (`packet_540/raw/data.json`, `10` mutations rejected) passes all preregistered tolerances with zero failures: `jet_err` $`\le 1.777 \times 10^{-14}`$, `far_160_err` $`\le 3.984 \times 10^{-5}`$ (`rate = 3.99982151546`), `sphere_err` $`\le 7.550 \times 10^{-15}`$, across `n = 32, 64` `graph_flux_err` $`\le 2.034 \times 10^{-12}`$, and at `n >= 20` (`n = 20, 28`) `spectral_err` $`\le 6.730 \times 10^{-15}`$. Pre-run normalization correction (`UNIT.md`) is recorded directly in Table 35 via `flow`, `normalized`, and `initial`.

**Table 32 (Package 540 — Stationary 64-Jet Root-Action Identities and Positive Stress Combination (`jets`)).**

Exact positivity of $`\mathcal{P} \ge 0`$ and `D >= b^2 = 0.64` across `64` jets per $`k \in \{0, 0.4, 0.6\}`$ (`a = 0.6, b = 0.8`, `jet_err` $`\le 1.777 \times 10^{-14}`$).

| `k` | `minD` | `min_pressure` | `err` |
|---:|---:|---:|---:|
| `0` | `0.64` | `-1.11022302463e-16` | `1.7763568394e-14` |
| `0.4` | `0.8` | `0` | `4.88498130835e-15` |
| `0.6` | `1` | `-4.57966997658e-16` | `1.50990331349e-14` |

**Table 33 (Package 540 — Far-Field Nonlinear Angular System Convergence Across `s = 20, 40, 80, 160` (`far`)).**

Quadratic $`O(s^{-2})`$ convergence (`rate = 3.99982151546`, `far_160_err` $`\le 3.984 \times 10^{-5}`$) of the exact $`s^3`$ rescaled full-root operators to the coupled nonlinear angular PDE targets `U0 = 0.04224`, `V0 = 0.04188`.

| `s` | `u` | `U0` | `v` | `V0` | `err` |
|---:|---:|---:|---:|---:|---:|
| `20` | `0.0419453952686` | `0.04224` | `0.0393328674458` | `0.04188` | `0.00254713255418` |
| `40` | `0.0421670580351` | `0.04224` | `0.0412427592114` | `0.04188` | `0.000637240788643` |
| `80` | `0.0422218089133` | `0.04224` | `0.0417206613295` | `0.04188` | `0.000159338670469` |
| `160` | `0.042235455004` | `0.04224` | `0.0418401635548` | `0.04188` | `3.98364451647e-05` |

**Table 34 (Package 540 — Physical vs. Scaled Angular Flux Integral (`flux`)).**

Gauss–Legendre verification (`n = 64, 128`) of the physical-sphere vs. $`y`$ sphere Jacobian identity yielding exact `-2.09048264669 = -4 pi (0.8)(0.3) atanh(0.6)` (`sphere_err` $`\le 7.550 \times 10^{-15}`$).

| `n` | `physical` | `scaled` |
|---:|---:|---:|
| `64` | `-2.09048264669` | `-2.09048264669` |
| `128` | `-2.09048264669` | `-2.09048264669` |

**Table 35 (Package 540 — Rotated Minimal Graph Flux: Corrected `flow`, Normalized `d delta J`, and Pre-Correction Discrepancy (`graphs`, `n = 64`)).**

Rotated minimal graph at $`C_* = 0.75`$ across $`k = 0, 0.4, 0.6`$ and $`s = 20, 40, 80, 160`$: `normalized = -7.53982236862 = -4 pi b C_*` vs. unscaled `flow = -4 pi b C_* / d` (`-9.42477796077`, `-8.42977767725`, `-7.53982236862`), preserving pre-`UNIT.md` discrepancies `initial` (`-1.88495559215`, `-0.889955308634`; across `n = 32, 64`: `graph_flux_err` $`\le 2.034 \times 10^{-12}`$, with displayed `n = 64` `err <= 7.79820652497e-13`).

| `k` | `s` | `flow` | `normalized` | `initial` | `err` | `height` |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `20` | `-9.42477796077` | `-7.53982236862` | `-1.88495559215` | `0` | `2.63672261247e-07` |
| `0` | `40` | `-9.42477796077` | `-7.53982236862` | `-1.88495559215` | `0` | `1.64794937696e-08` |
| `0` | `80` | `-9.42477796077` | `-7.53982236862` | `-1.88495559215` | `0` | `1.02996833284e-09` |
| `0` | `160` | `-9.42477796077` | `-7.53982236862` | `-1.88495559215` | `0` | `6.43729514138e-11` |
| `0.4` | `20` | `-8.42977767725` | `-7.53982236862` | `-0.889955308633` | `3.5527136788e-15` | `2.63672261247e-07` |
| `0.4` | `40` | `-8.42977767725` | `-7.53982236862` | `-0.889955308633` | `2.30926389122e-14` | `1.64794937696e-08` |
| `0.4` | `80` | `-8.42977767725` | `-7.53982236862` | `-0.889955308634` | `1.4921397451e-13` | `1.02996833284e-09` |
| `0.4` | `160` | `-8.42977767725` | `-7.53982236862` | `-0.889955308634` | `7.79820652497e-13` | `6.43729514138e-11` |
| `0.6` | `20` | `-7.53982236862` | `-7.53982236862` | `-2.57571741713e-14` | `2.57571741713e-14` | `2.63672261247e-07` |
| `0.6` | `40` | `-7.53982236862` | `-7.53982236862` | `-1.33226762955e-14` | `1.33226762955e-14` | `1.64794937696e-08` |
| `0.6` | `80` | `-7.53982236862` | `-7.53982236862` | `4.50306458788e-13` | `4.50306458788e-13` | `1.02996833284e-09` |
| `0.6` | `160` | `-7.53982236862` | `-7.53982236862` | `1.32338584535e-13` | `1.32338584535e-13` | `6.43729514138e-11` |

**Table 36 (Package 540 — Linearized Axisymmetric Bifurcation Eigenvalue and Nonzero-Flux Mode (`spectral`)).**

Legendre-Galerkin convergence (`n = 12, 20, 28`) of the second eigenvalue `lam = 14.5280034094`, nonzero mean `zero = 0.557004346146`, positivity `slope = 0.436162359362`, and nonzero flux integral `flux = 0.768541644679` at $`a = 0.6`$ (contrasting coarse `n = 12` `error = 1.25326088096e-08` against `n >= 20` (`n = 20, 28`) `spectral_err` $`\le 6.730 \times 10^{-15}`$).

| `n` | $`\lambda`$ | `zero` | `slope` | `flux` | `error` |
|---:|---:|---:|---:|---:|---:|
| `12` | `14.5280034094` | `0.557004346146` | `0.436162359362` | `0.768541644679` | `1.25326088096e-08` |
| `20` | `14.5280034094` | `0.557004346146` | `0.436162359362` | `0.768541644679` | `6.72923747347e-15` |
| `28` | `14.5280034094` | `0.557004346146` | `0.436162359362` | `0.768541644679` | `3.30578854018e-15` |

---

<a id="p541"></a>
[Source 541](../studies/CXVIII.md#p541) · [Contents](#main)

## 9. Package 541: Time-Averaged Null-Background Far Fields, Stream Control, Periodic Rapid Decay, and Dispersive Separation

### 9.1 Tier I — Divergence-Free Stream Lemma, Ring Classification, Periodic Rapid Decay, and Dispersive Isometry (`MEAN.md`, `STREAM.md`, `FAR.md`, `RETURN.md`, `EXAMPLES.md`)

Consider fully time-dependent smooth free solutions of $`\mathcal{L}_0`$ on the null background $`\theta_0 = a(t - z)`$ ($`0 < a < 1, b^2 = 1 - a^2`$, $`d = a(dt - dz)`$), with uniform small tail lift $`(u, v) \to 0`$, first jets sufficiently small on the tail relative to $`a`$, uniformly bounded first derivatives and locally uniformly bounded higher derivatives, $`R = \sqrt{D}`$ bounded away from `0`, and $`\int\langle w\rangle < \infty`$ ($`w = h - 1 - S_z \ge 0`$), where $`\langle\cdot\rangle`$ denotes either period average (for $`N(t + T) = R_3(aT)N(t)`$) or long-time limit average. All local averages and required derivatives use the same intervals of diverging length or one common convergent subsequence. A true period requires $`aT=2\pi n`$, whereas a return up to the specified rotation implies periodic lifted tails without imposing this integer condition. In the exterior chart set $`A=1-u^2`$, $`p=d+\mathrm dv`$, $`l=\mathrm du`$, $`F=p\wedge l`$, $`J_i=R_{p_i}`$, where $`R^2=1+Ap^2+l^2/A+p^2l^2-(p\cdot l)^2`$ uses the background spacetime contraction.

**Theorem 9.1 (Divergence-Free Stream-Control Lemma and Stretched-Ring Far-Field Classification; `MEAN.md`, `STREAM.md`, `FAR.md`).**
1. *Exact averaged identities and stream control:* Time-averaging yields $`\mathrm{div}\,K = 0`$ for $`K = \langle S + a J\rangle`$ (zero on the background) and exact oriented-area identity
```math
\langle F_{ti}\rangle = \partial_i(aU + B), \qquad U = \langle u\rangle, \quad B = \langle u v_t\rangle,
```
so at the kinematic level $`U = 0`$ alone does NOT annihilate $`\langle F_{ti}\rangle`$. Writing $`e = A v_z^2 + u_z^2/A`$, $`E = \langle e\rangle`$, $`W_* = \langle w + u^4\rangle`$, and $`H_*(r) = \int_{r_0 < \lvert x\rvert < r} E`$, the exact cancellation $`K = E e_z + B_*`$ ($`\lvert B_*\rvert \le C(W_* + \sqrt{E W_*})`$) implies: whenever $`\int W_* < \infty`$, $`H_*(\infty) < \infty`$ is **equivalent** to $`H_*(r) = o(r)`$ (implied by the tail envelope without derivative gain $`\lvert u\rvert + \lvert u_z\rvert + \lvert v_z\rvert \le C/r`$, or by uniform integrability of $`r^2 E(rx)`$ on rings). Under absolute budgets $`\int\langle\lvert\delta\mathbf{q}\rvert + \lvert\delta S\rvert + \lvert\delta h\rvert\rangle < \infty`$, the tail envelope is removed unconditionally.
2. *Stretched-ring classification and global speed-bounded rigidity:* Assume spherical limits over Euclidean balls of the integrated means of $`\delta q_3,\delta S_z`$ together with $`\int W_*<\infty`$ and $`H_*(r)=o(r)`$, or the absolute budgets of part 1. Set $`V=\langle v\rangle`$, $`M=\mathrm{diag}(1,1,b^2)`$, $`\mathcal L=\mathrm{div}(M\nabla)`$, $`P=M\nabla V-\langle\delta J\rangle`$ and $`f_0=\mathrm{div}\langle\delta J\rangle`$ after smooth interior extension, keeping the true current for a global solution. With $`\Gamma = -(4\pi b\sqrt{\lvert x_\perp\rvert^2 + z^2/b^2})^{-1}`$, $`\mathcal{L} V = f_0 + \mathrm{div}\,P`$, $`m = \int f_0`$, $`c = \int P - \int x f_0`$, and distributional ring notation $`o_*(r^{-j})`$ ($`r^j f(rx) \to 0`$ against smooth compactly supported ring tests):
   - *Oriented area:* Under spherical limits of $`\langle\delta q_3\rangle, \langle\delta S_z\rangle`$ (plus stream control), $`\langle F_{ti}\rangle = o_*(r^{-5/2})`$ and $`\langle F_{ij}\rangle = o_*(r^{-5/2})`$ with zero limit, if it exists, for the flux $`\int_{\partial B_r}\langle F_{ti}\rangle n_i`$ on spheres; under absolute budgets, both upgrade to $`o_*(r^{-4})`$. If $`\int\lvert x f\rvert < \infty`$ ($`f = \langle R_u\rangle`$), then $`U = c_u\cdot\nabla\Gamma + o_*(r^{-2})`$. Here $`Q_i=(M\nabla U)_i-\langle R_{l_i}\rangle`$ on the tail. Extend $`U,Q`$ by cutoff, set $`f=\mathcal L U-\mathrm{div}\,Q`$ inside and take $`c_u=\int Q-\int x f`$.
   - *Metric perturbation:* Jointly across all components,
```math
\langle\delta g\rangle = \mathcal{S}\bigl(d,\, m\nabla\Gamma + (\nabla\nabla\Gamma)c\bigr) + o_*(r^{-3}), \qquad \mathcal{S}(p, q) = p\otimes q + q\otimes p.
```
   For any full-space solution in these classes, $`m = 0`$ (removing the order $`r^{-2}`$ coefficient of the averaged metric in this distributional expansion); under absolute budgets, $`m = c = 0`$ even on exteriors.
   - *Global core stress identity:* Globally, $`\int\langle\mathcal{P}\rangle = -a c_z/b^2`$ where $`\mathcal{P} = -\frac{1}{2}\delta(T_{11} + T_{22}) - \delta T_{zz}/b^2 \ge 0`$ pointwise whenever $`\lvert N_t\rvert \le a`$. Hence under absolute budgets ($`c_z = 0`$) and $`\lvert N_t\rvert \le a`$, exact recurrence (periodic up to $`R_3(aT)`$) forces ONLY the background everywhere; any nontrivial recurrent core under absolute budgets MUST attain $`\sup\lvert N_t\rvert > a`$.

**Theorem 9.2 (Super-Polynomial Decay of Periodic Oscillations, Nonlinear Exterior Dipoles/Octupoles, and Dispersive Separation of Limits; `RETURN.md`, `EXAMPLES.md`).**
1. *Periodic super-polynomial oscillation decay and pointwise dipoles:* For exact rotating-periodic solutions in either class of Theorem 9.1(2) whose spatial derivatives of $`(u, v, u_t, v_t)`$ of every order $`j`$ obey $`O(r^{-1-j})`$ uniformly, bootstrap differentiation of the graphical PDE $`g^{\mu\nu}(\partial_{\mu\nu} y^j + \Gamma^j_{kl}\partial_\mu y^k \partial_\nu y^l) = 0`$ forces the entire oscillatory part $`(u - U, v - V)`$ to decay faster than EVERY negative power of $`r`$, upgrading $`(V, U)`$ at $`m = 0`$ to pointwise dipoles $`V = c\cdot\nabla\Gamma + o_1(r^{-2})`$, $`U = c_u\cdot\nabla\Gamma + o_1(r^{-2})`$. Conversely, any exterior dipole pair $`(c, c_u)`$ (and $`O_3(r^{-4})`$ absolute-class degree-three octupoles with nonzero area) is realized nonlinearly on exteriors.
2. *Exact dispersive minimal-graph isometry separating spatial and temporal limits:* Setting $`U' = s - y_z, V' = s + y_z`$ and $`t - z = U'`$, $`t + z = V' + 2a w_0 + a^2 U'`$, $`x_\perp = y_\perp`$, $`\theta = w_0 + a U'`$ maps global smooth solutions with nontrivial sufficiently small smooth compactly supported Cauchy data $`w_0(s, y)`$ of the scalar minimal-graph PDE $`\Box w_0 = (1 + \partial w_0\cdot\partial w_0)^{-1}\partial^\mu w_0 \partial^\nu w_0 \partial_{\mu\nu} w_0`$ (proved global with $`O((1 + \lvert s\rvert)^{-1})`$ decay via 12th-order vector-field energy estimates) isometrically to exact global full-space solutions of $`\mathcal{L}_0`$ with compact perturbation on every fixed $`t`$ slice, conserved $`W > 0`$, and identically vanishing local time averages ($`\int\langle w\rangle = 0`$).

### 9.2 Tier II — Verified Time-Dependent Jet, Oriented-Area Average, Ring-Dipole, and Isometry Certificates (Tables 37–40)

Primary JSON certificate (`packet_541/raw/data.json`, `10` mutations rejected) passes all preregistered tolerances on the first run with zero anomalies: `jet_err` $`\le 5.552 \times 10^{-16}`$, `time_err` $`\le 2.299 \times 10^{-17}`$, `pair_grid_err` $`\le 5.806 \times 10^{-16}`$, and `graph_err` $`\le 8.882 \times 10^{-16}`$.

**Table 37 (Package 541 — Scaled 64-Jet Exact Identities and Quadratic Linearization Remainder (`jets`)).**

Exact null (`i < 32`: $`w = 0`$) and general (`i >= 32`) jet identities (`jet_err` $`\le 5.552 \times 10^{-16}`$) across `scale = 1, 0.5, 0.25, 0.125`, confirming quadratic linearization decay `order_ratio = 4.06857850986` (`0.00131617065307 / 0.000323496437362`).

| `scale` | `minD` | `linear` | `err` |
|---:|---:|---:|---:|
| `1` | `0.785967847095` | `0.0234745775947` | `4.4408920985e-16` |
| `0.5` | `0.890084209398` | `0.00545160838927` | `3.33066907388e-16` |
| `0.25` | `0.944302202397` | `0.00131617065307` | `5.55111512313e-16` |
| `0.125` | `0.971964201484` | `0.000323496437362` | `4.4408920985e-16` |

**Table 38 (Package 541 — Full-Period vs. Finite-Interval Oriented-Area Time Averages (`time`)).**

Kinematic verification with $`U = \langle u\rangle = 0`$ yet nonzero $`\nabla B`$: full-period average (`full = 1`) yields `(0.0075, 0.0025, 0.005)` with `end = 0`, whereas finite-interval average (`full = 0`) carries exact endpoint contribution `end = 0.039646395739` (`time_err` $`\le 2.299 \times 10^{-17}`$).

| `n` | `full` | `x` | `y` | `z` | `end` | `err` |
|---:|---:|---:|---:|---:|---:|---:|
| `16` | `1` | `0.0075` | `0.0025` | `0.005` | `0` | `3.46944695195e-18` |
| `32` | `1` | `0.0075` | `0.0025` | `0.005` | `0` | `6.07153216592e-18` |
| `16` | `0` | `0.021612462962` | `0.0283599181261` | `-0.0492318602605` | `0.039646395739` | `1.30104260698e-18` |
| `32` | `0` | `0.021612462962` | `0.0283599181261` | `-0.0492318602605` | `0.039646395739` | `2.29850860567e-17` |

**Table 39 (Package 541 — Stretched-Ring Dipole Approximation Convergence Across `r = 16, 32, 64, 128` (`pair`)).**

Gauss–Legendre stretched-ring RMS error (`n = 32, 64`, `pair_grid_err` $`\le 5.806 \times 10^{-16}`$) confirming $`O(r^{-2})`$ dipole convergence (`radial_ratio = 3.9997361989`, `rms = 1.21196715093e-05` at `r = 128`).

| `n` | `r` | `rms` |
|---:|---:|---:|
| `32` | `16` | `0.000774588683612` |
| `32` | `32` | `0.000193850847737` |
| `32` | `64` | `4.84754888553e-05` |
| `32` | `128` | `1.21196715097e-05` |
| `64` | `16` | `0.000774588683612` |
| `64` | `32` | `0.000193850847737` |
| `64` | `64` | `4.84754888547e-05` |
| `64` | `128` | `1.21196715093e-05` |

**Table 40 (Package 541 — Null-Background Metric Isometry Verification Summary (`graphs`, `64` samples)).**

Exact metric-pullback and determinant verification across `64` Jacobian samples (`min_abs_det = 0.891036752277`, `graph_err` $`\le 8.882 \times 10^{-16}`$) alongside quadratic jet (`order_ratio = 4.06857850986`) and dipole (`radial_ratio = 3.9997361989`) scaling ratios.

| `count` | `min_abs_det` | `max_err` | `order_ratio` | `radial_ratio` |
|---:|---:|---:|---:|---:|
| `64` | `0.891036752277` | `8.881784197e-16` | `4.06857850986` | `3.9997361989` |

---

<a id="p551"></a>
[Source 551](../continuation.md#p551) · [Contents](#main)

## 551. Two separated regions and the cost of distance

On the open line with matching uniform rotation at both ends, a special commensurate two-frequency solution returns with its velocity. Its mechanical flux vanishes. The relative work $`W=\Delta E-a\Delta Q_3=4a(1/k_1+1/k_2)`$ is redistributed through the internal current. For two prescribed cuts in time define the positive through-transfer as the positive part of the infimum of rightward net fractions over all spatial cuts in $`[-Y_0,Y_0]`$, with $`Y_0=(k_1+k_2)aR/\sqrt{1-a^2}`$ for physical half-width $`R`$. Write $`Q=\delta^2`$, $`0<\delta<1`$, $`h=h_0+\delta Y`$. The reduced fraction is $`(1-Q)(\delta\sinh h-Q\sinh Y)/[(\cosh h+Q\cosh Y)^2-(1-Q)^2]`$. At the far cut $`Y=Y_0`$ expand the denominator into $`\sinh^2 h+2Q(1+\cosh h\cosh Y)+Q^2\sinh^2Y`$. For positive transfer set $`u=\sinh h/\delta>\sinh Y`$. Dropping positive terms bounds the fraction by $`(1-Q)(u-\sinh Y)/(u^2+2(1+\cosh Y))`$. Differentiation gives the maximum at $`u=1+e^Y`$. Thus the fraction through every cut is at most $`(1-Q)/[2(1+e^{Y_0})]`$, strictly below a quarter even at $`Y_0=0`$. Reversing $`Y,h_0`$ covers the opposite sign. This bound uses a particular family and time pair. An unrestricted choice of times and finite total work in three open directions remain open.

<a id="p557"></a>
[Source 557](../recent.md#p557) · [Contents](#main)

## 557. Can sufficiently weak motion stay local?

In the weak class of the three-dimensional uniform rotor estimate the long-time mean of the work in any fixed ball vanishes. The smallness assumptions matter. A moving ball or a strong solution is a different test.

<a id="p558"></a>
[Source 558](../recent.md#p558) · [Contents](#main)

## 558. Which side of the energy can return?

For the localized cycles under consideration, arbitrarily close compact changes within the same class lower the available work. If the target cycle needs the original work in the limit, nonnegative energy outside prevents convergence from that side. Attraction from all nearby data would include this side.

<a id="p576"></a>
[Source 576](../recent.md#p576) · [Contents](#main)

## 576. Where was the next section prepared?

One free release permits a chain from an interior output through a changed surrounding field to a new section. The finite reconstruction theorem uses the equatorial map on a rotating exterior. The same proof does not produce persistent rank-two motion.

<a id="p606"></a>
[Source 606](../recent.md#p606) · [Contents](#main)

## 606. Which centre moves?

For the subtracted energy E, axial excess Q and work W=E−aQ, the corresponding first moments obey the same linear relation. Their centres need not track each other. Interchanging two shells preserves the initial integrated data but changes the response of the work centre to the same impulse. The comparison must fix the observable before inferring the displacement.

<a id="p608"></a>
[Source 608](../recent.md#p608) · [Contents](#main)

## 608. Window averages and a local limit

At one event the oriented area is a pullback of a two-form on a surface and thus simple. A fixed detector can record arbitrary sufficiently small six-component averages in the construction. With a uniform work bound and convergence against fixed spacetime tests the limiting area density remains simple. Purely spatial tests at the initial instant do not imply this restriction.

<a id="p622"></a>
[Source 622](../recent.md#p622) · [Contents](#main)

## 622. When the sign can be recovered

Differentiate a full return in a smooth family at fixed background. If the duration varies, the endpoint displacements and the subtracted determinant integral recover the axial moment after boundary terms are included. At fixed duration this reading degenerates. The annular example exposes a sign error when a side contribution is omitted.
