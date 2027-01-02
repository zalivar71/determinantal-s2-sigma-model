# S2D-10 · Tests of sign, transport and persistence · extended reading

### Reading through 1105 · What can an exterior measurement distinguish?

Pair and triple proximity measurements distinguish one asymptotic concentration under the stated limits (1093). Exchanging the limits loses the distinction.

Test one-sided crossing counts, conditional exit fractions and simultaneous stocks separately. Finite probes can miss a change of interface (1053).

Use an independent momentum response after selecting a ratio of initial works. With zero initial velocity the trace equals three times the work minus its derivative under logarithmic dilation. A deformable preparation need not have the same ratio of responses.

Studies 974–975 separate repeated measurements on chords from a complete spherical observation. Finite tests of a formula do not certify its full inverse problem.

If interior and exterior reflections are related by a full reflection, the two readings may differ exactly by sign. Count a single independent comparison. Vary the width of the transition as well as the radius.

At a rotating exterior distinguish the unweighted internal integral from its first spatial moment. For the smooth profile of volume 06, a paired perturbation ±λ(∂zφ)∂θN keeps the integrated transverse increment zero because the z derivative of exp(iφ) has equal limits. Integration by parts gives a change of −2λ∫(1 − cos φ) in the z-weighted first component. The two preparations thus agree in an integral while differing in a spatial moment.

With zero transverse total change the first-moment difference survives a common shift of origin. In one axial discretization the intervals between two detections were 77.2 and 78.8. The comparison was selected after reading the histories. The step in observation time was 0.4. Only one spatial resolution is available for this matched pair. An external readout or a second grid must be tested separately. If a comparison discards a different set of pairs at each setting, its four means need not arise from one common sample. Recover the complete list before applying a common-sample bound.

For intervals covered by sample times, erode the moving observation region by the maximum relative travel distance before bounding continuous residence. [Joint-origin test](../origin.md)

**[Transfer test](../transfer/README.md)** · Form the intersection over grids and preparations before reading a late sign. Never extend the interval past a failed guard.

**Environment supplement.** Full containment of the difference of two histories places a bound on the first spatial moment of the energy difference. A change of viewing centre cannot remove a nonzero first moment when the integrated difference vanishes. [Derivation and scope](../variation/README.md).

The last question is what one can certify about a moving concentration without guessing its identity. We give three tests that survive changes of representation, show how signed windows can mislead and derive an upper speed bound under a strict majority hypothesis.

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. [Short edition](../10-tests.md) · [All volumes](README.md) · [Notation](../base/CORE.md)

Start at [the common calculation](#input). Read the prerequisites in order or go to [the main argument](#main). The [selected studies](#details) keep their own notation, hypotheses and level of evidence. A study may compare actions. Its stronger premises apply only inside that comparison.

- [10.1 · How long can an imitation last?](#s10.1)
- [10.2 · Which sign is measured?](#s10.2)
- [10.3 · What follows a moving region?](#s10.3)
- [10.4 · Can two windows disagree?](#s10.4)
- [10.5 · How is a result recorded?](#s10.5)
- [10.6 · How far can a majority move?](#s10.6)
- [10.7 · How can the ring comparison be falsified?](#s10.7)
- [10.8 · Can an early slice exclude later collection?](#s10.8)
- [10.9 · Is repeated equality of the ledger sufficient?](#s10.9)
- [10.10 · Does an exterior signal record internal order?](#s10.10)
- [10.11 · How much of a returning state must be measured?](#s10.11)
- [10.13 · How long must the boundary be observed?](#s10.13)
- [10.15 · Can a layer recover the interior path in one period?](#s10.15)
- [10.16 · Which centre does a conserved impulse move?](#s10.16)
- [10.17 · When does a long time average resolve the response?](#s10.17)
- [10.18 · Can the mean period conceal a nonlinear departure?](#s10.18)
- [10.19 · Can a layer of different clocks repair the planar repeat?](#s10.19)
- [10.20 · How much time can fixed work buy inside a ball?](#s10.20)
- [10.21 · Does a rotating exterior change the cost of residence?](#s10.21)
- [10.22 · Can a section cover both poles with zero rim winding?](#s10.22)
- [10.23 · Can all initial lines disappear while the two degrees stay fixed?](#s10.23)
- [10.14 · Which part of an observed return survives the resolution test?](#s10.14)
- [10.12 · Which return measurements resolve an internal sign?](#s10.12)

[326](#p326) · [342](#p342) · [543](#p543) · [545](#p545) · [330](#p330) · [349](#p349) · [350](#p350) · [317](#p317) · [320](#p320) · [351](#p351) · [531](#p531) · [533](#p533) · [548](#p548) · [567](#p567) · [570](#p570) · [577](#p577) · [594](#p594) · [599](#p599) · [597](#p597) · [600](#p600) · [610](#p610) · [611](#p611) · [620](#p620) · [621](#p621) · [622](#p622) · [623](#p623) · [628](#p628) · [633](#p633) · [634](#p634) · [637](#p637) · [638](#p638) · [640](#p640) · [641](#p641) · [642](#p642) · [644](#p644)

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
- [0.4 · When does a pattern persist?](#s0.4)
- [2.1 · Can a front propagate without a distinguished curve?](#s2.1)
- [10.1 · How long can an imitation last?](#s10.1)
- [7.1 · How can a unit be constructed?](#s7.1)
- [7.3 · Which internal state was prepared?](#s7.3)
- [4.3 · Does a returning region contain the same labels?](#s4.3)
- [1.4 · What is finite after subtraction?](#s1.4)
- [9.4 · Which quantity returns?](#s9.4)
- [10.2 · Which sign is measured?](#s10.2)
- [10.3 · What follows a moving region?](#s10.3)
- [10.4 · Can two windows disagree?](#s10.4)
- [10.5 · How is a result recorded?](#s10.5)
- [10.6 · How far can a majority move?](#s10.6)
- [0.3 · Which features can be read from a map?](#s0.3)
- [5.1 · How does a regular fibre move?](#s5.1)
- [6.3 · Can a ring appear and disappear?](#s6.3)
- [5.5 · Which part of a tube can survive a disturbance?](#s5.5)
- [6.6 · From a local birth to a measured ring](#s6.6)
- [8.1 · What is added by mutual linking?](#s8.1)
- [8.3 · When does a joined region remain joined?](#s8.3)
- [9.1 · What was actually created?](#s9.1)
- [9.6 · Which part of a two-input response belongs to the encounter?](#s9.6)
- [10.7 · How can the ring comparison be falsified?](#s10.7)
- [9.7 · Which differences survive a common reading?](#s9.7)
- [0.6 · Which work pays for a return?](#s0.6)
- [7.2 · Can linking fix the size?](#s7.2)
- [8.2 · What follows from a strict energy inequality?](#s8.2)
- [8.6 · Does a lower cost imply a rigid carrier?](#s8.6)
- [6.7 · Does the radius approach the control from both sides?](#s6.7)
- [8.7 · What does a change of part or sign measure?](#s8.7)
- [10.8 · Can an early slice exclude later collection?](#s10.8)
- [1.1 · Which uniform states solve the equation?](#s1.1)
- [4.2 · Can a return be unstable?](#s4.2)
- [4.5 · Can contraction resume after the direct pulse?](#s4.5)
- [4.6 · When does a slope change sign indefinitely?](#s4.6)
- [10.9 · Is repeated equality of the ledger sufficient?](#s10.9)
- [2.4 · Can an outgoing front replenish the interior?](#s2.4)
- [9.3 · Can a probe register a departed disturbance?](#s9.3)
- [1.2 · What does a change of frame preserve?](#s1.2)
- [1.3 · Do equal means imply equal response?](#s1.3)
- [1.6 · Which field has its own initial data?](#s1.6)
- [10.10 · Does an exterior signal record internal order?](#s10.10)
- [6.8 · What separates a recorded curve from a persistent object?](#s6.8)
- [6.9 · Can one smooth start meet all four tests?](#s6.9)
- [10.11 · How much of a returning state must be measured?](#s10.11)
- [10.13 · How long must the boundary be observed?](#s10.13)
- [10.15 · Can a layer recover the interior path in one period?](#s10.15)
- [10.16 · Which centre does a conserved impulse move?](#s10.16)
- [10.17 · When does a long time average resolve the response?](#s10.17)
- [10.18 · Can the mean period conceal a nonlinear departure?](#s10.18)
- [10.19 · Can a layer of different clocks repair the planar repeat?](#s10.19)
- [10.20 · How much time can fixed work buy inside a ball?](#s10.20)
- [10.21 · Does a rotating exterior change the cost of residence?](#s10.21)
- [10.22 · Can a section cover both poles with zero rim winding?](#s10.22)
- [10.23 · Can all initial lines disappear while the two degrees stay fixed?](#s10.23)
- [10.14 · Which part of an observed return survives the resolution test?](#s10.14)
- [0.5 · Does a cycle set its own unit?](#s0.5)
- [8.9 · Can a fixed shape reach rest by slowing down?](#s8.9)
- [10.12 · Which return measurements resolve an internal sign?](#s10.12)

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

<a id="s10.1"></a>
## 10.1 · How long can an imitation last?

**Identity** · moving boundaries, finite integrals and valid traces · translation invariance in two directions and work per area.

Previous steps [0.4](#s0.4), [2.1](#s2.1). Common results C.

Let the nonnegative work measure on each slice have mass $`E`$. Suppose a fixed ball contains at least $`m`$ for a set of times of length $`\tau`$. By integration,
```math
m\tau\le\int_0^T\!\int_{B_R}e\,dx\,dt.
```
If an independent estimate bounds the right side by $`C(R)E`$, this gives $`\tau\le C(R)E/m`$. Without such an estimate the inequality is just bookkeeping. The weak-field and geometric assumptions in 326 and 342 are part of the estimate. A moving aperture can track a pulse after the fixed window has emptied.

As a check, for a right-moving nonnegative planar density $`f(z-t)`$ of finite mass per area, integration over all times and a fixed interval of length $`2R`$ gives exactly $`2R\int f`$ by changing variables. A translating interval of the same length can instead keep the full pulse for all time. This counterexample explains why the window rule must precede the measurement.

**Boundary.** A residence estimate needs a specified aperture.

Further arguments with their own hypotheses · [326](#p326) · [342](#p342) · [543](#p543) · [545](#p545)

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

<a id="s4.3"></a>
## 4.3 · Does a returning region contain the same labels?

**Identity** · moving boundaries, finite integrals and valid traces.

Previous steps [0.4](#s0.4). Common results C.

For $`w_t+j_z=0`$ set $`M=\int_{a(t)}^{b(t)}w\,dz`$ and $`X=M^{-1}\int_{a(t)}^{b(t)}zw\,dz`$ when $`M\ne0`$. Let $`j_a^*=j(a)-\dot a\,w(a)`$ and likewise at $`b`$. Differentiation gives
```math
\dot M=j_a^*-j_b^*,\qquad M\dot X=\int_a^b j\,dz+(a-X)j_a^*-(b-X)j_b^*.
```
Both readings may return while a nonzero common throughput crosses the region. Even for a fixed aperture the velocity inferred by dividing an integrated current by a content is biased by leakage. For signed densities $`X`$ need not lie inside the window. To interpret it as a centre use a positive density and control both faces.

**Boundary.** Motion of a centre need not equal integrated flux divided by content.

<a id="s1.4"></a>
## 1.4 · What is finite after subtraction?

**Identity** · moving boundaries, finite integrals and valid traces · same subtraction on both sides.

Previous steps [0.4](#s0.4). Common results C.

For a fixed rotation axis $`u`$, $`q=u\cdot(N\times\Pi)`$ and $`j_i=-u\cdot(N\times\Lambda G_i)`$ satisfy a local conservation law because $`(VV^T-\sum_iG_iG_i^T)\Lambda`$ is symmetric. Subtract another solution and multiply the charge law by a constant $`a`$. The resulting density and flux are $`w=\Delta e-a\Delta q`$ and $`F=\Delta S-a\Delta j`$. Replacing $`a`$ by a varying field produces the source $`-a_t\Delta q-\nabla a\cdot\Delta j`$. Even the constant subtraction only makes sense globally after checking the tails.

In 551 the mechanical flux vanishes, so the change of relative work in a fixed interval is $`a[\Delta j]_{\rm left}^{\rm right}`$. A nonzero change is possible with no mechanical energy crossing. The result for this open line has finite work per transverse area in a planar extension. Sections 9.4 and 10.2 give two checks on what can be inferred from this measurement.

**Boundary.** Separate convergence, and the connection between different exteriors, require proof.

<a id="s9.4"></a>
## 9.4 · Which quantity returns?

**Reduction** · translation invariance in two directions and work per area · two chosen observation times in the commensurate planar family.

Previous steps [4.3](#s4.3), [1.4](#s1.4). Common results C.

For a conserved density on a line, define $`F(x)=\int_{t_0}^{t_1}j(t,x)\,dt`$. Integrating the balance on $`[a,b]`$ gives $`\Delta W_{[a,b]}=F(a)-F(b)`$. If the map returns with its velocity over a full period, all these differences vanish. A common flux can persist on a periodic line. If each end has vanishing integrated flux on an open line, the common value is zero. Nonzero transfer on half-periods remains possible.

In the two-region example below, an infimum over cuts prevents crediting storage in the gap as transfer all the way through it. The upper bound concerns two specified times. For a finite budget on a line it gives a distance penalty in rescaled coordinates. It does not measure work carried by individually labelled components.

### 551. Two separated regions and the cost of distance

On the open line with matching uniform rotation at both ends, a special commensurate two-frequency solution returns with its velocity. Its mechanical flux vanishes. The relative work $`W=\Delta E-a\Delta Q_3=4a(1/k_1+1/k_2)`$ is redistributed through the internal current. For two prescribed cuts in time define the positive through-transfer as the positive part of the infimum of rightward net fractions over all spatial cuts in $`[-Y_0,Y_0]`$, with $`Y_0=(k_1+k_2)aR/\sqrt{1-a^2}`$ for physical half-width $`R`$. Write $`Q=\delta^2`$, $`0<\delta<1`$, $`h=h_0+\delta Y`$. The reduced fraction is $`(1-Q)(\delta\sinh h-Q\sinh Y)/[(\cosh h+Q\cosh Y)^2-(1-Q)^2]`$. At the far cut $`Y=Y_0`$ expand the denominator into $`\sinh^2 h+2Q(1+\cosh h\cosh Y)+Q^2\sinh^2Y`$. For positive transfer set $`u=\sinh h/\delta>\sinh Y`$. Dropping positive terms bounds the fraction by $`(1-Q)(u-\sinh Y)/(u^2+2(1+\cosh Y))`$. Differentiation gives the maximum at $`u=1+e^Y`$. Thus the fraction through every cut is at most $`(1-Q)/[2(1+e^{Y_0})]`$, strictly below a quarter even at $`Y_0=0`$. Reversing $`Y,h_0`$ covers the opposite sign. This bound uses a particular family and time pair. An unrestricted choice of times and finite total work in three open directions remain open.

**Boundary.** A two-time inequality is not a uniform-in-time maximization.

<a id="s10.2"></a>
## 10.2 · Which sign is measured?

**Identity** · two chosen observation times in the commensurate planar family.

Previous steps [7.3](#s7.3), [9.4](#s9.4). Common results C, G.

Under reflection of the spatial domain a scalar volume integral with unsigned measure has no orientation Jacobian, while the integral of a pulled-back oriented three-form changes sign. Reversing $`\Pi`$ at fixed $`N`$ reverses the charge density and mechanical energy flux but leaves the spatial index, spatial internal current and energy unchanged. These two operations already separate the signs at one slice. For a response measured by an outgoing probe, compute its own parity by applying the same transformation to the apparatus and incident state.

In 551 the reduced fraction is odd under $`(Y,h_0)\mapsto(-Y,-h_0)`$. At $`h_0=0`$ the central transfer vanishes, but for $`Y>0`$ the inequality $`\sinh(\delta Y)<\delta\sinh Y`$ gives negative transfer there, and positive transfer on the opposite side. A zero at the centre does not exclude redistribution. All these statements are about signed readings, not a particular conserved species.

**Boundary.** The transformation of a probe requires a separate calculation.

Further arguments with their own hypotheses · [330](#p330) · [349](#p349) · [350](#p350)

<a id="s10.3"></a>
## 10.3 · What follows a moving region?

**Identity** · differentiable critical family at fixed constraints.

Previous steps [1.4](#s1.4). Common results B.

Let $`F(v)`$ be the extremal value of $`W-vP`$ on a differentiable branch with exterior, action and constraints fixed. If the branch is critical with respect to the varied field, differentiating gives $`F'=-P`$. Consequently $`W'=vP'`$ and at zero $`W''=P'(0)`$ provided the derivatives exist. For a scalar component $`P(0)`$ need not vanish by this algebra. A constant offset drops out of the derivative. Matching values of $`W`$ and $`P`$ at a point does not fix a tangent slope.

For example two smooth curves $`F_i=F_0-P_0v-M_iv^2/2`$ obey the same identities with different slopes. They give a counterexample to inference from the identities alone. Existence of two solution branches in an actual variational class needs its own construction. Subtraction depending on the velocity adds further derivative terms. Study 320 specifies which quantity is kept fixed.

**Boundary.** A differentiable family must be proved or supplied.

Further arguments with their own hypotheses · [317](#p317) · [320](#p320)

<a id="s10.4"></a>
## 10.4 · Can two windows disagree?

**Counterexample** · smooth compact disturbances of a constant exterior in three dimensions.

Previous steps [0.2](#s0.2). Common results B, C.

Choose disjoint smooth nonnegative bumps $`f,g`$ of integral one supported respectively in an inner ball and its surrounding shell. For the signed density $`q=f-2g`$, the readings are $`+1`$ and $`-1`$. This can even be realized on a quiet initial slice. Put $`N=e_1,\Pi=q e_2`$ so $`q_3=q`$, $`e=\sqrt{1+q^2}-1`$ and $`D=1/(1+q^2)`$. No index is involved.

For bounded amplitudes spread $`g`$ to a much larger shell by $`g_L(x)=L^{-3}g(x/L)`$. The shell reading remains $`-2`$ while its work is at most $`2L^{-3}\int g^2`$. Both apertures can register essentially the same work with opposite charge. This is a sequence of initial states. Study 351 establishes a stronger phenomenon within its evolving, subtracted setting.

**Boundary.** Signed aperture agreement is independent of work coverage.

Further arguments with their own hypotheses · [351](#p351)

<a id="s10.5"></a>
## 10.5 · How is a result recorded?

**Construction** · smooth compact disturbances of a constant exterior in three dimensions.

Previous steps [10.4](#s10.4). Common results C.

Record geometry, input, units, conserved totals, observation region, uncertainty and first failure. As a worked record for the preceding construction take $`f`$ supported in a unit ball and $`g`$ at radii two to three. At $`t=0`$ use radii $`1`$ and $`3L`$, $`L>1`$. The vector charge equals $`-e_3`$ after integration. The momentum vanishes since the map is constant. The exact work difference is nonnegative and bounded by $`2L^{-3}\|g\|_2^2`$. The support restriction is checked before integration. No late-time ownership or restoration is certified by this record.

For discrete data repeat with several radii, spatial and temporal refinements and an enlarged domain. Stop at lost determinant margin, loss of a required cap, first boundary contamination or failure of the stated error budget. Report that time even when later frames appear regular.

**Boundary.** A slice does not certify later ownership.

<a id="s10.6"></a>
## 10.6 · How far can a majority move?

**Reduction** · quiet exterior, finite energy, strict work majority and positive area on every slice.

Previous steps [0.4](#s0.4). Common results D, F.

A different test is possible for positive work and unsigned area on an entire interval. The local algebra bounds the joint magnitude of flux and area by the energy density. A strict majority prevents two disjoint tracking balls from being assigned to the same history at the same time. The strip argument below combines the two facts. For a lower area fraction $`b/E=3/5`$ the asymptotic speed bound becomes $`4/5`$, with an additive allowance $`6R`$ in displacement. The bound tends to the causal speed when $`b\downarrow0`$.

At exactly half work the disjointness contradiction fails. If area is known only at the two endpoints, time integration of the strip estimate is unsupported. Thus an observed slowdown cannot be inverted to infer permanent positive area. The theorem constrains a history satisfying its premises and leaves existence of that history open.

### Supporting argument F · Continuation without tracking individual labels

Consider the quiet, open three-dimensional case with finite conserved work $`E>0`$. In singular axes from D write $`\Pi=(p_1,p_2)`$, $`d=a_1^2-a_2^2`$. B implies
```math
 (1+e)^2=1+C+B^2+|\Pi|^2+|S|^2,\quad
 (2+C+|\Pi|^2)^2-4(1+e)^2=(d-|\Pi|^2)^2+4dp_2^2 .
```
Thus $`e\ge0`$ and $`e^2-|S|^2\ge B^2`$. Suppose on **every** slice there is a ball of radius $`R`$ centred at $`p(t)`$ containing at least $`m>E/2`$ work and at least $`b>0`$ integrated $`B`$. The balance in C with $`|S|\le e`$ transports at least the original work into a ball expanding at speed one. Any two chosen centres at $`s<t`$ satisfy $`|p(t)-p(s)|\le t-s+2R`$, since otherwise the work of disjoint regions would exceed $`E`$.

Let $`n`$ point along the endpoint displacement, $`h(u)=n\cdot p(u)-u`$, $`\ell=n\cdot x-u`$. The first bound on both subintervals places every intermediate ball in $`h(t)-3R\le\ell\le h(s)+3R`$. Across each plane $`\ell=\lambda`$ the loss of work from $`\ell>\lambda`$ is the integral of $`e-n\cdot S`$. Integrate over the strip and time. The total is at most $`E[h(s)-h(t)+6R]`$. The same identity follows by smoothing a bounded ramp in $`\ell`$, so separate plane traces are unnecessary. On any such ball with work $`m'`$ the triangle inequality applied to $`(|S|,B)`$ gives
```math
 \int(e-n\cdot S)\ge m'-\sqrt{m'^2-b^2}\ge E-\sqrt{E^2-b^2}.
```
Combining the two bounds yields
```math
 |p(t)-p(s)|\le\sqrt{1-(b/E)^2}(t-s)+6R .
```
This bound needs the two input inequalities at all times. It constructs no initial data that sustain them. A few matching frames cannot certify this hypothesis.

**Boundary.** The theorem needs two inequalities throughout the interval.

Further arguments with their own hypotheses · [531](#p531) · [533](#p533) · [548](#p548)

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

<a id="s6.3"></a>
## 6.3 · Can a ring appear and disappear?

**Identity** · specified regular locus and rank.

Previous steps [5.1](#s5.1). Common results B.

Follow a regular colour on a smooth space-time slab. If every spatial differential over that colour has rank two and the preimage stays in a compact interior, the normal velocity in 5.1 lifts time translation to a smooth vector field on the preimage. Its finite-time flow gives diffeomorphic fibres. A change of component count therefore requires failure of spatial regularity or a boundary event. It does not require $`D=0`$. For example the local chart $`(x^2+y^2-t,z)`$ has circles after $`t=0`$ and none before. Choosing small chart velocities keeps a positive determinant near the event. This is a kinematic illustration. Study 314 supplies a dynamical test.

**Boundary.** Local topology change need not cross a singularity of the evolution.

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

<a id="s10.7"></a>
## 10.7 · How can the ring comparison be falsified?

Prior steps · [6.6](#s6.6) · [9.6](#s9.6)

Run [survey.py](../survey.py) on [the selected records](../observations.json). Fit a straight line with intercept from 7.2 through 36. The base slopes are 0.753509 for the oriented line and 0.754059 for the intensity centre. The finer report gives 0.751211 and 0.754027. The relative changes differ by a factor of about 73 in absolute value. The terminal radius measured by pierced faces changes by 0.325 percent under joint space and time refinement and by 3.881 percent when the transverse box is enlarged. The initial truncation also changes in the latter test.

At 67.5 a disturbed run and its control each record one loop. Their radii differ by +7.1 percent and widths by −15.8 percent. In another experiment the final integral near two coexists with growing centre separation. Neither count fixes a shape or proves binding. An unmatched sweep cannot test uniqueness at fixed momentum. For actual selection repeat disturbances of both signs at matched momentum after outgoing radiation clears the window.

**Limit.** The samples support a finite episode. A raw field replay and a lifetime bound require more data.

Further arguments with their own hypotheses · [567](#p567) · [570](#p570) · [577](#p577)

<a id="s9.7"></a>
## 9.7 · Which differences survive a common reading?

Prior steps · [9.6](#s9.6) · [1.4](#s1.4)

Fix the exterior, the initial slice, the coordinates of the target and the incoming test. The Cauchy state is the pair $`(N,\Pi)`$. A list of integrals $`m`$ would be sufficient for the next measurement $`Y`$ if $`m(f)=m(g)`$ always implied $`Y(f)=Y(g)`$. This is a quantifiable requirement on the chosen class. A single pair of histories disproves it.

In 580 the pre-contact stress tensors agree pointwise, along with work, momentum and vector internal moment. The difference is read in the front and rear of a later probe. For a current with density q and flux j, integrate over two adjacent cells. An internal face contributes the same integral with opposite signs. The sum erases it. A weighted difference with weights +1 and −1 counts it twice. Account for the exterior faces as well. This explains how the observed distinction is compatible with a conserved total. Constructing the incoming data is an additional step in 580.

In a shared tangent frame write each nonzero outgoing component as $`z_i=r_i e^{i\theta_i}`$. Under a common rotation the complex products $`\bar z_i z_j`$ are unchanged. Knowledge of all $`r_i`$ and the products on a spanning tree reconstructs each phase difference by multiplying normalized edge products along a path. A single missing connection leaves an independent rotation of a component. An isolated zero has no phase. Intensities alone lose this test. The separated windows in 595 realize the ambiguity at the level of outgoing data. The slower mean term in 596 has different hypotheses.

A probe reading, the replenishment of an amplitude and the return of ordinary energy require three separate flux balances. In 583 even the same influx can accompany correction or doubling of a squared error.

**Limit.** An observable internal orientation need not stay in a compact region once the probe leaves.

<a id="s0.6"></a>
## 0.6 · Which work pays for a return?

Prior steps · [0.2](#s0.2)

Write $`c=\sqrt{1-a^2}`$ with $`0<a<1`$, $`G=d_x N`$, $`K=e_3\times N`$ and $`H^2=\det(I+GG^t)+|\Pi|^2+|G^t\Pi|^2`$ using two tangent coordinates. Then $`w=H-aK\cdot\Pi-c`$. Drop the nonnegative spatial terms and minimize over tangent momentum. The minimizer of the remaining expression is $`\Pi=aK/\sqrt{1-a^2|K|^2}`$. Consequently
```math
w\ge\sqrt{c^2+a^2 N_3^2}-c\ge(1-c)N_3^2 .
```
The second inequality is the chord bound for a concave function of $`N_3^2`$. A region B with root mean square height A needs $`W_B\ge(1-c)|B|A^2`$. At rate 0.6 and A=0.8 this requires 0.128 per unit volume. For a moving boundary add the transported density times its normal speed to the negative outward work flux. Use the flux of H minus a times the axial flux. As $`a\to0`$ this particular estimate loses its content.

**Limit.** A central peak cannot substitute for an integral over the original region.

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

Further arguments with their own hypotheses · [594](#p594) · [599](#p599)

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

Further arguments with their own hypotheses · [597](#p597) · [600](#p600)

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

<a id="s1.2"></a>
## 1.2 · What does a change of frame preserve?

**Construction** · translation invariance in two directions and work per area · great-circle restriction.

Previous steps [1.1](#s1.1). Common results B, C.

On a great circle of phase $`\phi`$ the equation becomes $`\partial_t(\phi_t/\sqrt D)=\partial_z(\phi_z/\sqrt D)`$, $`D=1+\phi_z^2-\phi_t^2`$. Choose $`\phi=t-\int_0^z w(u)\,du`$ with $`w>0`$ smooth and equal to $`k\in(0,1)`$ off a compact interval. Then $`D=w^2`$, the temporal term is stationary and the spatial quotient is identically $`-1`$. Thus an arbitrary such modulation persists in these coordinates. If one also wants equal phases on both sides, impose $`\int(w-k)\,dz=0`$ modulo $`2\pi`$.

For constant $`w=k`$, the longitudinal line element is $`-2k\,dt\,dz+(1+k^2)dz^2`$. Its speeds are $`0`$ and $`2k/(1+k^2)`$. The coordinate $`t'=(t-kz)/\sqrt{1-k^2}`$ gives a uniform rate $`\sqrt{1-k^2}`$ in the boosted frame. A stationary pattern here extends over the entire transverse plane. Its excess per area is not a localized three-dimensional rest energy.

**Boundary.** Only a per-area disturbance on an assigned exterior.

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

<a id="s1.6"></a>
## 1.6 · Which field has its own initial data?

Prior steps · [0.3](#s0.3) · [1.3](#s1.3) · [1.4](#s1.4)

Start with a smooth map N and tangent momentum Π. On the regular branch the inverse gives the velocity. The induced metric and the oriented area $`F_{\mu\nu}=N\cdot(N_\mu\times N_\nu)`$ can then be read without prescribing another initial value. In a tangent frame write $`dN=e_1 u+e_2 v`$ with the orientation chosen consistently. Thus $`F=u\wedge v`$, $`F\wedge F=0`$ and $`dF=0`$ by pullback. With temporal components U and cyclic spatial components B this gives $`U\cdot B=0`$.

Averages of products need not be products of averages. For example, averaging the simple forms $`dt\wedge dx`$ and $`dy\wedge dz`$ gives a form whose square is nonzero. This is an algebraic example. Realization by a smooth map in a fixed window and the compactness result for a limiting spacetime measurement are separate assertions in 608.

Keep the centre convention fixed. For W=E−aQ the unnormalized first moment is $`M_W=M_E-aM_Q`$. When the denominators are nonzero, $`X_W-X_E=a(QX_E-M_Q)/W`$. Redistribution of the axial density can move the two readings in opposite directions. A single projected centre cannot define the motion of the entire map.

**Limit.** Coarse data can lose local constraints. A family of six independent readings does not establish six independent local variables.

<a id="s10.10"></a>
## 10.10 · Does an exterior signal record internal order?

Prior steps · [9.3](#s9.3) · [9.6](#s9.6) · [1.6](#s1.6)

In the radial test begin with matching exterior data. Use the same incoming direction at relative angle β and compare two signs of internal motion. Read the selected component after both direct passages and before a reflected contribution can arrive. For common amplitude h the difference has leading term $`h^3\sin(2\beta)\mathcal K`$ with remainder $`O(h^5)`$. Reversing β changes the leading sign. Halving h divides the leading difference by eight at a nonzero reading. A cancellation at one position is compatible with a nontrivial source. Moving the probe and comparing a family of readings is stronger.

In the ordered-path test transport tangent axes along the first four paths. Opposite orders generate opposite signed areas in the developed plane. A separate path crosses all four and then the distant receiver. For the selected shapes the leading signed curvatures at that receiver are $`\mp4\pi^3\delta^3+O(\delta^4)`$. Taking half their difference and dividing by the signed leading term gives a unit limit with an order-δ correction. Removing the first paths and retracing the crossing path are distinct controls. Reuse of the crossing path is possible in the construction, while the receiver does not transfer the imprint by a complete crossing of its two halves.

**Limit.** The radial and ordered-path preparations are distinct. Neither result proves that every receiver can regenerate the recorded signal.

Further arguments with their own hypotheses · [610](#p610) · [611](#p611)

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

Further arguments with their own hypotheses · [620](#p620) · [621](#p621)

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

Further arguments with their own hypotheses · [622](#p622)

<a id="s10.13"></a>
## 10.13 · How long must the boundary be observed?

**Theorem** · specified uniform great-circle reference with absolute rate below one.

Previous step [10.11](#s10.11). Common results B, C.

Fix a ball of radius L and the rate $`0\le a<1`$. A measurement consists of N and **all** its first derivatives on the entire lateral wall. Put $`b=\sqrt{1-a^2}`$. Every duration $`T>2L/b`$ admits a sufficiently small neighbourhood in the twice continuously differentiable norm on this cylinder where the record stably determines the interior history. The size of that neighbourhood can shrink as T approaches the threshold.

To test sharpness, replace the local reference at the middle time by a slightly faster rotation. Its cone is narrower. A small smooth perturbation supported near the centre now misses the wall in both time directions, even at equality for the original rate. The obstruction is uniform over neighbourhoods. It does not imply failure for every individual reference trajectory.

**Limit.** The theorem concerns a fixed sphere and a full trace. Integrated fluxes alone and a moving sphere require separate tests.

[Reproduction](../feedback/README.md) · [Study 623](#p623)

<a id="s10.14"></a>
## 10.14 · Which part of an observed return survives the resolution test?

**Numerical** · sampled periodic cube with declared preparation and observation interval.

Previous step [10.13](#s10.13). Common results B, C.

On an axisymmetric reference of rate 0.25, start from a smooth map with positive lower bound on squared equatorial projection. Follow the moving meridional disk of radius 4.1 centred at cylindrical radius 6.5 and height 0.75t − 1.3. Over times 18 to 54 the computed boundary winding stays one under the recorded interpolation bounds. The original cap tests 0.77 and 0.95 fail. The stated bound 0.99 was chosen **after** inspection. Read mechanical integrals in a separate smooth moving weight with plateau radius 14 and taper length 3. At both spacings the mean internal action rate is positive, work decreases and the local excess changes sign. These are simultaneous observations on each trajectory.

In another experiment subtract the independent travelling background and free pulse before reading the even part in amplitude. On all five records containing the linked configuration the interval ending at 6.72 first exceeds the angle gate. The apparent late transfer between 19 and 24 is therefore excluded. Small errors in total work did not detect the resolution failure.

**Limit.** The disk is a symmetry reduction. Its winding is distinct from a three-dimensional linking number. A finite internal rate does not give a discrete action unit.

[Reproduction](../feedback/README.md)

<a id="s10.15"></a>
## 10.15 · Can a layer recover the interior path in one period?

**Conditional** · open smooth solutions observed on a bounded cylinder.

Previous step [10.13](#s10.13). Common results B, C.

Record N and all spatial and temporal first derivatives on the entire sphere. Require both competing continuations to return in N and Π throughout the ball. Test one continuation using the induced metric g and a smooth time-periodic weight φ. With $`X=\nabla_g\phi`$, $`H=\nabla_g^2\phi`$ and a positive constant c require
```math
H-cg>0,\qquad H(X,X)+c g(X,X)>0 .
```
The first inequality is positive definiteness on all real vectors. These hypotheses allow uniqueness on the time cylinder even when the observation is shorter than a diameter crossing.

**Limit.** The weight is a condition on an interior solution. A repeated trace supplies neither existence nor a full interior return.

[Reproduction](../limits/README.md) · [Study 628](#p628)

<a id="s10.16"></a>
## 10.16 · Which centre does a conserved impulse move?

**Conditional** · open three-space with a constant exterior.

Previous step [10.15](#s10.15). Common results B, C.

Define $`K=\int x E\,d^3x-tP`$ for the excess energy density E and total momentum P. Integrate the divergence law once with weight x. With integrable moments and vanishing boundary terms the resulting position is $`(K+tP)/\int E`$. A finite moving aperture contributes a surface term. A position obtained by matching the map has a different differential. At rest on a fixed template its best translation satisfies $`I\,\delta\dot Y=\delta P`$ in the normal graph metric.

**Limit.** These are short-time responses. The template is part of the measurement. Long-time motion requires another test.

[Reproduction](../limits/README.md) · [Study 633](#p633)

<a id="s10.17"></a>
## 10.17 · When does a long time average resolve the response?

**Conditional** · uniform rotation at both longitudinal ends.

Previous step [10.16](#s10.16). Common results B, C.

Separate a drift from a bounded periodic displacement. For each fixed launch the endpoint displacement divided by duration vanishes. Varying the launch before taking the long-time limit differentiates the internal phase as well. If a relative position is $`f(\omega(u)t,u)`$ with launch parameter u, its derivative divided by t contains $`\omega'(u)f_1(\omega t,u)`$. This term can oscillate without decay. Comparing equal laboratory durations can therefore hide agreement on matched events.

**Limit.** The extended example has finite excess per transverse area. The three-dimensional construction realizes predetermined finite intervals with increasing support.

[Reproduction](../limits/README.md) · [Study 634](#p634)

<a id="s10.18"></a>
## 10.18 · Can the mean period conceal a nonlinear departure?

**Conditional** · uniform rotation at both longitudinal ends.

Previous step [10.17](#s10.17). Common results B, C.

In $`X=ax/b`$, $`T=at`$ use the standing profile with shape parameter $`0<k<1`$ and recurrence interval $`2\pi/\sqrt{1-k^2}`$ in T. Add a long transverse variation of wave number q. Its growing branch has laboratory exponent $`kb\lvert q\rvert+o(\lvert q\rvert)`$. Starting earlier on the same nonlinear history gives arbitrarily small initial deviations with a fixed later departure in the same windows. This is an existence result for particular perturbations.

**Limit.** Saturation, recovery, generic instability of compact three-dimensional carriers and the fate of a moving pair remain open.

[Reproduction](../limits/README.md) · [Study 637](#p637)

<a id="s10.19"></a>
## 10.19 · Can a layer of different clocks repair the planar repeat?

**Conditional** · uniform rotation at both longitudinal ends.

Previous step [10.18](#s10.18). Common results B, C.

Allow both arguments of the exact repeating section to be affine in the longitudinal coordinate and time, with coefficients and shape varying smoothly across one or two entire transverse directions. Require positive localization rate, nonzero internal rate and the same rotating far reference. Compare the two longitudinal ends independently. The absent constant harmonic obstructs centre motion in this family. The second tail order fixes both the magnitude and the sign of the clock rate. A test solely in the tail still allows an apparent phase tilt.

**Limit.** The obstruction concerns this section ansatz. More general varying profiles and finite transverse boundaries remain open.

[Reproduction](../limits/README.md) · [Study 638](#p638)

<a id="s10.20"></a>
## 10.20 · How much time can fixed work buy inside a ball?

**Conditional** · open three-space with a constant exterior.

Previous step [10.19](#s10.19). Common results B, C.

Let W be finite total excess over the constant reference and $`W_R(t)`$ its part inside a fixed ball. In the equatorial reduction impose $`\lvert\sqrt D-1\rvert/(\sqrt D+1)\le R/[16(R+r)]`$ along the observed history, with distance r from the centre. The weighted space-time balance yields
```math
\int_0^T W_R(t)\,dt\le144RW,\qquad T\le144RW/m
```
whenever the time mean in the ball is at least m greater than zero. Repeated entries count against the same budget.

**Limit.** The hypothesis controls the actual history. This does not exclude strong configurations outside the inequalities or impose the same bound on a rotating exterior.

[Reproduction](../limits/README.md) · [Study 640](#p640)

<a id="s10.21"></a>
## 10.21 · Does a rotating exterior change the cost of residence?

**Conditional** · specified uniform great-circle reference with absolute rate below one.

Previous step [10.20](#s10.20). Common results B, C.

Fix $`0<a<1`$, $`b=\sqrt{1-a^2}`$ and subtract $`aq_3+b`$ from the Hamiltonian density. The tangent estimates have scales $`R/b`$ for longitude and $`R/b+aR^2/b^2`$ for latitude. For the nonlinear wide family take a smooth localized latitude profile of width R and amplitude of order $`R^{-3/2}`$. Adjust its normalization to hold W fixed. The resulting longitudinal response must be evolved as well. For large R there are histories with positive relative occupancy on a time scale proportional to $`R^2`$.

**Limit.** The limit changes both the initial data and the observation radius. Persistent work for arbitrarily long times at one fixed radius is a separate problem.

[Reproduction](../limits/README.md) · [Study 641](#p641)

<a id="s10.22"></a>
## 10.22 · Can a section cover both poles with zero rim winding?

**Conditional** · specified uniform great-circle reference with absolute rate below one.

Previous step [10.21](#s10.21). Common results B, C.

Take initially constant N with velocity $`a(0,\cos f,\sin f)`$ for a smooth compactly supported direction change f. Choose the finite observation period before choosing the preparation width. On an oriented disk put $`Z=N_1+iN_2`$. Keep Z nonzero on the rim at the observation. The signed degrees at the two poles use the oriented sphere. Excision gives
```math
m=d_+-d_-,\qquad \int N^*\Omega=2\pi(d_++d_-)-\oint N_3\,d\arg Z .
```
The constructed sequence passes from zero through equal negative degrees, zero, equal positive degrees and back to zero. At a rim passage the corresponding degree need not exist. A complementary region compensates the disk.

**Limit.** These are section degrees. They determine neither three-dimensional linking nor a persistent separated pair. A prescribed preparation does not select a universal unit of work.

[Reproduction](../limits/README.md) · [Study 642](#p642)

<a id="s10.23"></a>
## 10.23 · Can all initial lines disappear while the two degrees stay fixed?

**Conditional** · open smooth solutions observed on a bounded cylinder.

Previous step [10.22](#s10.22). Common results B, C.

On each normal disk of a closed tube count both polar values. If the lateral boundary avoids them for the whole interval, each degree is constant in disk angle and time. A nonzero degree for a regular value forces a curve with nonzero longitudinal winding. For a regular space-time inverse image, a component with nonzero net winding joins the two time slices. Test next whether any path on it has nondecreasing time. That extra requirement distinguishes the survival of a branch from the survival of its oriented count.

**Limit.** A fold can preserve both degrees while reversing temporal order. An observed level can also move outside the signal cone.

[Reproduction](../circulation/README.md) · [Study 644](#p644)

<a id="details"></a>
## Selected studies

These are excerpts from the local treatments. For the notation preceding an excerpt, follow its source link. Numbers refer to the study sequence. Omitted material remains omitted. Where the argument depends on a missing table or a separate calculation the excerpt cannot certify that step.

<a id="p326"></a>
[Source 326](../studies/LXXXVII.md#p326) · [Contents](#main)

## 2. Finite-Window Wave-Residence Costs, Two-Window Overlap Bounds, and Exact Nonlinear Work Embedding (Package 326)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Finite-Window Free-Wave Imitation Cost, Positive Filter-Measure Bound, Causal Front Separation, and Far-Data Indistinguishability):**
*Work over the uniform equatorial rotor ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$) in the unmodified $`\mathcal{L}_0`$ model.*

1. *(Sharp finite-time imitation cost and dispersing counterexample.) Let $`y`$ solve the linearized rotor equation $`(\partial_t^2 - s^2\Delta + \mu^2)y = 0`$ ($`\mu \in \{0, a\}`$, $`c_0 = s^{-3}`$, $`c_a = s^{-1}`$) with finite work $`E_\mu = \int e_\mu\,d^3x`$. Suppose that inside the open subsonic moving cylinder $`r^2 + (z - vt)^2 < R^2`$, $`\lvert t\rvert < \tau`$ ($`\lvert v\rvert < s`$), a single nonzero azimuthal component $`y_m`$ ($`m \neq 0`$) coincides identically with a rotating helical profile $`y_m = e^{im\varphi - ibt}Y(r, z - vt)`$ ($`b = m\omega \neq 0`$). Introducing the acoustic Lorentz transform $`\gamma = (1 - v^2/s^2)^{-1/2}`$, $`z' = \gamma(z - vt)`$, $`t' = \gamma(t - vz/s^2)`$, $`\nu = \gamma b`$, $`\nu_0 = \mu/\gamma = \mu\sqrt{1 - v^2/s^2}`$, the wave equation is invariant, total works satisfy $`E'/A \le E \le A E'`$ with $`A = \gamma(1 + \lvert v\rvert/s)`$ (by integrating the conserved energy-momentum density on the tilted plane and applying $`\lvert P_z\rvert \le E/s`$), and the observed cylinder contains $`\varrho = \lvert x'\rvert < R`$, $`\lvert t'\rvert < T_- = \tau/\gamma - \lvert v\rvert R/s^2`$ (whenever $`T_- > 0`$) and is contained in $`\varrho < \gamma R`$, $`\lvert t'\rvert < T_+ = \tau/\gamma + \lvert v\rvert\gamma R/s^2`$. Expanding in normalized spherical harmonics $`\mathcal{Y}_{\ell m}`$ ($`\ell \ge \lvert m\rvert`$) and setting $`w = \varrho(\partial_{t'} + i\nu)u_\ell`$, the radial hyperbolic equation*

```math
\partial_\varrho^2 w - s^{-2}\partial_{t'}^2 w = \left(\frac{\mu^2}{s^2} + \frac{\ell(\ell + 1)}{\varrho^2}\right)w
```

   *has bounded potential on $`\varrho \ge R/2`$ and zero Cauchy data on $`\varrho = R/2`$, $`\lvert t'\rvert < T_-`$. Integrating the positive energy $`\lvert w_\varrho\rvert^2 + s^{-2}\lvert w_{t'}\rvert^2 + \lvert w\rvert^2`$ on the shrinking interval $`(\varrho - R/2)/s`$ propagates $`w = 0`$ without assuming analyticity all the way to $`B_- = R/2 + s T_-`$ at $`t' = 0`$, forcing $`u_\ell = e^{-i\nu t'}h_\ell(\varrho)`$ where $`h_\ell`$ solves the regular spherical Bessel/modified-Bessel ODE $`h_\ell'' + 2 h_\ell'/\varrho + [(\nu^2 - \mu^2)/s^2 - \ell(\ell+1)/\varrho^2]h_\ell = 0`$. Consequently,*

```math
E \ge \frac{c_\mu}{2A}\sum_\ell\int_0^{B_-}\!\left[(\nu^2 + \mu^2)\lvert h_\ell\rvert^2 + s^2\lvert h_\ell'\rvert^2 + \frac{s^2\ell(\ell+1)}{\varrho^2}\lvert h_\ell\rvert^2\right]\varrho^2\,d\varrho,
```

   *and for any fixed nonzero regular degree $`\ell`$ at fixed inner normalization, the optimal free-wave imitation cost scales sharply as $`\tau \to \infty`$ according to*

```math
\inf E(\tau) \asymp \begin{cases} \exp\bigl(2\tau\sqrt{\nu_0^2 - b^2}\bigr), & 0 < \lvert b\rvert < \nu_0,\\ \tau^{2\ell+3}, & \lvert b\rvert = \nu_0 > 0,\\ \tau, & \lvert b\rvert > \nu_0, \end{cases}
```

   *(in particular $`\tau^5`$ at threshold for $`\ell = 1`$, where $`h_1(\varrho) = \varrho`$ yields exact radial integral $`s^2 R^3 + \frac{2}{5}\nu^2 R^5`$). Smoothly truncating the exact radial mode on a fixed-width collar outside $`B_+ = \gamma R + s T_+`$ produces compactly supported finite-energy free initial data matching the helical target identically throughout the observed cylinder (attaining all three scaling orders) while dispersing to zero in any fixed co-moving ball as $`t' \to \infty`$, proving that a single exact finite-window return cannot certify a bound carrier without a global budget bound.*

2. *(Positive-measure robust filter criterion and nonlinear latitude-source bound.) Write the free energy state as $`X = \sqrt{c_\mu/2}(y_t, s\nabla y, \mu y)`$ ($`\lVert X\rVert_2^2 = E`$), $`X_v(t, x) = X(t, x + v t e_z)`$, and fix $`0 \le c \le b < \nu_0`$ with $`h = \nu_0 - c > 0`$. The positive measure on $`[-\tau, \tau]`$*

```math
dM_h(t) = \frac{\delta_{ -\tau } + \delta_\tau}{2} + \frac{\tau h\,I_1\bigl(h\sqrt{\tau^2 - t^2}\bigr)}{2\sqrt{\tau^2 - t^2}}\,dt, \qquad \int_{ -\tau }^\tau e^{-i\lambda t}\,dM_h(t) = \cos\bigl(\tau\sqrt{\lambda^2 - h^2}\bigr),
```

   *(with $`\cos(i x) = \cosh x`$ for $`\lvert\lambda\rvert < h`$, total mass $`B = \cosh(h\tau)`$, and exact variance $`\int t^2\,dM_h/B = \tau\tanh(h\tau)/h`$) satisfies $`\lvert\widehat{M}_h(\lambda_\pm)\rvert \le 1`$ on both free frequency branches $`\lambda_\pm = \pm\sqrt{\mu^2 + s^2\lvert k\rvert^2} - v k_z`$ (which obey $`\lvert\lambda_\pm\rvert \ge \nu_0`$ and are orthogonal in the complexified Euclidean inner product of $`X`$). Hence for every spatial mask $`0 \le \chi \le 1`$ and azimuthal projection $`P_m`$, $`F_c = \sqrt{\chi} P_m \int e^{ict} X_v(t)\,dM_h(t)`$ obeys $`\lVert F_c\rVert_2 \le \sqrt{E}`$ for **every** free solution of any shape. Whenever $`\sqrt{\chi} P_m X_v(t) = e^{-ibt} X_0 + \delta X(t)`$ with $`\lVert\delta X(t)\rVert_2 \le \varepsilon\lVert X_0\rVert_2`$ (or weighted average error $`\le \varepsilon`$),*

```math
\frac{E}{\lVert X_0\rVert_2^2} \ge \left(\cosh\!\left[\tau\sqrt{(\nu_0 - b)(\nu_0 + b - 2c)}\right] - \varepsilon\cosh\bigl[(\nu_0 - c)\tau\bigr]\right)_+^2,
```

   *yielding at $`c = b`$ ($`0 \le \varepsilon < 1`$) the hard duration ceiling $`2\tau \le \frac{2}{\nu_0 - b}\mathrm{arcosh}(\sqrt{K}/(1 - \varepsilon))`$ for any normalized budget cap $`K`$. For the full nonlinear latitude $`y = N_3`$ with free-operator residual $`S = (\partial_t^2 - s^2\Delta + a^2)y`$ and any global linear extension energy $`E_{\mathrm{ext}}`$ of the mid-slice data from $`B(0, R + (s + \lvert v\rvert)\tau)`$, Duhamel's formula and finite speed $`s`$ of the linear comparison operator yield*

```math
\bigl(\lVert F_c\rVert_2 - \sqrt{E_{\mathrm{ext}}}\bigr)_+ \le \sqrt{\frac{c_a}{2}}\int_{ -\tau }^\tau M_h\bigl\{t : t\lambda \ge 0,\ \lvert t\rvert \ge \lvert\lambda\rvert\bigr\}\,\lVert S(\lambda)\rVert_{L^2(D_*(\lambda))}\,d\lambda,
```

   *where $`D_*(\lambda) = \bigcup_{t\lambda \ge 0,\ \lvert\lambda\rvert \le \lvert t\rvert \le \tau}\{\lvert x - vt e_z\rvert < R + s\lvert t - \lambda\rvert\}`$, without assuming nonlinear propagation speed $`\le s`$ (note also that discrete-time quadrature introduces aliasing errors unless $`\sup\lVert\partial_t(e^{ict}\sqrt{\chi} P_m X_v)\rVert`$ is bounded between frames).*

3. *(Causal massless front separation and full $`\mathcal{L}_0`$ far-data indistinguishability.) On the exterior algebra of $`\mathbb{R}^3`$, constant symmetric matrices $`A_i = e_i\wedge + \iota_{e_i}`$ satisfy $`A_i A_j + A_j A_i = 2\delta_{ij}`$, so $`\mathcal{A} = \sum_i A_i\partial_i`$ satisfies $`\mathcal{A}^2 = \Delta`$ and $`X_t = s\mathcal{A}X`$ is exact on the massless phase state $`X = \sqrt{c_0/2}(y_t, s\nabla y)`$. Its unitary propagator $`U(t) = \exp(ts\mathcal{A}) = \partial_t G + s\mathcal{A}G`$ is supported strictly on the sphere $`\lvert x\rvert = s\lvert t\rvert`$ ($`t \neq 0`$). Thus whenever moving balls $`B_j = \{\lvert x - X_j\rvert < R_j\}`$ at times $`t_j`$ satisfy $`s\lvert t_j - t_i\rvert > \lvert X_j - X_i\rvert + R_i + R_j`$ for all $`i \neq j`$, the orthogonal projectors $`U(-t_j)\mathbf{1}_{B_j} U(t_j)`$ have pairwise orthogonal ranges, proving*

```math
\sum_j\int_{B_j} e_0(t_j)\,d^3x \le E_0, \qquad \int_{\mathbb{R}} dt\int_{\lvert x - vt e_z\rvert < R} e_0\,d^3x \le \frac{2R}{s - \lvert v\rvert}E_0,
```

   *together with the two-ball nonlinear phase-source bound $`(\sqrt{E_2} - \sqrt{E_{\mathrm{ext},1} - E_1})_+ \le \sqrt{c_0/2}\int_{t_1}^{t_2}\lVert S_0(t)\rVert_{L^2(\lvert x - X_2\rvert < R_2 + s(t_2 - t))}\,dt`$ ($`S_0 = (\partial_t^2 - s^2\Delta)y`$). Conversely, in full nonlinear $`\mathcal{L}_0`$, because $`g(V, V) = \eta(V, V) + \lvert\partial_V N\rvert^2`$, every causal vector of $`g`$ lies inside the unit Minkowski cone. Placing two identical small compact radial equatorial velocity perturbations on the initial slice at mirror points $`\pm d`$ outside all backward unit cones of the recording interval (at $`\lvert d\rvert = sT`$ in preparation 1, and beyond $`sT`$ plus support radius in preparation 2) yields smooth full $`\mathcal{L}_0`$ histories with identical recording-window fields, identical conserved budgets $`(E, Q, \mathbf{P}, \mathbf{M}, H_{\mathrm{Hopf}})`$, and identical first energy moments, yet strictly different late detector signals at $`t = T`$ — proving that late exterior feeding cannot be ruled out from an early finite-window record alone.*

**Theorem 2.2 (Two-Window Propagator Overlap, Half-Turn Parity Sharpening, and Exact 18-Component Nonlinear Work Embedding):**
*Under the setting of Theorem 2.1:*

1. *(Two-window angle bound and massive interior propagator.) For any normalized linear state ($`\lVert X\rVert_2 = 1`$), spatial masks $`0 \le M, N \le 1`$ at times $`0`$ and $`T > 0`$, and work fractions $`p = \langle X, M X\rangle > 0`$, $`q = \langle U(T)X, N U(T)X\rangle > 0`$, Cauchy–Schwarz on $`M X/\sqrt{p}`$ and $`U^* N U X/\sqrt{q}`$ yields*

```math
\sqrt{pq} - \sqrt{(1 - p)(1 - q)} \le \lVert\sqrt{N}\,U(T)\sqrt{M}\rVert
```

   *(with shell refinement $`\sum_{ij} C_{ij}\sqrt{p_i q_j/(pq)}`$ for $`M = \sum M_i`$, $`N = \sum N_j`$, and mandatory total energy $`E \ge (A + B - 2C\sqrt{AB})/(1 - C^2)`$ whenever $`C < \sqrt{\min(A, B)/\max(A, B)}`$). Adjoining a formal fourth unit vector $`e_4`$ and skew operator $`J`$ satisfying $`J^2 = -I`$, $`J A_i = -A_i J`$, and exact orientation $`J 1 = e_4`$, $`J e_4 = -1`$ embeds both linear polarizations ($`\mu \in \{0, a\}`$) isometrically as $`\sqrt{c_\mu/2}(y_t + s\,d_x y + \mu y\,e_4)`$ with skew-adjoint generator $`\mathcal{D} = s\sum_i A_i\partial_i + \mu J`$ obeying $`\mathcal{D}^2 = s^2\Delta - \mu^2`$ and $`\partial_t X = \mathcal{D} X`$ on all 16 exterior-algebra components (whereas reversing $`J \mapsto -J`$ violates the massive equation on unit-amplitude plane waves by $`2\mu^2 \ge \mu^2`$). Whenever $`\lvert x - y\rvert < sT`$ throughout $`\mathrm{supp}\,M \times \mathrm{supp}\,N`$, the massless phase kernel vanishes identically while the interior massive kernel ($`w = \lvert x - y\rvert/(sT)`$, $`Y = w^2`$, $`u = aT\sqrt{1 - Y} \ge u_* > 1`$) is $`(\partial_T + \mathcal{D})G`$ with $`G = -\frac{a^2}{4\pi s^3}\frac{J_1(u)}{u}`$. By Sonin's monotone energy $`f'^2 + (1 - \frac{3}{4u^2})f^2 \le \frac{2}{\pi}`$ for $`f = \sqrt{u}\,J_1(u)`$ and $`\sqrt{u}\,J_2(u) = \frac{3f}{2u} - f'`$,*

```math
\lVert U(T, x - y)\rVert_{\mathrm{op}} \le F_*\left(\frac{a}{2\pi s^2 T}\right)^{3/2}(1 + \sqrt{Y})(1 - Y)^{-5/4}, \qquad F_* = \frac{1 + 3/(2u_*)}{\sqrt{1 - 3/(4u_*^2)}},
```

   *yielding a grid-free two-moment upper bound $`C`$ via third-derivative convexity ($`G''' \ge 0`$) for polynomial radial masks.*

2. *(Half-turn latitude parity sharpening.) If the massive latitude field is odd under spatial half-turn ($`y(r, \phi + \pi, z) = -y(r, \phi, z)`$ and likewise for $`y_t`$) in two coaxial, spherically radial masks $`M, N`$ (i.e., each mask depends solely on the Euclidean radius from its own center, with second radial moments $`r_2, l_2`$ relative to those centers), projecting onto physical degrees $`0 \oplus 1`$ splits the state into half-turn-odd components $`O = (y_t, s y_z, a y)`$ and half-turn-even components $`E = (s y_x, s y_y)`$. Defining normalized kernel amplitudes $`(f, g) = \sqrt{\pi u/2}\,(J_1(u), J_2(u))/F_*`$, replacing the $`OO`$ block by its azimuthal half-turn half-difference ($`c = x_\perp \cdot y_\perp`$, where spherical radiality gives $`\mathbb{E}[c^2] = \frac{2}{9}r_2 l_2`$ and exact spherical weights $`\frac{1}{5}, \frac{3}{4}, \frac{13}{25}`$) to obtain the odd-odd block bound $`C_O`$, integrating $`2g^2 = f^2 + g^2 - (fg)'_u`$ by parts in $`EE`$ to obtain the even-even bound $`C_E`$, and denoting the cross-block ($`OE`$/$`EO`$) bound by $`C_X`$ yields the tightened $`2 \times 2`$ symmetric block bound on the inner-product pairing of physical states in degrees $`0 \oplus 1`$ (not the full operator norm on auxiliary forms):*

```math
C_\pi = \frac{C_O + C_E + \sqrt{(C_O - C_E)^2 + 4 C_X^2}}{2},
```

   *which remains stable under foreign-parity energy fraction $`\le \delta`$ in each window via $`C_\pi + (C - C_\pi)\delta`$ whenever $`C_\pi < C`$ (with all massless phase energy conservatively absorbed into the permitted sector).*

3. *(Exact 18-component nonlinear work embedding and free-reference cone-defect bound.) On any smooth nonlinear $`\mathcal{L}_0`$ Cauchy slice in the rotor frame ($`n = R_3(-at)N`$, $`\pi = R_3(-at)\Pi`$, $`L = n \times \pi`$, $`q = L_3`$, $`S_i = -\pi \cdot \partial_i n`$, $`B_{ij} = n \cdot (\partial_i n \times \partial_j n)`$), the identity $`\rho^2 = 1 + \sum_i\lvert\partial_i n\rvert^2 + \sum_{i<j} B_{ij}^2 + \lvert\pi\rvert^2 + \lvert S\rvert^2`$ and strictly positive denominator $`d_{\mathrm{work}} = \sqrt{\rho + s + aq} > 0`$ (even when $`q < 0`$, since $`\rho \ge \lvert\pi\rvert`$) decompose the full nonlinear excess work density $`w = \rho - s - aq`$ globally without longitude charts or polar singularities into 18 real components:*

```math
X_0 = \frac{(s q - a,\ s\nabla n_2 - a S)}{d_{\mathrm{work}}}, \qquad X_a = \frac{(-L_2,\ \nabla n_3,\ -L_1)}{d_{\mathrm{work}}}, \qquad X_* = \frac{(\nabla n_1,\ a\nabla n_2 + s S,\ (B_{ij})_{i<j})}{d_{\mathrm{work}}},
```

```math
\lvert X_0\rvert^2 + \lvert X_a\rvert^2 + \lvert X_*\rvert^2 = w.
```

   *Near the uniform rotor ($`n = e_1 + (0, \theta, y) + O(2)`$), $`X_0`$ and $`X_a`$ coincide identically at first order with the linear massless and massive energy states, while $`X_* = O(2)`$. Embedding $`X_0, X_a`$ into the $`\mu = 0, a`$ Clifford slots and each of the 9 entries of $`X_*`$ into an auxiliary $`\mu = 0`$ scalar slot defines the free-reference residual $`\mathcal{R} = \partial_t X - \mathcal{D}X`$ (vanishing at first order near the rotor). For any smooth nonlinear history with initial work $`W = \int w(0) > 0`$, window fractions $`p = \int M w(0)/W`$, $`q_* = \int N w(T)/W`$, and valid two-frame overlap cap $`C < \sqrt{p}`$, Duhamel's formula and Cauchy–Schwarz yield the exact nonlinear cone-defect bound*

```math
\int_0^T\lVert\mathcal{R}(t)\rVert_{L^2(\mathcal{B}_t)}\,dt \ge \lVert\sqrt{N}[X(T) - U(T)X(0)]\rVert_2 \ge \sqrt{W}\left[\sqrt{q_*} - C\sqrt{p} - \sqrt{(1 - p)(1 - C^2)}\right]_+,
```

   *where $`\mathcal{B}_t = \{x : \mathrm{dist}(x, \mathrm{supp}\,N) \le s(T - t)\}`$, requiring no periodicity, no longitude lift, and no assumption that nonlinear speeds are bounded by $`s`$ (a strictly positive lower bound establishes nonzero non-free evolution inside the backward comparison cone, without by itself localizing where along $`[0, T]`$ the departure occurred or proving eternal persistence).*

### Tier II — Primary-JSON & Pure-Stdlib Verified Numerical Certificates (Package 326)

*Table 1. Package 326: Radial $`\ell = 1`$ free-wave imitation cost across sub-threshold ($`\mu = a = 0.25,\ \nu = \gamma b \approx 0.2407001623 < \mu`$), exact threshold ($`\mu = \nu = 0.25`$, $`R^5`$ scaling), above-threshold ($`\mu = 0.25,\ \nu = 0.34`$), and massless phase ($`\mu = 0,\ \nu = \gamma b`$) branches (`packet_326/raw/controls.json`, 20 rows; $`v = 0.322`$, $`b = 0.227`$, $`s = \sqrt{15}/4`$, max quadrature gap $`\le 7.276 \times 10^{-13}`$, max boundary-identity error $`\le 6.182 \times 10^{-13}`$, max threshold $`R^5`$ error $`\le 1.114 \times 10^{-15}`$).*

| Branch | $`\mu`$ | $`\nu`$ | $`R`$ | $`Q_{96}`$ | $`Q_{192}`$ | Boundary Identity | Rel. Quad. Gap | Rel. Bnd. Err |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Sub-threshold | `0.25` | `0.2407001623` | `20` | `112692.6851` | `112692.6851` | `112692.6851` | `5.708e-14` | `4.894e-14` |
| Sub-threshold | `0.25` | `0.2407001623` | `40` | `7492349.317` | `7492349.317` | `7492349.317` | `8.490e-14` | `7.210e-14` |
| Sub-threshold | `0.25` | `0.2407001623` | `80` | `3821325802` | `3821325802` | `3821325802` | `1.642e-13` | `1.380e-13` |
| Sub-threshold | `0.25` | `0.2407001623` | `160` | `3.449666429e+14` | `3.449666429e+14` | `3.449666429e+14` | `3.468e-13` | `2.971e-13` |
| Sub-threshold | `0.25` | `0.2407001623` | `320` | `1.904564513e+24` | `1.904564513e+24` | `1.904564513e+24` | `7.275e-13` | `6.182e-13` |
| Threshold | `0.25` | `0.25` | `20` | `87500` | `87500` | `87500` | `4.823e-14` | `4.075e-14` |
| Threshold | `0.25` | `0.25` | `40` | `2620000` | `2620000` | `2620000` | `5.030e-14` | `4.248e-14` |
| Threshold | `0.25` | `0.25` | `80` | `82400000` | `82400000` | `82400000` | `5.082e-14` | `4.304e-14` |
| Threshold | `0.25` | `0.25` | `160` | `2625280000` | `2625280000` | `2625280000` | `5.122e-14` | `4.323e-14` |
| Threshold | `0.25` | `0.25` | `320` | `8.39168e+10` | `8.39168e+10` | `8.39168e+10` | `5.128e-14` | `4.328e-14` |
| Above-threshold | `0.25` | `0.34` | `20` | `5993.716037` | `5993.716037` | `5993.716037` | `2.610e-14` | `2.185e-14` |
| Above-threshold | `0.25` | `0.34` | `40` | `12911.98377` | `12911.98377` | `12911.98377` | `7.748e-15` | `6.339e-15` |
| Above-threshold | `0.25` | `0.34` | `80` | `26014.8297` | `26014.8297` | `26014.8297` | `9.369e-15` | `7.691e-15` |
| Above-threshold | `0.25` | `0.34` | `160` | `52107.01927` | `52107.01927` | `52107.01927` | `1.033e-14` | `8.797e-15` |
| Above-threshold | `0.25` | `0.34` | `320` | `104124.0148` | `104124.0148` | `104124.0148` | `1.831e-14` | `1.481e-14` |
| Massless | `0` | `0.2407001623` | `20` | `2582.500785` | `2582.500785` | `2582.500785` | `1.972e-14` | `1.655e-14` |
| Massless | `0` | `0.2407001623` | `40` | `5373.670809` | `5373.670809` | `5373.670809` | `1.489e-14` | `1.269e-14` |
| Massless | `0` | `0.2407001623` | `80` | `10890.09064` | `10890.09064` | `10890.09064` | `1.604e-14` | `1.353e-14` |
| Massless | `0` | `0.2407001623` | `160` | `21827.36843` | `21827.36843` | `21827.36843` | `1.667e-14` | `1.417e-14` |
| Massless | `0` | `0.2407001623` | `320` | `43681.32262` | `43681.32262` | `43681.32262` | `1.682e-14` | `1.432e-14` |

*Table 2. Package 326: Summary of self-contained pure-PDE analytical, quadrature, interior-propagator, spherical-moment, and 16-component Clifford mass-sign controls (`packet_326/raw/controls.json` + independent pure-stdlib recomputation; Sonin quantity max $`0.6366159391 \le 2/\pi`$, kernel envelope ratio max $`0.9962695635 \le 1`$, reversed-orientation Clifford defect min $`0.125 = 2a^2 \ge a^2`$).*

| Control Suite | Cases | Max Observed Error | Outward Cap | Independent Status |
|---|---:|---:|---:|---|
| Radial quadrature ($`n = 96`$ vs $`192`$) | `20` | `7.275e-13` | `7.276e-13` | Verified |
| Radial closed-form boundary identity | `20` | `6.182e-13` | `6.182e-13` | Verified |
| Threshold $`R^5`$ scaling ($`\mu = \nu = a`$) | `5` | `1.114e-15` | `1.114e-15` | Verified |
| Filter $`I_1/I_0`$ Fourier-cosine transform | `100` | `3.264e-14` | `3.265e-14` | Verified |
| Filter variance quadrature ($`m_1`$ vs $`m_2`$) | `100` | `3.716e-14` | `3.717e-14` | Verified |
| Filter variance closed form $`\tau\tanh(h\tau)/h`$ | `100` | `3.257e-14` | `3.257e-14` | Verified |
| Polynomial mask radial moments ($`R = 30, 50, 70`$) | `6` | `4.646e-16` | `4.647e-16` | Verified |
| Interior kernel Bessel recurrence | `44` | `2.220e-16` | `2.221e-16` | Verified |
| Interior kernel operator-norm identity | `44` | `4.381e-16` | `4.381e-16` | Verified |
| Weighted spherical angular moments ($`2/9, 2/45, 26/225`$) | `3` | `4.163e-16` | `4.164e-16` | Verified |
| Parity-block $`Y`$-derivative identity | `9` | `4.682e-16` | `4.683e-16` | Verified |
| Clifford 16-component mass-sign ($`+1`$ orientation) | `24` | `1.110e-16` | `1.111e-16` | Verified |

*Table 3. Package 326: Exact 18-component nonlinear work embedding $`w = \lvert X_0\rvert^2 + \lvert X_a\rvert^2 + \lvert X_*\rvert^2`$ across large-amplitude (north-pole, negative $`q`$, generic) and small-amplitude linearization ($`t = 10^{-3}, 5\times 10^{-4}, 2.5\times 10^{-4}`$) jets (`packet_326/raw/controls.json`, 18 rows; max sum-of-squares error $`\le 3.331 \times 10^{-16}`$, strict $`O(t)`$ halving ratio in $`(0.48, 0.52)`$).*

| Jet | $`a`$ | $`t`$ | $`D`$ | $`q`$ | $`w`$ | Sum-of-Squares Err | Linearization Residual |
|---|---:|---:|---:|---:|---:|---:|---:|
| North pole (#1) | `0.25` | `0` | `1.499416378` | `0` | `0.6096958607` | `2.220e-16` | `N/A` |
| Negative $`q`$ (#2) | `0.25` | `0` | `0.3643672136` | `-2` | `2.601887661` | `0` | `N/A` |
| Generic $`S^2`$ (#3) | `0.25` | `0` | `1.104263901` | `0.2828427125` | `0.3934823539` | `5.551e-17` | `N/A` |
| Linear $`t_1`$ (#4) | `0.25` | `0.001` | `0.9374006072` | `0.258418961` | `5.312371367e-07` | `3.456e-17` | `7.950e-04` |
| Linear $`t_2`$ (#5) | `0.25` | `0.0005` | `0.9374501518` | `0.25830899` | `1.327947294e-07` | `1.181e-16` | `3.975e-04` |
| Linear $`t_3`$ (#6) | `0.25` | `0.00025` | `0.937475038` | `0.258253956` | `3.319685833e-08` | `6.368e-17` | `1.987e-04` |
| North pole (#7) | `0.7` | `0` | `1.499416378` | `0` | `0.8637988544` | `3.331e-16` | `N/A` |
| Negative $`q`$ (#8) | `0.7` | `0` | `0.3643672136` | `-2` | `3.755990654` | `0` | `N/A` |
| Generic $`S^2`$ (#9) | `0.7` | `0` | `1.104263901` | `0.2828427125` | `0.520306127` | `1.110e-16` | `N/A` |
| Linear $`t_1`$ (#10) | `0.7` | `0.001` | `0.5097206688` | `0.9807442075` | `1.006433829e-06` | `6.871e-17` | `9.437e-04` |
| Linear $`t_2`$ (#11) | `0.7` | `0.0005` | `0.5098601673` | `0.9804703784` | `2.515380539e-07` | `2.328e-17` | `4.719e-04` |
| Linear $`t_3`$ (#12) | `0.7` | `0.00025` | `0.5099300418` | `0.9803332799` | `6.287570986e-08` | `2.448e-16` | `2.359e-04` |
| North pole (#13) | `0.95` | `0` | `1.499416378` | `0` | `1.265691797` | `1.754e-16` | `N/A` |
| Negative $`q`$ (#14) | `0.95` | `0` | `0.3643672136` | `-2` | `4.657883597` | `1.907e-16` | `N/A` |
| Generic $`S^2`$ (#15) | `0.95` | `0` | `1.104263901` | `0.2828427125` | `0.8514883918` | `1.110e-16` | `N/A` |
| Linear $`t_1`$ (#16) | `0.95` | `0.001` | `0.09712122656` | `3.049001233` | `3.411506868e-06` | `5.722e-18` | `2.634e-03` |
| Linear $`t_2`$ (#17) | `0.95` | `0.0005` | `0.09731030703` | `3.045718841` | `8.523438342e-07` | `3.223e-16` | `1.317e-03` |
| Linear $`t_3`$ (#18) | `0.95` | `0.00025` | `0.09740507681` | `3.044077072` | `2.130193892e-07` | `2.601e-16` | `6.588e-04` |

---

<a id="p342"></a>
[Source 342](../studies/XCI.md#p342) · [Contents](#main)

## 2. Open-Volume Weak-Map Residence Bounds, Free Finite-Work Ring Assembly, and Symmetry-Free 3D Focusing Pairs (Package 342)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Open-Volume Weak-Map Moving-Ball Residence Bound and Weighted Strong-Field Budget):**
*On flat $`\mathbb{R}^{1,3}`$ ($`\eta = \mathrm{diag}(-1, 1, 1, 1)`$, $`\alpha = 0`$), let $`N : \mathbb{R}^{1,3} \to S^2`$ be a smooth solution of unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ with $`D > 0`$, $`N \to n = \mathrm{const}`$ at spatial infinity, and finite conserved total energy $`E = \int_{\mathbb{R}^3} e\,d^3x`$ (compact deviations from quiet rest suffice; no symmetry, wavelength, periodicity, or bend restriction is assumed). In the tangent plane $`T_N S^2`$, set $`C = I_2 + \sum_i N_i N_i^{\mathsf{T}} - N_t N_t^{\mathsf{T}} > 0`$, $`L = \sqrt{\det C} = \sqrt{D}`$, $`M = L C^{-1}`$, $`\Pi = M N_t`$, $`W = N_t\cdot\Pi`$, $`G_{ij} = N_i\cdot M N_j`$, $`B = \mathrm{tr}\,G`$, $`b = \mathrm{tr}\,M - 2`$, $`m = n\cdot N`$, $`Z = 1 - m`$, and $`Y = m N - n = \nabla_{S^2} Z`$.*

1. *(Exact tangent-plane algebraic and virial identities.) Everywhere on the solution, $`e = W + L - 1`$, $`p_i = -\Pi\cdot N_i = -L g^{0i}`$, $`T_{ij} = G_{ij} + (1 - L)\delta_{ij}`$ obey $`e_t + \partial_i p_i = 0`$, $`(p_i)_t + \partial_j T_{ij} = 0`$, and the exact identities*

```math
B - W = 2L - 2 - b, \qquad B + W = 2e - b, \qquad 0 \le b \le \frac{e^2}{1 + e}, \qquad (M - I_2)^2 = b M,
```

   *together with $`\lvert p\rvert \le \sqrt{BW} \le e`$, $`\lvert\Pi\rvert^2 \le 2(1 + e)e`$, $`\lvert\nabla N\rvert^2 \le 2(1 + e)e`$. From $`\nabla_t\Pi = \sum_i\nabla_i(M N_i)`$ and $`\mathrm{Hess}_{S^2} Z = m\,I_2`$, we have $`\partial_t(Y\cdot\Pi) - \partial_i(Y\cdot M N_i) = m(W - B)`$ and, for every unit direction $`d`$,*

```math
\mathrm{tr}\,T + m(B - W) = e - 2b - Z(B - W), \qquad e - T_{dd} = B - G_{dd} + b.
```

   *In particular, for compactly supported deviations from quiet rest,*

```math
\frac{d}{dt}\int_{\mathbb{R}^3}(x\cdot p - Y\cdot\Pi)\,d^3x = \int_{\mathbb{R}^3}\bigl[e - 2b - Z(B - W)\bigr]\,d^3x.
```

2. *(Moving-ball weak-map residence bound.) Suppose $`e \le e_*`$ and $`Z \le Z_*`$ hold everywhere on a time interval $`[t_0, t_0 + T]`$, and let $`A : [t_0, t_0 + T] \to \mathbb{R}^3`$ be any Lipschitz trajectory with $`\lvert\dot A(t)\rvert \le v < 1`$ a.e. Choose $`0 < s < 1`$ such that*

```math
\gamma = s - v - (1 + s)e_* - 2 Z_* - \frac{1 - s}{s}\bigl(e_* + v\sqrt{1 + e_*}\bigr)^2 > 0
```

   *(for every fixed $`v < 1`$, pick $`s \in (v, 1)`$ and sufficiently small $`e_*, Z_*`$; concretely, $`s = 1/2`$, $`v \le 1/4`$, $`e_*, Z_* \le 1/100`$ gives $`\gamma \ge 1/8`$). Then for all $`0 < R \le T`$,*

```math
\frac{1}{T}\int_{t_0}^{t_0+T}\int_{\lvert x - A(t)\rvert < R} e(t, x)\,d^3x\,dt \le C(s, e_*, v)\gamma^{-1} E\,(R/T)^{1 - s}.
```

   *Proof sketch:* Set $`X = x - A(t)`$, $`r = \lvert X\rvert`$, $`d = X/r`$, and $`h(r) = r^{s-1}\chi(r/T)`$ where smooth $`\chi \equiv 1`$ on $`[0, 1]`$ and $`\chi \equiv 0`$ on $`[2, \infty)`$. Differentiating $`F = \int h(X\cdot p - Y\cdot\Pi)\,d^3x`$ on $`r < T`$ yields bulk integrand $`h[s e + (1 - s)(B - G_{dd}) - (1 + s)b - Z(B - W)] - Z\Delta h + h' Y\cdot(M - I_2)N_d - h[(I + (s - 1)dd^{\mathsf{T}})\dot A]\cdot p + h'(\dot A\cdot d)Y\cdot\Pi`$, where $`-\Delta(r^{s-1}) = s(1 - s)r^{s-3}`$ uses spatial dimension three. Completing the square against $`-Z\Delta h`$ via $`\lvert Y\rvert^2 \le 2Z`$ and $`(M - I_2)^2 = b M`$ bounds the mixed $`h'`$ terms below by $`-\frac{1 - s}{s} h e(\sqrt{b} + v\sqrt{1 + e})^2`$, while dropping $`B - G_{dd} \ge 0`$ and using $`\lvert B - W\rvert \le 2e`$ leaves $`\ge \gamma h e`$. On the cutoff annulus $`T < r < 2T`$ and at the endpoints $`t_0, t_0 + T`$, the 3D Hardy inequality $`\int\lvert N - n\rvert^2/r^2\,d^3x \le 4\int\lvert\nabla N\rvert^2\,d^3x`$ bounds the error and $`\lvert F\rvert`$ by $`C T^{s-1} E`$ and $`C T^s E`$ respectively without assuming finite first moments. Integrating over $`[t_0, t_0 + T]`$ gives $`\gamma R^{s-1}\iint_{r < R} e \le C T^s E`$.
   *Scope caveats:* Retaining a time-averaged fraction $`\theta > 0`$ inside radius $`R`$ requires $`T/R \le [C/(\gamma\theta)]^{1/(1 - s)}`$, excluding strictly periodic or uniformly localized subluminal weak-branch remnants with fixed radius and positive average energy; it does **not** exclude rare brief returns, luminal transport ($`v = 1`$), transient compression followed by escape, strong fields ($`e, Z`$ large), nonzero Hopf sectors, or rotating asymptotic backgrounds.

3. *(One-sided local weighted strong-field budget.) When $`e`$ is bounded on $`[t_0, t_0 + T]`$ without satisfying the uniform hypothesis above, define the local coefficient*

```math
g = s - v - (1 + s)\frac{b}{e} - 2Z - \frac{1 - s}{s}\bigl(\sqrt{b} + v\sqrt{1 + e}\bigr)^2
```

   *(with $`b/e = 0`$ at $`e = 0`$). Then $`\int_{t_0}^{t_0+T}\int_{r < T} h g e \le C T^s E`$, so for any $`\gamma_0 > 0`$,*

```math
\int_{t_0}^{t_0+T}\int_{r < T} h(\gamma_0 - g)_+ e\,d^3x\,dt \ge \gamma_0 R^{s-1}\int_{t_0}^{t_0+T}\int_{r < R} e\,d^3x\,dt - C T^s E.
```

   *This is strictly a necessary one-sided condition: pointwise or regional negativity of $`g`$ does not prove retention.*

**Theorem 2.2 (Free Finite-Work Azimuthal-Ring Closure, Controlled Slow-Time Cubic Envelope, Curvature Drift, Three-Fate Trichotomy, and Ball-Share Vanishing):**
*In cylindrical coordinates $`(\rho, \varphi, z)`$ on open $`\mathbb{R}^3`$ (no imposed spatial period or outer wall), consider the exact symmetry class $`N = (\sin f\cos m\varphi, \sin f\sin m\varphi, \cos f)`$, $`f = f(t, \rho, z)`$, $`m \in \mathbb{N}`$, with $`f, f_t`$ compactly supported away from the axis $`\rho = 0`$. Set $`X = (x, z) = (\rho - R, z)`$, $`g = \nabla_X f`$, $`K = m^2/\rho^2`$, $`U = \sqrt{1 + K\sin^2 f}`$, and $`S = \sqrt{1 + \lvert g\rvert^2 - f_t^2}`$.*

1. *(Exact meridional PDE and radial acceleration without azimuthal momentum flux.) The azimuthal Euler–Lagrange equation holds identically, while the meridional equation and observables (in unit orthonormal frame) are*

```math
\partial_t\!\left(\frac{U f_t}{S}\right) - \nabla_X\cdot\!\left(\frac{U g}{S}\right) - \frac{U f_\rho}{\rho S} + U_f S = 0, \qquad D = U^2 S^2, \qquad \Pi = \frac{U f_t}{S} N_f,
```

```math
e = \frac{U(1 + \lvert g\rvert^2)}{S} - 1, \qquad p_X = -\frac{U f_t g}{S}, \qquad p_\varphi \equiv 0, \qquad T_{\varphi\varphi} = 1 - \frac{S}{U}.
```

   *For $`z`$ even data, global $`\mathbf{P} = \mathbf{J}_{\mathrm{space}} = \mathbf{Q} = 0`$ (and on the hemisphere weak branch the Hopf index is $`0`$, so $`m`$ is not topologically protected outside the symmetry class). Projecting $`(p_i)_t + \partial_j T_{ij} = 0`$ onto $`\nabla\rho`$ ($`\nabla^2\rho = e_\varphi\otimes e_\varphi/\rho`$) yields for supports bounded away from the axis*

```math
\frac{d}{dt}\int_{\mathbb{R}^3}\rho e\,d^3x = P_\rho := \int_{\mathbb{R}^3} p_\rho\,d^3x, \qquad \dot P_\rho = \int_{\mathbb{R}^3} T_{\varphi\varphi}\,\frac{d^3x}{\rho}.
```

2. *(Finite-work simultaneous scaling limit and exact outward ring drift.) Fix $`\ell > 0`$ and $`q_0 \in C_c^\infty(\mathbb{R}^2)`$, and set*

```math
\varepsilon = \left(\frac{\ell}{m}\right)^{1/3}, \qquad R = \frac{\ell}{\varepsilon^2}, \qquad \frac{m}{R} = \frac{1}{\varepsilon}, \qquad T = \frac{\varepsilon t}{2}, \qquad f(0) = \sqrt{2}\,\varepsilon^2\Re q_0(X), \qquad f_t(0) = \sqrt{2}\,\varepsilon\Im q_0(X)
```

   *(allowing a $`1 + O(\varepsilon^2)`$ common scalar rescaling to match exact total $`E`$ across a family). Let $`q(x, z, T)`$ solve the tilted 2D cubic nonlinear Schrödinger equation on a fixed smooth interval $`0 \le T \le T_0`$:*

```math
i q_T + \Delta q + \frac{2x}{\ell} q + 2\lvert q\rvert^2 q = 0, \qquad q(0) = q_0.
```

   *For the error estimate put $`b_a=q e^{-it/\varepsilon}`$, $`f_a=\varepsilon^2(b_a+\bar b_a)/\sqrt{2}`$ and $`u_j=\partial_X^j(f-f_a)`$. Write $`\mathcal F(f)`$ for the left side of the meridional equation multiplied by $`S^3/U`$. Extend $`1/\rho`$ smoothly as $`R^{-1}d(x/R)`$, with $`d(y)=(1+y)^{-1}`$ for $`\lvert y\rvert\le1/2`$ and positive constant tails beyond $`\lvert y\rvert=3/4`$. Finite propagation keeps the solution in the unchanged region of the coefficients on the stated interval. Define*

```math
Z_e^2=\sum_{\lvert j\rvert\le s}\int_{\mathbb R^2}\left[(1+\lvert g\rvert^2)u_{j,t}^2+
(\nabla u_j)^{\mathsf T}(S^2 I_2-gg^{\mathsf T})\nabla u_j+K u_j^2\right]\,d^2X .
```

   *Under $`Z_e\le\varepsilon^2`$ the form is coercive and $`\|f-f_a\|_{H^s}\le C\varepsilon Z_e`$ since $`K\asymp\varepsilon^{-2}`$. Positive-order spatial derivatives of $`K`$ are bounded, so its commutators cost $`O(\varepsilon Z_e)`$. Using $`g=O_{H^s}(\varepsilon^2)`$, $`f_t=O_{H^s}(\varepsilon)`$ and $`f_{tt}=O_{H^{s-1}}(1)`$ in the differentiated difference equation, integration against $`u_{j,t}`$ bounds the coefficient losses by $`C\varepsilon Z_e^2`$. The residual below thus gives $`Z_e'\le C\varepsilon Z_e+C\varepsilon^4`$ with $`Z_e(0)=O(\varepsilon^3)`$. Gronwall closes the estimate for fixed $`T_0`$.*

   *Then for all sufficiently large $`m`$, the exact full nonlinear PDE admits a smooth solution up to physical time $`t = 2 T_0/\varepsilon`$ (remaining silent at the axis $`\rho = 0`$ by finite speed of propagation) with $`D = 1 + O(\varepsilon^2)`$, error energy $`\sup_{t \le 2T_0/\varepsilon} Z_e = O_{T_0}(\varepsilon^3)`$ in $`H^s`$ ($`s \ge 5`$, since the cubic third harmonic cancels in $`K^2 f_a^3 + K f_a f_{a,t}^2`$ and $`K = \varepsilon^{-2} - 2x/\ell + O(\varepsilon^2 x^2)`$ produces $`\|\mathcal{F}(f_a)\|_{H^s} \le C\varepsilon^4`$), and uniform window energy for every measurable meridional set $`A \subset \mathbb{R}^2`$*

```math
\int_{X \in A} e\,d^3x = 2\pi\ell\int_A\lvert q\rvert^2\,d^2X + O_{T_0}(\varepsilon^2).
```

   *Exact gauge reduction $`q(x, z, T) = e^{i(2Tx/\ell - 4T^3/(3\ell^2))} w(x - 2T^2/\ell, z, T)`$ maps $`q`$ to the free 2D cubic NLS $`i w_T + \Delta w + 2\lvert w\rvert^2 w = 0`$, $`w(0) = q_0`$. From $`T_{\varphi\varphi} = e + O_{L^1_X}(\varepsilon^4)`$, the global radial acceleration holds for every $`q_0 \in C_c^\infty(\mathbb{R}^2)`$, and for nonzero radial $`q_0`$ (more generally, any nonzero $`q_0`$ with $`\int x\lvert q_0\rvert^2\,d^2X = \int\Im(\bar q_0\partial_x q_0)\,d^2X = 0`$, giving $`\bar\rho(0) = R + O(\varepsilon^2)`$ and $`P_\rho(0) = O(\varepsilon^3)`$) the centroid drift obeys*

```math
\dot P_\rho = \frac{E}{R} + O(\varepsilon^4), \qquad \bar\rho := E^{-1}\int_{\mathbb{R}^3}\rho e\,d^3x = R + \frac{t^2}{2R} + O_{T_0}(\varepsilon^2) = R + \frac{2T^2}{\ell} + O_{T_0}(\varepsilon^2).
```

> [Line omitted in this extract.]

```math
\frac{1}{2\pi\ell\varepsilon}\int_{\mathbb{R}^3} X\cdot p_X\,d^3x = J + 2\int uv\,d^2X + O(\varepsilon^2), \qquad q_0 = u + iv, \qquad J = \frac{bV}{2}, \qquad \left\lvert 2\int uv\right\rvert \le M < \lvert J\rvert.
```

   *Writing $`Y = (x - 2T^2/\ell, z)`$ relative to the expanding circle and $`U_j(t) = \{\lvert Y\rvert < r_j\}`$ (full azimuth), pseudoconformal scaling $`w_b(Y, T) = d^{-1} e^{ib\lvert Y\rvert^2/(4d)} W(Y/d, T/d)`$ ($`d = 1 + bT > 0`$) yields sequences $`T_j \uparrow T_c = T_*/(1 + BT_*) < 1/B`$, $`r_j \downarrow 0`$, $`m_j \to \infty`$ such that on exact solutions at $`t_j = 2T_j/\varepsilon_j`$:*

```math
\liminf_{j \to \infty}\frac{E_{-B}(U_j(t_j))}{E} \ge \frac{M_*}{M}, \qquad \sup_{\text{meridional center}}\frac{E_{+B}(U_j(t_j))}{E} \longrightarrow 0
```

   *(with the first bound also holding at $`b = 0`$ along $`T_j \uparrow T_*`$ from zero initial velocity everywhere; choosing $`\ell > 4T_*^2/r_0`$, the fixed tube around the final circle is completely empty at $`t = 0`$, so all accumulated energy enters solely through a fixed boundary surface). For the smoothly truncated ground state $`Q`$ (cut off outside $`R/4 \le \lvert X\rvert \le R/3`$), the profile $`w = e^{iT} Q`$ preserves its cross-sectional width around the moving circle on every fixed $`[0, T_0]`$ while emptying any fixed-width window on the initial circle in the ordered limit $`m \to \infty`$ followed by $`T \to \infty`$ (a false-decay control, **not** proof of an eternal solution at fixed $`m`$). Crucially, in **every** example above, every ball of radius $`L = o(R)`$ at any centre captures at most $`O(L/R) \to 0`$ of $`E`$ by azimuthal homogeneity: this is two-dimensional cross-sectional compression at growing circumference, not three-dimensional point focusing, and evolution beyond controlled intervals at fixed $`m`$ remains `OPEN`.*

**Theorem 2.3 (Symmetry-Free 3D Small-Data Global Focusing-Versus-Dispersing Pair):**
*In local coordinates $`N = (u_1, u_2, \sqrt{1 - \lvert u\rvert^2})`$ near the north pole, take smooth compactly supported zero-velocity initial data at $`t = 0`$ inside the unit ball $`B_1`$ of the form $`u(0) = \lambda(F, G)`$ with rank two at the origin and smooth asymmetric perturbations (no symmetry or periodicity), for sufficiently small $`\lambda > 0`$.*

1. *(Global smooth existence and dispersive decay.) Using the graph equation $`g^{\mu\nu}(\partial_{\mu\nu} N + N\,\partial_\mu N\cdot\partial_\nu N) = 0`$ (whose $`u`$ nonlinearities are smooth cubic $`O(u(\partial u)^2)`$ with $`g^{-1} - \eta^{-1} = O((\partial u)^2)`$) and Klainerman vector fields $`\mathcal{Z}`$ (translations, rotations, Lorentz boosts, and scaling $`t\partial_t + x\cdot\nabla`$) up to order $`k \ge 12`$, the weighted Sobolev–Hardy bounds ($`d = 1 + \lvert t - \lvert x\rvert\rvert`$) yield $`\mathcal{E}_k' \le C\mathcal{E}_k^3/(1 + t)^2`$, closing globally for all $`t \in \mathbb{R}`$ with*

```math
\mathrm{supp}\,u(t) \subset \{\lvert x\rvert \le 1 + \lvert t\rvert\}, \qquad \|e(t)\|_\infty \le \frac{C\lambda^2}{(1 + \lvert t\rvert)^2}, \qquad D = 1 + O(\lambda^2).
```

2. *(Identical-snapshot focusing-versus-dispersing pair and virial sign.) Fixing one small $`E > 0`$ and taking full Cauchy slices of this single solution at $`-L`$ and $`+L`$ ($`L \gg 1`$) as two free initial preparations evolved forward in time gives identical pointwise $`N, e, D`$ and spatial stresses, opposite $`\Pi`$, and identical global $`E > 0`$, $`\mathbf{P} = \mathbf{Q} = \mathbf{J}_{\mathrm{space}} = 0`$, with initial share $`\le C/(1 + L)^2`$ in every unit ball. Under the first preparation, **100%** of $`E`$ passes into $`B_1`$ at $`t = L`$ (and into $`B_{1+\delta}`$ throughout $`\lvert t - L\rvert \le \delta`$) before dispersing out of every bounded ball; under the second, the share in every unit ball (stationary or moving) remains $`\le C/(1 + L)^2`$ for all future times. Before meeting, the two slices are separated by the translation-invariant (at $`\mathbf{P} = 0`$) virial functional*

```math
I = \int_{\mathbb{R}^3}(x\cdot p - Y\cdot\Pi)\,d^3x, \qquad I' \ge (1 - 2\sup e - 2\sup Z)E > 0, \qquad I(-L) < 0 < I(L),
```

   *where $`\lvert I(\pm L)\rvert \asymp L E`$. On small maps $`I`$ crosses zero at most once; for general unprepared data, $`I < 0`$ alone does not guarantee focusing.*

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Package 342)

**Table 1.** Local tangent-plane current and weak-map residence-bound jet checks across `24` test points per amplitude scale (`packet_342/raw/data.json`: `jets`, $`s = 1/2`$, $`v = 1/4`$, $`r_i = 0.12 + 0.07 i`$). Across all `48` jets, exact algebraic identities hold with metric tensor residual $`\le 7.772 \times 10^{-16}`$, matrix defect residual $`\le 5.815 \times 10^{-16}`$, trace identity $`\le 5.552 \times 10^{-16}`$, virial identity $`\le 1.145 \times 10^{-15}`$, normal stress identity $`\le 5.552 \times 10^{-16}`$, and pure-stdlib recomputation residual $`\le 1.000 \times 10^{-15}`$. At $`a_{\mathrm{test}} = 0.48`$, $`\min g < 0`$ illustrates where the uniform weak-map hypothesis fails without implying retention.

| $`a_{\mathrm{test}}`$ | $`\max e`$ | $`\min D`$ | $`\min g`$ | $`\min(\text{bulk}/(he))`$ |
|---|---|---|---|---|
| `0.032` | `0.002602812138` | `1.000538524` | `0.1819918814` | `0.6578519487` |
| `0.48` | `0.51759047` | `1.121154833` | `-0.8322736956` | `0.2894523097` |

**Table 2.** Local meridional ring PDE residual and curvature-tilt convergence across four points ($`\ell = 1`$, $`q_{TT} = 0`$, `packet_342/raw/data.json`: `residual`). Omitting the radial curvature tilt $`2xq/\ell`$ (`tilt = 0`) leaves an $`O(\varepsilon^2)`$ residual matching the analytical prediction $`-2x\sqrt{2}\Re q`$ within $`\le 5.679 \times 10^{-4}`$ at $`\varepsilon = 2^{-7}`$ (slope error $`\le 4.657 \times 10^{-5}`$); restoring the tilt (`tilt = 1`) raises the convergence order to $`O(\varepsilon^4)`$ (slope error $`\le 7.416 \times 10^{-4}`$). Direct and expanded divergence forms agree to $`\le 4.410 \times 10^{-16}`$.

| Tilt flag | $`\varepsilon`$ | Max residual | Observed order |
|---|---|---|---|
| `0` | `0.0625` | `1.426491e-02` | — |
| `0` | `0.03125` | `3.568065e-03` | `1.999256599` |
| `0` | `0.015625` | `8.921315e-04` | `1.999813819` |
| `0` | `0.0078125` | `2.230401e-04` | `1.999953433` |
| `1` | `0.0625` | `1.404478e-04` | — |
| `1` | `0.03125` | `8.849991e-06` | `3.988214655` |
| `1` | `0.015625` | `5.542613e-07` | `3.997037666` |
| `1` | `0.0078125` | `3.465914e-08` | `3.999258408` |

**Table 3.** Full azimuthal-ring initial data integrals at Gauss–Legendre order $`n = 96`$ ($`\ell = 1`$, profile $`H(s) = s(1 - s/4)^{12}`$ on $`s = \lvert X\rvert^2 \in [0, 4]`$, `packet_342/raw/data.json`: `rings`). Analytical mass $`M = 128\pi/(25\cdot 26\cdot 27)`$ matches to $`\le 6.246 \times 10^{-17}`$, phase moment $`J = 3bM/14`$ to $`\le 2.082 \times 10^{-17}`$, $`b \mapsto -b`$ reversal residual is identically `0`, $`n = 64 \to 96`$ quadrature agreement is $`\le 1.874 \times 10^{-16}`$, and at $`\varepsilon = 2^{-7}`$ relative discrepancies are $`\le 5.039 \times 10^{-4}`$ (energy), $`\le 5.040 \times 10^{-4}`$ (azimuthal stress), $`\le 1.008 \times 10^{-3}`$ (radial acceleration $`R\dot P_\rho/E`$), $`\le 4.937 \times 10^{-7}`$ (flow moment), and $`\le 2.152 \times 10^{-7}`$ (radial momentum drift $`2P_\rho/[\varepsilon^3(J + 2\int uv)]`$).

| $`\varepsilon`$ | $`b`$ | $`M`$ | $`E/(2\pi)`$ | $`R\dot P_\rho/(2\pi)`$ | Moment $`\int X\cdot p_X/(2\pi\ell\varepsilon)`$ | $`J + 2\int uv`$ | $`\min D`$ | $`P_\rho/(2\pi\varepsilon^3)`$ |
|---|---|---|---|---|---|---|---|---|
| `0.0625` | `-8` | `0.02291304044` | `0.02365189318` | `0.02217410861` | `-0.05474741351` | `-0.05474575576` | `0.999961505635` | `-0.02737321883` |
| `0.0625` | `0` | `0.02291304044` | `0.02359564235` | `0.02222900719` | `0` | `0` | `1` | `0` |
| `0.0625` | `8` | `0.02291304044` | `0.02365189318` | `0.02217410861` | `0.05474741351` | `0.05474575576` | `0.999961505635` | `0.02737321883` |
| `0.03125` | `-8` | `0.02291304044` | `0.02309774993` | `0.02272829377` | `-0.0547461839` | `-0.05474575576` | `0.999989764778` | `-0.02737296997` |
| `0.03125` | `0` | `0.02291304044` | `0.02308367501` | `0.02274198798` | `0` | `0` | `1` | `0` |
| `0.03125` | `8` | `0.02291304044` | `0.02309774993` | `0.02272829377` | `0.0547461839` | `0.05474575576` | `0.999989764778` | `0.02737296997` |
| `0.015625` | `-8` | `0.02291304044` | `0.02295921757` | `0.02286685292` | `-0.05474586365` | `-0.05474575576` | `0.99999740297` | `-0.02737290133` |
| `0.015625` | `0` | `0.02291304044` | `0.02295569808` | `0.02287027457` | `0` | `0` | `1` | `0` |
| `0.015625` | `8` | `0.02291304044` | `0.02295921757` | `0.02286685292` | `0.05474586365` | `0.05474575576` | `0.99999740297` | `0.02737290133` |
| `0.0078125` | `-8` | `0.02291304044` | `0.02292458471` | `0.0229014935` | `-0.05474578279` | `-0.05474575576` | `0.999999348353` | `-0.02737288377` |
| `0.0078125` | `0` | `0.02291304044` | `0.02292370479` | `0.0229023488` | `0` | `0` | `1` | `0` |
| `0.0078125` | `8` | `0.02291304044` | `0.02292458471` | `0.0229014935` | `0.05474578279` | `0.05474575576` | `0.999999348353` | `0.02737288377` |

---

<a id="p543"></a>
[Source 543](../continuation.md#p543) · [Contents](#main)

## 543. Two limits on growing sections

Use one fixed time translation to bound the work on future hyperboloids. The sixth-power estimate relative to a common point gives a mean distance bounded by $`C(\mathcal E^3+\mathcal E^{3/2})^{1/6}\tau^{-1/2}`$ by Hölder and the volume lower bound for fixed label radius. This tends to zero without forcing the derivative measure to vanish. On compact strips in $`u=t-r`$ the work has a weak limit. Control of its total mass needs tightness toward $`u=\infty`$.

<a id="p545"></a>
[Source 545](../continuation.md#p545) · [Contents](#main)

## 545. Turning the initial velocity

For the open line with coincident distant directions and fast tails, $`D\ge1-a^2`$. In the one monotone turn test, $`A_0(i)>0`$ retains positive content in a fixed window. For $`A_0(i)<0`$ the two windows move at $`\pm\sqrt{1-a^2}\sqrt{k^2-1}/k`$ in the stated coordinate, with the selected zero $`A_0(ik)=0`$. This gives lower bounds. A multiple zero and complete late fractions require other arguments.

<a id="p330"></a>
[Source 330](../studies/LXXXVIII.md#p330) · [Contents](#main)

## 2. Three-Dimensional Finite-Work Equatorial Transmission, Two-Radius Recovery, and Second-Order Even-Probe Readout (Package 330)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Equatorial Graph-Boost Identities, Finite-Work Mirror-Pair Leading Phase Indistinguishability, Global Small-Data Decay, and Two-Radius Subleading Sign Recovery):**
*Work on the equatorial invariant submanifold $`N_3 = 0`$ of unmodified $`\mathcal{L}_0`$ over the uniform equatorial rotor ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`q_b = a/s`$), with smooth global longitude lift $`\Phi = at + f`$ where $`f`$ vanishes at spatial infinity ($`d^2 = 1 + \lvert\nabla\Phi\rvert^2 - \Phi_t^2 > 0`$, $`q = \Phi_t/d`$, $`j = -\nabla\Phi/d`$, $`\rho = (1 + \lvert\nabla\Phi\rvert^2)/d`$, $`Q = \int(q - a/s)`$, $`W = \int(\rho - s - aq)`$).*

1. *(Graph-boosted scalar reduction and exact charge/work identities.) Whenever the graph coordinate transformation*

```math
T = \frac{t - a\Phi}{s}, \qquad F = \frac{\Phi - at}{s}, \qquad t = \frac{T + aF}{s}, \qquad \Phi = \frac{aT + F}{s}
```

   *is a valid spacetime diffeomorphism ($`\lvert a F_T\rvert < 1`$, with spatial coordinates $`x`$ unchanged), the induced quadratic form $`-dt^2 + d\Phi^2 = -dT^2 + dF^2`$ is preserved identically. Writing $`u = F_T`$, $`p = \nabla_x F\rvert_T`$, $`d_0 = \sqrt{1 + \lvert p\rvert^2 - u^2} > 0`$, and $`\rho_0 = (1 + \lvert p\rvert^2)/d_0`$, the Euler–Lagrange equation and energy balance reduce to the unboosted scalar Born–Infeld system*

```math
\partial_T\left(\frac{u}{d_0}\right) - \nabla \cdot \left(\frac{p}{d_0}\right) = 0, \qquad \partial_T \rho_0 - \nabla \cdot \left(\frac{up}{d_0}\right) = 0,
```

   *conserving $`M = \int u/d_0\,d^3x`$ and $`E = \int(\rho_0 - 1)\,d^3x`$ on constant $`T`$ slices. On fixed laboratory slices $`t`$, $`\Phi_t = (a + u)/(1 + au)`$, $`\nabla\Phi = s p/(1 + au)`$, $`d = s d_0/(1 + au)`$, and $`\nabla T = -ap/(1 + au)`$, so the fluxes of the conserved boosted currents across the tilted slice $`T = T(t, x)`$ have densities $`m_* = (u - a\lvert p\rvert^2/(1 + au))/d_0`$ and $`e_* = \rho_0 - 1 - au\lvert p\rvert^2/((1 + au)d_0)`$ satisfying $`s(q - a/s) = m_* + a e_*`$ and $`\rho - s - aq = s e_*`$. For smooth compactly supported data with valid slice transition,*

```math
Q = \frac{M + aE}{s}, \qquad W = sE.
```

2. *(Finite-work mirror pair and leading $`O(1/r)`$ phase-transmission indistinguishability.) Choosing initial data at $`T = 0`$ (hence simultaneously at $`t = 0`$) with $`F(0) = 0`$ and $`u(0) = \pm\varepsilon g(x)`$, where $`g \ge 0`$ is smooth, nonzero, supported in $`B(0, L)`$, and $`0 < \varepsilon\lVert g\rVert_\infty < 1`$, yields zero initial spatial gradient and momentum, identical finite work $`W_+ = W_- = sE > 0`$, and strictly opposite charges $`Q_+ > 0 > Q_-`$ with $`Q_+ + Q_- = 2aE/s`$ (because $`E = \int[(1 - \varepsilon^2 g^2)^{-1/2} - 1] < \int\varepsilon g(1 - \varepsilon^2 g^2)^{-1/2} = \lvert M_\pm\rvert`$ since $`1 - \sqrt{1 - z^2} < \lvert z\rvert`$ for $`0 < \lvert z\rvert < 1`$). By oddness of the unboosted equation, $`F_- = -F_+`$ throughout smooth evolution in $`T`$ coordinates (a nonlinear transformation in lab time $`t`$). For any weak phase probe $`h = \delta F\rvert_T`$, $`\psi = \delta\Phi\rvert_t`$,*

```math
\partial_\mu\!\left[\left(\frac{\eta^{\mu\nu}}{d_0} - \frac{\partial^\mu F\,\partial^\nu F}{d_0^3}\right)\partial_\nu h\right] = 0, \qquad \psi(t, x) = \frac{s\,h(T, x)}{1 + a F_T(T, x)}, \qquad T = st - a F(T, x).
```

   *The linearized operator for $`h`$ is **identically equal** on $`F_+`$ and $`F_- = -F_+`$. For every weak free probe launched outside $`B(0, L)`$ at $`t = 0`$ (where $`\psi = s h`$ and $`\psi_t = s^2 h_T`$ on the exact rotor collar), $`h`$ evolves identically on both backgrounds. Under global small-amplitude dispersive decay (part 3 below), $`F = O(1/r)`$ and $`\partial F = O(1/r)`$ along fixed retarded time $`w = st - r`$ ($`r = \lvert x\rvert`$, $`n = x/r`$), forcing*

```math
\lim_{r\to\infty} r\,\psi_\pm\bigl((r + w)/s,\, rn\bigr) = s H(w, n), \qquad H(w, n) = \lim_{r\to\infty} r\,h(r + w, rn),
```

   *together with all $`w`$ derivatives: **no** collection of weak free phase probes can distinguish $`\mathrm{sign}\,Q`$ from leading $`O(1/r)`$ transmission on this finite-work class. (This obstruction does not extend to the massive latitude polarization, whose linearized coefficient contains an odd $`-2au/(s^2 d_0^2)`$ term, nor to lab energy excess $`W + aQ`$, nor to the unperturbed wave's own leading phase profile.)*

3. *(Global small-amplitude Klainerman decay and exact radiation-field charge formula.) Writing $`\Box = -\partial_T^2 + \Delta`$, the unboosted equation takes the quasilinear form $`\Box F = F^\alpha F^\beta F_{\alpha\beta}/d_0^2`$ with causal cone inside the unit cone. For the Klainerman vector-field family $`\Gamma`$ (translations, rotations, boosts $`T\partial_i + x_i\partial_T`$, scaling $`T\partial_T + x\cdot\nabla`$) and $`A_N = \sum_{\lvert I\rvert \le N}\lVert\partial\Gamma^I F\rVert_2`$ ($`N = 20`$), the Klainerman–Sobolev estimate $`\lvert\partial\Gamma^I F\rvert \le C A_N (1 + T + r)^{-1}(1 + \lvert T - r\rvert)^{-1/2}`$ ($`\lvert I\rvert \le N - 4`$) yields $`A_N(T) \le C_0\varepsilon + C_1(B\varepsilon)^2\int_0^T(1 + t)^{-2} A_N(t)\,dt`$, closing global smooth existence for sufficiently small $`\varepsilon`$ (with $`\lvert a F_T\rvert < 1`$, vanishing work in every bounded moving ball, and analogous bounds for $`h`$ up to 12 commutations). Null-structure cancellation inside $`F^\alpha F^\beta F_{\alpha\beta}`$ enforces at least one good derivative ($`\partial_T + \partial_r`$ or angular), proving integrable global source bounds*

```math
\int_0^\infty \lVert G_F\rVert_2\,dT \le C\varepsilon^3, \qquad \int_0^\infty \lVert G_F\rVert_1\,dT \le C\varepsilon^3, \qquad \int_0^\infty \lVert G_h\rVert_2\,dT \le C\varepsilon^2,
```

   *where $`G_F = (\partial_T^2 - \Delta)F`$ and $`G_h = (\partial_T^2 - \Delta)h`$. On compact strips of $`\xi = T - r`$, $`G_F, G_h = O(r^{-4})`$, establishing rigorous expansions $`F(T, rn) = R(\xi, n)/r + O(r^{-2})`$ and $`h(T, rn) = H(\xi, n)/r + H_2(\xi, n)/r^2 + O(r^{-3})`$ with $`2\partial_\xi H_2 = -\Delta_{S^2} H`$ ($`H_2 = 0`$ prior to front arrival), together with exact spherical-mean convergence $`M = \int_{\mathbb{R} \times S^2} R\,dw\,dn`$ and $`E = \int_{\mathbb{R} \times S^2} \lvert R'\rvert^2\,dw\,dn`$, hence*

```math
s Q = \int_{\mathbb{R} \times S^2} \bigl(R + a\lvert R'\rvert^2\bigr)\,dw\,dn.
```

4. *(Two-radius subleading $`O(1/r^2)`$ laboratory sign recovery and single-radius mixed derivative.) Holding common laboratory rotor retarded time $`w = st - r`$ fixed, substituting $`T = w + r - a R(w, n)/r + O(r^{-2})`$ into $`X_r(w, n) = \frac{r}{s}\psi((r + w)/s, rn)`$ gives*

```math
X_r(w, n) = H(w, n) + \frac{H_2(w, n) - a\,\partial_w(R H)(w, n)}{r} + O(r^{-2}),
```

   *where $`-a R H'`$ comes from the clock shift and $`-a R' H`$ from converting variations at fixed $`t`$. Forming $`B(w, n) = \lim_{r\to\infty} 2r(X_r(w, n) - X_{2r}(w, n))`$ yields the unperturbed-amplitude-free reconstruction*

```math
R(w, n) H(w, n) = \frac{1}{a}\int_{-\infty}^w\!\left[-\frac{1}{2}\int_{-\infty}^z \Delta_{S^2} H(y, n)\,dy - B(z, n)\right] dz
```

   *(with $`\int_{S^2} H_2\,dn = 0`$ on the full sphere). Launching a detached free spherical probe $`h^0(T, r) = [b(T - r) - b(T + r)]/r`$ ($`b \equiv 1`$ on $`\lvert w\rvert \le 2L`$, $`b \equiv 0`$ on $`\lvert w\rvert \ge 3L`$, initial data in $`2L \le r \le 3L`$) yields $`H = 1 + O(\varepsilon^2)`$ on $`[-L, L]`$ and*

```math
\mathcal{D} = -\frac{1}{a}\int_{-L}^L\!\int_{S^2}\!\int_{-L}^w B(z, n)\,dz\,dn\,dw = \int_{-L}^L\!\int_{S^2} R H\,dn\,dw = \pm\varepsilon\int g\,d^3x + O(\varepsilon^3),
```

   *matching $`\mathrm{sign}\,Q`$ whenever $`\int g \neq 0`$ and $`\varepsilon`$ is sufficiently small (requiring synchronized rotor clocks to accuracy better than $`O(1/r)`$, since an error $`\eta`$ in $`X_r`$ amplifies into $`B`$ by $`4r\eta`$). Differentiating additionally with respect to $`\varepsilon`$ at $`\varepsilon = 0`$ (where $`h_\varepsilon\rvert_0 = 0`$ by evenness) gives the exact single-radius mixed-derivative law*

```math
\left.\partial_\varepsilon\psi\right|_{\varepsilon=0} = -as\,\partial_T\bigl(F_1 h^0\bigr)(st, x),
```

   *where $`F_1`$ is the free wave with data $`(0, g)`$; for radial $`g`$ and $`r > 2L`$, $`\lvert w\rvert \le L`$, this reduces to $`\left.\partial_\varepsilon\psi\right|_{\varepsilon=0} = \frac{as}{2r^2} w g(\lvert w\rvert)`$ with zero $`1/r`$ term and signed $`1/r^2`$ coefficient.*

**Theorem 2.2 (Second-Order Even-Probe Leading-Radiation Readout and Large-Separation Linear-Charge Limit):**
*Keep the equatorial setting of Theorem 2.1 with $`F(0) = 0`$, $`F_T(0) = \varepsilon g(x)`$ supported in $`B(0, 1)`$ (rescalable by any length $`L > 0`$), and launch an initially detached free spherical probe $`\delta h(T, r) = \delta[b(T - r) - b(T + r)]/r`$ with smooth nonzero $`b`$ supported in $`[10, 12]`$.*

1. *(Leading $`O(1/r)`$ second-order even-probe phase readout.) Expanding $`F = \varepsilon U + \delta h + \dots + \varepsilon\delta^2 Y + \dots`$ (where $`U`$ is the free wave for data $`(0, g)`$ and $`Y`$ has zero initial data, justified by fivefold differentiation of the Klainerman decay estimates), the cubic term of $`1/d_0 = 1 - \frac{1}{2}(\partial F)^2 + O(\lvert\partial F\rvert^4)`$ yields*

```math
\Box Y = \frac{1}{2}\partial_\mu\!\left[(\partial h)^2 \partial^\mu U + 2(\partial U \cdot \partial h)\partial^\mu h\right].
```

   *From the leading $`O(1/r)`$ laboratory radiation field $`R = \lim_{r\to\infty} r(\Phi - at)/s`$ (where laboratory clock corrections vanish at leading order), form the even second probe difference*

```math
\mathcal{Y}_\varepsilon = \lim_{\delta\to 0}\frac{R_{\varepsilon,\delta} + R_{\varepsilon,-\delta} - 2 R_{\varepsilon,0} - R_{0,\delta} - R_{0,-\delta} + 2 R_{0,0}}{2\delta^2} = \varepsilon Y_{\mathrm{out}} + O(\varepsilon^3).
```

   *Introduce a fixed smooth radial processing weight $`V`$ with data $`(0, g_V)`$ ($`0 \le g_V \le 1`$, $`g_V \equiv 1`$ on $`r \le 1`$, $`g_V \equiv 0`$ on $`r \ge 2`$, radiation profile $`C(w) = \frac{1}{2}\int_{\lvert w\rvert}^2 r g_V(r)\,dr`$) and measure $`\mathcal{O} = -2\int_{S^2}\int C'(w)\mathcal{Y}_\varepsilon(w, n)\,dw\,dn = \varepsilon\mathcal{O}_1 + O(\varepsilon^3)`$. Because the spacetime intersection of $`U`$ ($`\lvert w\rvert \le 1`$) and incoming $`h`$ ($`v = T + r \in [10, 12]`$) is compact and angular integration replaces $`U`$ by its spherical average $`A(w)/r`$ ($`A(w) = \frac{1}{2}\int_{\lvert w\rvert}^1 y\bar{g}(y)\,dy`$), Green's formula and integration by parts over $`r = (v - w)/2 \in [r_-, r_+] = [4.5, 6.5]`$ give the exact identity*

```math
\frac{\mathcal{O}_1}{\pi} = \iint\!\left[\frac{8 A' C' b'^2}{r^2} - \frac{4(A' C' b^2 + A C b'^2)}{r^4} + \frac{8 A C b^2}{r^6}\right] dw\,dv.
```

   *When $`g \ge 0`$ is nonzero (so $`A' C' = w^2\bar{g}(\lvert w\rvert)/4 \ge 0`$, $`0 \le C \le 1`$, $`\int A' C' = \frac{1}{2}\int A = (8\pi)^{-1}\int g`$, and $`\int b^2 \le 2\int b'^2`$ by Cauchy–Schwarz on $`[10, 12]`$), discarding the nonnegative $`r^{-6}`$ term yields the strict positive lower bound*

```math
\mathcal{O}_1 \ge \pi\left(\frac{4}{r_+^2} - \frac{8}{r_-^4}\right)\int A\,dw \int b'^2\,dv > 0,
```

   *so $`\mathrm{sign}\,\mathcal{O} = \mathrm{sign}\,Q`$ at leading $`O(1/r)`$ order for sufficiently small $`\varepsilon \neq 0`$ (requiring the signed phase field itself, not intensity or energy even differences).*

2. *(Large-separation $`D \to \infty`$ linear-charge limit for sign-changing profiles.) Allow $`g`$ to change sign and shift the probe to $`b_D(v) = b_0(v - D)`$ ($`\mathrm{supp}\,b_0 \subset [-1, 1]`$, fixed $`\mathcal{B} = \int b_0'^2 > 0`$). Taking **first** the $`\varepsilon\delta^2`$ leading-radiation coefficient $`\mathcal{O}_1(D)`$ at fixed $`D > 4`$ and **then** $`D \to \infty`$ (where $`r = (D + y - w)/2`$ satisfies $`D^2/r^2 \to 4`$ and $`D^2/r^4 \to 0`$ uniformly on $`\lvert y\rvert, \lvert w\rvert \le 1`$, and $`\int A' C' = (8\pi)^{-1}\int g`$ regardless of sign) yields*

```math
\lim_{D\to\infty} \frac{D^2\,\mathcal{O}_1(D)}{4\mathcal{B}} = \int g\,d^3x = s\left.\frac{dQ}{d\varepsilon}\right|_{\varepsilon=0},
```

   *with convergence error $`O(D^{-2})`$ when $`b_0'^2`$ is even and $`O(D^{-1})`$ in general. Whenever $`\int g = 0`$, $`sQ = \frac{1}{2}a\varepsilon^2\int g^2 + O(\varepsilon^3)`$, whereas finite $`D`$ radial weighting in $`\mathcal{O}_1(D)`$ can be nonzero of either sign without determining $`\mathrm{sign}\,Q`$; moreover, the $`D^{-2}`$ scaling governs delayed radiation-intersection amplitude rather than a static two-body force.*

### Tier II — Primary-JSON & Pure-Stdlib Verified Numerical Certificates (Package 330)

All controls in Tables 1–4 use $`g(r) = (1 - r^2)^6`$ on $`r \le 1`$ ($`A(w) = (1 - w^2)^7/28`$), $`b_0(y) = (1 - y^2)^6`$ on $`\lvert y\rvert \le 1`$ ($`b(v) = b_0(v - 11)`$), and $`g_V(r) = (1 - ((r^2 - 1)/3)^6)^6`$ on $`1 \le r \le 2`$, verified directly against `packet_330/raw/data.json` and independent pure-stdlib Simpson quadratures (all 18 nonlinear graph-boost jet checks across $`a \in \{0.25, 0.6, 0.9\}`$: graph determinant error $`\le 3.331 \times 10^{-16}`$, flux identity $`\le 2.741 \times 10^{-16}`$, work identity $`\le 3.661 \times 10^{-16}`$, mirror-pair linearized operator difference `0`; exact weight $`G_V`$ check `0`; linear radiation integrals $`M_1, E_1`$ errors $`\le 5.552 \times 10^{-17}`$ and `0`).

*Table 1. Package 330: Finite-work mirror-pair initial data ($`F(0) = 0`$, $`u(0) = \varepsilon(1 - r^2)^6`$, $`n = 128`$ radial Simpson grid; 12 rows from `packet_330/raw/data.json`, all 24 rows across $`n \in \{64, 128\}`$ satisfy absolute residuals $`\lvert Q - (M + aE)/s\rvert \le 2.237 \times 10^{-15}`$, $`\lvert W - sE\rvert \le 3.936 \times 10^{-16}`$, exact mirror-pair work equality $`\le 8.944 \times 10^{-17}`$, charge sum $`\lvert Q_+ + Q_- - 2aE/s\rvert \le 3.888 \times 10^{-15}`$, and strict $`\lvert M\rvert > E > 0`$, $`\varepsilon Q > 0`$).*

| $`a`$ | $`\varepsilon`$ | $`Q`$ | $`W`$ | $`M`$ | $`E`$ |
|---:|---:|---:|---:|---:|---:|
| `0.25` | `0.02` | `0.005906992758` | `2.236966065e-05` | `0.005713645323` | `2.310328618e-05` |
| `0.25` | `-0.02` | `-0.005895062272` | `2.236966065e-05` | `-0.005713645323` | `2.310328618e-05` |
| `0.25` | `0.01` | `0.002951902763` | `5.591936946e-06` | `0.002856723729` | `5.775327644e-06` |
| `0.25` | `-0.01` | `-0.002948920397` | `5.591936945e-06` | `-0.002856723729` | `5.775327644e-06` |
| `0.6` | `0.02` | `0.007159384118` | `1.848262894e-05` | `0.005713645323` | `2.310328618e-05` |
| `0.6` | `-0.02` | `-0.007124729189` | `1.848262894e-05` | `-0.005713645323` | `2.310328618e-05` |
| `0.6` | `0.01` | `0.003575236156` | `4.620262115e-06` | `0.002856723729` | `5.775327644e-06` |
| `0.6` | `-0.01` | `-0.003566573165` | `4.620262115e-06` | `-0.002856723729` | `5.775327644e-06` |
| `0.9` | `0.02` | `0.01315570366` | `1.007048897e-05` | `0.005713645323` | `2.310328618e-05` |
| `0.9` | `-0.02` | `-0.01306029903` | `1.007048897e-05` | `-0.005713645323` | `2.310328618e-05` |
| `0.9` | `0.01` | `0.006565698266` | `2.517406957e-06` | `0.002856723729` | `5.775327644e-06` |
| `0.9` | `-0.01` | `-0.006541849147` | `2.517406957e-06` | `-0.002856723729` | `5.775327644e-06` |

*Table 2. Package 330: Two-radius subleading laboratory clock-shift recovery $`B = 2r(X_r - X_{2r})`$ against $`B_{\mathrm{ref}} = \frac{1}{2}a\varepsilon w(1 - w^2)^6`$ and rescaled single-radius mixed derivative $`r^2 \partial_\varepsilon\psi\rvert_{\varepsilon=0}`$ against $`\frac{1}{2}as w(1 - w^2)^6`$ across all `180` cases (`60` per radius over $`a \in \{0.25, 0.6, 0.9\}`$, $`\varepsilon \in \{\pm 0.02, \pm 0.01\}`$, $`w \in \{-0.6, -0.25, 0, 0.25, 0.6\}`$ in `packet_330/raw/data.json`; max two-radius error $`\le 5.425 \times 10^{-7}`$ halving cleanly by $`4\times`$ from $`r = 16`$ to $`r = 64`$, max mixed-derivative error $`\le 2.377 \times 10^{-10}`$, exact algebraic reduction error `0`).*

| $`r`$ | Max $`\lvert B - B_{\mathrm{ref}}\rvert`$ | Max Mixed-Deriv. Err |
|---:|---:|---:|
| `16` | `5.424e-07` | `2.377e-10` |
| `32` | `2.712e-07` | `5.916e-11` |
| `64` | `1.356e-07` | `1.494e-11` |

*Table 3. Package 330: Second-order even-probe radiation readout $`\mathcal{O}_1`$ comparing direct spacetime integral, integrated-by-parts formula, retarded far-front readout $`\mathcal{O}_1`$, and analytic lower bound $`\pi(4/6.5^2 - 8/4.5^4)\int A\int b'^2`$ across grids $`n \in \{16, 32, 64, 128\}`$ (`packet_330/raw/data.json`, 4 rows; at $`n \ge 64`$ by-parts error $`\le 3.034 \times 10^{-12}`$, far-vs-local error $`\le 1.670 \times 10^{-9}`$, fine-grid $`n = 64 \to 128`$ gap $`\le 1.511 \times 10^{-9}`$, $`\mathcal{B}`$ norm error $`\le 1.383 \times 10^{-11}`$, retarded propagation/quadrature/far errors $`\le 6.939 \times 10^{-18}`$).*

| $`n`$ | Direct Integral | By-Parts Integral | Far-Front $`\mathcal{O}_1`$ | Analytic Lower Bound | $`\lvert\mathrm{Direct} - \mathrm{Far}\rvert`$ | $`Y_{\mathrm{out}}(1)`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `16` | `0.03133392835` | `0.03133412836` | `0.0313345656` | `0.01816634489` | `6.372e-07` | `-4.242696004e-05` |
| `32` | `0.03132729184` | `0.03132729262` | `0.03132723045` | `0.01816634489` | `6.139e-08` | `-4.225317883e-05` |
| `64` | `0.03132725635` | `0.03132725636` | `0.03132725468` | `0.01816634489` | `1.669e-09` | `-4.225010702e-05` |
| `128` | `0.03132725621` | `0.03132725621` | `0.03132725619` | `0.01816634489` | `1.661e-11` | `-4.225005743e-05` |

*Table 4. Package 330: Large-separation normalized response $`D^2\mathcal{O}_1(D)/(4\mathcal{B}) \to \int g_c\,d^3x = \frac{4096\pi}{45045}(1 - \frac{3}{17}c)`$ for $`g_c(r) = (1 - r^2)^6(1 - c r^2)`$ across $`c \in \{0, 4, 17/3\}`$ and $`D \in \{11, 22, 44, 88\}`$ (`packet_330/raw/data.json`, 12 rows from 24 grid runs; max $`n = 32 \to 64`$ grid gap $`\le 1.937 \times 10^{-6}`$, exact $`D = 11, c = 0`$ agreement with Table 3 error `0`, clean $`O(D^{-2})`$ convergence, and negative control at zero-mean $`c = 17/3`$ where all finite $`D`$ readings are strictly negative while converging to `0`).*

| $`c`$ | $`D`$ | $`n=32`$ Norm. | $`n=64`$ Norm. | Exact Limit $`\int g\,d^3x`$ | Grid Gap | Dist. Err |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `11` | `0.2800280418` | `0.2800277177` | `0.2856690756` | `3.241e-07` | `5.641e-03` |
| `0` | `22` | `0.2842642554` | `0.2842639388` | `0.2856690756` | `3.166e-07` | `1.405e-03` |
| `0` | `44` | `0.2853184315` | `0.2853181168` | `0.2856690756` | `3.147e-07` | `3.510e-04` |
| `0` | `88` | `0.2855816713` | `0.2855813571` | `0.2856690756` | `3.142e-07` | `8.772e-05` |
| `4` | `11` | `0.08188561335` | `0.08188688493` | `0.08402031634` | `1.272e-06` | `2.133e-03` |
| `4` | `22` | `0.08348585734` | `0.08348710269` | `0.08402031634` | `1.245e-06` | `5.332e-04` |
| `4` | `44` | `0.08388577966` | `0.08388701855` | `0.08402031634` | `1.239e-06` | `1.333e-04` |
| `4` | `88` | `0.08398575102` | `0.0839869883` | `0.08402031634` | `1.237e-06` | `3.333e-05` |
| `17/3` | `11` | `-0.0006737318497` | `-0.000671795394` | `0` | `1.936e-06` | `6.718e-04` |
| `17/3` | `22` | `-0.0001718085078` | `-0.0001699123647` | `0` | `1.896e-06` | `1.699e-04` |
| `17/3` | `44` | `-4.449193264e-05` | `-4.260572071e-05` | `0` | `1.886e-06` | `4.261e-05` |
| `17/3` | `88` | `-1.254909906e-05` | `-1.066536086e-05` | `0` | `1.884e-06` | `1.067e-05` |

---

<a id="p349"></a>
[Source 349](../studies/XCII.md#p349) · [Contents](#main)

## 5. Divergence-Free Local Momentum-Moment Windows, Polar-Cap Connected-Arc Bounds, Mirrored Pairs, and Global Equatorial Dispersive Escape (Package 349)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Divergence-Free Local Momentum-Moment Windows Without Distant Lever Arms, Polar-Cap Work Floor, and Coarea Connected-Arc Diameter Bound):**
*Work in unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ on $`\mathbb{R}^{1,3}`$ over the uniform equatorial rotor ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`q_b = a/s`$) with compact smooth deviations on the regular branch $`D > 0`$. From $`2w = (U - aK)^{\mathsf{T}}\Lambda(U - aK) + \mathrm{tr}\,G + \mathrm{tr}[(I - a^2 K K^{\mathsf{T}})\Lambda] - 2s`$ ($`G = B^{\mathsf{T}}\Lambda B \succeq 0`$, $`T = G + (s - \sqrt{D})I`$), we have $`\mathrm{tr}\,G \le 2w`$ pointwise.*

1. *(Divergence-free local test masks and frozen-final-center moving-window bound.) Fix center $`c`$, scale $`R > 0`$, $`y = (x - c)/R`$, and a smooth (or $`C^2`$ piecewise-smooth) compactly supported divergence-free mask $`X(y) = \mathrm{curl}_y A(y)`$. Testing $`\partial_t S + \mathrm{div}\,T = 0`$ against $`X`$ eliminates both gradient subtractions and the isotropic pressure $`(s - \sqrt{D})I`$ identically, yielding for $`L_X(c, t) = \int S(t, x)\cdot X(y)\,dx`$:*

```math
\partial_t(S\cdot X) + \mathrm{div}(T X) = R^{-1} G : \mathrm{sym}\nabla_y X, \qquad \lvert L_X(c, t) - L_X(c, 0)\rvert \le \frac{2\Gamma_X}{R}\int_0^t W_{\mathrm{edge}}(c, \tau)\,d\tau,
```

   *where $`\Gamma_X = \sup\|\mathrm{sym}\nabla_y X\|_{\mathrm{op}}`$ and $`\mathrm{edge} = \mathrm{supp}(\mathrm{sym}\nabla_y X)`$ (a naive radial cutoff on $`S`$ without the curl correction fails by leaving linear isotropic pressure!). Choosing a radial cutoff $`\eta_0(r)`$ ($`\eta_0 = 1`$ on $`r \le b`$, $`\eta_0 = 0`$ on $`r \ge B_0 > b`$, $`r = \lvert y\rvert`$) and for each constant unit vector $`e`$*

```math
A_P = \frac{1}{2}\eta_0(r)\,e \times y, \qquad A_J = e\int_r^\infty u\,\eta_0(u)\,du,
```

   *gives $`X_P = \eta_0 e + \frac{1}{2} r\eta_0'(e - n(n\cdot e))`$ ($`n = y/r`$) and $`X_J = \eta_0 e \times y`$, reducing to pure translation and rotation inside $`r \le b`$ with edge source supported strictly in the shell $`b \le r \le B_0`$. Defining $`e\cdot P_L = L_{X_P}`$ and $`e\cdot J_L = L_{X_J}`$ (with $`J_L`$ divided by $`R`$) and uniform bounds $`(\Gamma_i, K_i, H_i, D_i)`$ for $`\|\mathrm{sym}\nabla_y X\|_{\mathrm{op}}, \lvert X\rvert, \lvert A\rvert, \|\nabla A\|_{\mathrm{op}}`$ ($`i \in \{P, J\}`$), when a single initial component lies inside the $`r \le b`$ plateau and all others lie outside $`r \ge B_0`$, setting $`E_i = 2\Gamma_i R^{-1}\int_0^t W_{\mathrm{edge}}\,d\tau \le 2\Gamma_i W t/R`$ preserves the local sign $`\mathrm{sgn}(P_L\cdot J_L) = \mathrm{sgn}(P_0\cdot J_0)`$ whenever*

```math
\lvert P_0\cdot J_0\rvert > \lvert J_0\rvert E_P + (\lvert P_0\rvert + E_P) E_J,
```

   *with zero distant lever arm. For any moving center $`c(t)`$ whose initial plateau still covers the component while excluding all others, applying the bound on $`[0, t]`$ to the mask frozen at the final position $`c(t)`$ (where $`P_0`$ is unchanged and $`J_0(c') = J_0(c) + (c - c') \times P_0/R`$ preserves $`P_0\cdot J_0`$) controls $`L_X(c(t), t)`$ simultaneously across all admissible final centers without any assumption on the velocity of $`c(t)`$. Measure the edge work over the history of the frozen mask (or use total work). A uniform sign test requires a uniform upper bound for $`\lvert J_0(c')\rvert`$ over the admissible centers.*
2. *(Polar-cap work floor, coarea connected-arc diameter bound, and polynomial-weight scaling boundary.) Let $`\Omega = B_{B_0 R}(c)`$ ($`A\rvert_{\partial\Omega} = 0`$) and fix $`0 < \delta \le 1`$. Define the capped 1-form $`\mathcal{A}^\delta = \min\{1, (1 - Z^2)/\delta\}\,d\phi`$ and polar-cap set $`U_\delta = \{1 - Z^2 < \delta\}`$, so weakly $`\mathrm{curl}_x\mathcal{A}^\delta = \frac{2 Z}{\delta}\mathbf{1}_{U_\delta}\mathcal{B}`$. From $`w + s \ge \sqrt{s^2 + a^2 Z^2 + s^2\lvert B\rvert^2 + \lvert\mathcal{B}\rvert^2}`$, we have $`w \ge s\lvert\mathcal{B}\rvert`$ and $`w \ge a s\lvert Z\rvert\lvert B\rvert`$, while $`\lvert\mathcal{A}^\delta - \mathcal{A}\rvert \le Z^2\lvert B\rvert/\sqrt{\delta}`$ yields $`\lvert S + q_b\mathcal{A}^\delta\rvert \le C_\delta w`$ with $`C_\delta = 1/s + 1/(s^2\sqrt{\delta})`$ (sharpened to $`C_1 = 1/s`$ at $`\delta = 1`$). Hence the purely geometric cap functional*

```math
L_g^\delta = -q_b\int \mathcal{A}^\delta\cdot X = -\frac{2 q_b R}{\delta}\int_{\Omega \cap U_\delta} Z\mathcal{B}\cdot A
```

   *obeys $`\lvert L_X - L_g^\delta\rvert \le K_X C_\delta W_\Omega`$. Whenever the reserve $`B_* = \lvert L_X(c, 0)\rvert - 2\Gamma_X W t/R - K_X C_\delta W > 0`$, $`L_g^\delta`$ retains the initial sign with modulus $`\ge B_*`$, forcing both the polar-cap work floor and (via the smooth coarea formula over regular colours in $`U_\delta`$, subtracting $`A`$ at an interior point on closed curves or at $`\partial\Omega`$ on boundary-to-boundary arcs where $`A = 0`$) the connected-arc diameter product bound:*

```math
W_{\Omega \cap U_\delta}(t) \ge \frac{s\delta B_*}{2 q_b R H_X}, \qquad d_m\,W_{\Omega \cap U_\delta}(t) \ge \frac{s\delta B_*}{2 q_b D_X},
```

   *where $`d_m`$ is the essential supremum of diameters of connected colour-fibre components inside $`\Omega \cap U_\delta`$. In particular, choosing the half-threshold $`d = \frac{s\delta B_*}{4 q_b D_X W}`$ guarantees at least half the work floor ($`\ge \frac{s\delta B_*}{4 q_b R H_X}`$) is carried specifically by connected arcs of diameter $`\ge d`$ inside $`\Omega \cap U_\delta`$ (without asserting survival of one single tracked arc or exact pole). By contrast, smooth polynomial weights $`\mathcal{A}_m = (1 - Z^{2m+2})d\phi`$ ($`\mathrm{curl}\,\mathcal{A}_m = 2(m + 1)Z^{2m+1}\mathcal{B}`$) satisfy $`\lvert S + q_b\mathcal{A}_m\rvert \le (1/s + \sqrt{m}/s^2)w`$, whose $`\sqrt{m}`$ degradation forbids taking $`m \to \infty`$ at fixed $`R`$.*

**Theorem 5.2 (Zero-Global-Momentum Mirrored Strong Pairs vs. Global Small-Data Equatorial Dispersive Controls at Identical Budgets):**
*Under the setting of Theorem 5.1:*

1. *(Zero-global-momentum mirrored two-loop pairs and conditional $`O(R^2/\log R)`$ local retention.) Place the smooth nonplanar $`H = 0`$ loop of Theorem 4.2(1) ($`A = 2, B_0 = 1, \lambda = \pm 1/2`$, translating initial speed $`U = aK - V\partial_z N`$, fixed $`0 < \lvert V\rvert < s`$ guaranteeing $`U^{\mathsf{T}} C^{-1} U \le a^2 + V^2 < 1`$, support inside radius $`\sqrt{41} R`$) at $`c_+ = +14 R e_z`$, and place at $`c_- = -14 R e_z`$ its copy obtained by spatial rotation by $`\pi`$ about $`x`$ combined with target flip $`N_3 \mapsto -N_3`$. Then globally $`P = 0`$, $`J = 0`$, $`Q_1 = Q_2 = 0`$, and the initial first moment of excess energy vanishes; the two runs $`\lambda = \pm 1/2`$ (related by spatial reflection in $`y`$) share **identical** global $`(W, E, \mathbf{Q}, P = 0, J = 0)`$, while both upper and lower windows carry the **same** local sign $`-\mathrm{sgn}\,\lambda`$, with upper-window asymptotics*

```math
P_0 = 4\pi^2 q_b R^2 e_z + O(R\log R), \qquad J_0 = -3\lambda\pi^2 q_b R^2 e_z + O(R\log R), \qquad W \asymp R\log R.
```

   *Using test masks with $`b = 8, B_0 = 12`$ (and centers within $`R`$ of $`c_\pm`$ and radial scale in $`[0.95, 1.05]`$), for fixed $`0 < \delta \le 1`$ and sufficiently large $`R`$, on the interval*

```math
0 \le t \le c_* \frac{R^2}{\log R}
```

   *strictly conditionally on smooth existence up to $`t`$, both windows preserve the distinguishable local sign $`-\mathrm{sgn}\,\lambda`$ (for both $`S`$ and $`L_g^\delta`$) and retain polar-cap work $`\ge c_1 \delta R`$ on connected colour arcs of diameter $`\ge c_2 \delta R/\log R`$ inside $`1 - Z^2 < \delta`$ (at least order $`1/\log R`$ of total work $`W`$ at fixed $`\delta`$, even past the time when the two halves come into causal contact).*
2. *(Global small-data equatorial dispersive control in two explicit limit orders.) Restrict to the invariant equator $`N = (\cos\phi, \sin\phi, 0)`$ (action $`1 - \sqrt{1 + \lvert\nabla\phi\rvert^2 - \phi_t^2}`$, lifted real phase $`\phi`$). Performing the exact volume-preserving hodograph rotation*

```math
T = \frac{t - a\phi}{s}, \qquad \Psi = \frac{\phi - a t}{s}, \qquad \tau = \frac{T}{L}, \qquad y = \frac{x}{L}, \qquad u = \frac{\Psi}{L}
```

   *reduces unmodified $`\mathcal{L}_0`$ identically to the 3D quasilinear wave equation*

```math
g^{\mu\nu} u_{\mu\nu} = 0, \qquad g^{\mu\nu} = \eta^{\mu\nu} - \frac{u^\mu u^\nu}{1 + u^\lambda u_\lambda}.
```

   *Using the Klainerman vector fields $`\Gamma`$ (translations, rotations, Lorentz boosts, scaling) and energy $`E_{12} = \sum_{\lvert I\rvert \le 12}\|\partial\Gamma^I u\|_2^2`$, Klainerman–Sobolev decay*

```math
\lvert\partial\Gamma^j u\rvert \le \frac{C\sqrt{E_{12}}}{(1 + \tau + \lvert y\rvert)\sqrt{1 + \lvert\tau - \lvert y\rvert\rvert}} \qquad (j \le 9)
```

   *closes the cubic commutator estimate $`\widetilde E_{12}' \le C C_0^2 \varepsilon^2 (1 + \tau)^{-2}\widetilde E_{12}`$ for sufficiently small scaled data norm $`\varepsilon`$, proving **global forward smooth existence** with $`1 + a u_\tau > 0`$ and $`D`$ uniformly bounded away from zero:*
   - *Limit Order 1 (fixed pair $`R`$, then sufficiently large $`L`$, then $`t \to \infty`$):* setting $`\phi(0, x) = 0`$, $`p = q_b + L^{-3/2} A f(x/L) + L^{-3} Q h_0(x/L)`$ for smooth radial $`f,h_0`$ supported in the unit ball ($`\int f = 0, \int f^2 > 0, \int h_0 = 1`$) matches $`(W, E, \mathbf{Q}, P = 0, J = 0)`$ identically with $`\varepsilon = O_{W, Q, a}(L^{-3/2})`$, keeps even the total phase $`\lvert\phi - at\rvert`$ uniformly small for large $`L`$, concentrates all work along speed $`s`$ and empties every inner cone $`\lvert x\rvert \le c t`$, $`0 < c < s`$, of work. In each fixed-radius moving ball both the work and the absolute charge excess $`\int\lvert q - q_b\rvert`$ tend to zero uniformly in the center. No charge concentration claim is made on growing volumes.
   - *Limit Order 2 (matched spatial scale $`L = \kappa R`$, $`0 < \kappa < 14`$, two equatorial balls at $`c_\pm`$, then large $`R`$):* taking $`f, h_0`$ to be identical translates of the respective smooth radial profiles in the two unit balls and normalized jointly across both balls ($`\int_{\mathrm{two\,balls}} f = 0, \int_{\mathrm{two\,balls}} f^2 = 1, \int_{\mathrm{two\,balls}} h_0 = 1`$, i.e. $`\int_{\mathrm{one\,ball}} h_0 = 1/2`$), matching $`W/2`$ and $`Q_3/2`$ per ball via $`p - q_b = A L^{-3/2} f + Q_3 L^{-3} h_0`$ yields scaled norms $`O(\sqrt{\log R}/R)`$ and $`O(1/R)`$ (using $`W \asymp R\log R`$ and $`Q_3 = O(R^2)`$), closing global nonlinear existence for large $`R`$ across both interacting balls. At any common time $`t_R/R \to \infty`$ with $`t_R \le c_* R^2/\log R`$ (in particular $`t_R = R\log R`$), every moving ball of radius $`12 R`$ obeys*

```math
\frac{W_{\mathrm{wave,ball}}}{W} \le C_\kappa\left(1 + \frac{t_R}{R}\right)^{-2} = O\!\left(\frac{1}{\log^2 R}\right) \qquad (t_R = R\log R),
```

   *strictly smaller than the $`\Omega(1/\log R)`$ lower bound on the polar-cap work fraction of the strong pair whenever the strong pair stays smooth up to $`R\log R`$ (note that in Limit Order 2 the total phase $`L\varepsilon = O(\sqrt{\log R})`$ is not uniformly small, and the dispersive control is a separate Cauchy datum at matched budgets, not a dynamic transition from the strong pair).*

---

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Package 349)

Tables 8–10 verify Theorems 5.1–5.2 (`packet_349/raw/data.json`, $`a = 0.6`$, $`s = 0.8`$, $`V = 0.12`$, $`\lambda = 0.5`$, $`\delta = 1/4`$, $`C_\delta = 4.375`$, quintic cutoff on $`[8, 12]`$ with certified constants $`(\Gamma_P, K_P, H_P, D_P) = (4, 4, 6, 4)`$, $`(\Gamma_J, K_J) = (3, 12)`$), with complete pure-stdlib recomputation of all 6 `jets` masks and 3×3 Jacobi symmetric operator norms, the 100-point Gauss–Legendre polar-cap reference integrals, all 18 `waves` two-ball matched-budget bisection rows ($`3n \in \{108, 180\}`$), and cross-package consistency with Package 348 in `verify_paper_xcii.py`.

**Table 8.** Zero-global-momentum mirrored two-loop pairs ($`n = 60`$, $`\lambda = 0.5`$, $`\delta = 1/4`$, `packet_349/raw/data.json`; across $`R \in \{8, 512, 2^{20}\}`$ and $`n \in \{36, 60\}`$: cap-mass integral residual $`\le 1.111 \times 10^{-15}`$, cap-impulse reference error $`\le 3.080 \times 10^{-10}`$, cap-moment reference error $`\le 8.464 \times 10^{-10}`$, two-grid ring discrepancy $`\le 1.546 \times 10^{-9}`$, and $`\lambda \mapsto -\lambda`$ mirror residual $`\le 6.400 \times 10^{-16}`$; at $`R = 8, 512`$ the conservative local bound exceeds `1` at $`t = 0`$, while at $`R = 2^{20}`$ it activates with ratio `0.01017243347` and certifies smooth-interval horizon, half-horizon arc diameter, and half-horizon long-arc work without PDE time-stepping).

| $`R`$ | Total $`W`$ | Total $`Q_3`$ | Upper $`P_z`$ | Upper $`J_z/R`$ | Initial ratio | Smooth horizon $`T_{\mathrm{loc}}`$ | Half-horizon $`d_{\mathrm{half}}`$ | Half-horizon $`W_{\mathrm{arc}}`$ | Node $`\min D`$ |
|---|---|---|---|---|---|---|---|---|---|
| `8` | `6164.602088` | `-3026.3729` | `1959.396683` | `-675.0709603` | `26930.32691` | `0` | `0` | `0` | `0.6347437105` |
| `512` | `626156.7267` | `4364458.226` | `7793387.03` | `-2933043.035` | `28.37256381` | `0` | `0` | `0` | `0.6347802628` |
| `1048576` | `2100544773` | `2.034527499e+13` | `3.255533665e+13` | `-1.220828685e+13` | `0.01017243347` | `563810219.5` | `222.1709234` | `296707.1353` | `0.6347772512` |

**Table 9.** Matched-budget two-ball equatorial dispersive controls ($`n = 60`$, $`3n = 180`$ radial Gauss–Legendre nodes, `packet_349/raw/data.json`; across all 18 rows $`n \in \{36, 60\}`$: exact $`(W, Q_3)`$ matching error vs. Table 8 $`\le 1.056 \times 10^{-13}`$ and two-grid wave discrepancy $`\le 1.480 \times 10^{-9}`$; at fixed $`R`$, $`\max\lvert p - q_b\rvert`$ decreases strictly with $`\kappa = L/R`$, while $`R = 8, \kappa = 1`$ is explicitly outside the small-data regime).

| $`R`$ | $`\kappa = L/R`$ | Amplitude $`A`$ | Matched $`W`$ | Matched $`Q_3`$ | $`\max\lvert p - q_b\rvert`$ | Node $`\min D`$ |
|---|---|---|---|---|---|---|
| `8` | `1` | `146.8967002` | `6164.602088` | `-3026.3729` | `13.15476296` | `0.006456688943` |
| `8` | `4` | `131.8978783` | `6164.602088` | `-3026.3729` | `1.238310059` | `0.5176849474` |
| `8` | `12` | `149.816973` | `6164.602088` | `-3026.3729` | `0.2636964767` | `0.6102535587` |
| `512` | `1` | `1604.865879` | `626156.7267` | `4364458.226` | `0.2145412581` | `0.6113273089` |
| `512` | `4` | `1569.354373` | `626156.7267` | `4364458.226` | `0.02766990522` | `0.636726394` |
| `512` | `12` | `1564.993263` | `626156.7267` | `4364458.226` | `0.005343093382` | `0.6393770369` |
| `1048576` | `1` | `94339.95588` | `2100544773` | `2.034527499e+13` | `0.0001373150255` | `0.6399817875` |
| `1048576` | `4` | `91095.6952` | `2100544773` | `2.034527499e+13` | `1.734735875e-05` | `0.6399979498` |
| `1048576` | `12` | `90682.50538` | `2100544773` | `2.034527499e+13` | `3.341127525e-06` | `0.6399996105` |

**Table 10.** Divergence-free test-mask jets and symmetric operator-norm audit (`packet_349/raw/data.json`, fine difference step $`h = 0.001`$; across all 6 test points: determinant residual $`\le 2.935 \times 10^{-16}`$, signed $`S`$ residual $`\le 5.552 \times 10^{-17}`$, exact mask divergence residual $`\le 2.221 \times 10^{-16}`$, coarse $`h = 0.002`$ gradient / edge-source residuals $`\le 7.855 \times 10^{-7}`$ / $`\le 1.673 \times 10^{-7}`$, fine $`h = 0.001`$ gradient / edge-source residuals $`\le 1.964 \times 10^{-7}`$ / $`\le 4.182 \times 10^{-8}`$ with exact $`4\times`$ refinement, symmetric operator-norm bound violations against $`(\Gamma_P, \Gamma_J) = (4, 3)`$ identically `0`, and paired equal-work / fixed $`S_x`$ opposite-charge residuals $`\le 2.221 \times 10^{-16}`$).

| Case | $`\lvert y\rvert`$ | $`D`$ | $`\lVert\mathrm{sym}\nabla X_P\rVert_{\mathrm{op}}`$ | $`\lVert\mathrm{sym}\nabla X_J\rVert_{\mathrm{op}}`$ | Fine grad. err. | Fine edge-src err. |
|---|---|---|---|---|---|---|
| `0` | `9.5` | `1.126234741` | `0.5903150363` | `1.201139077` | `8.754e-08` | `1.469e-08` |
| `1` | `9.698582371` | `1.513243122` | `0.5759260552` | `2.064545551` | `1.964e-07` | `2.039e-08` |
| `2` | `9.899494937` | `1.404543369` | `0.4084593301` | `1.992399749` | `1.652e-07` | `1.692e-08` |
| `3` | `10.10259868` | `1.108005104` | `0.3880036069` | `1.359445911` | `1.142e-07` | `2.008e-08` |
| `4` | `10.30776406` | `1.463511779` | `0.1978502657` | `2.203133158` | `1.467e-07` | `4.182e-08` |
| `5` | `10.51487042` | `1.464164087` | `0.419761817` | `1.890135576` | `1.536e-07` | `2.930e-09` |

---

<a id="p350"></a>
[Source 350](../studies/XCIII.md#p350) · [Contents](#main)

## 2. Colour-Fibre History Consensus, Polar Remainder Bounds, and Regular-Pole Sign Reversal (Package 350)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Single-Slice Colour-Fibre $`L^2`$ Consensus, Reconnection-Tolerant Temporal Total Variation, and Single-Branch Attribution):**
*Work in unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ on the smooth regular branch over the uniform equatorial rotor $`N_b(t) = R_3(at) e_1`$ ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`q_b = a/s`$) with compact initial deviation. Track colours in the co-rotating frame $`m = R_3(-at) N`$, with spatial area vector $`b_i = \frac{1}{2}\epsilon_{ijk} m\cdot(m_j \times m_k)`$ and mixed area form $`E_i = m\cdot(m_t \times m_i)`$. For a smooth compactly supported vector potential $`A(y)`$ ($`y = (x - c)/R`$), divergence-free mask $`X(y) = \mathrm{curl}_y A(y)`$, $`K_X = \sup\lvert X\rvert`$, and region $`\Omega \supset \mathrm{supp}\,A`$, define the local momentum readout and signed colour-fibre integral*

```math
L = \int S\cdot X\,dx, \qquad F(p) = R \int_{m = p} A(y)\cdot dx,
```

*where each fibre $`m = p`$ is oriented by $`b`$ and $`F(p)`$ sums over all branches of regular colour $`p`$ (giving $`\int F(p) f(p)\,d\sigma = R\int A(y)\cdot b\,f(m)\,dx`$ by coarea).*

> [Line omitted in this extract.]

```math
\int_{B_{\mathrm{sq}}} F_\pm\,\partial_u f\,du\,dv = \pm\int X\cdot f(m)\nabla v\,dx, \qquad \int_{B_{\mathrm{sq}}} F_\pm\,\partial_v f\,du\,dv = \mp\int X\cdot f(m)\nabla u\,dx.
```

   *Using the pointwise rotor bound $`w \ge a s\lvert Z\rvert\lvert d_x N\rvert`$ (Paper XCII, Package 349) on the two disjoint caps gives total variation masses $`V_\pm = \lvert D_u F_\pm\rvert(B_{\mathrm{sq}}) + \lvert D_v F_\pm\rvert(B_{\mathrm{sq}})`$ satisfying*

```math
V_+ + V_- \le \frac{\sqrt{2}\,K_X W_\Omega}{a s z_0}, \qquad \|F_\pm - \bar F_\pm\|_{L^2(\mu)} \le \frac{2 V_\pm}{\sqrt{\pi}\,r},
```

   *where the second inequality follows by estimating $`\int_{B_{\mathrm{sq}}} \lvert g\rvert^2 \le 4 V^2`$ for a zero-mean function $`g`$ on a square of side $`l`$ via horizontal/vertical line integration and minimizing over the disk mean. Consequently, for **any** joint probability law on $`(p_+, p_-)`$ whose two marginals equal $`\mu`$ (independence is not required; e.g. paired points over the same flat disk coordinate),*

```math
\|H - L\|_{L^2} \le K_X W_\Omega\left(C_r + \frac{4\sqrt{2\pi}\,q_b}{r a s z_0}\right) =: \Delta_X.
```

   *For any error threshold $`b_0 > 0`$, the fraction of colour pairs with $`\lvert H - L\rvert > b_0`$ is at most $`\Delta_X^2 / b_0^2`$. For vector readouts $`P, J`$ with tolerances $`b_P, b_J`$, the product $`P\cdot J`$ deviates by at most $`\lvert J\rvert b_P + (\lvert P\rvert + b_P) b_J`$, preserving the strict sign whenever this bound lies below $`\lvert P\cdot J\rvert`$. On the mirrored pair of Paper XCII (Package 349 `PAIR.md`, where $`\lvert P_L\rvert, \lvert J_L\rvert = O(R^2)`$, $`\lvert P_L\cdot J_L\rvert \ge c R^4`$, and $`W = O(R\log R)`$ up to $`c_* R^2/\log R`$ conditional on smooth existence), at fixed $`r`$ the excluded pair fraction on each slice is $`O((\log R / R)^2)`$ (controlling the time-averaged fraction of bad slices, not every time for a single fixed pair; letting $`r \downarrow 0`$ blows up the bound as $`1/r`$ and does not control the exact pole).*

2. *(Reconnection-tolerant temporal total variation and single-branch attribution.) Allowing a moving window center $`c(t)`$ at fixed scale $`R`$ and weight orientation, spacetime closedness of the pullback $`f(m)\,d\sigma`$ gives $`\partial_t[f(m) b] = \mathrm{curl}_x[f(m) E]`$, and hence*

```math
\frac{d}{dt}\int F(p, t) f(p)\,d\sigma = \int f(m) X(y)\cdot(E - \dot c \times b)\,dx.
```

   *Along a regularly continuing fibre branch $`\gamma(t)`$ with unit tangent $`\ell = b/\lvert b\rvert`$ and normal level velocity $`v_{\mathrm{lev}}`$ defined by $`m_t + d_x m\,v_{\mathrm{lev}} = 0`$, $`v_{\mathrm{lev}}\cdot b = 0`$ (note $`v_{\mathrm{lev}}`$ is a level-set speed, not an energy or causal speed), $`E = v_{\mathrm{lev}} \times b`$ and $`\dot F_\gamma = \int_{\gamma(t)} X\cdot[(v_{\mathrm{lev}} - \dot c) \times \ell]\,dl`$ (with zero boundary term on $`\mathrm{supp}\,A`$). Without assuming any bound on the number of reconnections or critical events, define $`\mathcal{D}_X(T) = \int_0^T\int\lvert X\cdot(E - \dot c \times b)\rvert\,dx\,dt`$. Weak-derivative measure mass and lower semicontinuity of total variation yield*

```math
\int \mathrm{Var}_{[0, T]} H\,d\mathbb{P} \le \frac{2 q_b}{r^2}\mathcal{D}_X(T), \qquad \lvert E\rvert \le \sqrt{Y_{\mathrm{rel}}^{\mathsf{T}}\Lambda Y_{\mathrm{rel}}\,\mathrm{tr}\,G} \le w, \qquad \lvert b\rvert \le \frac{w}{s},
```

   *where $`Y_{\mathrm{rel}} = U - a K = N_t - a(e_3 \times N)`$ is the co-rotating relative velocity, so $`\mathcal{D}_X(T) \le K_X\int_0^T(1 + \lvert\dot c\rvert/s) W_{\Omega(t)}\,dt`$ (with $`Y_{\mathrm{rel}}`$ replaceable by $`Y_{\mathrm{rel}} + B\dot c`$ for relative $`E`$). Combining slice control at $`t = 0`$ with temporal total variation controls **all** regular times simultaneously for a single initial colour-pair draw:*

```math
\mathbb{P}\left\{\sup_{t\text{ reg.}} \lvert H(t) - L(0)\rvert > b_0 + b_1\right\} \le \frac{\Delta_X(0)^2}{b_0^2} + \frac{2 q_b \mathcal{D}_X(T)}{r^2 b_1}.
```

   *On the Paper XCII Package 349 pair at fixed $`r`$ and $`c`$, the all-interval sign-loss probability is $`O((\log R / R)^2 + T\log R / R)`$, tending to $`0`$ on any $`T = o(R/\log R)`$ and remaining strictly below $`1`$ on a small constant multiple of $`R/\log R`$ (conditional on smooth existence). Attributing a readout to a **single** continuing branch $`\gamma(t)`$ (rather than a signed sum over multiple branches) is certified whenever (i) all visible preimages are regular without boundary loss on $`[0, T]`$, (ii) all other branches have total contribution below the margin in $`\lvert P\cdot J\rvert`$, and (iii) for a single positively signed branch, $`\sup_{t \in [0, T]}\bigl(-\int_0^t \dot F_\gamma\bigr) < F_\gamma(0)`$ (plus transverse control).*

**Theorem 2.2 (Exact Polar Remainder, Uniform Submersion Criterion, and Two Regular-Pole Sign-Reversal Counterexamples):**
*Under the setting of Theorem 2.1, write the horizontal part of $`m`$ as $`u + iv = \rho e^{i\phi}`$ ($`\rho^2 = 1 - Z^2`$) with locally integrable longitude differential $`\nabla\phi = (u\nabla v - v\nabla u)/\rho^2`$ on the complement of regular polar fibres.*

1. *(Exact polar remainder and uniform submersion criterion.) Whenever both poles $`\pm e_3`$ are regular on the support of the weights $`A,X`$ (empty preimages allowed), $`\int X\cdot\nabla\phi\,dx = 2\pi[F(e_3) - F(-e_3)]`$ in distributions, giving the exact identity*

```math
L - H_{\mathrm{pole}} = \int X\cdot(S + q_b\mathcal{A})\,dx + q_b\int Z^2 X\cdot\nabla\phi\,dx, \qquad \mathcal{A} = (1 - Z^2)\nabla\phi,
```

   *and hence*

```math
\lvert L - H_{\mathrm{pole}}\rvert \le \frac{K_X W_\Omega}{s} + q_b T_X, \qquad T_X = \int Z^2\lvert X\cdot\nabla\phi\rvert\,dx.
```

   *Outside $`\rho < \rho_0`$, the contribution to $`T_X`$ is bounded by $`K_X W_\Omega/(a s\rho_0)`$, so any large discrepancy at $`W = o(R^2)`$ requires concentration of $`T_X`$ inside every fixed polar neighborhood. Suppose that on $`0 \le \rho < \rho_0 < 1`$ within $`\mathrm{supp}\,X`$ plus a fixed spatial collar, the uniform quantitative submersion bounds*

```math
\sigma_{\min}\bigl(d_x(u, v)\bigr) \ge \kappa > 0, \qquad \lvert d_x m\rvert \le M, \qquad \lvert d_x^2 m\rvert \le M_2
```

   *hold (where $`\sigma_{\min}`$ is the smaller singular value of the $`2 \times 3`$ derivative matrix). Covering $`\{\rho < \rho_0/2\} \cap \mathrm{supp}\,X`$ by Vitali balls of fixed radius $`l`$ (disjoint half-balls carry strictly positive work density $`w \ge \sqrt{s^2 + a^2(1 - \rho_0^2)} - s > 0`$, bounding the ball count by $`C W/l^3`$) and integrating $`1/\rho`$ in local submersion coordinates proves $`T_X = O(W)`$ uniformly in $`t`$ and $`R`$ **without** time accumulation. On the Paper XCII Package 349 pair, uniform $`T_X = o(R^2)`$ across the six components implies exact polar-window sign agreement over the full horizon $`c_* R^2/\log R`$ (conditional on smooth existence; the initial loop satisfies these bounds at $`t = 0`$, but persistence of the submersion bounds in time is **not** deduced from the initial slice and remains `OPEN`). If the submersion hypotheses hold throughout the swept closed ball near the poles and no small-cap colour reaches its boundary at any time, the component count inside is conserved. The local bounds on the weighted region also imply $`\lvert F(p) - F(e_3)\rvert \le C W r`$ on the smaller cap.*

2. *(Two smooth $`H = 0`$ regular-pole sign-reversal counterexamples with zero critical events.)*
   - *(Multi-loop free-evolution counterexample at fixed large window reserve, `POLE.md`.)* Take the Paper XCII (Package 349 `PAIR.md`) upper loop with $`\lambda = 1/2`$ shifted to the origin, whose initial physical polar impulse and angular momentum are $`P_z^{\mathrm{pole}} = 4\pi^2 q_b R^2`$ and $`J_z^{\mathrm{pole}} = -\frac{3}{2}\pi^2 q_b R^3`$ (corresponding to the moment normalized by $`R`$, $`J_z^{\mathrm{pole}}/R = -\frac{3}{2}\pi^2 q_b R^2`$, used in `POLE.md` and `PAIR.md`). Inside a ball of radius $`9`$ (where the base map is equatorial to $`O(1/R)`$), set $`u = x^2/4 + y^2 - 1`$, $`g_k(u) = \cos(2\pi k u)`$, $`d_k(u) = -\sin(2\pi k u)`$ on $`0 \le u \le 1`$ (smoothly cut off to $`1, 0`$ within $`1/(8k)`$ with no extra zeros), ball cutoff $`\chi`$ ($`1`$ on $`r \le 4`$, $`0`$ on $`r \ge 5`$), and for $`0 \le \xi \le 1`$:

```math
f_1 = 1 + \chi(g_k - 1), \qquad f_2 = \chi\bigl(z - \beta(\xi) d_k x y\bigr), \qquad \beta(\xi) = \frac{1 - 2\xi}{4}.
```

Choosing first $`R`$, then integer $`k > R^3`$, then sufficiently small $`\tau > 0`$ with $`\varepsilon = \tau^{3/2}`$, prescribe on $`B_5`$ the initial data $`(m_1, m_2)(0) = -\varepsilon f(0)`$, $`(\partial_t m_1, \partial_t m_2)(0) = -(\varepsilon/\tau)\partial_\xi f(0)`$ (positive $`Z`$ root, smooth meridional transition to the base equator on $`5.5 \le r \le 9`$, $`H = 0`$, uniform margin $`D > 0`$). By local quasilinear hyperbolic well-posedness around the smooth polar limit ($`\tau \downarrow 0`$), the exact free solution on $`0 \le t \le \tau`$ obeys $`-\varepsilon^{-1}(m_1, m_2)(t) = f(t/\tau) + O_{R, k}(\sqrt{\tau})`$ in $`C_x^1(B_5)`$, continuously tracking all $`2k + 1`$ regular north-pole loops with zero critical events and empty south pole. In physical units (matching Table 2; dividing $`\Delta J_z^{\mathrm{pole}}`$ by $`R`$ yields the form normalized by $`R`$ in `POLE.md (15)`), their limiting polar additions are

```math
\Delta P_z^{\mathrm{pole}} = 4\pi^2 q_b \sum_{j = 0}^{2k - 1} \sigma_j(1 + u_j) = 2\pi^2 q_b, \qquad \Delta J_z^{\mathrm{pole}} = -3\pi^2 q_b \beta \sum_{j = 0}^{2k - 1} (1 + u_j)^2,
```

where $`u_j = (2j + 1)/(4k)`$, $`\sigma_j = (-1)^{j + 1}`$, and $`\sum_{j = 0}^{2k - 1}(1 + u_j)^2 = 2k\bigl[\frac{7}{3} - \frac{1}{12(2k)^2}\bigr] > 2k`$. At $`t = \tau`$ ($`\xi = 1`$, $`\beta = -1/4`$), $`\Delta J_z^{\mathrm{pole}} > 0`$ outweighs the main loop's negative moment ($`-\frac{3}{2}\pi^2 q_b R^3`$) and **reverses the sign of the exact pole product**, while for sufficiently small $`\tau`$ the small-ball contribution to $`W, P_L, J_L`$ is bounded by a constant independent of $`R, k`$, so the window and every fixed-width cap retain their original sign.
   - *(Single regular loop counterexample at identical divergence-free momentum tests, Package 350 `ONE.md`.)* Take the planar $`\lambda = 0`$ smooth $`H = 0`$ closed loop of Paper XCII (Package 348 `RIBBON.md`, $`A = 2, B_0 = 1, R > 1`$, rescaled coordinates $`X_R = x/R, Y_R = y/R, u = X_R^2/4 + Y_R^2 - 1, v = z/R, \rho = \lvert u + iv\rvert`$, single regular north-pole ellipse $`x = 2R\cos b, y = R\sin b, z = 0`$, empty south pole) with twisted longitude addition $`\gamma = \delta X_R Y_R\eta(\rho)`$ ($`0 < \delta < \pi`$) and gradient momentum perturbation $`\Pi_p = q_b K + p\nabla_{S^2} f(N)`$ ($`f(N) = N_1\chi(N_3)`$, with smooth $`\chi`$ equal to one near the north pole and zero below a fixed positive height, $`p = \pm p_*`$, $`p_* > 0`$). Because $`\Pi_p - \Pi_0`$ shifts $`S`$ by the pure gradient $`-p\nabla_x f`$, **every** compact divergence-free momentum test coincides at $`t = 0`$ across $`\pm p_*`$, giving physical moments $`P_z = 4\pi^2 q_b R^2`$ and $`J_z = 6\pi^2 q_b \delta R \int_0^1 t\cos^2\theta(t)\,dt > 0`$, while $`J_z^{\mathrm{pole}}(0) = 0`$. With $`\ell = \theta'(0) > 0`$, $`d_1 = 1 + \ell^2(\cos^2 b + 4\sin^2 b)`$, $`d_2 = 1 + \ell^2`$, and $`h^2 = d_1 d_2 + p^2(d_1\cos^2\gamma + d_2\sin^2\gamma)`$, the exact initial vertical pole velocity is $`\dot z = \frac{p d_2\sin(\delta\sin 2b)}{\ell h}`$, yielding the exact free-evolution initial derivative

```math
\frac{d J_z^{\mathrm{pole}}}{dt}(0) = -3\pi q_b R^2 \int_0^{2\pi} \dot z\sin(2b)\,db, \qquad \mathrm{sgn}\,\dot J_z^{\mathrm{pole}}(0) = -\mathrm{sgn}\,p.
```

Global $`(E, W, P, J, Q_3)`$ match identically between $`+p_*`$ and $`-p_*`$ by the symmetry $`(x, y, z) \mapsto (x, -y, -z)`$ and target reflection $`\mathrm{diag}(1, -1, 1)`$ (with optional remote pure-rotor $`e_3`$ compensation matching the full vector $`Q`$). Local smooth well-posedness continues the **single** regular loop across $`t = 0`$ with strictly opposite pole-product signs for $`\pm p_*`$ (or crossing zero inside one solution) while the window sign remains positive (consistent with Theorem 2.2(1), `packet_350/TRACE.md (18)`, because $`J_z = O(R)`$ lacks a large margin over $`W`$).

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Tables 1–2)

**Table 1.** Single regular twisted planar loop initial polar-moment derivative $`\dot J_z^{\mathrm{pole}}(0)`$ at $`R = 4, \delta = 0.7, \ell = 1, q_b = 0.75`$ (`packet_350/raw/data.json`, `pole` block; 100% recomputed in pure Python stdlib including pseudo-inverse normal lift, periodic DFT spectral derivatives, central differences at $`h = 0.01, 0.005`$, and 120-point Gauss–Legendre analytic reference). Pure-stdlib verified max residuals across all Package 350 pure-PDE controls: 10 metric states $`D`$ $`\le 5.013 \times 10^{-16}`$, signed $`S`$ $`\le 1.111 \times 10^{-16}`$, mixed bound $`\lvert E\rvert \le w`$ `0`, north-pole-vanishing gradient pulse $`\Pi = q_b K + f(Z)(e_3 - Z N)`$ (Jacobian rate $`-f(1)\,\mathrm{tr}\,C/h`$) $`\le 1.388 \times 10^{-17}`$, normal lift $`\le 4.441 \times 10^{-16}`$, single-loop area-current rate $`\le 1.513 \times 10^{-12}`$, coarse difference $`\le 7.587 \times 10^{-8}`$, fine difference $`\le 1.897 \times 10^{-8}`$ (4× step-halving convergence).

| $`n`$ | $`p`$ | Area-current rate | Central diff. $`h = 0.01`$ | Central diff. $`h = 0.005`$ | Analytic formula |
|---|---|---|---|---|---|
| `40` | `0.31` | `-54.6844244721` | `-54.6844286208` | `-54.6844255093` | `-54.6844244722` |
| `40` | `-0.31` | `54.6844244721` | `54.6844286208` | `54.6844255093` | `54.6844244722` |
| `72` | `0.31` | `-54.6844244722` | `-54.6844286209` | `-54.6844255094` | `-54.6844244722` |
| `72` | `-0.31` | `54.6844244722` | `54.6844286209` | `54.6844255094` | `54.6844244722` |

**Table 2.** Multi-loop regular pole comparison family ($`2k = 160`$ small loops plus main loop at $`R = 4, q_b = 0.75`$, physical $`J_z`$ without dividing by $`R`$, i.e. $`R`$ times the moments normalized by $`R`$ in `POLE.md (15)`; `packet_350/raw/data.json`, `many` block; 100% recomputed in pure Python stdlib). Pure-stdlib verified max residuals: $`\Delta P_z^{\mathrm{pole}}`$ $`\le 3.480 \times 10^{-15}`$, $`\Delta J_z^{\mathrm{pole}}`$ $`\le 2.195 \times 10^{-16}`$; archived 3D volume quadrature (`integrals`, $`n = 40, 72`$) audited against 120-point Gauss–Legendre radial moment: colour mean $`\le 3.350 \times 10^{-11}`$, signed shape rate $`\le 3.350 \times 10^{-11}`$, shift vector residual $`\le 3.331 \times 10^{-16}`$, twist moment $`\le 2.708 \times 10^{-14}`$, two-grid volume discrepancy $`\le 3.350 \times 10^{-11}`$.

| $`n`$ | $`k`$ | $`\xi`$ | Small-loop $`\Delta P_z`$ | Small-loop $`\Delta J_z`$ | Total $`J_z`$ at $`R = 4`$ |
|---|---|---|---|---|---|
| `40` | `80` | `0` | `14.8044066` | `-2072.614033` | `-2783.22555` |
| `40` | `80` | `0.5` | `14.8044066` | `0` | `-710.6115169` |
| `40` | `80` | `1` | `14.8044066` | `2072.614033` | `1362.002516` |
| `72` | `80` | `0` | `14.8044066` | `-2072.614033` | `-2783.22555` |
| `72` | `80` | `0.5` | `14.8044066` | `0` | `-710.6115169` |
| `72` | `80` | `1` | `14.8044066` | `2072.614033` | `1362.002516` |

---

<a id="p317"></a>
[Source 317](../studies/LXXXIV.md#p317) · [Contents](#main)

## 5. Intrinsic Running-Pattern Charge, Window-Shape Dependence, Absolute-Summation Obstruction, and Stress-Trace Sign Dichotomy (Package 317)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Intrinsic Line-Integrated Profile Charge, Star-Shaped Window Dependence, and Momentum-Induced Absolute-Summation Equivalence):**
*Let $`N(t, x) = \mathcal{R}_3(a t)m(t, y)`$ ($`y = x - v t`$, $`m(t + T, y) = m(t, y)`$) be a smooth subsonic relative cycle ($`\lvert v\rvert < s = \sqrt{1 - a^2}`$, $`0 < a < 1`$, including rigid translation $`m = m(y)`$) of the unmodified $`\mathcal{L}_0`$ equation on $`\mathbb{R}^3`$ (arbitrary interior topology and polar zeros permitted) with $`D > 0`$, approaching the equatorial background uniformly with its first derivatives as $`r = \lvert y\rvert \to \infty`$, and having finite period-bounded work $`W = \int \bar{w}\,d^3y < \infty`$. Outside a sufficiently large ball write $`m = (\sqrt{1 - z^2}\cos\psi, \sqrt{1 - z^2}\sin\psi, z)`$, choosing the exterior phase branch with $`\psi(t, y) \to 0`$ as $`r = \lvert y\rvert \to \infty`$, and extend $`\psi`$ to any smooth $`T`$-periodic function $`f`$ inside.*

1. *(Global elliptic phase regularity and intrinsic $`L^1`$ profile budgets.) With $`D_t = \partial_t\rvert_y - v \cdot \nabla_y`$ and $`X^2 = \lvert D_t\psi\rvert^2 + \lvert\nabla\psi\rvert^2 + \lvert D_t z\rvert^2 + \lvert\nabla z\rvert^2 + z^2`$, finite quadratic work $`2 w_2 = s^{-3}(D_t f)^2 + s^{-1}\lvert\nabla f\rvert^2 + s^{-1}(D_t z)^2 + s\lvert\nabla z\rvert^2 + (a^2/s)z^2`$ places $`X^2 \in L^1`$, so the four renormalized profile densities*

```math
q_c = \overline{\delta q} + s^{-3} v \cdot \nabla\bar{f}, \qquad j_c = \bar{j} + s^{-1}\nabla\bar{f}, \qquad S_c = \bar{S} + q_b\nabla\bar{f}, \qquad T_c = \bar{T} + s I + q_b(v \cdot \nabla\bar{f})I
```

   *all lie in $`L^1(\mathbb{R}^3)`$ with integrals $`(Q_c, J_c, P_c, \mathcal{T}_c)`$ independent of the interior extension $`f`$. Setting $`B = I - v v^{\mathsf{T}}/s^2 > 0`$ and $`H = j_c - v q_c \in L^1 \cap L^2`$ ($`D_c = \int H`$), period-averaged charge conservation yields the global anisotropic elliptic equation*

```math
\mathrm{div}(B\nabla\bar{f}) = s\,\mathrm{div}\,H \qquad \Longrightarrow \qquad \hat{\bar{f}}(k) = -\frac{i s\,k \cdot \hat{H}(k)}{k^{\mathsf{T}} B k} \in L^2(\mathbb{R}^3),
```

   *forcing $`f \in L^2([0, T] \times \mathbb{R}^3)`$ and hence invariance of $`(Q_c, J_c, P_c, \mathcal{T}_c)`$ under replacing $`f`$ by any smooth colour coordinate sharing the same value and first differential at the background (such as $`m_2`$ or $`m_1 m_2`$). For $`v \neq 0`$, $`e = v/\lvert v\rvert`$, $`Q_c`$ admits the operational line-integral readout*

```math
Q_c = \int_{e^\perp} d^2 b\,\left[\lim_{L_\pm \to \infty}\int_{-L_-}^{L_+} \overline{\delta q}(b + \ell e)\,d\ell\right].
```

   *Applying the vanishing-integral theorem for divergence-free $`L^1`$ vectors to $`\bar{F} - v\bar{w}`$ and $`T_c - v \otimes S_c`$ yields the exact global profile identities ($`E_c = W + a Q_c`$):*

```math
P_c - a J_c = v W, \qquad \mathcal{T}_c = v \otimes P_c, \qquad a D_c = P_c - v E_c
```

   *(and for any non-constant rigid translation, $`W - v \cdot P_c = \int (L n)^{\mathsf{T}}\Lambda(L n) > 0`$ for any unit $`n \perp v`$). Along any smooth branch of rigid translations with $`\psi = O(r^{-2})`$ and $`(\nabla\psi, z, \nabla z, \Pi - q_b K) = O(r^{-3})`$ (together with parameter derivatives), the canonical functional $`\mathcal{A} = W - v \cdot P_c`$ obeys $`\partial_a\mathcal{A} = -Q_c`$ and $`\nabla_v\mathcal{A} = -P_c`$.*
2. *(Exact star-shaped window dependence and momentum criterion.) In Fourier space ($`k \neq 0`$), $`\widehat{\overline{\delta q}}(k) = \hat{q}_c(k) - (v \cdot k)(k \cdot \hat{H}(k))/(s^2 k^{\mathsf{T}} B k)`$, whose directional limits along $`k \perp v`$ and $`k \parallel v`$ differ by $`C = v \cdot D_c/(s^2 - \lvert v\rvert^2)`$. Writing $`\xi = B^{-1/2} y`$, $`r = \lvert\xi\rvert`$, $`n = \xi/r`$, $`\mu = n \cdot v/\lvert v\rvert`$, and taking any smooth non-increasing cutoff $`\chi_0(r e^{-h(n)})`$ ($`1`$ near $`0`$, compactly supported),*

```math
Q[h] = \lim_{R \to \infty}\int \chi_0\!\left(\frac{r}{R} e^{-h(n)}\right)\overline{\delta q}(y)\,dy = Q_c + C\left[-\frac{1}{3} + \frac{1}{4\pi}\int_{S^2}(3\mu^2 - 1)h(n)\,dn\right].
```

   *Choosing $`h(n) = \tau(3\mu^2 - 1)`$ yields $`Q[h] = Q_c + C(\frac{4}{5}\tau - \frac{1}{3})`$, attaining **every real number** whenever $`C \neq 0`$. Thus for $`v \neq 0`$, all smooth star-shaped windows agree on $`Q_c`$ if and only if $`P_c = v E_c`$ (at $`v = 0`$, $`C = 0`$ identically and every window gives $`Q_c`$). Conversely, on an open non-periodic time slice, the instantaneous time-derivative subtraction $`Q_t[f] = \int\chi(\delta q - s^{-3} D_t f)`$ and boundary subtraction $`Q_b[f] = \int\chi(\delta q + s^{-3} v \cdot \nabla f)`$ differ by $`Q_b[f] - Q_t[f] = s^{-3}\partial_t\rvert_y \int\chi f`$, which can remain non-zero even on infinite windows for distinct extensions $`f = m_2`$ vs. $`g = m_1 m_2`$, while far-field equatorial packets $`\Pi = (q_b + \lambda L^{-3} g(y/L))e_2`$ shift global $`\Delta Q = \lambda`$ at vanishing work cost $`\Delta W = (s^3\lambda^2/(2 L^3))\int g^2 + O(L^{-6})`$.*
3. *(Exact far-field dipole tail and absolute-summation equivalence for rigid translations.) If $`N`$ is a smooth subsonic rigid translation ($`m = m(y)`$, $`0 < \lvert v\rvert < s`$) with uniformly bounded far-field second derivatives, then exterior Caccioppoli energy decay ($`\int_{\lvert y\rvert > R} \lvert Y\rvert^2 = O(R^{-2}) \to O(R^{-3})`$), uniform Lipschitz interpolation ($`\sup_{\lvert y\rvert > R}\lvert Y\rvert = O(R^{-3/5})`$), and Calderon–Zygmund convolution on dyadic shells yield*

```math
\delta q(y) = s^{-2} v^{\mathsf{T}}\nabla^2 G_B(y)\,D_c + g(y), \qquad g \in L^1(\mathbb{R}^3), \qquad \int_{1 < \lvert y\rvert < R}\lvert\delta q\rvert\,dy = \frac{4\lvert C\rvert}{3\sqrt{3}}\log R + O(1),
```

   *establishing the sharp equivalence (extending the star-window formula also to sharp star-shaped boundaries $`r < R e^{h(n)}`$ with bounded $`h`$):*

```math
\delta q \in L^1(\mathbb{R}^3) \quad \Longleftrightarrow \quad P_c = v E_c.
```

**Theorem 5.2 (Pointwise Non-Negative Trace-Gap Identity and Exact Subsonic Sign Dichotomy):**
*At every point of any smooth $`\mathcal{L}_0`$ field on the live equatorial rotor $`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, let $`d = \sqrt{D}`$, $`p = \lvert\Pi\rvert`$, and $`\ell = \lambda_{\max}(\Lambda) \ge 1`$ (since $`\det\Lambda = 1`$). By the rank-one inverse identity $`\rho\Lambda = \mathrm{adj}\,A + \Pi\Pi^{\mathsf{T}}`$ on the two-dimensional tangent plane $`T_N S^2`$, one has $`\ell \ge (1 + p^2)/\rho`$ and $`p \ge q`$, giving the exact pointwise non-negative sum-of-squares decomposition:*

```math
g = \mathrm{tr}\,\Lambda - \left(s + \frac{1}{s}\right) - a^3\delta q + a^2 w = \frac{(1 - s\ell)^2}{\ell} + a^2\left(\ell - \frac{1 + p^2}{\rho}\right) + \frac{a^2}{\rho}\Bigl[(p - a\rho)^2 + (1 - s\rho)^2\Bigr] + 2 a^3(p - q) \ge 0,
```

*with equality $`g = 0`$ if and only if $`\rho = 1/s`$, $`p = q = a/s`$, $`L = 0`$, and $`N`$ lies on the exact equatorial rotor. Consequently, for any non-trivial smooth subsonic relative cycle of Theorem 5.1, $`G = \int \bar{g}\,d^3y > 0`$ is finite; defining the rotor-frame canonical momentum $`\Pi_{\mathrm{rot}} = \mathcal{R}_3(-a t)\Pi`$ and combining the exact local algebraic identities $`\mathrm{tr}\,T = \rho - 2 d - \mathrm{tr}\,\Lambda`$ and $`w = d - s + v \cdot S + \Pi_{\mathrm{rot}} \cdot \partial_t\rvert_y m`$ with $`\mathrm{tr}\,\mathcal{T}_c = v \cdot P_c`$ and $`a D_c = P_c - v E_c`$ yields*

```math
a s^2 Q_c = s^2 W - v \cdot P_c - 2 I + G, \qquad a(s^2 + \lvert v\rvert^2)Q_c = (s^2 - \lvert v\rvert^2)(W - a C) + G - 2 I,
```

*where $`I = \int\overline{\Pi_{\mathrm{rot}} \cdot \partial_t\rvert_y m - q_b\partial_t\rvert_y f}\,d^3y`$ ($`C = 0`$ at $`v = 0`$). This enforces a strict sign dichotomy:*
1. *(Rigid subsonic translations, $`I = 0`$.) If raw smooth windows are consistent ($`C = 0`$, i.e. $`P_c = v E_c`$), then the intrinsic profile charge is **strictly positive** with the quantitative lower bound*

```math
Q_c > \frac{s^2 - \lvert v\rvert^2}{a(s^2 + \lvert v\rvert^2)} W > 0.
```

   *Conversely, any non-positive intrinsic charge $`Q_c \le 0`$ forces a quantitatively large infrared window mismatch*

```math
C \ge \frac{W}{a} + \frac{G}{a(s^2 - \lvert v\rvert^2)} > \frac{W}{a},
```

   *and (under the far-field smoothness hypothesis of Theorem 5.1(3)) an absolute-sum logarithmic divergence coefficient strictly exceeding $`4 W/(3\sqrt{3} a)`$.*
2. *(Pulsating relative cycles, $`I \neq 0`$.) Window-independent raw charge ($`C = 0`$) with $`Q_c \le 0`$ requires strictly positive internal cycle work $`2 I \ge (s^2 - \lvert v\rvert^2) W + G`$. (On any finite window $`\chi`$, the right-hand side of the first global trace identity $`a s^2 Q_c = s^2 W - v \cdot P_c - 2 I + G`$ additionally loses the boundary stress-moment term $`\int y_j\partial_i\chi[(T_c)_{ij} - v_i(S_c)_j]`$, and open non-periodic evolutions carry further moment-derivative and endpoint terms, so finite-window residuals cannot be equated directly to $`I`$ or charge loss.)*

*Proof outline.* Expanding the right-hand side of $`g`$ gives $`\ell + 1/\ell + a^2\rho - 2 a^3 q - 2 s(1 + a^2) = \mathrm{tr}\,\Lambda - (s + 1/s) - a^3(q - a/s) + a^2(\rho - a q - s)`$, since $`s + 1/s + a^2 s - a^4/s = 2 s(1 + a^2)`$. Eliminating $`d`$ between $`\mathrm{tr}\,T = \rho - 2 d - \mathrm{tr}\,\Lambda`$ and $`w = d - s + v \cdot S + \Pi_{\mathrm{rot}} \cdot \partial_t\rvert_y m`$ gives $`\mathrm{tr}\,T + 2 w + \mathrm{tr}\,\Lambda - (\rho - 2 s) = 2 v \cdot S + 2\Pi_{\mathrm{rot}} \cdot \partial_t\rvert_y m`$. Re-expressing $`\mathrm{tr}\,\Lambda`$ via $`g`$, subtracting the background constants together with the matching $`L^1`$ phase-gradient counterterms (which combine to $`3 q_b v \cdot \nabla\bar{f}`$, exactly matching $`\mathrm{tr}\,T_c`$), integrating over $`\mathbb{R}^3`$, and substituting $`\mathrm{tr}\,\mathcal{T}_c = v \cdot P_c`$ gives $`a s^2 Q_c = s^2 W - v \cdot P_c - 2 I + G`$. Substituting $`v \cdot P_c = \lvert v\rvert^2(W + a Q_c) + a(s^2 - \lvert v\rvert^2) C`$ from $`a D_c = P_c - v E_c`$ yields the boxed identity immediately. $`\square`$

### Tier II — Primary-Archive & Independent Pure-Stdlib Verified Certificates (Package 317)

*Table 10. Star-shaped deformed window limit $`Q[h] = Q_c + C(\frac{4}{5}\tau - \frac{1}{3})`$ at $`R = 1000`$ ($`Q_c = 1`$, $`C \in \{3, -3, 0\}`$, $`\tau \in \{-1, 0, +1\}`$), comparing verbatim `32`-node and `64`-node quadratures from `packet_317/TABLES.md` against independent pure-stdlib `96`-node Gauss–Legendre integration of the exact boundary-derivative representation and the exact $`R \to \infty`$ limit. Across all `54` star-window configurations ($`R \in \{10, 100, 1000\}`$, $`n \in \{32, 64\}`$): `32`-node and `64`-node quadrature errors $`\le 9.165 \times 10^{-14}`$ and $`\le 8.549 \times 10^{-15}`$, $`R = 1000`$ asymptotic error $`\le 4.257 \times 10^{-5}`$, and piecewise `96`-node Gauss–Legendre verification of the logarithmic absolute-sum constant $`\int_0^1 \lvert 3\mu^2 - 1\rvert\,d\mu = 4/(3\sqrt{3})`$ exact to $`\le 4.441 \times 10^{-16}`$.*

| $`C`$ | $`\tau`$ | $`Q_{32}`$ (archive) | $`Q_{64}`$ (archive) | $`Q_{96}`$ (ref.) | Exact Limit | $`Q_{64} - \mathrm{Lim}`$ |
|---|---|---|---|---|---|---|
| `3` | `-1` | `-2.39997275` | `-2.39997275` | `-2.39997275` | `-2.4` | `2.7249675e-05` |
| `3` | `0` | `7.918665723e-14` | `-1.45716772e-16` | `4.215378047e-16` | `0` | `-1.4571677e-16` |
| `3` | `1` | `2.399992468` | `2.399992468` | `2.399992468` | `2.4` | `-7.5319702e-06` |
| `-3` | `-1` | `4.399957432` | `4.399957432` | `4.399957432` | `4.4` | `-4.256781e-05` |
| `-3` | `0` | `1.999997` | `1.999997` | `1.999997` | `2` | `-2.9999963e-06` |
| `-3` | `1` | `-0.4000004838` | `-0.4000004838` | `-0.4000004838` | `-0.4` | `-4.838061e-07` |
| `0` | `-1` | `0.9999923409` | `0.9999923409` | `0.9999923409` | `1` | `-7.6590675e-06` |
| `0` | `0` | `0.9999985` | `0.9999985` | `0.9999985` | `1` | `-1.4999981e-06` |
| `0` | `1` | `0.9999959921` | `0.9999959921` | `0.9999959921` | `1` | `-4.0078881e-06` |

*Table 11. Independent pure-stdlib verification of the pointwise non-negative trace-gap identity $`g = \mathrm{tr}\,\Lambda - (s + 1/s) - a^3\delta q + a^2 w \ge 0`$ and second-order central-difference convergence of the pointwise canonical action density derivative $`-\partial_a a_{\mathcal{A}} = q_c`$ ($`a_{\mathcal{A}} = \rho - s - a q - v \cdot (S + q_b\nabla f)`$, whose spatial integral is $`\mathcal{A} = W - v \cdot P_c`$ obeying $`-\partial_a\mathcal{A} = Q_c`$) across all `12` generic moving jets ($`i = 1, \dots, 12`$, $`a = 1/4`$, $`v = 0.45 e_3`$, $`h \in \{0.002, 0.001\}`$), matching all verbatim error caps in `packet_317/TABLES.md`: sum-of-squares trace-gap identity error $`\le 4.441 \times 10^{-16}`$, determinant identity $`D = (\det A/\rho)^2`$ error $`\le 3.553 \times 10^{-15}`$, coarse FD error $`\le 4.995 \times 10^{-7}`$, and fine FD error $`\le 1.249 \times 10^{-7}`$ (clean `4×` second-order refinement across every jet).*

| $`i`$ | $`D`$ | $`g \ge 0`$ | Exact $`-\partial_a a_{\mathcal{A}}`$ | Coarse Err. ($`0.002`$) | Fine Err. ($`0.001`$) | Ratio |
|---|---|---|---|---|---|---|
| `1` | `1.535802161` | `0.3219492828` | `-1.082168495` | `4.99416e-07` | `1.24854e-07` | `4.00001` |
| `2` | `2.417758375` | `0.1248355846` | `-0.9031906695` | `4.11283e-07` | `1.02821e-07` | `4.00001` |
| `3` | `3.055188771` | `0.2825631327` | `-0.7234021601` | `3.23151e-07` | `8.07875e-08` | `4.00002` |
| `4` | `2.976986184` | `0.5827295774` | `-0.5449697859` | `2.35019e-07` | `5.87546e-08` | `4.00001` |
| `5` | `4.550090435` | `0.1157908976` | `-0.3701509198` | `1.46887e-07` | `3.67215e-08` | `4.00002` |
| `6` | `2.948417279` | `0.3122363744` | `-0.2013682467` | `5.87542e-08` | `1.46886e-08` | `3.99998` |
| `7` | `4.984502846` | `0.1872629731` | `-0.04131182236` | `2.93781e-08` | `7.34445e-09` | `4.00004` |
| `8` | `8.038019159` | `0.3586640994` | `0.1069080168` | `1.1751e-07` | `2.93775e-08` | `4.00001` |
| `9` | `4.192826409` | `0.5062708673` | `0.2395090805` | `2.05643e-07` | `5.14108e-08` | `4` |
| `10` | `8.705265993` | `0.3718506175` | `0.3515772975` | `2.93775e-07` | `7.34434e-08` | `4.00002` |
| `11` | `14.76033839` | `0.4598500016` | `0.4361034014` | `3.81907e-07` | `9.54763e-08` | `4.00002` |
| `12` | `8.43715564` | `0.4867071183` | `0.4815209069` | `4.7004e-07` | `1.17509e-07` | `4.00001` |

---

<a id="p320"></a>
[Source 320](../studies/LXXXV.md#p320) · [Contents](#main)

## 4. Operational Inertia, Free-Recoil Action Floor, Exact Planar Moving Breathers with Opposite Slopes, and Slice-Kick Convexity (Package 320)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Open-Region Centroid Law, Three Operational Inertias, Longitudinal Current-Derivative Sign Criterion, and Free-Recoil Action-Loss Floor):**
*On the fixed live rotor $`0 < a < 1`$ ($`s = \sqrt{1 - a^2}`$) in open three-dimensional space:*

1. *(Non-closed open-region centroid law.) For any smooth translating domain $`\Omega(t)`$ moving at velocity $`U(t)`$ with $`W_\Omega = \int_\Omega w > 0`$, $`P_\Omega = \int_\Omega p`$, $`J_\Omega = \int_\Omega h`$, work centroid $`X = W_\Omega^{-1}\int_\Omega x w`$, $`u = \dot{X}`$, and boundary work flux $`b = (F - U w) \cdot n`$, the exact local conservation laws $`\partial_t p_i + \partial_j B_{ji} = 0`$, $`w_t + \mathrm{div}\,F = 0`$, $`F = p - a h`$ imply*

```math
W_\Omega \dot{X} = P_\Omega - a J_\Omega - \oint_{\partial\Omega} (x - X) b, \qquad W_\Omega \dot{u} = -\oint_{\partial\Omega}(B^{\mathsf{T}} n - p\,U \cdot n) - a\dot{J}_\Omega - \partial_t\oint_{\partial\Omega}(x - X) b + u\oint_{\partial\Omega} b,
```

   *which does not close on $`X`$ even when $`\dot{P}_\Omega = 0`$ and $`\oint b = 0`$.*

2. *(Three operational inertias and longitudinal current-derivative criterion.) On a smooth subsonic 3D cycle family at fixed $`a`$, $`dW = v \cdot dP_c + \omega\,d\mathcal{I}`$ yields the constant-action and constant-frequency inverse inertia tensors*

```math
K_{\mathcal{I}} = \left(\frac{\partial v}{\partial P_c}\right)_{\mathcal{I}} = W_{PP}, \qquad K_\omega = K_{\mathcal{I}} - \frac{W_{P\mathcal{I}} W_{\mathcal{I}P}}{W_{\mathcal{I}\mathcal{I}}} \quad (W_{\mathcal{I}\mathcal{I}} \neq 0),
```

   *while rigid spatial rotation of a single moving cycle ($`u = \lvert v\rvert > 0`$, $`n = v/u`$, $`P_c = P_\parallel n`$) fixes the exact transverse inertia without varying speed magnitude:*

```math
M_\perp = \frac{P_\parallel}{u} = W + a Q_c + \frac{a(n \cdot D_c)}{u},
```

   *which equals $`E_c > 0`$ whenever $`D_c = 0`$ and $`s^2 \ge 1/3`$ (Theorem 3.2(2)). Differentiating $`P = v W + a J`$ along a fixed longitudinal axis ($`P = P_{c,z}`$, $`J = [h_z]`$, $`D = J - v Q_c`$) gives $`W\,dv = (1 - v^2) dP - a\,dJ - v\omega\,d\mathcal{I}`$ and $`E_c\,dv = (1 - v^2) dP - a(dD + v\,dQ_c) - v\omega\,d\mathcal{I}`$; hence at fixed action,*

```math
\left(\frac{\partial v}{\partial P}\right)_{\mathcal{I}} < 0 \quad \Longleftrightarrow \quad a\left(\frac{\partial J}{\partial P}\right)_{\mathcal{I}} > 1 - v^2.
```

   *In particular, on any branch with $`s^2 \ge 1/3`$, $`D = 0`$, $`dQ_c = 0`$, and $`d\mathcal{I} = 0`$, longitudinal inertia is strictly positive: $`M_\parallel = E_c/(1 - v^2) > 0`$.*

3. *(Free-recoil action-loss floor.) Comparing an incoming and outgoing exact subsonic 3D cycle on the same rotor separated by weak waves ($`s\lvert P_{\mathrm{w}}\rvert \le W_{\mathrm{w}}`$), asymptotic additivity of $`W`$ and $`P_c`$ implies the first two inequalities below; moreover, whenever the two asymptotic states are connected by a smooth segment in joint branch coordinates $`(P_c, \mathcal{I})`$ with segment-averaged derivatives $`\bar{v}`$ and $`\bar{\omega}`$ satisfying $`\Delta W = \bar{v} \cdot \Delta P_c + \bar{\omega}\,\Delta\mathcal{I}`$, the third inequality follows:*

```math
2 W_{\mathrm{in}} \ge s\lvert\Delta P_c\rvert + \Delta W, \qquad 2 W_{\mathrm{out}} \ge s\lvert\Delta P_c\rvert - \Delta W, \qquad 2 W_{\mathrm{in}} - \bar{\omega}\,\Delta\mathcal{I} \ge (s - \sup\lvert v\rvert)\lvert\Delta P_c\rvert.
```

   *Consequently, along any smooth constant-action branch with $`\lvert v\rvert \le s - \delta`$, purely radiative recoil ($`W_{\mathrm{in}} = 0`$) is strictly impossible ($`\Delta P_c = 0`$) regardless of the sign of $`W_{PP}`$; any spontaneous recoil ($`W_{\mathrm{in}} = 0`$) forces first-order internal action loss $`-\bar{\omega}\,\Delta\mathcal{I} \ge (s - \sup\lvert v\rvert)\lvert\Delta P_c\rvert`$, and rotating direction at constant speed magnitude requires incoming wave work $`W_{\mathrm{in}} \ge \frac{1}{2} s\lvert\Delta P_c\rvert`$.*

**Theorem 4.2 (Exact Planar Moving Breathers, Characteristic Phase-Closing Fronts, Opposite-Slope Realization at Identical $`(Q, W, v, S=0)`$, and Instantaneous Kick Convexity):**

1. *(Exact planar moving breather family.) On one open spatial axis $`x`$ (uniform along two transverse periodic coordinates; all integrals per unit transverse area), rescale $`T = a t`$, $`X_{\mathrm{pl}} = a x/s`$ and reconstruct an oriented orthonormal triad $`(n, e, h_{\mathrm{tri}} = n \times e)`$ from any solution of $`\Theta_{TT} - \Theta_{X_{\mathrm{pl}}X_{\mathrm{pl}}} + \sin\Theta\cos\Theta = 0`$ via $`n_T = \cos\Theta\,e`$, $`n_{X_{\mathrm{pl}}} = \sin\Theta\,h_{\mathrm{tri}}`$, $`e_T = -\cos\Theta\,n + \Theta_{X_{\mathrm{pl}}} h_{\mathrm{tri}}`$, $`e_{X_{\mathrm{pl}}} = \Theta_T h_{\mathrm{tri}}`$. Every such map solves the full $`\mathcal{L}_0`$ Euler–Lagrange equations with $`d = (s^2 + a^2\sin^2\Theta)/s \ge s`$, $`\rho = 1/s`$, and $`S = 0`$ identically pointwise. For any $`0 < k < 1`$ ($`\Omega = \sqrt{1 - k^2}`$) and $`\lvert b\rvert < 1`$ ($`\gamma = (1 - b^2)^{-1/2}`$, $`l = \gamma b`$, $`D_0 = k^2 + l^2`$), the boosted breather angle*

```math
\tau = \gamma(T - b X_{\mathrm{pl}}), \qquad \xi = \gamma(X_{\mathrm{pl}} - b T), \qquad \Theta = 2\arctan\!\left(\frac{k\sin(\Omega\tau)}{\Omega\cosh(k\xi)}\right)
```

   *reconstructs (with left asymptotic rotor $`R_3(T) e_1`$) an exact moving relative cycle of speed $`v = s b`$ and angular frequency $`\omega = a\Omega/\gamma`$, with exact physical charge, work, asymptotic phase jump, action, and boundary-term first law (at fixed $`a`$):*

```math
Q = -\frac{4\gamma k}{D_0}, \qquad W = -a Q, \qquad E = P = 0, \qquad \Delta = -4\arctan\!\left(\frac{l}{k}\right), \qquad \mathcal{I} = \frac{4 k\Omega}{D_0}, \qquad dW = \omega\,d\mathcal{I} + v\,dP_* \quad (P_* = q_b\Delta).
```

2. *(Exact characteristic phase-closing fronts and opposite-slope realization.) Choosing two smooth compactly supported characteristic profiles $`A(t + \sigma), B(t - \sigma) \in (0, 1)`$ equal to $`s`$ outside compacts (with primitives $`H_i, G_i`$ of $`i - s, \sqrt{1 - i^2} - a`$ and right limits $`h_i, g_i`$ satisfying the strict circle-concavity admissibility $`s h_i + a g_i < 0`$), the reparametrization*

```math
x = s\sigma + \frac{H_A - H_B}{2}, \qquad T = a t + \frac{G_A + G_B}{2} - \frac{g_B}{2}, \qquad X_{\mathrm{pl}} = a\sigma + \frac{G_A - G_B}{2} + X_0, \qquad g_A - g_B = -2\Delta
```

   *solves unmodified $`\mathcal{L}_0`$ with identical background rotors at both spatial infinities, exact front budgets $`E_i = -h_i/(2s)`$, $`P_A = -s E_A`$, $`P_B = s E_B`$, $`Q_i = a E_i + g_i/2`$, $`W_i = s^2 E_i - a g_i/2`$, and total momentum $`P_{\mathrm{total}} = P_* + (W_B - W_A)/s`$. Setting $`g_A = -\Delta, g_B = \Delta`$ admits both an equal-work protocol ($`W_A = W_B = \delta > 0 \implies P_{\mathrm{total}} = P_*`$) and an equal-energy protocol ($`E_A = E_B = e`$, $`2 s^2 e > a\lvert\Delta\rvert \implies P_{\mathrm{total}} = 0`$). Parametrizing by $`\phi = \arctan(l/k) \in (-\pi/2, \pi/2)`$ and $`R = -Q = \sqrt{\mathcal{I}^2 + 16\cos^2\phi}`$ ($`W = a R`$, $`P_* = -4 a\phi/s`$, $`\omega = a\mathcal{I}/R`$, $`v = 4 s\sin\phi\cos\phi/R`$), the equal-work differential inverse inertias are*

```math
K_{\mathcal{I}} = \left.\frac{\partial v}{\partial P_*}\right|_{\mathcal{I}} = -\frac{s^2}{a R}\left(\cos 2\phi + \frac{16\sin^2\phi\cos^2\phi}{R^2}\right), \qquad K_\omega = -\frac{s^2}{4a}\sqrt{1 - (\omega/a)^2}\cos\phi, \qquad K_Q = -\frac{s^2}{a R}\cos 2\phi.
```

   *At $`R = 4`$ and $`\phi \in \{\pi/6, \pi/3\}`$, two exact cycles on every $`0 < a < 1`$ share identical $`Q = -4`$, $`W = 4a`$, $`v = s\sqrt{3}/4`$, and $`S = 0`$, yet exhibit **strictly opposite constant-action inverse inertias**:*

```math
\phi = \frac{\pi}{6}:\ \left(\mathcal{I},\ \frac{\omega}{a},\ \frac{a K_{\mathcal{I}}}{s^2},\ \frac{a K_\omega}{s^2},\ \frac{a K_Q}{s^2}\right) = \left(2,\ \frac{1}{2},\ -\frac{11}{64},\ -\frac{3}{16},\ -\frac{1}{8}\right),
```

```math
\phi = \frac{\pi}{3}:\ \left(\mathcal{I},\ \frac{\omega}{a},\ \frac{a K_{\mathcal{I}}}{s^2},\ \frac{a K_\omega}{s^2},\ \frac{a K_Q}{s^2}\right) = \left(2\sqrt{3},\ \frac{\sqrt{3}}{2},\ +\frac{5}{64},\ -\frac{1}{16},\ +\frac{1}{8}\right),
```

   *proving that negative axial charge does not fix a universal sign for differential inertia inside $`\mathcal{L}_0`$ (while additional compactly supported characteristic fronts passing over the core leave $`k, b, \omega, \mathcal{I}`$ asymptotically unchanged).*

3. *(Strict convexity of instantaneous fixed $`N`$ momentum kicks.) On any fixed $`N`$ initial slice ($`A = I + L L^{\mathsf{T}}`$), the Hamiltonian density $`\rho = \sqrt{\det A + \Pi^{\mathsf{T}} A \Pi}`$ has strictly positive-definite momentum Hessian*

```math
C = \rho_{\Pi\Pi} = \frac{A}{\rho} - \frac{(A\Pi)(A\Pi)^{\mathsf{T}}}{\rho^3} \succeq \frac{(\det A) A}{\rho^3} > 0.
```

   *Hence any tangent momentum perturbation $`\pi`$ constrained to $`dQ = \int K \cdot \pi = 0`$ and $`dW - v_* dP = \int Y \cdot \pi = 0`$ ($`X = N_z`$, $`Y = N_t - a K + v_* X`$) with $`dP = -\int X \cdot \pi \neq 0`$ incurs a strictly positive second-order work cost $`\frac{1}{2}\int\pi^{\mathsf{T}} C\pi \ge (dP)^2/[2\inf_{\lambda,\mu}\int(X - \lambda K - \mu Y)^{\mathsf{T}} C^{-1}(X - \lambda K - \mu Y)]`$, independent of the sign of the established-branch inverse inertia $`K_{\mathcal{I}}`$ once $`N`$ evolves freely.*

### Tier II — Primary-Archive Verified Numerical Certificates (Tables 6–8)

At $`a = 0.25`$, Tables 6–8 bind all three exact control suites of `packet_320/raw/exact.json` (and independently recompute every RK4 frame ODE trajectory and Gauss–Legendre breather action in pure Python stdlib): Table 6 confirms the frame rotation $`R_3(\Delta)`$, orthogonality, charge $`Q = -4`$, action $`\mathcal{I} \in \{2, 2\sqrt{3}\}`$, and period-averaged $`\mathcal{A} = [s - d] \in \{-0.75, -0.25\}`$ across `2400` and `4800` RK4 steps; Table 7 confirms the exact opposite slopes $`-11/64`$ vs. $`+5/64`$ and `4×` second-order convergence of both the boundary first law and all three inverse inertias; and Table 8 confirms both equal-work ($`P_{\mathrm{total}} = P_*`$) and equal-energy ($`P_{\mathrm{total}} = 0`$) characteristic front closures.

*Table 6. Exact planar moving-breather RK4 frame-ODE (`2400`/`4800` steps) and 12-node Gauss–Legendre action (`48`/`96` phases) reconstruction (`packet_320/raw/exact.json`, $`a = 0.25`$, $`\phi = j\pi/6`$; pure-stdlib RK4 match $`\le 7.772 \times 10^{-15}`$, action match $`\le 6.662 \times 10^{-16}`$; at `4800` steps, rotation error $`\le 3.904 \times 10^{-9}`$, orthogonality error $`\le 6.545 \times 10^{-11}`$, $`Q`$ error $`\le 1.783 \times 10^{-9}`$, $`\mathcal{I}`$ error $`\le 3.565 \times 10^{-9}`$).*

| Branch $`j`$ | Steps | Rot. Err. | Orth. Err. | $`Q`$ | $`\mathcal{I}`$ | $`\mathcal{A} = [s - d]`$ |
|---|---|---|---|---|---|---|
| `1` | `2400` | `1.5103005e-08` | `1.3373193e-09` | `-4.000000033` | `2.000000066` | `-0.75` |
| `1` | `4800` | `1.2610124e-09` | `4.1807224e-11` | `-4.000000002` | `2.000000004` | `-0.75` |
| `2` | `2400` | `1.9796265e-08` | `2.0934248e-09` | `-3.999999985` | `3.464101598` | `-0.25` |
| `2` | `4800` | `3.9033961e-09` | `6.5440764e-11` | `-3.999999999` | `3.464101614` | `-0.25` |
| `-2` | `2400` | `1.9796265e-08` | `2.0934248e-09` | `-3.999999985` | `3.464101598` | `-0.25` |
| `-2` | `4800` | `3.9033961e-09` | `6.5440764e-11` | `-3.999999999` | `3.464101614` | `-0.25` |

*Table 7. Finite-difference opposite-slope verification in units of $`a K/s^2`$ at common $`(Q = -4, W = 1, \lvert v\rvert = s\sqrt{3}/4, S = 0)`$ ($`v = +s\sqrt{3}/4`$ for $`j \in \{1, 2\}`$, $`v = -s\sqrt{3}/4`$ for $`j = -2`$; `packet_320/raw/exact.json`, $`a = 0.25`$; state identities $`\le 1.111 \times 10^{-15}`$, fixed-invariant error $`\le 2.665 \times 10^{-15}`$, first-law error refining `4×` from $`\le 3.451 \times 10^{-7}`$ to $`\le 8.626 \times 10^{-8}`$, slope error refining `4×` from $`\le 8.480 \times 10^{-8}`$ to $`\le 2.120 \times 10^{-8}`$).*

| Branch $`j`$ | Step $`\delta\phi`$ | $`a K_{\mathcal{I}} / s^2`$ | $`a K_\omega / s^2`$ | $`a K_Q / s^2`$ | First-Law Err. | Slope Err. |
|---|---|---|---|---|---|---|
| `1` | `0.001` | `-0.1718749152` | `-0.1874999688` | `-0.1249999167` | `1.35387e-07` | `8.47982e-08` |
| `1` | `0.0005` | `-0.1718749788` | `-0.1874999922` | `-0.1249999792` | `3.38469e-08` | `2.11995e-08` |
| `2` | `0.001` | `0.07812505876` | `-0.06249998958` | `0.1249999167` | `3.45018e-07` | `8.33333e-08` |
| `2` | `0.0005` | `0.07812501469` | `-0.0624999974` | `0.1249999792` | `8.62545e-08` | `2.08333e-08` |
| `-2` | `0.001` | `0.07812505876` | `-0.06249998958` | `0.1249999167` | `3.45018e-07` | `8.33333e-08` |
| `-2` | `0.0005` | `0.07812501469` | `-0.0624999974` | `0.1249999792` | `8.62545e-08` | `2.08333e-08` |

*Table 8. Characteristic phase-closing front budget certificates (`packet_320/raw/exact.json`, $`a = 0.25`$, equal-work $`W_A = W_B = 0.01`$ vs. equal-energy $`E_A = E_B = 3 a/s^2`$; admissibility $`s h_i + a g_i < 0`$ holds strictly on all 12 fronts, and all front-budget identities hold to $`\le 2.221 \times 10^{-16}`$).*

| Branch $`j`$ | Protocol | $`g_A`$ | $`h_A`$ | $`W_A`$ | $`W_B`$ | $`P_{\mathrm{total}}`$ | Max Abs. Err. |
|---|---|---|---|---|---|---|---|
| `1` | equal-work | `2.094395102` | `-0.5614264013` | `0.01` | `0.01` | `-0.5407704901` | `3.81639e-17` |
| `1` | equal-energy | `2.094395102` | `-1.549193338` | `0.4882006122` | `1.011799388` | `0` | `5.55112e-17` |
| `2` | equal-work | `4.188790205` | `-1.102196891` | `0.01` | `0.01` | `-1.08154098` | `1.2837e-16` |
| `2` | equal-energy | `4.188790205` | `-1.549193338` | `0.2264012244` | `1.273598776` | `0` | `2.22045e-16` |
| `-2` | equal-work | `-4.188790205` | `1.060885069` | `0.01` | `0.01` | `1.08154098` | `1.2837e-16` |
| `-2` | equal-energy | `-4.188790205` | `-1.549193338` | `1.273598776` | `0.2264012244` | `0` | `2.22045e-16` |

---

<a id="p351"></a>
[Source 351](../studies/XCIII.md#p351) · [Contents](#main)

## 3. Exact Finite-Horizon Acoustic Charge Subtraction and Moving-Aperture Sign Reversal (Package 351)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Exact Nonlinear Acoustic Subtraction, Finite-Horizon Error Budget, Moving-Aperture Sign Reversal, and Reverse-Limit Emptying):**
*Work in unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ over the uniform equatorial rotor ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$) with local densities and fluxes $`(\rho, j)`$, $`(e, S)`$, $`(w, F) = (e - a\rho, S - aj)`$, and acoustic wave operator $`\mathcal{B} = \partial_t^2 - s^2\Delta`$.*

1. *(Exact nonlinear acoustic identities and two-shell finite-horizon subtraction.) On every smooth regular solution,*

```math
\mathcal{B} e = \partial_i\partial_j \Sigma_{ij}, \qquad a\mathcal{B}\rho = \partial_i\partial_j \Sigma_{ij} - \mathcal{B} w, \qquad \Sigma = T - s^2 e I = G - b_{\mathrm{ac}} I, \qquad b_{\mathrm{ac}} = d_{\mathrm{det}} + s^2 h - 2s.
```

> [Line omitted in this extract.]

```math
b_{\mathrm{ac}} = \frac{(d_{\mathrm{det}} - s)^2 + s^2(\det C - 1)}{d_{\mathrm{det}}} \ge 0, \qquad 2w - b_{\mathrm{ac}} = \frac{\lvert\Pi - a h K\rvert^2 + \lvert S\rvert^2}{h} + a^2 h N_3^2 \ge 0, \qquad \|\Sigma\|_{\mathrm{op}} \le 2w.
```

   *For a smooth compactly supported mask $`\chi`$ at $`t = 0`$, let $`H_\tau(x) = \tau\int_{S^2} \chi(x + s\tau n)\frac{d\Omega_n}{4\pi}`$ ($`\tau \ge 0`$), $`C_\tau = \partial_\tau H_\tau`$, and for $`\sigma \in \{-1, +1\}`$ define the free acoustic forecast from slice $`\sigma T`$ and subtracted readout:*

```math
A_\sigma(f, g) = \int \bigl[C_T f - \sigma\nabla H_T\cdot g\bigr](\sigma T, x)\,dx, \qquad \mathcal{Q}_\sigma = \int \chi\rho(0) - A_\sigma(\rho, j).
```

   *Then every smooth solution between times $`0`$ and $`\sigma T`$ obeys the exact identity*

```math
a\mathcal{Q}_\sigma = -\int \chi w(0) + A_\sigma(w, F) + \int_0^T d\tau \int \Sigma(\sigma\tau, x) : \nabla^2 H_\tau(x)\,dx.
```

   *Consequently, adding any homogeneous linear acoustic solution $`(\rho_{\mathrm{rad}}, j_{\mathrm{rad}})`$ ($`\mathcal{B}\rho_{\mathrm{rad}} = 0`$, $`\partial_t\rho_{\mathrm{rad}} + \mathrm{div}\,j_{\mathrm{rad}} = 0`$) to the records leaves both $`\mathcal{Q}_-`$ and $`\mathcal{Q}_+`$ identically unchanged even under overlap (and for finite-amplitude unidirectional equatorial phase waves $`at + f(x_1 - st)`$ with $`s + a f' > 0`$, $`\mathcal{Q}_\sigma \equiv 0`$). Restricting the right-hand side to a chosen spacetime domain leaves an omitted-region charge uncertainty bounded by $`\frac{1}{a}\bigl[\int_{R_0}\lvert\chi\rvert w + \int_{R_T}(\lvert C_T\rvert + \lvert\nabla H_T\rvert)w + 2\int_0^T\int_{R_\tau}\|\nabla^2 H_\tau\|_* w\bigr]`$ (where $`\|\cdot\|_*`$ is the sum of absolute eigenvalues), without any small-field hypothesis.*

> [Line omitted in this extract.]

```math
w_2 = \frac{Z_t^2 + s^2\lvert\nabla Z\rvert^2 + a^2 Z^2}{2s}, \qquad F_2 = -s Z_t\nabla Z, \qquad \Sigma_2 = s(\nabla Z \otimes \nabla Z - \lvert\nabla Z\rvert^2 I), \qquad \mathcal{B} e_2 = s\bigl[(\Delta Z)^2 - \lvert\nabla^2 Z\rvert^2\bigr],
```

   *with $`a\rho_2 = e_2 - w_2`$, $`e_2(0) = w_2(0)`$, $`e_{2, t}(0) = \mathrm{div}(Z_1\nabla Z_0/s)`$. Take the wide single-carrier packet $`Z_0 = L^{-3/2} A(x/L)\cos(k\cdot x)`$, $`Z_1 = L^{-3/2}\omega A(x/L)\sin(k\cdot x)`$ ($`A \in C_c^\infty(\mathbb{R}^3)\setminus\{0\}`$, $`\omega = \sqrt{a^2 + s^2\lvert k\rvert^2}`$, $`v = s^2 k/\omega`$, $`\lvert v\rvert < s`$, $`W_0(y) = \omega^2 A(y)^2/(2s)`$, $`W_v(y) = W_0(y - v\tau)`$, $`W_* = \int W_0`$). On $`t = L\tau, x = Ly`$ in the ordered limit $`\lim_{L\to\infty}\lim_{\varepsilon\to 0}`$, with axis $`3`$ along $`v`$, $`\gamma_v = 1 - \lvert v\rvert^2/s^2`$, $`C_v = \lvert v\rvert^2/s^4`$, and Fourier multiplier $`\widehat{\mathcal{P}_{\gamma_v} f}(p) = \frac{\lvert p_\perp\rvert^2}{\lvert p_\perp\rvert^2 + \gamma_v p_3^2}\hat f(p)`$, once the initial acoustic front clears ($`(s - \lvert v\rvert)\tau > R + r_0`$ for $`\mathrm{supp}\,W_0 \subset B_{r_0}`$ and test mask in $`B_R(v\tau)`$), the rescaled densities converge weakly against smooth masks in this cleared region, with $`L^3 e_2(L\tau,Ly)\rightharpoonup C_v\mathcal{P}_{\gamma_v} W_v`$ and $`L^3\rho_2(L\tau,Ly)\rightharpoonup\rho_{\mathrm{near}}`$, where $`\rho_{\mathrm{near}} = (C_v\mathcal{P}_{\gamma_v} W_v - W_v)/a`$. For every smooth compactly supported ellipsoidal-plateau mask $`\chi(y) = f(\lvert D_{\mathrm{ell}}^{-1}(y - y_c)\rvert)`$ ($`D_{\mathrm{ell}} = \mathrm{diag}(B, B, \sqrt{\gamma_v}\,B\lambda)`$, $`B, \lambda > 0`$, $`f \equiv 1`$ on $`[0, 1]`$) whose plateau interior contains $`\mathrm{supp}\,W_v`$, the scaled limiting charge $`Q(\lambda) = \lim_{L\to\infty}\lim_{\varepsilon\to 0}\varepsilon^{-2}\int\chi(x/L)\rho(L\tau, x)\,dx = \int\chi(y)\rho_{\mathrm{near}}(y)\,dy`$ obeys*

```math
\frac{a Q(\lambda)}{W_*} = C_v\bigl[1 - N_{\mathrm{ell}}(\lambda)\bigr] - 1, \qquad N_{\mathrm{ell}}(\lambda) = \int_0^1 \frac{u^2\,du}{\lambda^2 + (1 - \lambda^2)u^2}.
```

   *The normalized limit is independent of $`B`$, center shift $`y_c`$, and profile $`W_0`$. For a fixed finite collection of masks after clearance, strict signs persist for sufficiently large finite $`L`$ and then sufficiently small nonzero $`\varepsilon`$ depending on $`L`$ and the horizon. Since $`N_{\mathrm{ell}}(\lambda)`$ decreases strictly from $`1`$ to $`0`$ ($`N_{\mathrm{ell}}(1) = 1/3`$), $`v = 0`$ gives $`-W_*/a`$, $`0 < \lvert v\rvert \le s^2`$ is strictly negative for all finite $`\lambda`$, and for $`s^2 < \lvert v\rvert < s`$ (equivalently $`\lvert k\rvert > 1`$) **both opposite signs occur on the same slice of a single run**, with a unique zero of the limiting law in $`\lambda`$. Moreover, in this ordered limit with forecast length $`T`$ in scaled time, when $`(s - \lvert v\rvert)T > R + r_0`$ and $`(s - \lvert v\rvert)(\tau - T) > R + r_0 + (s + \lvert v\rvert)T`$, **both** forward and backward subtracted readouts $`\mathcal{Q}_\pm`$ equal raw $`Q(\lambda)`$ identically. Conversely, in the **reverse limit order** (fixed finite $`L`$, $`t \to \infty`$ on $`\rho_2`$), stationary-phase decay $`O_L((1 + t)^{-3/2})`$ of the massive Klein–Gordon field $`Z`$ yields uniform moving-window emptying:*

```math
\sup_c \left\lvert \int \chi(x - c)\rho_2(t, x)\,dx \right\rvert \le C_{L, \chi, a}(1 + t)^{-1/3}.
```

**Theorem 3.2 (Tracking-Range Sharp Envelopes, Collar Charge-Work Bound, Exchange Law, and Two Falsification Criteria):**
*Under the setting of Theorem 3.1:*

1. *(Sharp mask-envelope bounds, collar inequality, and transport balance.) Let a pre-registered family of masks $`\chi`$ (chosen by shape/work tracking, not by the sign of $`\rho`$) satisfy $`l(x) \le \chi(x) \le u(x)`$, and let $`b`$ denote any of the three densities $`\rho`$ or $`b_{(\sigma)}`$ ($`\sigma \in \{-1, +1\}`$, where $`b_{(\sigma)} = \rho(0) - C_T^{\mathrm{op}}\rho(\sigma T) - \sigma H_T^{\mathrm{op}}\mathrm{div}\,j(\sigma T)`$, so $`\int\chi b_{(\sigma)} = \mathcal{Q}_\sigma`$), and let $`b_+ = \max(b, 0)`$, $`b_- = \max(-b, 0)`$ denote the nonnegative positive and negative parts of $`b`$ (distinct from the time-direction index $`\sigma`$). Then the sharp attainable bounds across the extended mask class are*

```math
\int (l b_+ - u b_-) \le \int \chi b \le \int (u b_+ - l b_-),
```

   *with exact interval width $`\int (u - l)\lvert b\rvert`$. On any collar region $`D_{\mathrm{col}}`$ of volume $`V_{\mathrm{col}}`$ and work $`W_D = \int_{D_{\mathrm{col}}} w`$, the algebraic bound $`h \ge \sqrt{1 + q^2}`$ ($`q = \rho + a/s`$, $`h = 1/s + w + a\rho`$) and Cauchy–Schwarz yield*

```math
\int_{D_{\mathrm{col}}} \lvert\rho\rvert \le \frac{a W_D + \sqrt{W_D^2 + 2 s V_{\mathrm{col}} W_D}}{s^2}.
```

   *Raw integrated charge obeys $`Q_\chi(t_2) - Q_\chi(t_1) = \int_{t_1}^{t_2}\int(\chi_t\rho + \nabla\chi\cdot j)`$, so small net change alone does not certify small flux exchange.*

2. *(Parameter-free two-aspect falsifier and deterministic $`O(\varepsilon^2)`$ error bound.) In the single-carrier limit of Theorem 3.1(2), two plateau aspects $`\lambda_1 < \lambda_2`$ must obey the parameter-free identity*

```math
\frac{a(Q_2 - Q_1)}{W_*} = C_v\bigl[N_{\mathrm{ell}}(\lambda_1) - N_{\mathrm{ell}}(\lambda_2)\bigr] > 0 \qquad (v \neq 0).
```

   *At finite $`L`$ on the pure transverse $`O(\varepsilon^2)`$ system, for any smooth trial profile $`\tilde Z`$ define $`\mathcal{N}(Z) = (Z_t, s\nabla Z, a Z)/\sqrt{2s}`$, $`\delta(t) = \|\mathcal{N}(Z - \tilde Z)(0)\|_2 + (2s)^{-1/2}\int_0^t \|(\mathcal{B} + a^2)\tilde Z\|_2\,du`$, and $`B(t) = (2\sqrt{W_2} + \delta(t))\delta(t)`$ ($`W_2 = \int w_2(0)`$). Retaining exact initial $`(e_2, S_2)`$ and substituting $`\tilde Z`$ into the terminal work and stress source gives the deterministic forecast error bound for $`\int\chi\rho_2(T)`$:*

```math
\frac{1}{a}\left(\|\chi\|_\infty B(T) + 2\int_0^T \sup_x \|\nabla^2 H_{T - u}(x)\|_* B(u)\,du\right).
```

   *(This certifies the $`O(\varepsilon^2)`$ coefficient; certifying finite $`\varepsilon`$ additionally requires higher-order bounds.)*

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Tables 3–6)

**Table 3.** Non-parallel two-mode cross-harmonic acoustic subtraction control ($`k = (1, 2, -1)`$, $`l = (1/2, -1, 2)`$, $`a = 0.6, s = 0.8`$, free acoustic add-on amplitude $`\eta = 0.9`$; `packet_351/raw/data.json`, `acoustic` block; 100% recomputed in pure Python stdlib including 16-point and 32-point Gauss–Legendre quadratures). Max residuals across metric and acoustic controls: 12 metric states $`D`$ $`\le 5.526 \times 10^{-16}`$, current $`\le 6.662 \times 10^{-16}`$, energy-momentum $`\le 6.140 \times 10^{-16}`$, stress $`\le 6.539 \times 10^{-16}`$, identity `FILTER.md (2)` $`\le 8.882 \times 10^{-16}`$, inequalities `0`, Hessian source $`\le 1.154 \times 10^{-16}`$, forecast $`\le 6.480 \times 10^{-16}`$, 16-node source $`\le 1.002 \times 10^{-7}`$, 32-node source $`\le 5.998 \times 10^{-14}`$, subtraction balance `FILTER.md (3)` $`\le 8.494 \times 10^{-14}`$.

| $`T`$ | $`\sigma`$ | Forecast shift $`\Delta A`$ | Filtered charge $`a\mathcal{Q}_\sigma`$ | Source integral ($`n = 32`$) |
|---|---|---|---|---|
| `1.7` | `-1` | `0.8924057043` | `-1.175244316` | `-4.189528348` |
| `1.7` | `1` | `0.8924057043` | `-0.6294406469` | `-2.243839343` |
| `5.1` | `-1` | `0.8924057043` | `0.400854458` | `1.428971911` |
| `5.1` | `1` | `0.8924057043` | `0.7792030208` | `2.777714472` |

> [Line omitted in this extract.]

| $`n`$ | $`\lambda`$ | Center | Offset 1 | Offset 2 | Analytic $`1 - N_{\mathrm{ell}}(\lambda)`$ |
|---|---|---|---|---|---|
| `32` | `0.65` | `0.546904318675` | `0.546904318675` | `0.546904318675` | `0.546904318675` |
| `32` | `1` | `0.666666666667` | `0.666666666667` | `0.666666666667` | `0.666666666667` |
| `32` | `3` | `0.891290534961` | `0.8912905344` | `0.891290534809` | `0.891290534947` |
| `56` | `0.65` | `0.546904318675` | `0.546904318675` | `0.546904318675` | `0.546904318675` |
| `56` | `1` | `0.666666666667` | `0.666666666667` | `0.666666666667` | `0.666666666667` |
| `56` | `3` | `0.891290534947` | `0.891290534947` | `0.891290534947` | `0.891290534947` |

**Table 5.** Leading limit $`a Q(\lambda)/W_* = C_v[1 - N_{\mathrm{ell}}(\lambda)] - 1`$ across group speeds $`v \in \{0, 0.64, 0.72\}`$ at $`a = 0.6, s = 0.8`$ (exact sign-flip threshold $`v = s^2 = 0.64`$, $`\lvert k\rvert = 1`$; 100% recomputed in pure Python stdlib). At $`v = 0.72`$ ($`r_0 = 0.25, R = 2, T = 32, \tau = 800`$), both two-shell acoustic cone clearances are strictly positive (`0.31` and `10.55` in scaled $`y`$ units), and opposite signs appear simultaneously (`-0.3078242217` at $`\lambda = 0.65`$ vs. `+0.1280395833` at $`\lambda = 3`$). Max velocity-inversion residual $`\le 1.111 \times 10^{-16}`$.

| $`v`$ | $`\lvert k\rvert`$ | $`C_v`$ | $`\lambda = 0.65`$ | $`\lambda = 1`$ | $`\lambda = 3`$ |
|---|---|---|---|---|---|
| `0` | `0` | `0` | `-1` | `-1` | `-1` |
| `0.64` | `1` | `1` | `-0.4530956813` | `-0.3333333333` | `-0.1087094651` |
| `0.72` | `1.548556204` | `1.265625` | `-0.3078242217` | `-0.15625` | `0.1280395833` |

**Table 6.** Deterministic second-order approximation bound on the unit periodic torus ($`Z = \cos(at)`$, $`\tilde Z = 1 + (at)^2/2`$, $`\chi = 1`$, $`a = 0.6, s = 0.8`$; `packet_351/raw/data.json`, `bounds` block; 100% recomputed in pure Python stdlib together with all 64 vertices of the 6-cell sharp envelope extremum check). Max residuals: 64-vertex sharp interval extremum $`\le 1.683 \times 10^{-16}`$, Theorem 3.2(2) defect bound (`TEST.md` (17)) $`\le 1.111 \times 10^{-16}`$.

| $`T`$ | Actual $`O(\varepsilon^2)`$ error | Energy residual $`\delta(T)`$ | Deterministic bound |
|---|---|---|---|
| `0.2` | `-0.01081944` | `0.1139786062` | `0.2018678711` |
| `0.5` | `-0.068259375` | `0.2867395268` | `0.5904075938` |
| `1` | `-0.28215` | `0.5862862782` | `1.499886` |

---

<a id="p531"></a>
[Source 531](../studies/CXVII.md#p531) · [Contents](#main)

## 7. Package 531: Empty-Shell Exclusion for Long-Time Moving Averages

### 7.1 Tier I — Empty-Shell Theorem, Carleman Weight Below $`b`$, Critical Quartic Deficit, and Exact Traveling Layer (`MEAN.md`, `SLOW.md`, `EDGE.md`, `FAST.md`, `EXAMPLES.md`)

Let $`N`$ be a global smooth solution of full $`\mathcal{L}_0 = 1 - \sqrt{D}`$ on $`\mathbb{R}^{1,3}`$ with $`D \ge d_*^2 > 0`$ and uniformly bounded derivatives, compared against a homogeneous reference $`N^0 = (\cos at, \sin at, 0)`$ ($`\lvert a\rvert < 1, b = \sqrt{1 - a^2}`$; silence $`a = 0, b = 1`$). Define the conserved nonnegative excess current $`w = \delta e - a\delta q = H - aq - b \ge 0`$, $`F = S - aj`$ ($`\partial_t w + \mathrm{div}\,F = 0`$), co-rotating field $`m = R_3(-at)N`$ ($`w \asymp \lvert\partial_t m\rvert^2 + \lvert\nabla m\rvert^2 + a^2 m_3^2`$), and moving time averages $`\langle c\rangle_n(y) = T_n^{-1}\int_{s_n}^{s_n + T_n} c(t, x_n + ut + y)\,dt`$ for any fixed velocity $`\lvert u\rvert < 1`$ and arbitrary $`s_n,x_n`$ with $`T_n\to\infty`$.

**Theorem 7.1 (Empty-Shell Exclusion Across All Subluminal Speeds; `MEAN.md`, `SLOW.md`, `EDGE.md`, `FAST.md`).**
Assume uniformly bounded derivatives up to order `3` (order `2` suffices when $`\lvert u\rvert < b`$; order `2` together with uniform continuity of second derivatives suffices at $`\lvert u\rvert \ge b`$) and $`D \ge d_*^2 > 0`$. Then for every $`0 < R_1 < R_2 < \infty`$ and every $`\lvert u\rvert < 1`$:
```math
\int_{R_1 < \lvert y\rvert < R_2} \langle w\rangle_n\,dy \longrightarrow 0 \qquad \Longrightarrow \qquad \int_{\lvert y\rvert < R_1} \langle w\rangle_n\,dy \longrightarrow 0.
```
In particular, **no nonzero compactly supported local weak limit $`\bar{w}`$ exists** (and simultaneously compact $`\overline{\delta e}, \overline{\delta q}`$ force $`\bar{w} \equiv 0`$). Neither spatial decay at infinity, finite global energy, nor instantaneous compactness is assumed.
1. *Sub-critical quantitative control ($`\lvert u\rvert < b`$, covering all $`\lvert u\rvert < 1`$ on silence):* Boosted coordinates $`s = \gamma(bt - \lvert v\rvert z), \xi_\parallel = \gamma(z - \lvert v\rvert bt), \xi_\perp = x_\perp`$ ($`v = u/b, \nu = \gamma^{-2} = 1 - \lvert v\rvert^2`$) preserve $`\lvert(-\partial_s^2 + \Delta_\xi)m\rvert \le C(\lvert\partial_{s,\xi} m\rvert + \lvert a m_3\rvert)`$. For smooth compactly supported $`f(s,\xi)`$, with the longitudinal axis along the velocity (arbitrary at rest), $`r^2=\lvert\xi_\perp\rvert^2+\nu\xi_\parallel^2`$, $`\phi = r^2/2`$ and $`\lambda \ge 1`$, the weighted commutator identity yields
```math
\nu\lambda\int e^{2\lambda\phi}(\lvert\partial f\rvert^2 + \lvert f\rvert^2) \le \int e^{2\lambda\phi}\lvert(-\partial_s^2 + \Delta_\xi)f\rvert^2,
```
and subtracting a ring-averaged constant $`c(s)`$ (orthogonally projected onto the equatorial plane for $`a \neq 0`$) eliminates unknown phase/pole drift to yield, for $`R\ge1`$ and sufficiently large fixed $`\lambda`$ at the given speed,
```math
\int_{\lvert y\rvert < R}\langle w\rangle_T\,dy \le C e^{4\lambda R^2}\left(\int_{R < \lvert y\rvert < 2R}\langle w\rangle_T\,dy + \frac{R^4}{T}\right),
```
which excludes even non-compact nonzero limits with finite $`\int e^{4\lambda\lvert y\rvert^2}\bar{w}`$.
2. *Critical and super-critical measure proof ($`\lvert u\rvert \ge b`$) and quartic deficit absorption:* Compactness in $`C^2_{\mathrm{loc}}`$ produces a shift-invariant probability measure on entire solutions whose shell $`R_1 < \lvert y\rvert < R_2`$ is identically constant ($`m_*`$ equatorial) and is smoothly pasted to constant $`m_*`$ outside $`\lvert y\rvert \le R_1`$, obeying the planar balance $`\mathbb{E}\int_{\mathbb{R}^2}(U w - F_z)\,d^2 y_\perp = 0`$ ($`U = \lvert u\rvert`$). Put $`K=e_3\times N`$, $`P_0=V-aK`$ and $`Z=G_z`$. With zero transverse derivatives along the exact null line $`V = aK - bZ`$ on the equator, $`bw - F_z = 0`$ identically, yielding near the boundary the exact lower bound
```math
b w - F_z \ge c E_1^2 - C\lvert Z\rvert^4, \qquad E_1^2 = \lvert P_0 + bZ\rvert^2 + \lvert G_\perp\rvert^2 + N_3^2.
```
On the outer strip $`z>z_*-\delta`$ take $`\epsilon=\sup\lvert\partial_z^2 m\rvert\to0`$ as $`\delta\downarrow0`$. For $`U > b`$, $`Uw - F_z \ge (U - b)w/2`$ immediately contradicts the supremum $`z_*`$ of support; at critical speed $`U = b`$, boundary-free ray extension $`3f(-t) - 2f(-2t)`$ and transverse Poincaré inequality on the disk $`\lvert y_\perp\rvert \le R_1`$ yield $`\int_{z > z_* - \delta}\lvert Z\rvert^4 \le C R_1^2\epsilon^2\int\lvert G_\perp\rvert^2`$, absorbing the quartic term for small $`\delta`$ and forcing $`w = 0`$ throughout.
3. *Super-critical quantitative forward-tail bound ($`U > b`$):* The Gronwall cone estimate on $`e_c = \frac{1}{2}(\lvert m_t\rvert^2 + b^2\lvert\nabla m\rvert^2 + a^2 m_3^2)`$ for a weak limit with positive mass in the ball of radius $`l`$ at the origin requires forward mass $`\ge c e^{-CL}`$ in ahead-balls centered at $`uL`$ of radius $`l + bL`$, excluding forward exponential decay faster than $`C/(U - b)`$ using only second derivatives.

**Theorem 7.2 (Falsehood of Pointwise $`F_z \le bw`$ and Exact Transversely Unlocalized Critical Layer; `EXAMPLES.md`).**
1. *Quartic critical-speed flux deficit:* For $`a\ne0`$ on the equator with $`G_\perp=0`$, $`G_z = pK`$ and $`V = (a - bp - a p^2)K`$, exact expansion gives $`bw - F_z = -a^2 p^4/(2b^2) + O_a(p^5) < 0`$ for arbitrarily small $`p > 0`$, disproving any pointwise inequality $`F_z \le bw`$ and proving the transverse absorption step in Theorem 7.1 is essential.
2. *Exact traveling critical-speed planar layer:* For any nonconstant smooth compactly supported $`\psi(\xi)`$ ($`\xi = z - bt`$) with $`p=\psi^\prime`$ and $`\inf(b + a\psi') > 0`$, $`N_1 + i N_2 = \exp(i(at + \psi(\xi))), N_3 = 0`$ solves the full unmodified PDE globally with $`d = b + ap`$, $`w = p^2/d`$, $`F_z = bw`$, and $`\delta q = -p/(bd)`$, transporting constant positive work per unit transverse area forever at speed $`b`$ (the infinite transverse extent precludes an empty enclosing shell). Separately, opposite-frequency rotors $`\pm a`$ show that signed $`\delta e \equiv 0`$ alone does not control $`w = 2a^2/b > 0`$.

### 7.2 Tier II — Jet, Quartic-Deficit, Moving-Layer, and Carleman-Weight Certificates (Tables 22–25)

Primary JSON certificate (`packet_531/raw/data.json`, `3` jet ensembles of `256` jets each, `9` exact moving-layer grids, `8` 4D Gauss–Hermite controls, `10` mutations rejected) passes all preregistered tolerances with zero anomalies: `jet_id_err` $`\le 9.854 \times 10^{-16}`$, `jet_quad_err` $`\le 8.216 \times 10^{-10}`$, `null_edge_err` $`\le 2.776 \times 10^{-16}`$, `layer_law_err` $`\le 1.333 \times 10^{-15}`$, `layer_grid_err` $`\le 5.552 \times 10^{-17}`$, `layer_outer_err` $`\le 7.217 \times 10^{-16}`$, and `hermite_conv_err` $`\le 1.592 \times 10^{-12}`$.

**Table 22 (Package 531 — 256-Jet Exact Identity and Quadratic Directed-Balance Audits Across $`a = 0, \pm 0.6`$ (`jets`)).**

Exact $`2Hw`$ sum-of-squares verification (`jet_id_err` $`\le 9.854 \times 10^{-16}`$) and symmetric second-variation check of $`bw - F_z`$ (`jet_quad_err` $`\le 8.216 \times 10^{-10}`$).

| `a` | `count` | `mind` | `identity` | `quadratic` |
|---:|---:|---:|---:|---:|
| `0` | `256` | `1.00000000008` | `8.18789480661e-16` | `8.21593369726e-10` |
| `0.6` | `256` | `0.730583696573` | `9.85322934355e-16` | `8.17344955606e-10` |
| `-0.6` | `256` | `0.730573045502` | `9.85322934355e-16` | `8.17344955606e-10` |

**Table 23 (Package 531 — Critical-Speed Exact Null Line and Quartic Directed-Flux Deficit (`jets`, $`a = \pm 0.6`$)).**

Exact vanishing along $`V = aK - bZ`$ across `64` directions (`null_edge_err` $`\le 2.776 \times 10^{-16}`$) and strictly negative quartic deficit $`(bw - F_z)/p^4 \to -a^2/(2b^2) = -0.28125`$ (`-0.281033620942` and `-0.281019948906` at $`p = 1/64`$).

| `a` | `null` | `p` | `ratio` | `target` |
|---:|---:|---:|---:|---:|
| `0.6` | `2.77555756156e-16` | `0.0625` | `-0.278100694901` | `-0.28125` |
| `0.6` | `2.77555756156e-16` | `0.03125` | `-0.280411114142` | `-0.28125` |
| `0.6` | `2.77555756156e-16` | `0.015625` | `-0.281033620942` | `-0.28125` |
| `-0.6` | `2.77555756156e-16` | `0.0625` | `-0.277230831024` | `-0.28125` |
| `-0.6` | `2.77555756156e-16` | `0.03125` | `-0.280301854093` | `-0.28125` |
| `-0.6` | `2.77555756156e-16` | `0.015625` | `-0.281019948906` | `-0.28125` |

**Table 24 (Package 531 — Exact Moving Critical-Speed Layer Across $`N = 128, 256, 512`$ and $`R = 1, 2, 4`$ (`layer`)).**

Exact planar traveling wave at $`a = 0.6, b = 0.8`$ carrying constant work `0.16320632234` and axial charge `0.153005927193` per unit transverse area (`mind = 0.539557174496`, `layer_law_err` $`\le 1.333 \times 10^{-15}`$, `layer_grid_err` $`\le 5.552 \times 10^{-17}`$, `layer_outer_err` $`\le 7.217 \times 10^{-16}`$).

| `N` | `R` | `work` | `charge` | `mind` | `flux` | `law` | `price` | `qerr` | `root` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `128` | `1` | `0.16320632234` | `0.153005927193` | `0.539577605571` | `2.77555756156e-16` | `4.4408920985e-16` | `4.99600361081e-16` | `8.881784197e-16` | `2.22044604925e-16` |
| `256` | `1` | `0.16320632234` | `0.153005927193` | `0.539575236165` | `2.77555756156e-16` | `4.4408920985e-16` | `4.99600361081e-16` | `8.881784197e-16` | `2.22044604925e-16` |
| `512` | `1` | `0.16320632234` | `0.153005927193` | `0.539557174496` | `3.33066907388e-16` | `4.4408920985e-16` | `4.99600361081e-16` | `1.33226762955e-15` | `2.22044604925e-16` |
| `128` | `2` | `0.16320632234` | `0.153005927193` | `0.539577605571` | `2.77555756156e-16` | `4.4408920985e-16` | `4.99600361081e-16` | `8.881784197e-16` | `2.22044604925e-16` |
| `256` | `2` | `0.16320632234` | `0.153005927193` | `0.539575236165` | `2.77555756156e-16` | `4.4408920985e-16` | `4.99600361081e-16` | `8.881784197e-16` | `2.22044604925e-16` |
| `512` | `2` | `0.16320632234` | `0.153005927193` | `0.539557174496` | `3.33066907388e-16` | `4.4408920985e-16` | `4.99600361081e-16` | `1.33226762955e-15` | `2.22044604925e-16` |
| `128` | `4` | `0.16320632234` | `0.153005927193` | `0.539577605571` | `2.77555756156e-16` | `4.4408920985e-16` | `4.99600361081e-16` | `8.881784197e-16` | `2.22044604925e-16` |
| `256` | `4` | `0.16320632234` | `0.153005927193` | `0.539575236165` | `2.77555756156e-16` | `4.4408920985e-16` | `4.99600361081e-16` | `8.881784197e-16` | `2.22044604925e-16` |
| `512` | `4` | `0.16320632234` | `0.153005927193` | `0.539557174496` | `3.33066907388e-16` | `4.4408920985e-16` | `4.99600361081e-16` | `1.33226762955e-15` | `2.22044604925e-16` |

**Table 25 (Package 531 — 4D Gauss–Hermite Weighted Commutator Identity and Margin (`weights`)).**

Direct vs. integrated-by-parts mixed commutator term across $`\nu \in \{1, 0.36\}, \lambda \in \{1, 3\}, N \in \{4, 6\}`$ (`hermite_conv_err` $`\le 1.592 \times 10^{-12}`$, strictly positive Carleman margins `15.90178112` to `464.25`).

| `N` | $`\nu`$ | $`\lambda`$ | `left` | `right` | `mixed` | `target` | `residual` | `margin` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `4` | `1` | `1` | `7.5` | `24.75` | `12` | `12` | `1.7763568394e-15` | `17.25` |
| `6` | `1` | `1` | `7.5` | `24.75` | `12` | `12` | `3.5527136788e-15` | `17.25` |
| `4` | `1` | `3` | `76.5` | `540.75` | `180` | `180` | `0` | `464.25` |
| `6` | `1` | `3` | `76.5` | `540.75` | `180` | `180` | `1.42108547152e-13` | `464.25` |
| `4` | `0.36` | `1` | `2.312928` | `18.21470912` | `8.813312` | `8.813312` | `1.7763568394e-15` | `15.90178112` |
| `6` | `0.36` | `1` | `2.312928` | `18.21470912` | `8.813312` | `8.813312` | `0` | `15.90178112` |
| `4` | `0.36` | `3` | `21.236256` | `339.53019072` | `124.679424` | `124.679424` | `4.26325641456e-14` | `318.29393472` |
| `6` | `0.36` | `3` | `21.236256` | `339.53019072` | `124.679424` | `124.679424` | `5.68434188608e-14` | `318.29393472` |

---

<a id="p533"></a>
[Source 533](../studies/CXVII.md#p533) · [Contents](#main)

## 9. Package 533: Timelike Majority Tracking, Hopf-Price Sufficiency, Spanning Components, and Fixed-Radius Switching

### 9.1 Tier I — Subluminal Tube Tracking, Variational Hopf Price, Spanning Components, Hyperboloid Transfer, and Switching Counterexample (`TRACK.md`, `PRICE.md`, `BRIDGE.md`, `SLICE.md`, `SWITCH.md`)

On flat slices of $`\mathbb{R}^{1,3}`$ with finite conserved energy $`E = \int e\,dx > 0`$, the exact balance $`\partial_t e + \mathrm{div}\,S = 0`$ and $`e^2 - \lvert S\rvert^2 \ge B^2`$ imply two-sided finite-speed monotonicity $`\int_{B_{R + \lvert t - s\rvert}(p)} e(t) \ge \int_{B_R(p)} e(s)`$.

**Theorem 9.1 (Timelike Tracking of Majority-Plus-Area Balls, Variational Hopf Price, Spanning Components, and Hyperboloid Transfer; `TRACK.md`, `PRICE.md`, `BRIDGE.md`, `SLICE.md`).**
1. *Strictly subluminal tracking tube:* Suppose that on every slice $`t`$ there exists some center $`p(t)`$ (with no prior continuity assumed) satisfying
```math
\int_{B_R(p(t))} e(t)\,dx \ge m > \frac{E}{2}, \qquad \int_{B_R(p(t))} B(t)\,dx \ge b > 0.
```
Then **every** such center selection obeys
```math
\lvert p(t) - p(s)\rvert \le (1 - \delta)\lvert t - s\rvert + 6R, \qquad \delta = 1 - \sqrt{1 - (b/E)^2} > 0,
```
and all balls $`B_R(p(t))`$ are enclosed in ONE continuously moving strictly subluminal tube $`B_{D_0}(X(t))`$ with $`\lvert\dot{X}\rvert \le 1 - \delta/2`$ almost everywhere and $`D_0 = 24R/\delta + 3R`$. (Content turnover through the moving boundary is governed separately by $`\dot{m}_{\mathrm{in}} = -\int_{\partial B}(S\cdot\nu - V_\nu e)\,dA`$, with $`O,I`$ the integrated outward and inward parts of this relative flux, $`O - I \le m_{\mathrm{in}}(s) - m`$, without identifying individual fibres.)
2. *Variational Hopf-price sufficiency:* Under compact deviation, $`h \neq 0`$, and $`\|\nabla N\|_{\mathrm{op}} \le M < \infty`$, taking smooth maps constant outside a compact set and $`I_B=\int B\,dx`$, define $`J(M) = \inf\{\int B\,dx : h \neq 0, \|\nabla N\|_{\mathrm{op}} \le M\} = J(1)/M \in (0, \infty)`$ (positivity proved via the flat Biot–Savart bound $`(4\pi)^3 \le 4\pi M I_B + (M I_B)^2`$; exact value of $`J(1)`$ unknown). Whenever $`E < 2 J(M)`$, choosing $`1 < \lambda < (2J(M)/E)^{1/3}`$ and ball-separation covering with a degree-1 spherical map $`g`$ with $`\|dg\|_{\mathrm{op}}\le\lambda`$ collapsing the polar cap $`\theta\le 2\alpha`$ to $`N_\infty`$ ($`\theta`$ is distance from $`N_\infty`$, $`\alpha>0`$ sufficiently small) yields a single ball of radius $`R_*`$ carrying all $`h`$ for $`g(N)`$ extended by $`N_\infty`$ outside the ball with $`\int B \ge J(M)/\lambda^3 > E/2`$, activating Part 1 automatically. Rescaling a near-infimum static map $`N(x) = m(x/\varepsilon)`$ proves this class non-empty on a short smooth interval.
3. *Spanning components and exact discrete-grid reachability without majority:* Removing $`E < 2J(M)`$, but retaining compact deviation, nonzero Hopf invariant and the gradient bound, take any $`\lambda>1`$ with the corresponding collapse above. On any finite slab $`[s, t_1]`$ the open set $`\mathcal{O} = \{(t, x) : \theta(N) > \alpha\}`$ admits spanning connected components meeting both ends. Restricting $`g(N)`$ to their union and setting it equal to $`N_\infty`$ elsewhere retains the full Hopf invariant $`h`$ on every intermediate slice (on each slice some ball of radius $`R_*`$ meets the spanning union in a set with $`\int B \ge J(M)/\lambda^3`$), yielding a continuous path inside $`\mathcal{O}`$ whose time coordinate may fold backward. Independently, let $`K(t)`$ consist of all centers satisfying both ball thresholds at time $`t`$, now allowing any $`m>0`$ and $`b>0`$. For fixed $`(R, m, b, v_*)`$, a Lipschitz selector of speed $`v_*`$ $`X(t) \in K(t)`$ exists if and only if the reachability recursion $`A_0 = K(t_0), A_j = K(t_j)\cap\{p : \mathrm{dist}(p, A_{j-1}) \le v_*(t_j - t_{j-1})\}`$ remains non-empty on every finite grid of a dense countable time set (non-empty adjacent transitions do not guarantee a global chain).
4. *Transfer to Package 532 hyperboloids:* Assume smooth evolution for all $`t\ge t_0>0`$ and a uniform energy lower bound $`m`$ on $`B_{D_0}(X(t))`$. For initial support inside $`\lvert x\rvert < t_0`$, a strictly subluminal tracking curve $`X(t)`$ (speed at most $`v_*<v_1<1`$, hence eventually $`\lvert X(t)\rvert \le v_1 t`$) crosses every late hyperboloid uniquely with bounded rapidity, transferring the energy lower bound $`m`$ to a ball of intrinsic radius $`D_H = 2D_0/(1 - v_1)`$ on $`H^3`$ (shrinking label radius $`D_H/\tau \to 0`$). Positive area $`B`$ is not transferred to the tilted hyperboloid by this energy-flux proof (`OPEN-533.4`).

**Theorem 9.2 (Fixed-Radius Switching Counterexample Approaching Work Fraction `1/2` From Below; `SWITCH.md`).**
For any $`0 < \epsilon < 1/4`$, there exists a smooth compact-support free history on a short interval $`[-T, T]`$ with total Hopf invariant $`h = 1`$ such that on **every** slice some unit ball $`B_1(p)`$ carries energy $`\ge m`$ and positive area $`\ge b_0/2`$, with $`m/E`$ arbitrarily close to `1/2` from below as $`\epsilon \downarrow 0`$, yet **no continuous center path $`p(t)`$ exists** on $`[-T, T]`$ at fixed radius `1`.
*Construction:* At $`t = 0`$, place two radial copies separated by distance `12` with smooth profile $`f(s) = [1 + \exp(2s/(1 - s^2))]^{-1}`$ ($`s = (r - 1)/\epsilon`$, $`\lvert s\rvert<1`$, extended by $`1`$ on the left and $`0`$ on the right), $`g=f(1-f)`$, $`\theta(r)=-\int_r^\infty g\,dr`$, $`N=(\cos\theta,\sin\theta,0)`$, $`K=\partial_\theta N`$, $`p=f\sqrt{2+f^2-(1-f)^2}/\sqrt{1+g^2}`$, $`e = f^2`$, opposite radial momenta $`\Pi = \pm p K`$ ($`S_r = \mp gp`$), and an identical small 2D-rank insert inside $`r < 1/3`$ giving $`\int_{r < 1/3} B = b_0 > 0`$ while preserving $`e \equiv 1`$ inside the insert. Put $`m=m_*=4\pi\int_0^1 e(r)r^2\,dr`$. Both copies have unique non-degenerate unit-ball work maxima at their centers with Hessian $`(4\pi/3)e'(1)I_3 = -(2\pi/(3\epsilon))I_3`$ and opposite initial maximum work rates $`M_1'(0) = +4\pi g(1)p(1) = +\pi\sqrt{8/17}`$ versus $`M_2'(0) = -\pi\sqrt{8/17}`$. Adding a distant tiny initially stationary $`h = 1`$ ball of work $`\epsilon m_*`$ gives $`h = 1`$ globally while keeping the two admissible center regions strictly separated on $`[-T, T]`$ (only copy 2 qualifies at $`-T`$, only copy 1 at $`+T`$).

### 9.2 Tier II — Switching Copies, Hessian, Core Insert, Reachability, and Coarse-Grid Note (Tables 32–35)

**Transparent coarse-grid precision note (`REPRO.md`, `TABLES.md`):** On the coarsest `N = 32` Gauss grid, the integrated unit-ball work-rate error reaches `rate_err_coarse_32 = 7.44686623477e-09` (`rate_err_coarse_32` $`\le 7.447 \times 10^{-9}`$); as preregistered in `PLAN.md`, the `1e-9` flux tolerance applies to the two finer grids `N = 64, 128`, where error drops to `rate_err_fine` $`\le 3.642 \times 10^{-14}`$. Across `packet_533/raw/data.json` (`9` shell rows, `128`-jet core insert, `2` reachability logic controls, `10` mutations rejected): `shell_id_err` $`\le 3.331 \times 10^{-16}`$, `shell_grid_err` $`\le 3.420 \times 10^{-14}`$, `hess_grid_err` $`\le 1.358 \times 10^{-14}`$, `curv_rel_err` $`\le 1.946 \times 10^{-4}`$, and `core_id_err` $`\le 1.777 \times 10^{-15}`$. The two discrete reachability controls verify that `K = [[0], [0, 5], [5]]` has adjacent steps (`[True, True]`) yet empty global reachability (`[[0], [0], []]`), whereas `K = [[0], [0, 1, 5], [2, 5]]` reaches `[2]` (`[[0], [0, 1], [2]]`).

**Table 32 (Package 533 — Two Switching Copies and Remote Third Region Across $`\epsilon = 1/8, 1/32, 1/128`$ (`shell`)).**

Unit-ball work `mass`, single-copy total `whole`, remote $`h = 1`$ ball `third = eps * mass`, and switching work fraction `fraction = mass/(2*whole + third)` rising monotonically from `0.456289646072` to `0.497186078658` (`mass = 4.15446643626`, `whole = 4.16175106281`, `shell_id_err` $`\le 3.331 \times 10^{-16}`$, `shell_grid_err` $`\le 3.420 \times 10^{-14}`$).

| $`\epsilon`$ | `N` | `mass` | `whole` | `third` | `fraction` |
|---:|---:|---:|---:|---:|---:|
| `0.125` | `32` | `3.67544780936` | `3.79782254724` | `0.45943097617` | `0.456289646072` |
| `0.125` | `64` | `3.67544780936` | `3.79782254724` | `0.45943097617` | `0.456289646072` |
| `0.125` | `128` | `3.67544780936` | `3.79782254724` | `0.45943097617` | `0.456289646072` |
| `0.03125` | `32` | `4.05332283794` | `4.08274803818` | `0.126666338686` | `0.488813729768` |
| `0.03125` | `64` | `4.05332283795` | `4.08274803818` | `0.126666338686` | `0.488813729768` |
| `0.03125` | `128` | `4.05332283795` | `4.08274803818` | `0.126666338686` | `0.488813729768` |
| `0.0078125` | `32` | `4.15446643626` | `4.16175106281` | `0.0324567690333` | `0.497186078658` |
| `0.0078125` | `64` | `4.15446643626` | `4.16175106281` | `0.0324567690333` | `0.497186078658` |
| `0.0078125` | `128` | `4.15446643626` | `4.16175106281` | `0.0324567690333` | `0.497186078658` |

**Table 33 (Package 533 — Initial Unit-Ball Work Derivatives Across `N = 32, 64, 128` (`rates`)).**

Opposite-sign initial rates `±2.15511478074` ($`\pm\pi\sqrt{8/17}`$): coarse `N = 32` error reaches `rate_err_coarse_32` $`\le 7.447 \times 10^{-9}`$ (`7.44686623477e-09` at $`\epsilon = 1/128`$), while fine grids `N = 64, 128` achieve `rate_err_fine` $`\le 3.642 \times 10^{-14}`$.

| $`\epsilon`$ | `N` | `minus` | `plus` | `error` |
|---:|---:|---:|---:|---:|
| `0.125` | `32` | `-2.15511478669` | `2.15511478669` | `5.95211480103e-09` |
| `0.125` | `64` | `-2.15511478074` | `2.15511478074` | `1.7763568394e-15` |
| `0.125` | `128` | `-2.15511478074` | `2.15511478074` | `3.37507799486e-14` |
| `0.03125` | `32` | `-2.15511478787` | `2.15511478787` | `7.13469550107e-09` |
| `0.03125` | `64` | `-2.15511478074` | `2.15511478074` | `2.22044604925e-15` |
| `0.03125` | `128` | `-2.15511478074` | `2.15511478074` | `3.64153152077e-14` |
| `0.0078125` | `32` | `-2.15511478819` | `2.15511478819` | `7.44686623477e-09` |
| `0.0078125` | `64` | `-2.15511478074` | `2.15511478074` | `2.22044604925e-15` |
| `0.0078125` | `128` | `-2.15511478074` | `2.15511478074` | `3.64153152077e-14` |

**Table 34 (Package 533 — Non-Degenerate Center-Shift Hessian Convergence at `N = 128` (`hessian`)).**

Centered difference $`2[M(h) - M(0)]/h^2`$ at $`h = \epsilon/8, \epsilon/16, \epsilon/32`$ converging to exact targets `-16.7551608191`, `-67.0206432766`, and `-268.082573106` ($`-2\pi/(3\epsilon)`$) with `curv_rel_err` $`\le 1.946 \times 10^{-4}`$ and `hess_grid_err` $`\le 1.358 \times 10^{-14}`$.

| $`\epsilon`$ | `h` | `value` | `target` | `rel` |
|---:|---:|---:|---:|---:|
| `0.125` | `0.015625` | `-16.8038745802` | `-16.7551608191` | `0.0029073884502` |
| `0.125` | `0.0078125` | `-16.7673327233` | `-16.7551608191` | `0.00072645701707` |
| `0.125` | `0.00390625` | `-16.7582033612` | `-16.7551608191` | `0.000181588355544` |
| `0.03125` | `0.00390625` | `-67.2269718277` | `-67.0206432766` | `0.00307858207546` |
| `0.03125` | `0.001953125` | `-67.0721763572` | `-67.0206432766` | `0.000768913548522` |
| `0.03125` | `0.0009765625` | `-67.0335233856` | `-67.0206432766` | `0.000192181220744` |
| `0.0078125` | `0.0009765625` | `-268.918206904` | `-268.082573106` | `0.00311707615869` |
| `0.0078125` | `0.00048828125` | `-268.291263057` | `-268.082573106` | `0.000778453999238` |
| `0.0078125` | `0.000244140625` | `-268.134731564` | `-268.082573106` | `0.000194561166252` |

**Table 35 (Package 533 — Central Two-Tangent-Direction 128-Jet Insert (`core`)).**

128 independent jets verifying constant work density $`e = 1`$ and full-metric momentum inversion (`core_id_err` $`\le 1.777 \times 10^{-15}`$, `minD = 0.250035626232`, `peak = 0.0141410276187`), plus strictly positive pointwise and summed area-flux margins `point = 0.821556178631` and `total = 137.227984828`.

| `count` | `minD` | `energy` | `moment` | `peak` | `point` | `total` |
|---:|---:|---:|---:|---:|---:|---:|
| `128` | `0.250035626232` | `1.7763568394e-15` | `1.55431223448e-15` | `0.0141410276187` | `0.821556178631` | `137.227984828` |

---

<a id="p548"></a>
[Source 548](../continuation.md#p548) · [Contents](#main)

## 548. Regional closure

Keep the map together with interval integrals of work, longitudinal momentum and vector internal momentum on the plane-reduced open line. Matching cut values and cell integrals at mesh $`r`$ controls the indicated later errors by $`C_c r e^{4T}`$ while this expression stays small. At $`T=\beta\log(1/r)`$ the factor is $`r^{1-4\beta}`$, proving decay for $`\beta<1/4`$. The estimate alone says nothing about necessity at the endpoint.

<a id="p567"></a>
[Source 567](../recent.md#p567) · [Contents](#main)

## 567. Can a regular loop first appear?

Weak smooth preparations in the open construction generate closed preimages of a polar value. An unstable residual near the equator can later drive a second large excursion. A local regular fold and an indefinitely retained travelling state require different estimates.

<a id="p570"></a>
[Source 570](../recent.md#p570) · [Contents](#main)

## 570. Can a surrounding layer change connection?

After direct transverse passage the layer can alter the number of loops for the same selected values. Altering the direction of motion in the surrounding region is a control for the source of the later response.

<a id="p577"></a>
[Source 577](../recent.md#p577) · [Contents](#main)

## 577. What work can fund another excursion?

The minimum work for the observed root mean square height depends on the volume. In two resolved radial releases a subsequent high central peak does not restore the original excursion throughout the same volume. The most compressed preparation loses numerical resolution.

<a id="p594"></a>
[Source 594](../recent.md#p594) · [Contents](#main)

## 594. Which candidates can be rejected early?

A directed conserved current bounds the work forced into separated future regions. A set of prescribed diameter cannot collect both contributions. Passing this exclusion test does not ensure retention.

<a id="p599"></a>
[Source 599](../recent.md#p599) · [Contents](#main)

## 599. Can two changes use the same return budget?

At rest with a quiet exterior, summing the lengths of paired increments yields a joint bound. Testing each component separately can admit a duration the joint bound excludes.

<a id="p597"></a>
[Source 597](../recent.md#p597) · [Contents](#main)

## 597. Can a restoring response escape?

Yes. A free construction has a smaller directional difference, transfer of internal moment with a restoring sign and a nonlinear response beyond independent passages. The work nevertheless leaves every moving ball of bounded radius.

<a id="p600"></a>
[Source 600](../recent.md#p600) · [Contents](#main)

## 600. Can the same local totals have different futures?

Any prescribed finite number of simultaneous returns of excess energy, axial moment, angular momentum and joint work is possible for prepared free data. The slopes reverse. Increasing the count requires changing the start and the excursion is small at short steps.

<a id="p610"></a>
[Source 610](../recent.md#p610) · [Contents](#main)

## 610. A residual outside a radial packet

Prepare equal mechanical data and reverse part of the tangent motion. A common external input reads a difference after the direct signals and before reflection from the centre. The leading difference is cubic in the joint amplitude and odd in the input angle. The corresponding integrated planar term cancels. Coarse failed runs are excluded from the small-amplitude comparison.

<a id="p611"></a>
[Source 611](../recent.md#p611) · [Contents](#main)

## 611. Reading the order of four paths

In a separate construction a crossing input visits four paths, propagates alone, then affects a fifth path. Reversing the orientation of a developed square reverses the leading signed curvature read on the fifth path. Retracing the crossing path cancels the reading. The fifth path does not automatically relay the change to a fresh receiver.

<a id="p620"></a>
[Source 620](../recent.md#p620) · [Contents](#main)

## 620. A local return with escaping variations

A translated ball can recover its base data while all small interior perturbations leave to first order. A selected outgoing perturbation leaves a quadratic change that survives readjustment.

<a id="p621"></a>
[Source 621](../recent.md#p621) · [Contents](#main)

## 621. A global return obstruction

A smooth compact change of a homogeneous exterior in open three-space cannot repeat the full nontrivial pair exactly once modulo a common translation and spatial rotation in the rotating frame. Tails and approximate returns require their own tests.

<a id="p622"></a>
[Source 622](../recent.md#p622) · [Contents](#main)

## 622. When the sign can be recovered

Differentiate a full return in a smooth family at fixed background. If the duration varies, the endpoint displacements and the subtracted determinant integral recover the axial moment after boundary terms are included. At fixed duration this reading degenerates. The annular example exposes a sign error when a side contribution is omitted.

<a id="p623"></a>
[Source 623](../recent.md#p623) · [Contents](#main)

## 623. How long must the boundary be observed?

Subtract two nearby maps in a rotating chart. For the multiplier estimate choose $`2L/(bT)<\beta<1`$. Retain the lower order volume norm on the right. Failure to absorb it would give a normalized sequence with vanishing trace and a nonzero strong square-integrable limit by compactness on the cylinder. Extension by zero through the wall has no boundary distribution because both traces vanish. Its two components solve
```math
u_{tt}-b^2\Delta u+m^2u=0,\qquad m\in\{0,a\}.
```
After smoothing within the strict time margin, integrate over planes with signed coordinate s. Each integral solves $`U_{ss}-b^{-2}U_{tt}=m^2 U/b^2`$. Zero Cauchy data beyond the spatial support propagate from either side up to a common middle time strip. Invert the plane transform there and use uniqueness. This contradicts a nonzero limit. The calculation of margins and finite-volume examples checks parts of this argument. It does not certify the underlying multiplier estimate by sampling.

<a id="p628"></a>
[Source 628](../recent.md#p628) · [Contents](#main)

## 628. Can a layer recover the interior path in one period?

Invert Π to obtain the velocity on each end face. The field equation determines the remaining time derivatives recursively. Glue the ends, subtract the two equations with the tested metric as principal part and absorb the bounded first-order differences by the strictly weighted wave estimate. The two displayed inequalities control the derivative and scalar terms respectively. Both lateral traces of the difference vanish. There is no time face on the glued domain. Recovering the history fixes its path class relative to the given boundary. In a separate rank-one test reversing a path along a great circle preserves the quadratic differential data while changing a signed count. Mechanical traces lose that information.

<a id="p633"></a>
[Source 633](../recent.md#p633) · [Contents](#main)

## 633. Which centre does a conserved impulse move?

Linearize the residual of the translated graph against its three shift tangents. The Gram matrix is $`I=E_{\rm tot}\,\mathrm{Id}+\int T`$ with T the spatial stress. Its trace is at most twice the total work for the resting data in this test. Along a least eigenvector the normalized response is therefore at least 3/2 when the matrix is invertible. Compare two initial momenta with identical pointwise energy and equal total integrals. Even agreement of the first two derivatives of matched position can leave opposite cubic terms. The calculation tests these coefficients rather than fitting a velocity over an arbitrary interval.

<a id="p634"></a>
[Source 634](../recent.md#p634) · [Contents](#main)

## 634. When does a long time average resolve the response?

Stop at the same oriented crossing on each history and differentiate the stopping time too. Alternatively integrate the velocity against $`w(t/T)/T`$ with a smooth unit-integral w vanishing at both ends. Integrating by parts removes the boundary term. In the periodic example the derivative of the displacement contributes an oscillatory derivative of zero mean against a fixed smooth weight. Its integral tends to zero. This argument requires control of the differentiated remainder and its average. Compare the event, abrupt and smooth columns of the replay. A bounded position alone gives no such control.

<a id="p637"></a>
[Source 637](../recent.md#p637) · [Contents](#main)

## 637. Can the mean period conceal a nonlinear departure?

Follow oriented zeros of the third component at opposite X. With $`m=b\lvert q\rvert/a`$ and bend amplitude A in X units, the leading time shifts in T are $`\mp mA[kX_*+1/\tanh(kX_*)]`$. The average cancels. At $`kX_*=0.8`$ the bracket is about 2.30594. To infer nonlinear departure one constructs a solution on negative times with this leading mode, solving driven harmonics in weighted time directions and controlling the residual in energy. A first variation alone cannot imply a finite exit. The compact replay tests the clock coefficient and auxiliary estimates, not the long nonlinear evolution.

<a id="p638"></a>
[Source 638](../recent.md#p638) · [Contents](#main)

## 638. Can a layer of different clocks repair the planar repeat?

Evaluate the equation at the centre for phases with opposite signs. Subtract the accelerations and divide by two to remove the phase-even part. The remaining centre condition closes the freedom left by the two tail conditions. The surviving changes reduce to a spatial rotation, shifts and target symmetries compatible with the exterior. Rotating the axes transports the growing transverse direction of the previous test. The replay includes the centre residual, a far-end limit and the paired acceleration check. A local cut from the extended solution has a finite causal lifetime.

<a id="p640"></a>
[Source 640](../recent.md#p640) · [Contents](#main)

## 640. How much time can fixed work buy inside a ball?

Integrate the radial stress identity over all space with a bounded radial multiplier. Keep the exterior derivative terms. Under the displayed condition their adverse part is absorbed by the weighted positive integral. The endpoint term is controlled by total W. Divide by the requested mean to obtain the residence bound. The numerical constant is sufficient. Radial preparations can sustain many returns with the work in the ball decreasing as the inverse duration. Increasing the number of cycles while reducing their local share therefore fails a fixed-share test. The two-component weak estimate uses separate bounds on distortion and displacement.

<a id="p641"></a>
[Source 641](../recent.md#p641) · [Contents](#main)

## 641. Does a rotating exterior change the cost of residence?

The slow part of the dispersion has frequency $`\sqrt{a^2+b^2\lvert q\rvert^2}`$. Its speed at wave numbers of order inverse R is of order $`b^2/(aR)`$. This explains the second time scale. To pass to the nonlinear family one needs uniform control of the accumulated residual on scaled time. A distinct upper estimate for uniformly small histories, with the map latitude, momentum deviations and gradients controlled, gives
```math
\frac{1}{TW}\int_0^T W_R(t)\,dt\le C_{a,\delta} R^3(T/R)^\delta/T,\qquad T\ge R\ge1,\quad 0<\delta<1 .
```
At fixed R this tends to zero. No optimal R exponent is claimed for this last bound. The calculations test the spectral and weighted estimates separately.

<a id="p642"></a>
[Source 642](../recent.md#p642) · [Contents](#main)

## 642. Can a section cover both poles with zero rim winding?

Remove both polar caps. Integrate the primitive of the area form on the remainder, keeping the opposite orientations of the Z charts at the poles. In the first construction the full sphere is covered on the disk. In a second one leave a thin unperturbed layer, then choose a sufficiently broad preparation. Closing the boundary in the equatorial band gives both degrees one. Reflecting the lower input preserves the initial mechanical tensor and yields zero for both cap integrals. The two sampled layer widths do not certify the limiting margin. For a stack of thickness h with rim latitude bounded by c below one the work bound is
```math
W\ge 2\pi h(1-c)(\lvert d_+\rvert+\lvert d_-\rvert).
```
This estimate pays for resolved coverage at the declared thickness.

<a id="p644"></a>
[Source 644](../recent.md#p644) · [Contents](#main)

## 644. Can all initial lines disappear while the two degrees stay fixed?

Orient the inverse image by the target area form. Its intersection number with a transverse disk is the degree. Closed components that end on the same time slice contribute zero net winding there by Stokes applied to the longitudinal angle differential. Hence a connecting component is necessary. For the counterexample, insert a pair of opposite signs before the original positive branch meets the new negative one. Both counts remain one and the boundary windings remain zero. Nested test cylinders are visited in reversed order, excluding even continuous forward transfer between the old and new positive branches. Compare the direct and folded histories in s644. The weak wake example uses a different counting axis near the equator.
