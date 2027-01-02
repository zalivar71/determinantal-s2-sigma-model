# S2D-04 · Transitions, layers and local returns · extended reading

### Reading through 1105 · What crosses a moving boundary?

Two distinct nontrivial rigid rotations cannot in general be patched across a smooth interface. A time-dependent transition region is a separate problem (1100).

In a separate trim, the range of the stock between 10 and 24 falls below one percent of its mean for two late windows. This does not select a natural period.

One can add three separate regional responses. In the repeated test this reproduces one current combination much better than it reproduces a radius. A joint transfer remains a separate operation.

Studies 950–953 separate an observed response from its cause. Compare joint and separate transfers before treating two layers as additive.

A smooth cut at 14 with width 2 retains the mixed signal in twelve comparisons. At width 4 only five survive. Both the radius and the interpolation enter the test.

For ∂t q + div j = 0 and a smooth compact mask χ(x − X(t)), integrate by parts to get d∫χq/dt = ∫∇χ·j − X′·∫q∇χ. The two terms distinguish current through the mask from the effect of translation. Subtract a constant exterior from q before integrating and keep the sign convention fixed. For a changing radius include its explicit mask derivative.

For two conserved densities a surface comoving with both must satisfy j₁·ν = vₙq₁ and j₂·ν = vₙq₂ pointwise. Elimination gives q₂ j₁·ν = q₁ j₂·ν. At a zero of one density check the original normal current directly. Instantaneous compatibility does not produce a closed surface for a whole time interval. If the two angular rates match on a circle but only one radial flux vanishes, no common motion of both densities follows from the angular condition alone.

Order of incidence can change the next recorded onset at fixed total initial work. A local reading need not remain on the same side of zero. [Joint-origin test](../origin.md)

**[Transfer test](../transfer/README.md)** · At time 64 the sign at radius 8 distinguishes histories. At 16 both signs agree.

**Environment supplement.** Keep the far subtraction fixed through a transition. A reference with identical energy density and different axial density gives a work difference of −cΔq at reference rate c. A growing region can collect work without trapping it in a bounded part. [Derivation and scope](../variation/README.md).

A layer can be held by its ends, travel along a prescribed exterior or recur on a restricted symmetry class. The distinction matters even before taking a spectrum. We start with the smallest boundary problem and follow its changes of admissible variation.

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. [Short edition](../04-layers.md) · [All volumes](README.md) · [Notation](../base/CORE.md)

Start at [the common calculation](#input). Read the prerequisites in order or go to [the main argument](#main). The [selected studies](#details) keep their own notation, hypotheses and level of evidence. A study may compare actions. Its stronger premises apply only inside that comparison.

- [4.1 · How many stationary joins are admissible?](#s4.1)
- [4.2 · Can a return be unstable?](#s4.2)
- [4.3 · Does a returning region contain the same labels?](#s4.3)
- [4.4 · What turns around?](#s4.4)
- [4.5 · Can contraction resume after the direct pulse?](#s4.5)
- [4.6 · When does a slope change sign indefinitely?](#s4.6)
- [4.7 · Does a decreasing phase projection measure all the error?](#s4.7)
- [4.8 · How much of a whole state returns?](#s4.8)
- [4.9 · Do the constituents have to return?](#s4.9)
- [4.10 · Can an internal phase survive unchanged total readings?](#s4.10)
- [4.11 · When does a recurring pattern lose its internal clock?](#s4.11)
- [4.12 · Can the first arc change the response of the next one?](#s4.12)
- [4.13 · Can a fixed region turn with exactly zero work travel?](#s4.13)
- [4.14 · Can an outgoing field turn an initially quiet centre again?](#s4.14)
- [4.15 · How long is a local turn visible on a rotating exterior?](#s4.15)
- [4.16 · When do mechanical histories fix a linear height response?](#s4.16)
- [4.17 · Can a finite encounter sustain unlimited resolved turning?](#s4.17)
- [4.18 · Do two internal clocks record the same accumulated angle?](#s4.18)
- [4.19 · Can the centre repeat while a longitudinal channel remains open?](#s4.19)
- [4.20 · Can closing the first outgoing channel protect a local clock?](#s4.20)
- [4.21 · How much mechanical history fixes the hidden shape?](#s4.21)
- [4.22 · Can one variation recover an outgoing curve after separation?](#s4.22)

[220](#p220) · [222](#p222) · [287](#p287) · [288](#p288) · [296](#p296) · [297](#p297) · [545](#p545) · [547](#p547) · [345](#p345) · [346](#p346) · [544](#p544) · [391](#p391) · [500](#p500) · [504](#p504) · [562](#p562) · [563](#p563) · [564](#p564) · [571](#p571) · [573](#p573) · [576](#p576) · [584](#p584) · [585](#p585) · [586](#p586) · [587](#p587) · [588](#p588) · [589](#p589) · [590](#p590) · [601](#p601) · [602](#p602) · [603](#p603) · [614](#p614) · [615](#p615) · [616](#p616) · [697](#p697) · [699](#p699) · [700](#p700) · [703](#p703) · [705](#p705) · [706](#p706) · [708](#p708) · [710](#p710) · [711](#p711) · [712](#p712) · [713](#p713) · [715](#p715) · [716](#p716)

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
- [4.1 · How many stationary joins are admissible?](#s4.1)
- [1.1 · Which uniform states solve the equation?](#s1.1)
- [4.2 · Can a return be unstable?](#s4.2)
- [0.4 · When does a pattern persist?](#s0.4)
- [4.3 · Does a returning region contain the same labels?](#s4.3)
- [1.2 · What does a change of frame preserve?](#s1.2)
- [4.4 · What turns around?](#s4.4)
- [0.6 · Which work pays for a return?](#s0.6)
- [4.5 · Can contraction resume after the direct pulse?](#s4.5)
- [4.6 · When does a slope change sign indefinitely?](#s4.6)
- [1.5 · Which time does a background select?](#s1.5)
- [2.1 · Can a front propagate without a distinguished curve?](#s2.1)
- [2.5 · When does one scalar describe a whole group?](#s2.5)
- [4.7 · Does a decreasing phase projection measure all the error?](#s4.7)
- [1.4 · What is finite after subtraction?](#s1.4)
- [10.3 · What follows a moving region?](#s10.3)
- [7.1 · How can a unit be constructed?](#s7.1)
- [8.1 · What is added by mutual linking?](#s8.1)
- [8.3 · When does a joined region remain joined?](#s8.3)
- [0.3 · Which features can be read from a map?](#s0.3)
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
- [10.9 · Is repeated equality of the ledger sufficient?](#s10.9)
- [4.8 · How much of a whole state returns?](#s4.8)
- [4.9 · Do the constituents have to return?](#s4.9)
- [4.10 · Can an internal phase survive unchanged total readings?](#s4.10)
- [4.11 · When does a recurring pattern lose its internal clock?](#s4.11)
- [4.12 · Can the first arc change the response of the next one?](#s4.12)
- [4.13 · Can a fixed region turn with exactly zero work travel?](#s4.13)
- [4.14 · Can an outgoing field turn an initially quiet centre again?](#s4.14)
- [4.15 · How long is a local turn visible on a rotating exterior?](#s4.15)
- [4.16 · When do mechanical histories fix a linear height response?](#s4.16)
- [4.17 · Can a finite encounter sustain unlimited resolved turning?](#s4.17)
- [4.18 · Do two internal clocks record the same accumulated angle?](#s4.18)
- [4.19 · Can the centre repeat while a longitudinal channel remains open?](#s4.19)
- [4.20 · Can closing the first outgoing channel protect a local clock?](#s4.20)
- [4.21 · How much mechanical history fixes the hidden shape?](#s4.21)
- [4.22 · Can one variation recover an outgoing curve after separation?](#s4.22)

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

<a id="s4.1"></a>
## 4.1 · How many stationary joins are admissible?

**Construction** · great-circle restriction · fixed endpoints and chosen lift.

Previous steps [0.2](#s0.2). Common results B.

On a static great circle with coordinate $`z\in[0,L]`$ write $`N=(\cos\phi,\sin\phi,0)`$. For a chosen lift of the endpoints the functional is $`\int(\sqrt{1+\phi_z^2}-1)dz`$. Its first integral $`\phi_z/\sqrt{1+\phi_z^2}`$ is strictly increasing in $`\phi_z`$, so the stationary lift is affine. The second variation at slope $`c`$ is $`\int |\delta\phi_z|^2(1+c^2)^{-3/2}dz`$. It is positive at fixed endpoints within this lift. Distinct signed lifts connecting antipodal data can have the same energy.

Now allow the latitude $`f`$. The quadratic form becomes proportional to $`\int(f_z^2-c^2f^2)dz`$ in that direction. Taking $`f=\sin(\pi z/L)`$ exhibits a negative direction for $`|c|L>\pi`$ and a zero direction at equality. Thus the original positivity did not settle unrestricted stability. The two continued arcs of 220 and 222 use a different periodic variational class and a positive correction. The elementary interval argument illustrates the distinction without claiming their existence in the pure limit.

**Boundary.** The lift and its endpoints restrict the competitors.

Further arguments with their own hypotheses · [220](#p220) · [222](#p222)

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

Further arguments with their own hypotheses · [287](#p287) · [288](#p288) · [296](#p296) · [297](#p297) · [545](#p545) · [547](#p547)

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

Further arguments with their own hypotheses · [345](#p345) · [346](#p346) · [544](#p544)

<a id="s1.2"></a>
## 1.2 · What does a change of frame preserve?

**Construction** · translation invariance in two directions and work per area · great-circle restriction.

Previous steps [1.1](#s1.1). Common results B, C.

On a great circle of phase $`\phi`$ the equation becomes $`\partial_t(\phi_t/\sqrt D)=\partial_z(\phi_z/\sqrt D)`$, $`D=1+\phi_z^2-\phi_t^2`$. Choose $`\phi=t-\int_0^z w(u)\,du`$ with $`w>0`$ smooth and equal to $`k\in(0,1)`$ off a compact interval. Then $`D=w^2`$, the temporal term is stationary and the spatial quotient is identically $`-1`$. Thus an arbitrary such modulation persists in these coordinates. If one also wants equal phases on both sides, impose $`\int(w-k)\,dz=0`$ modulo $`2\pi`$.

For constant $`w=k`$, the longitudinal line element is $`-2k\,dt\,dz+(1+k^2)dz^2`$. Its speeds are $`0`$ and $`2k/(1+k^2)`$. The coordinate $`t'=(t-kz)/\sqrt{1-k^2}`$ gives a uniform rate $`\sqrt{1-k^2}`$ in the boosted frame. A stationary pattern here extends over the entire transverse plane. Its excess per area is not a localized three-dimensional rest energy.

**Boundary.** Only a per-area disturbance on an assigned exterior.

<a id="s4.4"></a>
## 4.4 · What turns around?

**Counterexample** · great-circle restriction · translation invariance in two directions and work per area.

Previous steps [1.2](#s1.2). Common results B.

In the planar great-circle restriction a rigid profile $`\phi=F(z-ct)`$ obeys
```math
(1-c^2)F''/[1+(1-c^2)F'^2]^{3/2}=0.
```
A localized profile with slope vanishing at infinity is therefore trivial unless $`|c|=1`$. At unit speed every smooth profile translates. A crossing of a fixed level by its leading and trailing edges is compatible with strictly one-way work transport. A second crossing by the *same flux label* asks a stronger question. The radial construction in 6.5 uses spatial spreading to obtain such a test. Neither test returns the full pair $`(N,\Pi)`$ to its starting value.

**Boundary.** Two crossings of a fixed level do not certify a return.

Further arguments with their own hypotheses · [391](#p391) · [500](#p500) · [504](#p504)

<a id="s0.6"></a>
## 0.6 · Which work pays for a return?

Prior steps · [0.2](#s0.2)

Write $`c=\sqrt{1-a^2}`$ with $`0<a<1`$, $`G=d_x N`$, $`K=e_3\times N`$ and $`H^2=\det(I+GG^t)+|\Pi|^2+|G^t\Pi|^2`$ using two tangent coordinates. Then $`w=H-aK\cdot\Pi-c`$. Drop the nonnegative spatial terms and minimize over tangent momentum. The minimizer of the remaining expression is $`\Pi=aK/\sqrt{1-a^2|K|^2}`$. Consequently
```math
w\ge\sqrt{c^2+a^2 N_3^2}-c\ge(1-c)N_3^2 .
```
The second inequality is the chord bound for a concave function of $`N_3^2`$. A region B with root mean square height A needs $`W_B\ge(1-c)|B|A^2`$. At rate 0.6 and A=0.8 this requires 0.128 per unit volume. For a moving boundary add the transported density times its normal speed to the negative outward work flux. Use the flux of H minus a times the axial flux. As $`a\to0`$ this particular estimate loses its content.

**Limit.** A central peak cannot substitute for an integral over the original region.

<a id="s4.5"></a>
## 4.5 · Can contraction resume after the direct pulse?

Prior steps · [0.6](#s0.6) · [4.2](#s4.2)

For a fixed region define the cumulative boundary inflow as the negative outward relative-work flux integrated over time. Subtract the initial stock and this inflow from the measured work. This residual should vanish while the regular balance applies. Repeat for nested regions. If an inward force resumes after the direct pulse, check whether the outer region lost the work that the inner region gained. A delayed response at a distant layer can bypass intermediate layers. Separate the contribution of every specified layer by inclusion and exclusion over preparations in which those layers are present or absent. A nonzero mixed term establishes dependence on them all. Its fraction of the total must still be measured. A new extremum or a repeated change of connection does not by itself identify a reservoir.

**Limit.** Recovery of a sign leaves the magnitude, support and next source to be checked.

Further arguments with their own hypotheses · [562](#p562) · [563](#p563) · [564](#p564) · [571](#p571) · [573](#p573) · [576](#p576)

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

Further arguments with their own hypotheses · [584](#p584) · [585](#p585) · [586](#p586) · [587](#p587) · [588](#p588)

<a id="s1.5"></a>
## 1.5 · Which time does a background select?

Prior steps · [0.6](#s0.6) · [1.1](#s1.1)

An imposed equatorial exterior has a signed rate a in radians per unit time. In turns use $`a/(2\pi)`$ and conjugate density $`2\pi q`$. Their product and the available work agree. Write $`c=\sqrt{1-a^2}`$, the quantity denoted by $`s`$ in §1.1. The two linear branches satisfy $`\omega^2=c^2|k|^2`$ and $`\omega^2=a^2+c^2|k|^2`$. Thus $`c/|a|`$ compares terms in the second dispersion relation. It diverges on approaching rest and cannot serve as a fixed calibration across exteriors. In particular a peak in a rotating experiment and a crossing of a spatially twisted initial state do not by themselves define successive stages of one history. Test the latter by evolving one common initial state and monitoring all spatial components of the phase gradient. An axial component alone can fall while a transverse component grows.

**Limit.** No common exterior or clock is selected by these examples.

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

<a id="s2.5"></a>
## 2.5 · When does one scalar describe a whole group?

Prior steps · [1.5](#s1.5) · [2.1](#s2.1)

Take $`0<a<1`$ and $`c=\sqrt{1-a^2}`$ as in §0.6. Write $`\phi=at+\theta`$ for the full equatorial angle, with $`\theta`$ the perturbation of §1.1. Use $`\tau=(t-a\phi)/c,\ u=(\phi-at)/c`$, $`U=\tau-z`$, $`u=F(U)`$ with smooth compactly supported F. Set $`p=F'`$ and require $`1+ap>0`$. The inverse is $`t=(\tau+au)/c,\ \phi=(u+a\tau)/c`$, so $`ct-z=U+aF`$ and $`\sqrt D=c/(1+ap)`$. On a time slice $`dz=-(1+ap)dU`$. With $`q_3=(a+p)/c`$, $`\phi_z=-cp/(1+ap)`$ and $`w=cp^2/(1+ap)`$, integration gives
```math
 E=\int p^2\,dU,\quad W=cE,\quad P_z=E,\quad \Delta Q_3=aE/c,\quad\Delta H=E/c .
```
All integrals are per transverse area. The momentum relation uses $`\int p\,dU=0`$. Here E denotes a profile integral. The excess translation energy is $`\Delta H=W+a\Delta Q_3`$.

Put $`I=\int_{-\infty}^U p^2`$, $`V=\tau+z-I`$, $`B=a/(2c)`$ and $`\Xi=U+2F/a+I`$. The background metric becomes $`-dU\,dV+dy^2`$. In the two linear equations the operator $`-4\partial_U\partial_V+\Delta_y`$ acts alone on the angle variation and with potential $`-4B^2\Xi'`$ on the latitude variation. For transverse wave vector q and factor $`\exp(i kV+i q\cdot y)`$, $`k\ne0`$, integration adds phase $`|q|^2 U/(4k)`$ and, for latitude, $`B^2\Xi/k`$. Beyond the group V shifts by −E and $`\Xi`$ by E. Relative to the reference the two factors are
```math
T_u=e^{-ikE},\qquad T_d=e^{i(-k+B^2/k)E}.
```
Disjoint supports add E and multiply these factors. Equality on an open k interval fixes E by differentiation. One frequency aliases whole turns. At k=B the second factor is one. Oblique mixed variations can resolve more structure. For a finite planar patch restrict the measurement to its domain of dependence.

**Limit.** The transmitted linear map presupposes a common axis, synchronized comparisons and crossing modes.

<a id="s4.7"></a>
## 4.7 · Does a decreasing phase projection measure all the error?

Prior steps · [4.6](#s4.6) · [2.5](#s2.5)

Write $`\omega=\sqrt{1-k^2}`$, $`c=\sqrt{1-a^2}`$ and $`\nu=a\omega`$. One turn lasts $`2\pi/\nu`$ in laboratory time. In the rotating frame the cycle average of the canonical phase pairing is $`J=4\omega/k`$, so $`J_\nu=4/(ak^3)>0`$. The integral around a turn per transverse area in this convention is $`2\pi J`$. It differs from a Lagrangian action. Set $`Q_0=-J_\nu`$.

Let u be the phase variation, w the frequency variation at fixed phase, and δ the full linear response starting at u with transverse wave number q. The bracket is the integrated canonical pairing. With $`\lambda=q^2`$, $`I=[u,\delta]`$, $`Q=[w,\delta]`$, the common longitudinal generator cancels, leaving $`I'=-\lambda\int u_n\cdot A\delta_n dz`$, $`Q'=-I-\lambda\int w_n\cdot A\delta_n dz`$. Here A has tangent eigenvalues $`1/c,c`$. On a whole number of turns the second integrand at $`\lambda=0`$ has zero mean by phase reflection. The first is even. Integrating twice gives
```math
 b_q(t)=Q/Q_0=1+t^2 q^2\,\overline S/(2Q_0)+O_t(q^4).
```
For an independent quadrature put $`h=\mathrm{sech}(kX)`$, $`p=\cos\chi/\omega`$, $`f=2h/[\omega(1+k^2p^2h^2)]`$. Average $`(c/a)\int f^2[h^2/c+c\sin^2\chi\tanh^2(kX)]dX`$ over $`\chi`$ for $`\overline S`$. This is positive.

At $`a=k=0.6`$ [the arithmetic](../outcomes.py) gives −0.3196572. The single first-turn difference at q=0.02 gives −0.3182479. At q=0.24 after two turns the projection is −0.03291 while the relative norm outside the two selected directions is 0.97946. A small projected error can hide a large remainder.

**Limit.** The coefficient is a derivative at zero amplitude and small transverse wave number for a fixed number of turns.

Further arguments with their own hypotheses · [589](#p589) · [590](#p590)

<a id="s1.4"></a>
## 1.4 · What is finite after subtraction?

**Identity** · moving boundaries, finite integrals and valid traces · same subtraction on both sides.

Previous steps [0.4](#s0.4). Common results C.

For a fixed rotation axis $`u`$, $`q=u\cdot(N\times\Pi)`$ and $`j_i=-u\cdot(N\times\Lambda G_i)`$ satisfy a local conservation law because $`(VV^T-\sum_iG_iG_i^T)\Lambda`$ is symmetric. Subtract another solution and multiply the charge law by a constant $`a`$. The resulting density and flux are $`w=\Delta e-a\Delta q`$ and $`F=\Delta S-a\Delta j`$. Replacing $`a`$ by a varying field produces the source $`-a_t\Delta q-\nabla a\cdot\Delta j`$. Even the constant subtraction only makes sense globally after checking the tails.

In 551 the mechanical flux vanishes, so the change of relative work in a fixed interval is $`a[\Delta j]_{\rm left}^{\rm right}`$. A nonzero change is possible with no mechanical energy crossing. The result for this open line has finite work per transverse area in a planar extension. Sections 9.4 and 10.2 give two checks on what can be inferred from this measurement.

**Boundary.** Separate convergence, and the connection between different exteriors, require proof.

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

<a id="s10.9"></a>
## 10.9 · Is repeated equality of the ledger sufficient?

Prior steps · [10.8](#s10.8) · [4.6](#s4.6) · [9.7](#s9.7)

With $`W=E-aQ`$, matching E and Q matches W exactly. A fourth column adds no independent constraint. For the rotating construction of 600 a finite number of simultaneous matches of E, Q, J and W inside a ball is compatible with alternating derivatives and compensating changes outside. One way to see the interpolation issue is to write a scalar difference proportional to $`\prod_{j=0}^k(t-j\tau)`$. It vanishes at every sampled time, but the derivatives there are proportional to $`(-1)^{k-j}j!(k-j)!\tau^k`$. This polynomial illustrates the logical gap. Its realization in the field requires the rank and data construction of 600. The order of the excursion is $`\tau^{k+1}`$ for fixed k and small step. Increasing k changes the preparation.

The stronger test keeps one preparation fixed. Follow the same connected region with a buffer and measure the field and its canonical momentum modulo one permitted symmetry. Record the outward flux and the change of current inside nested windows. Remove each part in matched controls and repeat the same later probe. In 597, even restoring signs and nonlinear transfer coexist with escape from every bounded moving ball. In 587 the indefinite alternation depends on a symmetric line. Neither result decides the unrestricted three-dimensional case.

**Limit.** A failure of this inference does not rule out a localized relative cycle. No complete three-dimensional example passes all tests here.

<a id="s4.8"></a>
## 4.8 · How much of a whole state returns?

Prior steps · [4.6](#s4.6) · [4.7](#s4.7) · [10.9](#s10.9)

**Obstruction.** Equal integrals on a ball can recur through successive incoming packets. In spherical symmetry integrate the radial balance along one ray without its area weight. For matching central and exterior background states, with H the positive Hamiltonian density including the constant,
```math
 \frac{d}{dt}\int_0^\infty -\Pi\cdot N_r\,dr
 =-2\int_0^\infty (|N_r|^2+(\Pi\cdot N_r)^2)/(rH)\,dr.
```
A nontrivial return would require the integral of a strictly negative derivative to vanish. An active centre contributes a boundary term. In a prepared family the interior repeats and the radial integral matches at three instants, while the connecting layer accumulates an orientation error. Neither the central argument nor spherical symmetry is assumed in the following comparison.

**Experiment.** Use the exterior frame with a=0.96. For Y=(N,Π), compare $`\epsilon_s(t)=\|Y(s+t)-Y(s)\|_2/\|Y(s)-Y_\infty\|_2`$, using equal component weights and no final shift or rotation. The fitted interval ends at 5T/4. The labels m count the initial winding on a chosen circle.

|m|T|ε₀(T)|ε₀(3T)|largest later error|ε₀(12T)|
|---|---:|---:|---:|---:|---:|
|1|6.51820|1.68%|4.65%|8.64%|14.97%|
|3|6.49011|2.23%|5.81%|9.55%|21.36%|

For the later test take the maximum at s/T=1.5, 1.75, 2, 2.25 over delays T, 2T, 3T in the larger periodic cube of side 88. The long test uses side 64 and can include recirculation. Through 3T the sampled minimum of W inside radius 12 relative to its own initial value exceeds 99% in both cases. Initial shares of the whole are 91.34% and 56.20%.

**Challenge.** Change the input length by ±5%, restore P, J₃ and excess Q₃, and compare the rms radius with its simultaneous baseline. The ratio of the signed offsets at 3T and at zero exceeds 0.98 for all four perturbations. The required reduction to 0.5 fails. Work changes in this comparison. Scale the odd tilt by 1/50 and its even correction by 1/2500. The return errors at 3T agree to within 0.002 percentage points with linear evolution at $`\sqrt{a^2+(1-a^2)|k_{\rm FD8}|^2}`$. Reducing both parts by 1/50 changes their relative orders and yields errors above 26%.

**Independent linear calculation.** At each grid frequency use the two input coefficients $`N=\widehat{N_3}`$, $`P=\widehat{\Pi_3}`$. Group by sorted absolute frequency indices $`i,j,k`$ including all permutations and signs exactly once. For n=64 and spacing one use
```math
 d(i)=2\sum_{\ell=1}^4 c_\ell\sin(2\pi\ell i/n),\quad
 c=(4/5,-1/5,4/105,-1/280),\quad
 \omega^2=a^2+b^2(d(i)^2+d(j)^2+d(k)^2).
```
Here $`b=\sqrt{1-a^2}`$. For each group the supplied row contains i,j,k and the sums of $`|N|^2, |P|^2,\mathop{\mathrm{Re}}\nolimits(N\bar P)`$ divided by the combined initial squared norm. Set $`x=\cos\omega t,\ y=\sin\omega t`$. Propagate the two coefficients to $`(xN+byP/\omega,xP-\omega yN/b)`$. For a difference of two states replace x,y by their differences at the two times. Squaring, adding and summing over groups uses just those three moments. Divide by the squared norm at the earlier time and take the square root. This reconstructs the linear error without storing the spatial phases. It cannot reconstruct the nonlinear trajectory.

**Limit.** The observations are finite and sampled. Neither periodicity nor a restoring family at fixed total work follows.

Further arguments with their own hypotheses · [601](#p601) · [602](#p602) · [603](#p603)

<a id="s4.9"></a>
## 4.9 · Do the constituents have to return?

Prior steps · [4.7](#s4.7) · [4.8](#s4.8)

Follow a moving interval and balance the two directed contributions through its ends. Under bounded through times neither direction alone can maintain a positive long-time mean by preserving the same passing pieces. Integrate the directed balances with opposite signs on opposite sides. The entering and leaving terms require conversion of opposite signs within bounded separation in the localization test of 614. Compare this with the limit in 615. Removing the short variation before computing deformation cost loses information even for a constant limiting map. Conversely the mean tensor and deformation cost together need not determine the growing perturbation. In 616 one can recover frequencies of a repeating centre from passing delays within the specified exact family. Changing phase during overlap need not change final delay. These tests resolve distinct information in a return.

**Limit.** An open line, a limit of oscillations and a repeating family have separate hypotheses.

Further arguments with their own hypotheses · [614](#p614) · [615](#p615) · [616](#p616)

<a id="s4.10"></a>
## 4.10 · Can an internal phase survive unchanged total readings?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [4.9](#s4.9). Common results B, C.

A relative phase survives the restoration of two frequencies, magnitudes and integrated stores. Use a later calibrated probe to read the phase in its quadratic measure and compare inputs with the same longitudinal readings.

For the quantitative test use study 697 and inspect `cone`, `frame`, `ray`, `record`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The reading is perturbative. A full volume calculation is absent.

[Reproduction](../survival/README.md) · [Study 697](#p697)

<a id="s4.11"></a>
## 4.11 · When does a recurring pattern lose its internal clock?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [4.10](#s4.10). Common results B, C.

For phase `Ωt + Kx` the sign of `Ω² − K²` distinguishes three longitudinal regimes. For positive sign transform to a spatially uniform rotation. At zero sign the exhibited profile drops to a curve. For negative sign a visible repeat can travel outside the characteristic interval while a nontrivial interior relative repeat is excluded.

For the quantitative test use study 699 and inspect `edge`, `rows`. Keep the limiting argument separate from the sampled calculation.

**Limit.** A repeating value at a fixed coordinate need not travel with a localized perturbation.

[Reproduction](../survival/README.md) · [Study 699](#p699)

<a id="s4.12"></a>
## 4.12 · Can the first arc change the response of the next one?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [4.11](#s4.11). Common results B, C.

Two finite inputs can amplify a small directional change into a finite rotation of a later arc. Hold the lengths and arrival times fixed and vary the relative directions. Each separate strip has unit square root of the determinant. The overlap depends on both directions.

For the quantitative test use study 700 and inspect `grid`, `thresholds`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The finite amplification requires its prepared overlap and has a time cost.

[Reproduction](../survival/README.md) · [Study 700](#p700)

<a id="s4.13"></a>
## 4.13 · Can a fixed region turn with exactly zero work travel?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [4.12](#s4.12). Common results B, C.

With vanishing work travel and no input in every direction the map in the bounded region is constant. Use vanishing of the nonnegative integrated current magnitude over an open time interval. Cancellation of vector components in the total impulse is insufficient.

For the quantitative test use study 703 and inspect `jets`, `rows`. Keep the limiting argument separate from the sampled calculation.

**Limit.** Exact vanishing cannot be inferred from small measured drift.

[Reproduction](../survival/README.md) · [Study 703](#p703)

<a id="s4.14"></a>
## 4.14 · Can an outgoing field turn an initially quiet centre again?

**Conditional** · small smooth releases in open space with a constant far field.

Previous step [4.13](#s4.13). Common results B, C.

After direct waves leave, a prepared outgoing solution can return a complete projected turn to the centre. Compare the two endpoint values of the map and separately track the tangent-plane projection along the path. Fix the resolution before counting late events.

For the quantitative test use study 705 and inspect `realized`, `refined`, `targets`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The construction concerns small smooth data on a quiet exterior. Fixed distinguishability limits the observation time.

[Reproduction](../survival/README.md) · [Study 705](#p705)

<a id="s4.15"></a>
## 4.15 · How long is a local turn visible on a rotating exterior?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [4.14](#s4.14). Common results B, C.

A nonzero conserved transverse integral Q forces decaying returns for small smooth data on the rotating branch. Set `b = √(1 − a²)` and `m = a/b`. The radius in the plane of height and scaled conjugate momentum is asymptotic to `K t^(−3/2)` with `K = √m norm(Q)/(2πb)^(3/2)`. Equating it to resolution ρ gives a visible horizon asymptotic to `(K/ρ)^(2/3)`. At zero Q the bound improves to order `t^(−5/2)`.

For the quantitative test use study 706 and inspect 2 rows. Keep the limiting argument separate from the sampled calculation.

**Limit.** A turn approaching the background period at vanishing amplitude is insufficient evidence of retention.

[Reproduction](../survival/README.md) · [Study 706](#p706)

<a id="s4.16"></a>
## 4.16 · When do mechanical histories fix a linear height response?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [4.15](#s4.15). Common results B, C.

Compact smooth changes of one great circle on a quiet exterior have a uniqueness property that extended layers can lose. Compare the full histories of the work density and three currents. Keep the compact-support hypothesis when inferring the linear height equation.

For the quantitative test use study 708 and inspect `cycles`, `jets`, `pulse`. Keep the limiting argument separate from the sampled calculation.

**Limit.** Equal integrated readings alone are weaker. Extended preparations admit ambiguity.

[Reproduction](../survival/README.md) · [Study 708](#p708)

<a id="s4.17"></a>
## 4.17 · Can a finite encounter sustain unlimited resolved turning?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [4.16](#s4.16). Common results B, C.

A finite encounter can complete one switch and carry its difference away. Keep the work, spatial resolution and equatorial organization fixed when applying the accumulated angle and coverage bounds.

For the quantitative test use study 710 and inspect `algebra`, `histories`, `strips`. Keep the limiting argument separate from the sampled calculation.

**Limit.** Changing the resolution or continually supplying new inputs changes the bound.

[Reproduction](../survival/README.md) · [Study 710](#p710)

<a id="s4.18"></a>
## 4.18 · Do two internal clocks record the same accumulated angle?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [4.17](#s4.17). Common results B, C.

For a small compact perturbation of a rotating exterior, relative longitude can remain bounded while a scaled height pair keeps turning. Compare the lifted longitude with the angle of the height and its conjugate variable. Track the radius as well as the turn count.

For the quantitative test use study 711 and inspect `algebra`, `local`, `rays`, `signs`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The two angles are distinct observables. Turn count alone does not fix a unit of action.

[Reproduction](../survival/README.md) · [Study 711](#p711)

<a id="s4.19"></a>
## 4.19 · Can the centre repeat while a longitudinal channel remains open?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [4.18](#s4.18). Common results B, C.

A return of the leading core coordinates is compatible with a forced exterior wave. Resolve the even perturbation of the exact repeat. With shape k and `ω² = 1 − k²` the leading coupling `4ω²/k` is nonzero. For scaled frequency above unity an open channel obstructs a normalized finite-norm continuation converging to the clock shift.

For the quantitative test use study 712 and inspect `a`, `rows`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The exclusion applies to the specified weighted limit of this family. It is not a general exclusion of moving rings.

[Reproduction](../survival/README.md) · [Study 712](#p712)

<a id="s4.20"></a>
## 4.20 · Can closing the first outgoing channel protect a local clock?

**Conditional** · uniform rotation at both longitudinal ends.

Previous step [4.19](#s4.19). Common results B, C.

The second harmonic gives a nonzero outgoing projection across the interior of the periodic family. Take an exact longitudinal repeat with shape 0 < k < 1 and frequency squared 1 − k². If a family of localized variations continued its clock shift as the transverse wavenumber tended to zero, pairing with every open channel would give zero. In the longitudinal equation test harmonic two. Its pairing contains a strictly positive integral with a fixed sign from the rotation current. Reducing the first frequency below the threshold of study 712 cannot cancel that term. Finite tests of the integral check the coefficient and its dependence on the end limits.

For the quantitative test use study 713 and inspect `a`, `exact`, `residues`, `rows`. Keep the limiting argument separate from the sampled calculation.

**Limit.** This excludes continuations with the stated weighted convergence, finite spatial norm and unit-modulus period multiplier. It does not exclude other oscillations or decide the fate of a compact ring.

[Reproduction](../survival/README.md) · [Study 713](#p713)

<a id="s4.21"></a>
## 4.21 · How much mechanical history fixes the hidden shape?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [4.20](#s4.20). Common results B, C.

Under a rank and curvature condition, two time derivatives of momentum in addition to energy and momentum determine the state up to one target isometry. On a connected region of one slice assume spatial rank one and rank two after including time. Use the nonzero momentum direction or an independently known common normal to identify the leaves. On each leaf require nonzero mean curvature somewhere. A compact boundaryless leaf meets this last condition. The first time derivative of momentum gives a stress divergence. The second detects a difference in how internal directions turn. In the constructed pairs even the complete initial stress and the listed integrated budgets agree, yet the second derivatives separate. This supplies a test of the information missing from a single mechanical snapshot.

For the quantitative test use study 715 and inspect `R`, `a`, `c`, `ms`, `ps`, `rows`. Keep the limiting argument separate from the sampled calculation.

**Limit.** Reconstruction in this class uses spatially resolved derivatives and regularity. Neither a global integral nor a reading at the centre provides those data.

[Reproduction](../survival/README.md) · [Study 715](#p715)

<a id="s4.22"></a>
## 4.22 · Can one variation recover an outgoing curve after separation?

**Conditional** · a finite observation before signals from the transverse edge arrive.

Previous step [4.21](#s4.21). Common results B, C.

In a protected region the response over a full set of ordered pairs supplies a Gram matrix for the transported tangent vectors. Write a travelling solution as N = C(u), u = t − x. Equal squared tangent speeds give equal mechanical readings. A transverse linear variation with constant probe amplitude on the support transports a derivative along C. Resolve tangents in a parallel orthonormal frame. Their measured kernel is U(u) dot U(v). Symmetry completes the sampled triangle. At most two independent vectors determine coordinates for every remaining tangent up to one common orthogonal transformation. Integrate the frame equations C′ = U₁E₁ + U₂E₂ and Eᵢ′ = −UᵢC from an orthonormal triple to recover the curve up to one target isometry.

For the quantitative test use study 716 and inspect `bound`, `cost`, `rho`, `rows`. Keep the limiting argument separate from the sampled calculation.

**Limit.** This requires the full continuum response on the stated support and its linear variation. A single number, the curvature magnitude alone or a few samples cannot guarantee the reconstruction.

[Reproduction](../survival/README.md) · [Study 716](#p716)

<a id="details"></a>
## Selected studies

These are excerpts from the local treatments. For the notation preceding an excerpt, follow its source link. Numbers refer to the study sequence. Omitted material remains omitted. Where the argument depends on a missing table or a separate calculation the excerpt cannot certify that step.

<a id="p220"></a>
[Source 220](../studies/LX.md#p220) · [Contents](#main)

## 4. Exact Stationary Circle Arcs, Paired Transverse Spectra, Invariant Area-Density Readout, and Sharp $`\sqrt{2}`$ Convex-Hull / Four-Pair Aperture Obstruction (Package 220)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Exact Stationary Holomorphic Circles $`C_j(t)`$, Continuous Regularity $`H > 0.23`$, Anticommuting Paired 3-Component Transverse Blocks, and Invariant Area-Density Readout $`b_*`$).**
*On $`X = \mathbb{C}/(2, \tau)`$ in the exact slow functional of Theorem 2.2(2) (no claim of finite-$`\beta`$ extremum continuation here), define $`L_{\mathrm{rot}} = (1 + i X_0)/\sqrt{2}`$ ($`\det L_{\mathrm{rot}} = 1`$), $`U_A = i Z_0`$, $`U_B = e^{i\pi/4} I`$, $`V_j = L_{\mathrm{rot}} U_j`$, and the closed embedded circles ($`t \sim t + \pi`$)*

```math
C_j(t) = E\cos t + V_j O\sin t \qquad (j \in \{A, B\}).
```

1. *(Exact continuous regularity $`H > 0.23`$ without $`t`$-discretization.) For $`C_j(t)`$, the normalized weighted spinor squared norm $`H`$ has nonzero Fourier classes strictly restricted to $`(0, 0)`$ ($`r = 1`$), $`(0, 2)`$ ($`r = \pm\cos 2t`$), and the cross-character pair $`\pm(1, 3)`$ ($`A`$) or $`\pm(1, 2)`$ ($`B`$) with constant-phase modulus $`\lvert\sin 2t\rvert/\sqrt{2}`$. Replacing $`e^{-\pi\sqrt{3}/24}`$ by the rational upper bound $`z = 4/5`$ and $`1/\sqrt{2}`$ by $`71/100`$, exact integer sums on $`\lvert m - n\rvert, \lvert n\rvert \le n_0`$ ($`n_0 = 8, 12`$) plus rigorous tail $`180 z^{(n_0 + 1)^2}`$ bound the four sector sums strictly below `0.057, 0.113, 0.599, 0.184` (`raw/cert.json`), proving $`H > 0.23`$ uniformly across **all** real $`t`$ and **all** $`(x, y) \in X`$ (zero spinor zeros anywhere on either circle).*
2. *(Exact three-isometry characterization and unconstrained stationarity.) Three explicit joint torus/target isometries — (i) half-period $`1 + \tau/2`$ ($`A`$) or $`\tau/2`$ ($`B`$) compensated by $`X_0`$; (ii) $`S J_{\mathrm{inv}}`$ ($`A`$) or $`S^{-1} J_{\mathrm{inv}}`$ ($`B`$, $`J_{\mathrm{inv}} f(w) = f(-w)`$) compensated by $`Z_0`$; and (iii) antilinear reflection $`\mathcal{R} f(w) = e^{2\pi i \tau w^2}\overline{f(\tau^2\bar w)}`$ (acting identically as $`L_{\mathrm{rot}}^{-1}`$ on $`E, O`$) composed with compensated $`S^2`$ ($`A`$) or $`S`$ ($`B`$) — leave $`C_j(t)`$ pointwise invariant and cut out a strictly 1-dimensional smooth connected fixed component coinciding with the circle. Consequently:*
   - *The homogeneous resultant $`R_{\mathrm{res}}(C_j(t))`$ is strictly real and positive everywhere ($`R_{\mathrm{res}}(E) = 1`$), certifying $`r(A) = 0`$ and $`r(B) = -1 \equiv 3 \pmod 4`$ (the two opposite odd classes).*
   - *The velocity $`C_j'(t)`$ is **identically orthogonal** to all 5 background isometries (zero frame subtraction along the curve).*
   - *Under the schedule $`dt/ds = \sqrt{2 W_{\mathrm{pot}}(t)/m(t)}`$, each open half-circle $`t \in (0, \pi/2)`$ solves the **full unconstrained** slow Euler–Lagrange equation on $`\mathbb{R}`$ with exact length $`\sigma_j = \int_0^{\pi/2}\sqrt{2 W_{\mathrm{pot}}(t) m(t)}\,dt`$ (`136.176846` for $`A`$, `21.008174` for $`B`$, sum `157.185021`, certifying $`x \le x_s \le \sigma_A`$, $`y \le y_s \le \sigma_B`$, $`u \le x + y \le \sigma_A + \sigma_B`$), while its tangent second variation factors as $`\int\lvert(\partial_s - \partial_l\sqrt{2 W_{\mathrm{pot}}})\eta\rvert^2\,ds`$ (unique kernel $`\mathbb{R} l'`$).*
3. *(Anticommuting paired 3-component transverse blocks and scalar tail-junction matrix.) On the 6-dimensional first-involution-breaking transverse sector ($`M = A_{\mathrm{mat}} V_j`$ at $`d = C_j'`$, plus Hermitian $`Z_0, i X_0 Z_0`$), the linearized second and third circle isometries obey $`J_2^2 = 1`$, $`J_2 J_3 = -J_3 J_2`$ ($`J_3^2 = +1`$ on $`A`$, $`-1`$ on $`B`$), splitting the 6-component quadratic form (including Schur elimination of frame velocities) orthogonally into **two isometric 3-component blocks**. Thus every negative mode, kernel direction, or invariant-norm eigenvalue has even multiplicity $`\ge 2`$, and on the 2-dimensional incoming $`B`$-direction $`(V_B, V'_B)`$ ($`V'_B = i Z_0 V_B Z_0`$) at $`t = \delta`$ of arc $`A`$, symmetry forces the reduced $`2 \times 2`$ junction matrix $`R_{\mathrm{jun}}`$ to be strictly scalar (exact equal eigenvalues for any common scalar basis).*
4. *(Orientation-free area-density readout $`b_*`$ and slow-jet wave threshold.) Define the three nontrivial half-period Fourier $`L^2`$-norms of $`j = N \cdot (N_x \times N_y)`$ and their second-largest value:*

```math
p_\ell = \left(\sum_{(m, n)\bmod 2 = \ell} \lvert\widehat j_{m, n}\rvert^2\right)^{1/2} \quad (\ell \in \{01, 10, 11\}), \qquad b_* = \text{second-largest of } (p_{01}, p_{10}, p_{11}).
```

   *Then $`b_*`$ is invariant under all $`SO(3)`$ rotations, torus translations, and sign reversal of $`j`$. On every holomorphic degree-4 map, $`b_* = 0 \iff d_* = 0`$ (since $`j(dx^2 + dy^2)`$ determines the conformal map up to target $`SO(3)`$ isometry); on $`C_A`$ only $`p_{11} > 0`$ and on $`C_B`$ only $`p_{10} > 0`$, allowing direct recovery of $`\lvert\sin 2t\rvert`$ and $`\lvert\cos 2t\rvert`$ from $`j`$ via $`\Delta f = j - \bar j, H = e^f/\langle e^f\rangle`$. Under strict binding $`u < x + y`$, every $`o(h)`$-minimizing 3D sequence retains $`b_* \ge c > 0`$ on a positive-length slow interval outside a set of slow length $`o(1)`$. Outside conformal maps, $`b_* > 0`$ still proves simultaneous loss of all three half-periods, whereas $`b_* = 0`$ does not (an explicit equatorial map with three small-amplitude cosines $`X_1, X_2, X_1 + X_2`$ breaks all three half-periods with $`j \equiv 0`$). In smooth time evolution, joint half-shift/rotation symmetry of $`(N, \Pi)`$ persists as long as smooth uniqueness holds (forbidding $`b_* > 0`$ from purely single-symmetry waves); in the leading slow-jet reduction $`\tfrac{1}{2}\|p_T\|_2^2 - \tfrac{1}{2}\|p_s\|_2^2 - (G - G_0)`$ ($`T = h t_{\mathrm{phys}}`$), any spatial profile along $`s`$ with both ends at $`E`$, reaching $`O`$ at an intermediate point, and returning to $`E`$ inside circle $`j`$ has instantaneous energy $`\ge 2\sigma_j`$ (sharp infimum over slices; does not guarantee pair creation).*

**Theorem 4.2 (Self-Contained Convex-Hull Six-Pair Matrix Obstruction, Sharp $`\sqrt{2}`$ Chord Bound, and Exact Four-Pair Midpoint Realization on Arcs $`A, B`$).**
*Let $`N : X \times [z_-, z_+] \to S^2`$ be **any** smooth degree-4 open transition connecting endpoints in $`K`$ (or within pointwise chord $`< 1/2`$ of $`K`$ on both ends, closed by short geodesic arcs), with **no** assumption on energy cost, small $`\beta`$, scale separation, or minimality:*
1. *(Six-pair zero-matrix witness and sharp $`\sqrt{2}`$ chord bound.) For every mandatory half-period $`\delta`$ — all three $`\{1, \tau/2, 1 + \tau/2\}`$ for odd-$`e`$ full transitions; $`\{1, \tau/2\}`$ for odd-$`A`$ ($`i = 0`$); $`\{1, 1 + \tau/2\}`$ for odd-$`B`$ ($`i = 1`$) — there exist a slice $`z`$ and **at most six** pairs $`u_i = N(w_i, z)`$, $`v_i = N(w_i + \delta, z)`$ with nonnegative weights $`\sum_i t_i = 1`$ such that*

```math
\sum_{i=1}^{m} t_i\,\frac{u_i v_i^{\mathsf{T}} + v_i u_i^{\mathsf{T}}}{2} = 0 \qquad (m \le 6),
```

   *and consequently, for every mandatory column,*

```math
\max_z \min_{R \in SO(3)} \max_{w \in X} \bigl\lvert N(w + \delta, z) - R N(w, z)\bigr\rvert \ge \sqrt{2},
```

   *sharpening Theorem 3.2's $`1/10`$ bound by more than a factor of 14 (and for $`\delta = 1`$ without rotation, an exact antipode $`\max\lvert v - u\rvert = 2`$ is forced; if the symmetric matrix sum has Frobenius error $`\eta`$, the weighted bidirectional squared chord is $`\ge 2 - 2\sqrt{3}\,\eta`$, and pointwise chord errors $`\le \varepsilon`$ perturb the matrix sum by at most $`2\varepsilon`$). Proof: if $`0`$ lies outside the compact convex hull of $`\{(u v^{\mathsf{T}} + v u^{\mathsf{T}})/2\}`$ in $`\mathrm{Sym}_3`$ ($`\dim 6`$, Carathéodory on the path-connected torus image lowers 7 to 6), separation yields $`v^{\mathsf{T}} S(z) u > 0`$ everywhere; gluing smoothly to the exact background involution $`J_0`$ yields nondegenerate $`S(z)`$ and continuous proper orthogonal involution $`J(z) = \mathrm{sign}\,S(z)`$ with $`u + J v \neq 0`$. On a closed odd-$`e`$ loop with $`(p, q) = (0, 0)`$, the moving-axis lift of Theorem 3.2 forces a double-quotient parity contradiction on $`\nu`$; for an open odd piece $`A`$ (resp. $`B`$), appending the reverse symmetric arc $`B^{-1}`$ (resp. $`A^{-1}`$, which preserves $`\tau/2`$ resp. $`1 + \tau/2`$ everywhere) and $`K`$-closures yields a closed odd-$`e`$ loop whose witness cannot lie on the added pieces, forcing it inside $`A`$ (resp. $`B`$) for the second half-period (and for $`\delta = 1`$, $`J \equiv I`$ would give even $`p`$, contradicting oddness).*
2. *(Exact four-pair midpoint realization on $`C_A, C_B`$.) At the midpoint $`t = \pi/4`$ of the exact stationary circles $`C_A, C_B`$, evaluating the four explicit points $`(w_1, w_2, w_3, w_4) = (3/4, (1+\tau)/4, \tau/8, -\tau/8 - 1/2)`$ for $`A`$ and $`(1/4, (1+\tau)/4, 3/4 + \tau/8, -1/4 - \tau/8)`$ for $`B`$ (where $`V_j O(w_3) = D_{\mathrm{op}} E(w_3)`$ with $`D_{\mathrm{op}} = (Z_0 - Y_0)/\sqrt{2}`$, making $`1 \pm D_{\mathrm{op}}`$ orthogonal projectors) gives $`v = u`$ along $`Z, Y`$ at $`w_1, w_2`$ and $`v = -u`$ along $`(Z \mp Y)/\sqrt{2}`$ at $`w_3, w_4`$. With equal weights $`1/4`$, even the **full non-symmetrized** outer-product average $`\frac{1}{4}\sum_{i=1}^4 u_i v_i^{\mathsf{T}} = 0`$ vanishes identically for **both** mandatory half-periods while attaining Frobenius norm $`1/\sqrt{2} \approx 0.707107`$ (and trace $`1`$ against the conserved rotation) on the conserved half-period (`raw/pairs.json`).*

### Tier II — Verified Primary Certificates (Tables 5–6)

**Table 5 (Package 220 · Exact Continuous Regularity Sums, Direct Stationary Circle Lengths, Released-Descent Checks, and Finite-Basis Second Variation).** *Top block: rational Fourier upper majorants in parts per million (`packet_220/raw/cert.json`, certifying $`H > 0.23`$ for all real $`t`$). Second block: direct lengths $`\sigma_j`$ and degree/class controls (`raw/direct.json`; $`n = 64`$ sum $`\sigma_A + \sigma_B = 157.1850205595`$). Third block: released-symmetry descent across 11 coordinates (`raw/brief.json` + `raw/coefs.json`, showing `A` at $`k = 4`$ suffers severe curvature error `12.255422` vs. `58.415214` on mesh refinement — rejected — while $`k = 8`$ matches to 6 digits and `phase defect` collapses to `5.780e-05` / `1.386e-06`). Bottom block: exact-circle second variation in finite sine bases (`raw/slow.json`, `—` for the auxiliary $`\gamma = 1/3`$ 4-component column not run).*

| Block / Arc | $`n`$ / Lim | $`k`$ / `00` | $`\gamma`$ / `02` | Cost / Sym / `A` | Grad / Minus / `B` | 6-Comp / Plus / $`\min H`$ | 4-Comp / Max $`d_*`$ / Deg Err | Ref Root / Class | Phase Defect |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `cert` (ppm) | `8` | `56346` | `112682` | `598881` | `183069` | — | — | — | — |
| `cert` (ppm) | `12` | `56344` | `112680` | `598878` | `183066` | — | — | — | — |
| `A` (direct) | `48` | — | — | `136.176861` | `1771.77007` ($`G_0`$) | `0.398851` | `2.096e-08` | `0` | — |
| `A` (direct) | `64` | — | — | `136.176846` | `1771.77007` ($`G_0`$) | `0.398503` | `1.719e-11` | `0` | — |
| `B` (direct) | `48` | — | — | `21.008174` | `1771.77007` ($`G_0`$) | `0.884782` | `8.882e-16` | `3` | — |
| `B` (direct) | `64` | — | — | `21.008174` | `1771.77007` ($`G_0`$) | `0.884707` | `8.882e-16` | `3` | — |
| `A` (brief) | — | `4` | — | `136.188446` | `136.188446` | `136.188446` | `5.828e-07` | `12.255422` / `58.415214` | `5.273e-03` |
| `B` (brief) | — | `4` | — | `21.008419` | `21.008419` | `21.008419` | `8.548e-08` | `127.008783` / `127.007647` | `8.260e-04` |
| `A` (brief) | — | `8` | — | `136.176853` | `136.176853` | `136.176853` | `3.898e-07` | `37.759979` / `37.760060` | `5.780e-05` |
| `B` (brief) | — | `8` | — | `21.008174` | `21.008174` | `21.008174` | `8.987e-08` | `78.479538` / `78.479532` | `1.386e-06` |
| `A` (slow) | `48` | `8` | `1` | `136.176861` | `5.107e-13` | `39.721126` | `123.278315` | — | — |
| `B` (slow) | `48` | `8` | `1` | `21.008174` | `2.318e-13` | `101.604522` | `27.638548` | — | — |
| `A` (slow) | `48` | `8` | `0.333333` | `136.176861` | `7.147e-07` | `75.861618` | — | — | — |
| `A` (slow) | `60` | `12` | `1` | `136.176846` | `2.004e-12` | `28.785725` | `89.960691` | — | — |
| `B` (slow) | `60` | `12` | `1` | `21.008174` | `3.464e-13` | `74.417606` | `19.713186` | — | — |
| `A` (slow) | `60` | `12` | `0.333333` | `136.176846` | `8.614e-08` | `74.895405` | — | — | — |

**Table 6 (Package 220 · Finite-Basis Tail-Junction Excess and Exact Four-Pair Midpoint Aperture Witness).** *Top block: incoming $`B`$-tail penetration through arc $`A`$ (`packet_220/raw/join.json` log-map and `raw/far.json` reciprocal $`p`$-map; endpoint parameters $`\lambda_A = 49.2463808, \lambda_B = 17.2058642, m_B = 2.42657237, r = \lambda_B/\lambda_A = 0.349383323`$; releasing the far end lowers the normalized excess at $`\delta = 0.005`$ from `8.467508` to `4.598822`, and refining $`p`$-quadrature from `104` to `132` nodes changes the result by `< 1e-6`). Bottom block: exact 4-pair midpoint ($`t = \pi/4`$) witness from `raw/pairs.json` (showing the coarse $`12^2`$ false positive `+0.159369` on `B`, `—` where no 4-point subset exists on $`12^2`$, machine-zero norms `< 5.7e-16` on both mandatory half-periods at $`24^2, 48^2`$, and `0.707107` = $`1/\sqrt{2}`$ on the conserved half-period).*

| Method / Arc | $`k`$ | Grid $`n`$ | Nodes | $`\delta`$ / $`\min u_1 v_1`$ | Block Low / Norm $`\delta = 1`$ | Norm Excess / Norm 2nd Mand. | Norm Conserved |
|---|---:|---:|---:|---:|---:|---:|---:|
| `log` (join) | `8` | `48` | `56` | `0.05` | `39.651611` | `21.301695` | — |
| `log` (join) | `8` | `48` | `56` | `0.02` | `37.030824` | `12.741222` | — |
| `log` (join) | `8` | `48` | `56` | `0.01` | `35.781605` | `11.156524` | — |
| `log` (join) | `8` | `48` | `56` | `0.005` | `34.877443` | `11.164209` | — |
| `log` (join) | `12` | `60` | `88` | `0.05` | `29.956819` | `20.130741` | — |
| `log` (join) | `12` | `60` | `88` | `0.02` | `27.968342` | `10.967134` | — |
| `log` (join) | `12` | `60` | `88` | `0.01` | `26.783513` | `8.921825` | — |
| `log` (join) | `12` | `60` | `88` | `0.005` | `25.862362` | `8.467508` | — |
| `p` (far) | `12` | `48` | `72` | `0.01` | `20.017436` | `5.684211` | — |
| `p` (far) | `12` | `48` | `72` | `0.005` | `19.955266` | `4.638697` | — |
| `p` (far) | `12` | `48` | `72` | `0.002` | `19.885444` | `4.135766` | — |
| `p` (far) | `20` | `60` | `104` | `0.01` | `12.565616` | `5.659629` | — |
| `p` (far) | `20` | `60` | `104` | `0.005` | `12.541798` | `4.598822` | — |
| `p` (far) | `20` | `60` | `104` | `0.002` | `12.514793` | `4.092520` | — |
| `p` (far) | `20` | `60` | `132` | `0.002` | `12.514793` | `4.092520` | — |
| `A` (pairs) | — | `12` | — | `-0.245702` | — | — | — |
| `A` (pairs) | — | `24` | — | `-0.370590` | `5.448e-16` | `3.992e-16` | `0.707107` |
| `A` (pairs) | — | `48` | — | `-0.370590` | `5.322e-16` | `3.950e-16` | `0.707107` |
| `B` (pairs) | — | `12` | — | `0.159369` | — | — | — |
| `B` (pairs) | — | `24` | — | `-0.017037` | `5.242e-16` | `4.779e-16` | `0.707107` |
| `B` (pairs) | — | `48` | — | `-0.017037` | `5.603e-16` | `4.899e-16` | `0.707107` |

---

<a id="p222"></a>
[Source 222](../studies/LXI.md#p222) · [Contents](#main)

## 2. Static Continuation, Full-Tube Local Minimality, Boosted Budgets, and Protected Threshold Exclusion (Package 222)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Exact Static Continuation of Both Degree-4 Transition Arcs, Unconstrained Morse Index Zero, Strict Tubular Local Minimality, and Exact Boosted Budgets).**
*Fix the flat double triangular torus $`X`$ with periods $`2`$ and $`\tau = e^{i\pi/3}`$ (cross-sectional area $`\sqrt{3}`$, transverse degree $`+4`$), axial line $`\mathbb{R}_z`$, quiet uniform vacuum ($`a = 0`$), $`\beta = \alpha/(1 + 2\alpha) > 0`$, and slow scale $`h = \sqrt{\beta}`$, $`s = h z`$. Let $`p_j(t) = [E\cos t + V_j O\sin t]`$ ($`j \in \{\mathrm{A}, \mathrm{B}\}`$) denote the two regular holomorphic transition arcs of Package 220 joining the periodic triangular support orbit $`K_\beta`$ of Package 218.*

1. *(Exact static continuation and excess-energy expansion, `LIFT.md`.) For all sufficiently small $`\beta > 0`$ (**no explicit numerical upper bound $`\beta_0`$ is established**), **each** of the two arcs `A` and `B` continues to a smooth exact static solution $`N_\beta`$ of the full unmodified determinantal Euler–Lagrange PDE on $`X \times \mathbb{R}_z`$, critical with respect to **all** smooth variations with compact axial support (not restricted to the symmetry subspace). As $`s \to \pm\infty`$, $`N_\beta`$ converges exponentially in $`s`$ (in every fixed $`H^k`$ norm) to exact reconstructed periodic triangular supports in $`K_\beta`$ (possibly with distinct registrations), preserving the relative transition types `A`, `B` of Package 219. On bounded smooth static jets ($`B = d_X N`$, $`j = N \cdot (N_x \times N_y)`$, $`C = I + B B^{\mathsf{T}}`$, $`D_2 = \det C = 1 + \lvert B\rvert^2 + j^2`$, $`A_{\mathrm{ax}} = D_2 N_s^{\mathsf{T}} C^{-1} N_s`$, $`D = D_2 + \beta A_{\mathrm{ax}} \ge 1`$), the cross-sectional density expands as $`F + \beta B_1 + \beta^2 B_2 + O(\beta^3)`$ with*

```math
F = \int_X (\sqrt{D_2} - 1), \qquad B_1 = \int_X \left[(\sqrt{D_2} - 1)^2 + \frac{A_{\mathrm{ax}}}{2\sqrt{D_2}}\right], \qquad B_2 = \int_X \left[A_{\mathrm{ax}}\left(1 - \frac{1}{\sqrt{D_2}}\right) - \frac{A_{\mathrm{ax}}^2}{8 D_2^{3/2}}\right],
```

   *and the total excess energy over the exact reconstructed support density $`w_\beta`$ satisfies*

```math
\mathcal{W}_\beta = \int_{\mathbb{R}} \left(\int_X e_\beta - w_\beta\right) dz = h\bigl(\sigma_j + \beta c_j + O(\beta^2)\bigr), \qquad \sigma_j = \int_0^{\pi/2}\sqrt{2 W m}\,dt, \qquad c_j = \int_{\mathbb{R}} \Bigl[B_2(p) - \tfrac12\bigl(\langle g, L_p^{-1} g\rangle - \langle g_e, L_e^{-1} g_e\rangle\bigr)\Bigr]\,ds,
```

   *where $`W = G - G(E)`$, $`G = \int_X j^2`$, $`m = \lVert p_t\rVert_2^2`$, $`L_p = (DU)^*(1 + j)^{-1} DU`$ is uniformly coercive on $`T_p\mathcal{M}^\perp \cap H^1(X)`$, $`g = \delta_w\int B_1\,ds\rvert_{p, 0}`$, and the endpoint subtraction is mandatory for integrability (the sign of $`c_j`$ is not fixed by this asymptotics). Existence uses **only** the 1D fixed-symmetry scalar sector ($`l_0' = \sqrt{2 W(l_0)}`$) and nondegeneracy of the support, never the full 11-coordinate index of Package 221. Every exact static profile satisfies the six exact axial first integrals*

```math
\int_X (N_z \cdot e_{N_z} - e_\beta) = -w_\beta, \qquad \int_X e_{N_z} \cdot Y(N) = 0
```

   *for all five continuous symmetry generators $`Y`$ (two transverse translations and three target rotations).*
2. *(Full second variation, unconstrained Morse index zero, zero modes, essential spectrum, and resolvent bound, `FORM.md`.) Parametrizing arbitrary variations around $`N_\beta`$ by the 11 holomorphic shape coordinates $`q`$ transverse to the 5 continuous isometries, the 5-dimensional isometry velocity $`r'`$ acting **after** normal reconstruction, and an arbitrary normal perturbation $`\eta \in H^1(X)`$, define $`D_q^2 = \lVert q\rVert_{H^1_s}^2 + \lVert r'\rVert_2^2`$ and $`D_n^2 = \beta^{-1}\lVert\eta\rVert_{L^2_s H^1_X}^2 + \lVert\eta_s\rVert_2^2`$. For all sufficiently small $`\beta > 0`$, the divided Hessian $`Q_\beta`$ satisfies uniform block estimates $`\lvert Q_{qq} - \mathcal{A}''[q, r]\rvert \le C\beta D_q^2`$, $`c D_n^2 \le Q_{nn} \le C D_n^2`$, and $`\lvert Q_{qn}\rvert \le C h D_q D_n`$ without frequency restriction. Invoking the interval-certified slow index of Package 221 solely to lift symmetry constraints yields on the single linear phase slice $`\int q_l y\,ds = 0`$ ($`y = l_0'`$):*

```math
Q_\beta \ge c_1\bigl(D_q^2 + D_n^2\bigr)
```

   *(with **no** $`\lVert r\rVert_2`$ gap). Consequently, for both `A` and `B`, the unconstrained Morse index is **0**, the unique $`L^2`$ zero mode is axial translation $`\partial_s N_\beta`$, all bounded smooth zero-frequency solutions are spanned by $`\partial_s N_\beta`$ and the five global isometries, and relative to the strictly positive static kinetic metric $`M_\beta = [(1 - 2\beta)\sqrt{D} + 2\beta D](C + \beta N_s N_s^{\mathsf{T}})^{-1}`$ (no gyroscopic term at rest) the full essential spectrum is $`[0, \infty)`$ (five massless support channels $`\omega^2 = k_z^2`$). Moreover, the resolvent of $`Q_\beta`$ relative to $`M_\beta`$ at spectral parameter $`-1`$ differs in operator norm by $`O(\beta)`$ from the leading slow resolvent extended by zero on normals (shifting isolated slow levels in a protected sector by $`O(\beta^2)`$ in $`\omega^2`$ and $`O(\beta^{3/2})`$ in $`\omega = O(h)`$, without by itself controlling thresholds, embedded levels, complex poles, or degenerate splittings).*
3. *(Strict tubular local minimality at fixed $`\beta`$, `LOCAL.md`.) For each sufficiently small **fixed** $`\beta > 0`$, both `A` and `B` strictly minimize the excess energy modulo global isometries and axial translation among all smooth configurations admitting a frame-tracked representation with $`g(s)`$ in the 5D connected isometry group, uniformly small $`q, q', \eta, d_X\eta, \eta_s`$ and logarithmic frame velocity $`\Omega = g^{-1} g'`$, and finite $`D_q, D_n`$ (with $`\Omega`$ replacing $`r'`$ and **no** smallness requirement on total accumulated angle/shift or fixed endpoints of $`g`$). This is a smooth tubular local minimum, **not** a uniform-in-time energy neighborhood: arbitrarily large accumulated angles can still be achieved over long intervals at vanishing energy cost, reconciling strict local minimality with the absence of a full spectral gap.*
4. *(Exact boosted family and slice-vanishing vector charge, `MOTION.md`.) For every $`\lvert v\rvert < 1`$ and $`\gamma = (1 - v^2)^{-1/2}`$, $`N_v(x, y, z, t) = N_\beta(x, y, \gamma(z - v t))`$ solves the full unmodified 3+1D PDE with unchanged determinant $`D`$. With resting axial derivative $`Z_{\mathrm{ax}} = e_{N_z} = M_\beta N_z`$ and $`K = Z_{\mathrm{ax}} \cdot N_z`$, pointwise densities and axial stress are*

```math
E_v = e_\beta + \gamma^2 v^2 K, \qquad p_z = \gamma^2 v K, \qquad p_i = \gamma v Z_{\mathrm{ax}} \cdot N_i \; (i = x, y), \qquad \mathbf{q} = -\gamma v\, N \times Z_{\mathrm{ax}}, \qquad T_{zz} = \gamma^2 K - e_\beta
```

   *(pointwise $`K`$ cannot be replaced by $`e_\beta`$; background subtraction is mandatory). Integrating over every cross-section via the six axial first integrals yields $`\int_X K = \int_X e_\beta - w_\beta`$ and exact global budgets*

```math
E_{\mathrm{exc}}(v) = \gamma\mathcal{W}_\beta, \qquad P_z(v) = \gamma v\mathcal{W}_\beta, \qquad \frac{dP_z}{dv} = \gamma^3\mathcal{W}_\beta, \qquad P_x(v) = P_y(v) = 0, \qquad \mathbf{Q}(v) \equiv \mathbf{0}
```

   *on **every** cross-section (even though pointwise charge density $`\mathbf{q}`$ is generally nonzero). Resting inertia $`dP_z/dv\rvert_{v=0} = \mathcal{W}_\beta`$ equals the kinetic norm squared $`\int N_z^{\mathsf{T}} M_\beta N_z\,dX\,dz`$ of the localized translation mode. Uniform boosts do not model acceleration, collisions, or dynamical creation.*

**Theorem 2.2 (Protected Fixed-Symmetry Threshold Exclusion via Exact Integer Partner Certification, `EDGE.md` & `CERT.md`).**
*Restrict to the common fixed subspace of the three joint symmetry operations of Package 220 (which eliminates all five massless support channels while allowing arbitrary symmetry-preserving normal deformations). Let $`\Lambda_\beta = \min_e \Lambda_e(\beta)`$ denote the exact lower continuum threshold in units $`\omega^2/\beta`$ relative to $`M_\beta`$, where at each reconstructed end $`e`$,*

```math
\Lambda_e(\beta) = \lambda^2 + \beta\bigl(\mathcal{V}''(l_e) - \lambda^2 \mathcal{M}_1(l_e)\bigr) + O(\beta^2), \qquad \mathcal{V}(l) = -\tfrac12\langle g_0, L_p^{-1} g_0\rangle, \qquad \lambda^2 = \frac{8 w'(0)}{m(0)},
```

*where $`g_0 = \delta_w \int_X (\sqrt{D_2} - 1)^2\rvert_{p, 0}`$ is the purely transverse first variation (distinct from the axially integrated $`g`$ of Theorem 2.1) and $`\mathcal{M}_1(l_e)`$ is the $`\beta`$-derivative at $`0`$ of $`\int_X \partial_l S_\beta \cdot M_\beta(S_\beta)\partial_l S_\beta`$ along the normal-stationary cross-sectional branch $`S_\beta(l) = p - \beta L_p^{-1} g_0 + O(\beta^2)`$.*

1. *(Exact third-order factorization identity and certified partner positivity.) In $`x = \sin^2(2t) \in [0, 1]`$ with $`w(x) = W(t)`$, $`m(x) = \lVert p_t\rVert_2^2`$, and $`b = x(1 - x)`$, the Darboux-factorized operator $`J = D_1^* D_1`$ ($`D_1 = \partial_s - y'/y`$) and its partner $`D_1 D_1^*`$ have potentials*

```math
U_+ = \frac{16 b w'' + 8(1 - 2x) w'}{m} - \frac{8 b w' m'}{m^2}, \qquad U_- = \frac{16 b (w')^2}{m w} - U_+.
```

   *For **every** smooth pair $`(w, m)`$ with $`w(0) = 0`$, the cleared polynomial combination $`P(x) = m_0 w m^2(U_- - \lambda^2)`$ ($`m_0 = m(0), w_1 = w'(0)`$) vanishes identically to order 3 at $`x = 0`$ ($`P(0) = P'(0) = P''(0) = 0`$). From the four certified fixed-point cosine series ($`S = 2^{94}`$, $`320 \times 160`$ spatial quadrature, $`k \le 56`$ Chebyshev modes, total quadrature-plus-aliasing bound $`< 10^{-21}`$, `series.json`), exact integer/rational Bernstein-basis certification of $`P(x)/x^3`$ (degree `165`) minus the third-derivative Leibniz remainder divided by `6` establishes strict uniform positivity $`P(x)/x^3 > 0`$ on all of $`[0, 1]`$ (`net_floor = 81928340` on `A` with outward-rounded $`\lambda_A^2 \in [2425.206009296, 2425.206009297]`$; `net_floor = 12215` on `B` with $`\lambda_B^2 \in [296.041766948, 296.041766949]`$), hence $`U_-(x) > \lambda^2`$ for all $`x \in (0, 1]`$ even though $`U_+(\pi/4) < 0`$ on both arcs (`-4946.490558` on `A`, `-306.061607` on `B`).*
2. *(Threshold coercivity and persistence to finite small $`\beta > 0`$.) Strict positivity $`U_- > \lambda^2`$ rules out both eigenvalues in $`(0, \lambda^2)`$ and bounded threshold solutions at $`\lambda^2`$ for $`J`$, yielding weighted coercivity $`\langle q, (J - \lambda^2) q\rangle \ge c\,Z(q)^2`$ on $`\int q y = 0`$ with $`Z(q)^2 = \lVert q'\rVert_2^2 + \int e^{-\delta\lvert s\rvert} q^2\,ds`$. Aligning the scalar basis on $`N_\beta`$ to the true $`M_\beta`$-normalized soft endpoint eigenvectors gives*

```math
(Q_\beta - \Lambda_\beta M_\beta)[q, \eta] \ge \langle q, (J - \lambda^2) q\rangle - C\beta Z(q)^2 - C h Z(q) D_n + c D_n^2,
```

   *which is strictly positive on codimension `1` for all sufficiently small $`\beta > 0`$. Therefore, inside the fixed symmetry subspace on the full reconstructed solution $`N_\beta`$ (including arbitrary symmetry-preserving normal deformations), **the axial translation zero mode is the unique eigenvalue below $`\Lambda_\beta`$, and no nonzero bounded solution exists at $`\Lambda_\beta`$ itself**. Other symmetry representations and complex poles are not covered by this theorem.*

### Tier II — Primary-Verified Data Tables (Package 222)

#### Table 1. Package 222: Exact Integer Partner Positivity Certificates (`proof.json`, Degree `165`, Divided by $`x^3`$) and Independent Direct Quadrature Convergence (`probe.json:curves`, Window $`t \in [0.025, \pi/2 - 0.025]`$)

| Certificate / Grid (`packet_222/raw/`) | Arc / Parameters | Threshold $`\lambda^2`$ (`ω²/β`) | Partner Sign / Margin & Degree Error | Window / Midpoint Diagnostics |
|---|---|---|---|---|
| `proof.json` (Bernstein cert, deg `165`) | Arc `A`, min index `0` | $`\lambda_A^2 \in [2425.206009296, 2425.206009297]`$ | floor `81929725`, err ceil `1385`, **net floor `81928340`** | $`P/x^3 > 0`$ on $`[0, 1]`$ (exact integer) |
| `proof.json` (Bernstein cert, deg `165`) | Arc `B`, min index `0` | $`\lambda_B^2 \in [296.041766948, 296.041766949]`$ | floor `12223`, err ceil `8`, **net floor `12215`** | $`P/x^3 > 0`$ on $`[0, 1]`$ (exact integer) |
| `probe.json` ($`n = 48, k = 24`$) | Arc `A`, $`t_{\mathrm{cut}} = 0.025`$ | `2425.20603072` | deg err `2.158e-08`, min $`(U_- - \lambda^2)/x^2 = 643.976377`$ | $`U_+(\pi/4) = -4946.516277`$, half `0.0725382732`, cost `136.037140`, int `46.9651052` |
| `probe.json` ($`n = 64, k = 40`$) | Arc `A`, $`t_{\mathrm{cut}} = 0.025`$ | `2425.20600929` | deg err `1.758e-11`, min $`(U_- - \lambda^2)/x^2 = 644.053871`$ | $`U_+(\pi/4) = -4946.490606`$, half `0.0725382751`, cost `136.037125`, int `46.9650657` |
| `probe.json` ($`n = 96, k = 48`$) | Arc `A`, $`t_{\mathrm{cut}} = 0.025`$ | `2425.20600930` | deg err `8.882e-16`, min $`(U_- - \lambda^2)/x^2 = 644.053835`$ | $`U_+(\pi/4) = -4946.490558`$, half `0.0725382752`, cost `136.037125`, int `46.9650656` |
| `probe.json` ($`n = 48, k = 24`$) | Arc `B`, $`t_{\mathrm{cut}} = 0.025`$ | `296.04176695` | deg err `8.882e-16`, min $`(U_- - \lambda^2)/x^2 = 9.53185534`$ | $`U_+(\pi/4) = -306.061607`$, half `0.213926879`, cost `20.9820847`, int `0.763812957` |
| `probe.json` ($`n = 64, k = 40`$) | Arc `B`, $`t_{\mathrm{cut}} = 0.025`$ | `296.04176695` | deg err `8.882e-16`, min $`(U_- - \lambda^2)/x^2 = 9.53187300`$ | $`U_+(\pi/4) = -306.061607`$, half `0.213926879`, cost `20.9820847`, int `0.763812958` |
| `probe.json` ($`n = 96, k = 48`$) | Arc `B`, $`t_{\mathrm{cut}} = 0.025`$ | `296.04176695` | deg err `8.882e-16`, min $`(U_- - \lambda^2)/x^2 = 9.53185462`$ | $`U_+(\pi/4) = -306.061607`$, half `0.213926879`, cost `20.9820847`, int `0.763812957` |

#### Table 2. Package 222: Static Taylor-Expansion Jets (`probe.json:jets`) and Exact 4D-Determinant Boosted Jets at $`\beta = 0.01`$ (`motion.json`, Local Pointwise Identities Without Global Stationarity)

| Certificate / Jet (`packet_222/raw/`) | Regime / Velocity $`v`$ | Determinant / $`\sqrt{D_2}, A_{\mathrm{ax}}`$ | Expansion / Energy & Momentum | Stress / Charge & $`O(\beta^3)`$ Remainder |
|---|---|---|---|---|
| `probe.json` (static jet `1`) | $`\beta = 0.01 \to 0.00125`$ | $`\sqrt{D_2} = 2.00000000`$, $`A_{\mathrm{ax}} = 0`$ | $`B_1 = 1.00000000`$, $`B_2 = 0`$ | $`\mathrm{rem}/\beta^3`$: first `0`, last `0` |
| `probe.json` (static jet `2`) | $`\beta = 0.01 \to 0.00125`$ | $`\sqrt{D_2} = 1.00000000`$, $`A_{\mathrm{ax}} = 2.00000000`$ | $`B_1 = 1.00000000`$, $`B_2 = -0.50000000`$ | $`\mathrm{rem}/\beta^3`$: first `1.48395948`, last `1.49797209` |
| `probe.json` (static jet `3`) | $`\beta = 0.01 \to 0.00125`$ | $`\sqrt{D_2} = 6.00000000`$, $`A_{\mathrm{ax}} = 78.0000000`$ | $`B_1 = 31.5000000`$, $`B_2 = 61.4791667`$ | $`\mathrm{rem}/\beta^3`$: first `10.7297554`, last `10.8399386` |
| `probe.json` (static jet `4`) | $`\beta = 0.01 \to 0.00125`$ | $`\sqrt{D_2} = 6.40312424`$, $`A_{\mathrm{ax}} = 55.0000000`$ | $`B_1 = 33.4885300`$, $`B_2 = 44.9701211`$ | $`\mathrm{rem}/\beta^3`$: first `3.81952847`, last `3.84328951` |
| `probe.json` (static jet `5`) | $`\beta = 0.01 \to 0.00125`$ | $`\sqrt{D_2} = 5.09901951`$, $`A_{\mathrm{ax}} = 7.00000000`$ | $`B_1 = 17.4883674`$, $`B_2 = 5.58098662`$ | $`\mathrm{rem}/\beta^3`$: first `0.0984855379`, last `0.0986033228` |
| `motion.json` (jet `1`, $`\beta = 0.01`$) | $`v = 0`$ | $`D = 4.00000000`$ | $`E_v = 1.01000000`$, $`p_z = 0`$ | $`q_1 = 0`$, $`q_2 = 0`$, $`T_{zz} = -1.01000000`$ |
| `motion.json` (jet `1`, $`\beta = 0.01`$) | $`v = 0.923076923`$ ($`12/13`$) | $`D = 4.00000000`$ | $`E_v = 1.01000000`$, $`p_z = 0`$ | $`q_1 = 0`$, $`q_2 = 0`$, $`T_{zz} = -1.01000000`$ |
| `motion.json` (jet `2`, $`\beta = 0.01`$) | $`v = 0`$ | $`D = 1.02000000`$ | $`E_v = 0.00995148396`$, $`p_z = 0`$ | $`q_1 = 0`$, $`q_2 = 0`$, $`T_{zz} = 0.00985540788`$ |
| `motion.json` (jet `2`, $`\beta = 0.01`$) | $`v = -0.6`$ | $`D = 1.02000000`$ | $`E_v = 0.0210928606`$, $`p_z = -0.0185689611`$ | $`q_1 = 0.0742758444`$, $`q_2 = 0.0742758444`$, $`T_{zz} = 0.0209967845`$ |
| `motion.json` (jet `2`, $`\beta = 0.01`$) | $`v = 0.6`$ | $`D = 1.02000000`$ | $`E_v = 0.0210928606`$, $`p_z = 0.0185689611`$ | $`q_1 = -0.0742758444`$, $`q_2 = -0.0742758444`$, $`T_{zz} = 0.0209967845`$ |
| `motion.json` (jet `2`, $`\beta = 0.01`$) | $`v = 0.923076923`$ ($`12/13`$) | $`D = 1.02000000`$ | $`E_v = 0.124039181`$, $`p_z = 0.123595005`$ | $`q_1 = -0.237682702`$, $`q_2 = -0.237682702`$, $`T_{zz} = 0.123943105`$ |
| `motion.json` (jet `3`, $`\beta = 0.01`$) | $`v = 0`$ | $`D = 36.7800000`$ | $`E_v = 5.32115865`$, $`p_z = 0`$ | $`q_1 = 0`$, $`q_2 = 0`$, $`T_{zz} = -5.17951678`$ |
| `motion.json` (jet `3`, $`\beta = 0.01`$) | $`v = -0.6`$ | $`D = 36.7800000`$ | $`E_v = 5.40083219`$, $`p_z = -0.132789247`$ | $`q_1 = -0.163432920`$, $`q_2 = 0.245149379`$, $`T_{zz} = -5.09984323`$ |
| `motion.json` (jet `3`, $`\beta = 0.01`$) | $`v = 0.6`$ | $`D = 36.7800000`$ | $`E_v = 5.40083219`$, $`p_z = 0.132789247`$ | $`q_1 = 0.163432920`$, $`q_2 = -0.245149379`$, $`T_{zz} = -5.09984323`$ |
| `motion.json` (jet `3`, $`\beta = 0.01`$) | $`v = 0.923076923`$ ($`12/13`$) | $`D = 36.7800000`$ | $`E_v = 6.13701578`$, $`p_z = 0.883845229`$ | $`q_1 = 0.522985343`$, $`q_2 = -0.784478014`$, $`T_{zz} = -4.36365965`$ |
| `motion.json` (jet `4`, $`\beta = 0.01`$) | $`v = 0.923076923`$ ($`12/13`$) | $`D = 41.5500000`$ | $`E_v = 6.28751390`$, $`p_z = 0.590420495`$ | $`q_1 = -0.0412881465`$, $`q_2 = -1.11477996`$, $`T_{zz} = -5.10288817`$ |
| `motion.json` (jet `5`, $`\beta = 0.01`$) | $`v = 0.923076923`$ ($`12/13`$) | $`D = 26.0700000`$ | $`E_v = 4.35991382`$, $`p_z = 0.0925734750`$ | $`q_1 = -0.203458187`$, $`q_2 = -0.559510014`$, $`T_{zz} = -4.17417345`$ |

---

<a id="p287"></a>
[Source 287](../studies/LXXVII.md#p287) · [Contents](#main)

## 3. Breather-Versus-Front Spectral Persistence, Lax Determinant, and Late-Probe Scattering (Package 287)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Exact Planar Moving-Frame Breather Family, Budget-Matched Dual-Front Equatorial Control, and Conserved Lax Transfer Determinant):**
*Fix the pure-root boundary $`\alpha = 0`$ ($`\mathcal{L}_0 = 1 - \sqrt{D}`$) in the exact planar $`1+1`$-dimensional invariant sector $`N(t, x)`$ (integrals per unit transverse area) on the uniform equatorial rotor $`n_\infty(t) = (\cos a_{\mathrm{rot}} t, \sin a_{\mathrm{rot}} t, 0)`$ with $`0 < a_{\mathrm{rot}} < 1`$, $`s_{\mathrm{rot}} = \sqrt{1 - a_{\mathrm{rot}}^2}`$, $`e_\infty = 1/s_{\mathrm{rot}} - 1`$, $`q_\infty = (a_{\mathrm{rot}}/s_{\mathrm{rot}}) e_3`$, and non-negative local work $`w = e - e_\infty - a_{\mathrm{rot}}(q_3 - a_{\mathrm{rot}}/s_{\mathrm{rot}})`$. Set $`T = a_{\mathrm{rot}} t`$ and $`X = a_{\mathrm{rot}} x / s_{\mathrm{rot}}`$. Then:*

1. *(Exact moving-frame reduction and critical $`k = 1`$ bifurcation.) Any smooth solution $`\theta(T, X)`$ of the sine-Gordon equation $`\theta_{TT} - \theta_{XX} + \sin\theta\cos\theta = 0`$ uniquely integrates the compatible orthonormal moving-frame system*

```math
n_T = \cos\theta\, e_*, \qquad n_X = \sin\theta\, h, \qquad (e_*)_T = -\cos\theta\, n + \theta_X h, \qquad (e_*)_X = \theta_T h, \qquad h_T = -\theta_X e_*, \qquad h_X = -\sin\theta\, n - \theta_T e_*
```

   *into a globally smooth exact solution $`N(t, x) = n(T, X)`$ of the full Euler–Lagrange equation $`\partial_t \mathbf{q} + \partial_x \mathbf{j} = 0`$ with $`\sqrt{D} = (s_{\mathrm{rot}}^2 + a_{\mathrm{rot}}^2 \sin^2\theta)/s_{\mathrm{rot}} \ge s_{\mathrm{rot}}`$, $`\Pi = N_t / s_{\mathrm{rot}}`$, spatial flux vector $`L_v = \partial\mathcal{L}_0/\partial N_x = -M_{\mathrm{op}} N_x = -s_{\mathrm{rot}} N_x`$, exact pointwise $`e = e_\infty`$ and $`S = 0`$, and densities $`\mathbf{q} = (a_{\mathrm{rot}}/s_{\mathrm{rot}})\cos\theta\, h`$, $`\mathbf{j} = a_{\mathrm{rot}}\sin\theta\, e_*`$, $`\mathcal{F}_{tx} = (a_{\mathrm{rot}}^2 / s_{\mathrm{rot}})\sin\theta\cos\theta`$. For every $`k > 0`$, the explicit family*

```math
\theta(T, X) = 2\arctan\bigl(g(T)\,\mathrm{sech}(kX)\bigr), \qquad g'' = (k^2 - 1)g, \qquad g(0) = 0, \qquad g'(0) = k,
```

   *starts from **identical flat arrows** $`N(0, x) = e_1`$ and twisted velocity $`n_T(0, X) = (0, \cos f, \sin f)`$ ($`f(X) = 4\arctan e^{kX}`$), returns to the same background rotor at both ends $`X \to \pm\infty`$, has exact vertical frame row $`n_3 = -b\sin\theta/k`$, $`(e_*)_3 = -b\theta_T/k`$, $`h_3 = b^2\cos\theta - (1 - b^2)`$ ($`b = \tanh kX`$), and carries exact global conserved excesses and half-line charge integral*

```math
E = P = Q_1 = Q_2 = 0, \qquad Q_3 = -\frac{4}{k}, \qquad W = \frac{4 a_{\mathrm{rot}}}{k}, \qquad \int_{-\infty}^x \bigl(q_3 - \tfrac{a_{\mathrm{rot}}}{s_{\mathrm{rot}}}\bigr)\,dx' = -\frac{2}{k}\left[1 + \frac{b}{1 + g(T)^2(1 - b^2)}\right].
```

   *Its central window work fraction $`W_L(t)/W = b_L / [1 + g(T)^2(1 - b_L^2)]`$ ($`b_L = \tanh(k a_{\mathrm{rot}} L / s_{\mathrm{rot}})`$) and half-work radius $`L_{1/2} = (s_{\mathrm{rot}}/(a_{\mathrm{rot}} k))\,\mathrm{arctanh}\,[(1 + g^2)/(1 + \sqrt{1 + g^2 + g^4})]`$ undergo a sharp bifurcation at $`k = 1`$:*
   - *$`0 < k < 1`$: $`g(T) = (k/\omega_{\mathrm{br}})\sin(\omega_{\mathrm{br}} T)`$ ($`\omega_{\mathrm{br}} = \sqrt{1 - k^2}`$) — exact periodic local breather returning in the corotating frame with period $`P_{\mathrm{cyc}} = 2\pi/\omega_{\mathrm{br}}`$, uniformly positive work fraction in every $`L > 0`$, and zero net current flux across any exterior cross-section per full cycle.*
   - *$`k = 1`$: $`g(T) = T`$ — critical false-rest regime whose velocity vanishes yet whose half-work radius grows logarithmically as $`L_{1/2} = (s_{\mathrm{rot}}/a_{\mathrm{rot}})\log T + O(1)`$, emptying every fixed window while shifting central phase by $`-\pi`$ and exporting $`-2`$ of axial charge through each distant end.*
   - *$`k > 1`$: $`g(T) = (k/\nu)\sinh(\nu T)`$ ($`\nu = \sqrt{k^2 - 1}`$) — ballistic splitting into two outgoing halves moving at speed $`s_{\mathrm{rot}}\sqrt{k^2 - 1}/k`$, shifting central phase by $`-2\arcsin(1/k)`$ and exporting $`-2/k`$ per side.*

2. *(Budget-matched dual-front equatorial control.) Introducing the exact energy coordinate $`y_x = 1 + e > 0`$, $`y_t = -S`$ maps the pure-root planar equation to $`\partial_t(m \times \dot m) - \partial_y(m \times m_y) = 0`$ subject to $`\dot x x_y + \dot m \cdot m_y = 0`$ and $`\dot x^2 + x_y^2 + \lvert\dot m\rvert^2 + \lvert m_y\rvert^2 = 1`$. Taking $`H' = C_0 = \cos\beta_{\mathrm{eq}} \ge c > 0`$, $`B_{\mathrm{eq}} = \sin\beta_{\mathrm{eq}}`$ (compactly supported smooth symmetric transition from $`\beta_0 = \arcsin a_{\mathrm{rot}}`$ to a central plateau $`\beta_1 = -\beta_0 - \delta_{\mathrm{eq}} > -\pi/2`$ whose length $`\ell`$ zeroes $`E`$ and whose $`y`$-dilation sets $`Q_3 = -4/k`$) yields the exact smooth global equatorial solution $`x(t, y) = \tfrac{1}{2}[H(y + t) + H(y - t)]`$, $`\phi(t, y) = \tfrac{1}{2}\int_{y-t}^{y+t} B_{\mathrm{eq}}(\xi)\,d\xi`$, $`m = (\cos\phi, \sin\phi, 0)`$. At $`t = 0`$, this dual-front solution has the **exact same** flat initial arrows $`N(0, x) = e_1`$ and identical global integrals $`E = P = Q_1 = Q_2 = 0`$, $`Q_3 = -4/k`$, $`W = 4 a_{\mathrm{rot}}/k`$ as the breather (differing in initial $`\Pi`$), yet splits into two outgoing fronts that completely clear every fixed central window (restoring $`\phi = a_{\mathrm{rot}} t - 2/k`$ and zero work density while leaving a permanent integrated current $`\int_0^\infty j_3(t, x)\,dt = -2/k`$ across any **right** exterior cross-section and $`+2/k`$ across any **left** exterior cross-section, i.e., outward axial-charge export $`-2/k`$ per side). Choosing $`k = 1/\pi`$ makes the residual phase shift $`-2\pi`$, restoring exact background $`N`$ and $`\Pi`$ everywhere inside the cleared core without quantizing $`Q_3`$ by law.*

3. *(Conserved current-built Lax transfer determinant.) With $`J_\pm = m \times (\partial_t \pm \partial_y) m`$ and $`t_i = -i\sigma_i/2`$, the compatible zero-curvature auxiliary system $`\partial_\pm Y = c_\pm (J_\pm \cdot t)\,Y`$ ($`c_+ = 1 + \lambda`$, $`c_- = 1 + 1/\lambda`$, $`\zeta = (\lambda - 1/\lambda)/4`$) has spatial equation $`Y_y = \tfrac{1}{2}(c_+ J_+ - c_- J_-) \cdot t\, Y`$. For integrable current deviations from the uniform rotor, the Wronskian transfer determinant $`\mathcal{A}(\lambda)`$ of the left- and right-normalized Jost columns ($`\mathrm{Im}\,\zeta > 0`$) is **identically conserved in time** without adding fields or charges. Evaluating both identically budgeted preparations gives*

```math
\mathcal{A}_{\mathrm{turn}}(\zeta) = \frac{k + 2i\zeta}{k - 2i\zeta}, \qquad \mathcal{A}_{\mathrm{out}}(\zeta) = \exp\Bigl(\frac{4 i \zeta}{k}\Bigr).
```

   *Both share unit modulus on $`\zeta \in \mathbb{R}`$, $`\mathcal{A}(0) = 1`$, and identical first-order slope $`(\log\mathcal{A})'(0) = 4i/k = -i Q_3`$, yet separate immediately in upper-half-plane zeros: $`\mathcal{A}_{\mathrm{out}}`$ is zero-free, whereas $`\mathcal{A}_{\mathrm{turn}}`$ has $`\zeta = i k / 2`$, corresponding to $`\lambda_\pm = i k \pm \sqrt{1 - k^2}`$ — two simple zeros on the open upper unit semicircle for $`0 < k < 1`$, a double zero at $`\lambda = i`$ for $`k = 1`$, and two distinct zeros off the unit circle for $`k > 1`$.*

**Theorem 3.2 (Decaying-Column Variational Work Bounds, Reflection-Symmetric Simple-Zero Persistence, and Exact Reflectionless Late-Probe Scattering):**
*Under the pure-root planar setting of Theorem 3.1 ($`\alpha = 0`$, $`0 < a_{\mathrm{rot}} < 1`$, regular coordinate $`y`$, integrable current deviations):*

1. *(Exact quadratic work identity, decaying-column lower bounds, and bounded-interval concentration.) In energy coordinate $`y`$, with $`J_t = m \times \dot m`$, $`J_y = m \times m_y`$, and $`w_y^{\mathrm{meas}} = w x_y`$,*

```math
2 w_y^{\mathrm{meas}} = 2\bigl(1 - s_{\mathrm{rot}} x_y - a_{\mathrm{rot}} J_{t,3}\bigr) = (x_y - s_{\mathrm{rot}})^2 + \dot x^2 + \lvert J_y\rvert^2 + \lvert J_t - a_{\mathrm{rot}} e_3\rvert^2.
```

   *Whenever $`\mathcal{A}(\lambda)`$ vanishes at $`\lambda = -\omega_{\mathrm{br}} + ik`$ ($`0 < k \le 1`$, $`\omega_{\mathrm{br}} = \sqrt{1 - k^2}`$), the unit Bloch vector $`d = Y^\dagger \boldsymbol{\sigma} Y / (Y^\dagger Y)`$ of the decaying column swings in polar angle $`\chi`$ from $`0`$ at $`-\infty`$ to $`\pi`$ at $`+\infty`$ with $`\lvert\chi' + a_{\mathrm{rot}} k \sin\chi\rvert^2 \le 4(1 - \omega_{\mathrm{br}}) w_y^{\mathrm{meas}}`$ (tightening to $`2 k^2 w_y^{\mathrm{meas}}`$ whenever $`N_x = 0`$ on the slice), proving*

```math
W \ge \frac{2 a_{\mathrm{rot}}(1 + \omega_{\mathrm{br}})}{k} \quad (\text{general slice}), \qquad W \ge \frac{4 a_{\mathrm{rot}}}{k} \quad (N_x = 0\text{ on the slice, sharp}).
```

   *Furthermore, any crossing of $`\chi`$ across $`[\pi/4, 3\pi/4]`$ yields on every slice a laboratory interval of length at most $`L`$ carrying work $`W_I`$ obeying*

```math
L \le \frac{8(1 - \omega_{\mathrm{br}}) W}{a_{\mathrm{rot}}^2 k^2}, \qquad W_I \ge \frac{\pi a_{\mathrm{rot}} k}{2\sqrt{2}(1 - \omega_{\mathrm{br}})},
```

   *preventing global dispersion to zero density (though at $`k = 1`$ this moving interval escapes logarithmically). In addition, along any breakup into finitely many separated $`L^1`$-bounded islands divided by growing vacuum gaps, $`\mathcal{A}(\lambda)`$ converges locally uniformly on compacts in $`\mathrm{Im}\,\zeta > 0`$ to the product of island determinants, obstructing creation of an isolated breather zero from a zero-free history under clean $`L^1`$ separation.*

2. *(Reflection-symmetric simple-zero fixed-window persistence.) Suppose the initial data are symmetric under $`x \mapsto -x`$ paired with target reflection $`O = \mathrm{diag}(1, 1, -1)`$ ($`J_t(-y) = R J_t(y)`$, $`J_y(-y) = -R J_y(y)`$, $`R = \mathrm{diag}(-1, -1, 1)`$), and suppose $`\mathcal{A}(\lambda)`$ has a **simple** zero $`\lambda_0`$ on the open upper unit semicircle ($`\lambda_0^\sharp = 1/\bar\lambda_0 = \lambda_0`$). Then the spatial generator obeys the exact symmetry*

```math
U(y, \lambda^\sharp) = -C\,\overline{U(-y, \lambda)}\,C^{-1}, \qquad C = \exp(\pi t_3)\, i\sigma_2,
```

   *giving $`A_R(\lambda^\sharp) = \overline{A_L(\lambda)}`$ for the scalar-normalized half-line transfer amplitudes $`A_L = M_{11}^L`$, $`A_R = M_{11}^R`$ in the exact conserved factorization $`\widetilde{\mathcal{A}} = \mathcal{A}\, e^{-\int D_1 dy} = A_R A_L + M_{12}^R M_{21}^L`$, where $`D_1(y, \lambda) = U_{11}(y, \lambda) + i a_{\mathrm{rot}}\zeta`$ is the integrable diagonal current-excess shift removing the uniform-rotor background rate. Because $`L^2`$ work-norm Gronwall bounds (absorbing the sublinear $`C\sqrt{\lvert y\rvert W}`$ term into half of the $`2 a_{\mathrm{rot}}\inf\mathrm{Im}\,\zeta`$ exponent on a compact disk around $`\lambda_0`$ in $`\mathrm{Im}\,\zeta > 0`$) yield exponential decay rate $`\gamma = a_{\mathrm{rot}}\inf\mathrm{Im}\,\zeta > 0`$ and $`\lvert M_{21}^L\rvert \le C_W \int_{-\infty}^0 e^{\gamma y} \sqrt{w_y^{\mathrm{meas}}}\,dy`$ without requiring uniform $`L^1`$ tail control, any sequence of times emptying growing central windows $`W_j(t_j) \to 0`$ would force $`A_R A_L \to \widetilde{\mathcal{A}}`$ with $`A_L(\lambda_0) = A_R(\lambda_0) = 0`$, implying a zero of multiplicity at least $`2`$ — contradiction. Hence there exist $`L < \infty`$ and $`\eta > 0`$ such that*

```math
W_L(t) \ge \eta > 0 \qquad (\text{all smooth times}).
```

   *In particular, because the 1+1D system in $`y`$-coordinates admits global smooth solutions with $`x_y > s_{\mathrm{rot}}/2`$ ($`D > 0`$) for initial perturbations sufficiently small in $`L^1(\mathbb{R}) \cap L^\infty(\mathbb{R})`$ current/coordinate deviation near any $`0 < k < 1`$ breather (where $`\zeta'(\lambda_0) \neq 0`$ keeps the zero simple and reflection pins it to the unit circle), **every** smooth rapidly decaying reflection-symmetric perturbation of the $`0 < k < 1`$ breather with sufficiently small $`L^1 \cap L^\infty`$ deviation retains strictly positive fixed-window work $`W_L(t) \ge \eta > 0`$ for all time (without claiming periodicity or shape stability; the simplicity hypothesis is sharp, failing at the double zero $`k = 1`$, where $`W_L(t) \to 0`$ despite exact reflection symmetry).*

3. *(Exact reflectionless late-probe area scattering.) Linearizing the moving-frame equation around any $`0 < k < 1`$ breather yields $`(\partial_T^2 - \partial_X^2 + \cos 2\theta)\,\delta\theta = 0`$ and linearized mixed area $`\delta\mathcal{F}_{TX} = \cos(2\theta)\,\delta\theta`$. Expanding the 3-exponential Hirota/bilinear identity ($`\xi_1 = k + i\omega_{\mathrm{br}}`$, $`\xi_2 = k - i\omega_{\mathrm{br}}`$, $`\xi_3 = i(p - \Omega)`$, $`\Omega = \sqrt{1 + p^2}`$, $`p > 0`$) to first order in probe amplitude yields an exact bounded periodic-coefficient wave $`\psi_p(T, X)`$ approaching $`e^{i p X - i\Omega T}`$ as $`X \to -\infty`$ and $`\mathcal{T}(p)\, e^{i p X - i\Omega T}`$ as $`X \to +\infty`$ with **zero reflection and zero sidebands**:*

```math
\mathcal{T}(p) = \left(\frac{p + i k}{p - i k}\right)^2 = \mathcal{A}_{\mathrm{turn}}\!\left(\frac{p}{2}\right)^{-2}, \qquad \Delta t = -\frac{4 k \Omega}{a_{\mathrm{rot}} p (p^2 + k^2)}.
```

   *Integrating $`\psi_p`$ against any smooth compact-band amplitude on $`0 < p_0 < p < p_1`$ reconstructs a physical linearized $`S^2`$ wavepacket with zero residual right-end global frame rotation ($`\partial_X(\delta R\, R^{\mathsf{T}}) = R\,\delta(R^{\mathsf{T}} R_X)\,R^{\mathsf{T}}`$), certifying that arbitrarily late physical probes distinguish the persistent breather (exact phase shift $`4\arctan(k/p)`$ and group advance $`\Delta t < 0`$, sub-characteristic) from the cleared dual-front control ($`\mathcal{T} = 1`$) without requiring continuous radiation from the breather.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 6–10)

*Table 6. Two-grid convergence summary for moving-frame RK4 reconstruction (`packet_287/raw/frames.json`, 24 rows), Euler–Lagrange physical current-conservation jets (`packet_287/raw/jets.json`, 96 rows, $`\min D \ge 0.5582`$), and linearized Jacobi probe PDE residuals (`packet_287/raw/probes.json`, 36 rows). Every check drops by more than the preregistered factor of `3` under step halving (`23.26x` for RK4 frame/quadrature, `~4.00x` for second-order central differences), with fine-grid errors $`\le 9.691 \times 10^{-7}`$, $`\le 7.879 \times 10^{-5}`$, and $`\le 4.283 \times 10^{-5}`$ respectively (Theorems 3.1–3.2).*

| Check | Step 1 | Step 2 | Max Error 1 | Max Error 2 | Convergence Ratio |
|---|---|---|---|---|---|
| `frames` | `0.0625` | `0.03125` | `2.2542566645e-05` | `9.6906582026e-07` | `23.262162563` |
| `jets` | `0.02` | `0.01` | `0.00031502282995` | `7.8784037581e-05` | `3.9985616329` |
| `probes` | `0.01` | `0.005` | `0.00017127516069` | `4.2822853231e-05` | `3.9996204776` |

*Table 7. Fine-grid ($`n = 32`$) moving-frame RK4 reconstruction across all four dynamical regimes $`k \in \{1/\pi, 0.8, 1, 1.25\}`$ and slices $`T \in \{0, 1.3, 4.1\}`$ (`packet_287/raw/frames.json`, all `12` fine rows). Half-work radius $`X_{1/2}`$ oscillates boundedly for $`k < 1`$, grows logarithmically at $`k = 1`$, and separates ballistically for $`k > 1`$, while right-half axial charge integral $`Q_{\mathrm{right}}`$ over $`[0, 24/k]`$ matches $`-2/k`$ and vertical-row error remains $`\le 3.610 \times 10^{-7}`$ (fine max orthogonality error $`\le 5.020 \times 10^{-8}`$; Theorem 3.1(1)).*

| $`k`$ | $`T`$ | RK4 Steps $`N`$ | Half-Work $`X_{1/2}`$ | Right Integral $`Q_{\mathrm{right}}`$ | Vertical Row Error |
|---|---|---|---|---|---|
| `0.31830988618` | `0` | `2414` | `1.7256961476` | `-6.2831853178` | `1.5343967655e-09` |
| `0.31830988618` | `1.3` | `2414` | `1.8792738308` | `-6.2831853158` | `1.2431940445e-09` |
| `0.31830988618` | `4.1` | `2414` | `1.8060626171` | `-6.2831853167` | `1.3234071061e-09` |
| `0.8` | `0` | `960` | `0.68663268042` | `-2.5000002145` | `6.128963052e-08` |
| `0.8` | `1.3` | `960` | `1.1214987257` | `-2.5000000607` | `2.0992220517e-08` |
| `0.8` | `4.1` | `960` | `1.0517113136` | `-2.5000000725` | `2.4266767984e-08` |
| `1` | `0` | `768` | `0.54930614433` | `-2.0000004559` | `1.4953735233e-07` |
| `1` | `1.3` | `768` | `1.1035892059` | `-2.0000000715` | `3.1398421418e-08` |
| `1` | `4.1` | `768` | `2.1191019514` | `-2.0000000189` | `1.1123854728e-08` |
| `1.25` | `0` | `616` | `0.43944491547` | `-1.6000009691` | `3.6094781389e-07` |
| `1.25` | `1.3` | `616` | `1.1224361122` | `-1.6000000796` | `4.257656494e-08` |
| `1.25` | `4.1` | `616` | `2.8675691996` | `-1.600000033` | `1.823117749e-08` |

*Table 8. Budget-matched dual-front equatorial control at $`k = 1/\pi`$ (`packet_287/raw/equator.json`, all `4` rows across $`a_{\mathrm{rot}} \in \{0.5, 0.8\}`$ and Gauss–Legendre node counts $`n \in \{48, 96\}`$). Across all rows, $`\lvert E\rvert \le 3.054 \times 10^{-16}`$, $`\lvert Q_3 + 4\pi\rvert \le 3.553 \times 10^{-15}`$, $`W = 4\pi a_{\mathrm{rot}}`$, residual central phase shift matches $`-2\pi`$ within $`\le 8.882 \times 10^{-16}`$, and the right exterior cross-section current integral $`\int_0^\infty j_3\,dt`$ equals $`-2\pi`$ ($`+2\pi`$ on a left exterior cross-section, i.e., outward export $`-2\pi`$ per side; Theorem 3.1(2)).*

| $`a_{\mathrm{rot}}`$ | Nodes $`n`$ | Plateau $`\ell`$ | Dilation | $`E`$ | $`Q_3`$ | $`W`$ | Phase Shift | Right Exterior Flux |
|---|---|---|---|---|---|---|---|---|
| `0.5` | `48` | `0.26872953242` | `7.2322096791` | `1.6653345369e-16` | `-12.566370614` | `6.2831853072` | `-6.2831853072` | `-6.2831853072` |
| `0.5` | `96` | `0.26872953242` | `7.2322096791` | `3.0531133177e-16` | `-12.566370614` | `6.2831853072` | `-6.2831853072` | `-6.2831853072` |
| `0.8` | `48` | `0.84575810501` | `2.7623754065` | `0` | `-12.566370614` | `10.053096491` | `-6.2831853072` | `-6.2831853072` |
| `0.8` | `96` | `0.84575810501` | `2.7623754065` | `2.7755575616e-16` | `-12.566370614` | `10.053096491` | `-6.2831853072` | `-6.2831853072` |

*Table 9. Exact reflectionless late-probe transmission amplitude $`\mathcal{T}(p) = ((p + ik)/(p - ik))^2`$ and dimensionless time advance $`a_{\mathrm{rot}}\Delta t`$ across $`k \in \{1/\pi, 0.8\}`$ and $`p \in \{0.4, 1, 2.2\}`$ (`packet_287/raw/probes.json`, $`T = 0, h = 0.005`$ values at $`X = 24/k`$; right-end error is the maximum across all $`T \in \{0, 0.7, 1.8\}`$ evaluated against exact 60-digit $`\mathcal{T}(p)`$). Across all `36` records, left-end error is $`\le 1.470 \times 10^{-20}`$ and right-end transmission error is $`\le 1.495 \times 10^{-15}`$ in exact arithmetic ($`\le 1.503 \times 10^{-15}`$ in FP64 primary `TABLES.md`; Theorem 3.2(3)).*

| $`k`$ | $`p`$ | $`\mathrm{Re}\,\mathcal{T}(p)`$ | $`\mathrm{Im}\,\mathcal{T}(p)`$ | $`a_{\mathrm{rot}}\Delta t`$ | Max Right-End Error |
|---|---|---|---|---|---|
| `0.31830988618` | `0.4` | `-0.89915753522` | `0.43762509853` | `-13.11911398` | `1.494153766e-15` |
| `0.31830988618` | `1` | `0.33171416501` | `0.94337994081` | `-1.6349750273` | `6.6511695457e-16` |
| `0.31830988618` | `2.2` | `0.83932458299` | `0.54363061392` | `-0.28304193044` | `4.5439718547e-16` |
| `0.8` | `0.4` | `-0.28` | `-0.96` | `-10.770329614` | `1.2035554982e-15` |
| `0.8` | `1` | `-0.90362879239` | `0.42831647829` | `-2.7594410973` | `8.0393627269e-16` |
| `0.8` | `2.2` | `0.17480952635` | `0.9846022697` | `-0.64143575175` | `1.2254601243e-16` |

*Table 10. Reflection-symmetry identity $`R_{11}(\lambda^\sharp) = \overline{L_{11}(\lambda)}`$ and spectral-zero multiplicity audit on piecewise-constant antisymmetric current test segments (`packet_287/raw/stay.json`, all `3` spectral points $`\lambda \in \{-3/5 + 4i/5, i, 2i\}`$). At $`\lambda = -0.6 + 0.8i`$ ($`k = 0.8`$), $`\lambda^\sharp = \lambda`$ is a simple zero ($`\lvert\zeta'(\lambda)\rvert = 0.3 > 0`$, enforcing fixed-window persistence); at $`\lambda = i`$ ($`k = 1`$), $`\zeta'(i) = 0`$ confirms zero coalescence; at $`\lambda = 2i`$ ($`k = 1.25`$), $`\lambda^\sharp = i/2 \neq \lambda`$. Max reflection error is $`\le 2.289 \times 10^{-16}`$ (Theorem 3.2(2)).*

| $`\mathrm{Re}\,\lambda`$ | $`\mathrm{Im}\,\lambda`$ | $`k`$ | $`\lvert\zeta'(\lambda)\rvert`$ | Reflection Error |
|---|---|---|---|---|
| `-0.6` | `0.8` | `0.8` | `0.3` | `9.5409791179e-18` |
| `0` | `1` | `1` | `0` | `0` |
| `0` | `2` | `1.25` | `0.1875` | `2.2887833993e-16` |

---

<a id="p288"></a>
[Source 288](../studies/LXXVII.md#p288) · [Contents](#main)

## 4. Infinite-Dimensional Floquet Transverse Instability of the Planar Breather (Package 288)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Full 4D Linearized Operator, Exact Period-Map Splitting, Exponentially Localized Transverse Floquet Instability, and Budget-Preserving Excitation):**
*Fix the pure-root boundary $`\alpha = 0`$ and any exact planar breather from Theorem 3.1(1) with $`0 < a_{\mathrm{rot}}, k < 1`$ ($`s_{\mathrm{rot}} = \sqrt{1 - a_{\mathrm{rot}}^2}`$, $`\omega_{\mathrm{br}} = \sqrt{1 - k^2}`$, period $`P_{\mathrm{cyc}} = 2\pi/\omega_{\mathrm{br}}`$). Consider full 3+1D tangent perturbations $`V = (A e_* + B h)\, e^{i q \cdot x_\perp}`$ with arbitrary transverse wavevector $`q`$ and scaled wavenumber $`m_{\mathrm{tr}} = s_{\mathrm{rot}}\lvert q\rvert / a_{\mathrm{rot}}`$. Then:*

1. *(Exact quadratic action, full operator, and odd/even parity splitting.) Writing $`v = (A, B)^{\mathsf{T}}`$, covariant derivatives $`u_{\mathrm{cov}} = D_T v = v_T + \theta_X J v`$, $`w_{\mathrm{cov}} = D_X v = v_X + \theta_T J v`$ ($`J(A, B) = (-B, A)`$), quadratic forms $`K_{TT} = \lvert u_{\mathrm{cov}}\rvert^2 - \cos^2\theta\, B^2`$, $`K_{XX} = \lvert w_{\mathrm{cov}}\rvert^2 - \sin^2\theta\, A^2`$, $`H_{\mathrm{met}} = 1 - a_{\mathrm{rot}}^2\cos^2\theta = s_{\mathrm{rot}}^2 + a_{\mathrm{rot}}^2\sin^2\theta`$, and $`R_{\mathrm{tr}} = \mathrm{diag}(s_{\mathrm{rot}}^{-2}, 1)`$, the exact second variation of the 4D root action has density*

```math
2\ell = K_{TT} - K_{XX} + \frac{a_{\mathrm{rot}}^2}{H_{\mathrm{met}}}\bigl[(\cos\theta\, u_{\mathrm{cov},1} + \sin\theta\, w_{\mathrm{cov},2})^2 - (\cos\theta\, w_{\mathrm{cov},1} + \sin\theta\, u_{\mathrm{cov},2})^2\bigr] - m_{\mathrm{tr}}^2 v^{\mathsf{T}} R_{\mathrm{tr}} v,
```

   *yielding the full wave system $`D_T \ell_{u_{\mathrm{cov}}} + D_X \ell_{w_{\mathrm{cov}}} - \mathrm{diag}(\sin^2\theta, -\cos^2\theta)\,v + m_{\mathrm{tr}}^2 R_{\mathrm{tr}} v = 0`$ (here $`D_T = \partial_T + \theta_X J`$, $`D_X = \partial_X + \theta_T J`$) whose far asymptotic modes carry squared masses $`m_{\mathrm{tr}}^2`$ (acoustic) and $`1 + m_{\mathrm{tr}}^2`$ (dispersive) — so the unit circle, including $`\rho = 1`$, lies inside the essential spectrum of the period monodromy $`M_{\mathrm{fl},m}`$ on $`H^1(\mathbb{R})^2 \oplus L^2(\mathbb{R})^2`$. Reflection $`(A, B)(X) \mapsto (A, -B)(-X)`$ decouples the dynamics into odd ($`-`$, $`A`$ odd) and even ($`+`$, $`A`$ even) sectors.*

2. *(Exact bounded decomposition at $`q = 0`$.) Every datum on $`\mathbb{R}`$ decomposes with equivalent norm into:*
   - *the four secular/neutral directions $`(Z, G_{\mathrm{bst}})`$ in sector $`-`$ ($`Z = n_X`$, $`G_{\mathrm{bst}}`$ the angle-boost derivative with asymptotic plateau $`A_G(\pm\infty) = \mp 2/k \notin L^2`$) and $`(Y, K_{\mathrm{par}})`$ in sector $`+`$ ($`Y = n_T - e_3 \times n`$, $`K_{\mathrm{par}} = \partial_k n`$), obeying $`M_{\mathrm{fl},0} Z_j = Z_j`$, $`M_{\mathrm{fl},0} G_j = G_j + P_{\mathrm{cyc}} l_j Z_j`$ with $`(l_-, l_+) = (-1, -k/\omega_{\mathrm{br}}^2)`$ and symplectic pairings*

```math
I_- = \Omega(Z, G_{\mathrm{bst}}) = \frac{4}{k}, \qquad I_+ = \Omega(Y, K_{\mathrm{par}}) = -\frac{4}{k^2};
```

   - *the free acoustic channel $`V = \phi n_T + s_{\mathrm{rot}}^{-2} \psi n_X`$ ($`\psi_X = \phi_T`$, $`\psi_T = \phi_X`$), combined in sector $`-`$ into the $`H^1 \times L^2`$ variable $`F = (\phi + \gamma A_G, U)`$ so the plateau cancels at $`\pm\infty`$; and*
   - *the massive dispersive channel $`(C_r r, D_B r, 0, D_W r_T)`$ with state $`D_{\mathrm{disp}} = (r, r_T) \in H^3(\mathbb{R}) \times H^2(\mathbb{R})`$ ($`D_B = (\partial_X - kb)^2`$, $`D_W = D_B + 2 k^2 \mathrm{sech}^2(kX)`$, $`C_r = 2k\,\mathrm{sech}(kX)(\partial_X - kb)`$, adjoint kernels $`\mathrm{sech}(kX)(1, X)`$ and $`\mathrm{sech}(kX)(b, 1 - kXb)`$), conjugated directly to free Klein–Gordon evolution $`U_1`$ via the reflectionless probe of Theorem 3.2(3).*

   *In these coordinates, $`M_{\mathrm{fl},0}`$ acts exactly as $`F' = W_0 F + \mathbf{1}_- \gamma(1 - W_0)(A_G, 0)`$, $`D'_{\mathrm{disp}} = U_1 D_{\mathrm{disp}}`$, $`z' = z + P_{\mathrm{cyc}} l_j \gamma + \mathbf{1}_- \mathcal{L}_{\mathrm{ac}}(F_1 - \gamma A_G, U)/s_{\mathrm{rot}}^2`$, $`\gamma' = \gamma`$ (with $`\mathcal{L}_{\mathrm{ac}}(\phi, U) = \phi(P_{\mathrm{cyc}}) + \int_0^{P_{\mathrm{cyc}}} U(\xi)\,d\xi`$), accounting for all resonant and period-multiple continuum waves without box truncation.*

3. *(Infinite-dimensional Schur reduction, simple growing Floquet pole, and exponential localization.) Seeking $`\rho = \exp(P_{\mathrm{cyc}} m_{\mathrm{tr}} \mu)`$ on any compact inside $`\mathrm{Re}\,\mu > 0`$, replacing $`W_0`$ by the exact massive wave step $`W_m`$ (unitary in $`\|F\|_m^2 = \|\partial_X F_1\|_2^2 + m_{\mathrm{tr}}^2 \|F_1\|_2^2 + \|U\|_2^2`$) yields $`O(m_{\mathrm{tr}}^2)`$ coupling residual $`\|\mathcal{B}_m\| \le C(c_j \|F\|_m + \|D_{\mathrm{disp}}\| + \lvert z\rvert + \lvert\gamma\rvert)`$ ($`c_- = 1`$, $`c_+ = m_{\mathrm{tr}}^{-1/2}`$) and strong convergence $`m_{\mathrm{tr}} R_m F \to 0`$, $`m_{\mathrm{tr}} R_D D_{\mathrm{disp}} \to 0`$ (with massive dispersive resolvent $`R_D = (\rho - U_1)^{-1}`$) together with local plateau recovery $`\|R_m(1 - W_0)(A_G, 0) - \chi(m_{\mathrm{tr}} X)(A_G, 0)\|_m = o(1)`$. Eliminating $`(F, D_{\mathrm{disp}})`$ by Neumann inversion and using the exact symplectic flux identity $`\Omega(Z_j, v)\rvert_{P_{\mathrm{cyc}}} - \Omega(Z_j, v)\rvert_0 = -m_{\mathrm{tr}}^2 \int_0^{P_{\mathrm{cyc}}} \int Z_j^{\mathsf{T}} R_{\mathrm{tr}} v\,dX\,dT`$ produces the exact $`2 \times 2`$ limiting characteristic determinants*

```math
\Delta_-(\mu) = \mu^2 - k^2, \qquad \Delta_+(\mu) = \mu^2 + \frac{k^3}{4\omega_{\mathrm{br}}^2} J_+, \qquad J_- = 4k, \qquad J_+ = \frac{2}{k}\int_{-1}^1 \left[\frac{(1 - b^2)(2 + u_b)}{s_{\mathrm{rot}}^2 (1 + u_b)^{3/2}} + \frac{b^2}{\sqrt{1 + u_b}}\right] db,
```

   *where $`u_b = k^2(1 - b^2)/\omega_{\mathrm{br}}^2`$. Because $`I_- = 4/k > 0`$ with $`l_- = -1`$ gives negative effective inertia against positive transverse cost $`J_- = 4k > 0`$, Rouché's theorem on $`\lvert\mu - k\rvert \le k/2`$ proves that for every fixed $`0 < a_{\mathrm{rot}}, k < 1`$ there exists $`q_0(a_{\mathrm{rot}}, k) > 0`$ such that for every $`0 < \lvert q\rvert < q_0`$, the full linearized operator possesses a **simple** growing Floquet eigenvalue with physical growth rate*

```math
\sigma(q) = k\sqrt{1 - a_{\mathrm{rot}}^2}\,\lvert q\rvert + o(\lvert q\rvert), \qquad \rho = \exp\!\left(\frac{2\pi\sigma}{a_{\mathrm{rot}}\sqrt{1 - k^2}}\right) > 1,
```

   *whose eigenfunction decays **exponentially** as $`\lvert X\rvert \to \infty`$ (proved via exponentially weighted contour projection $`e^{\delta\sqrt{1+X^2}}`$). By contrast, $`\Delta_+`$ has no zeros on compacts inside $`\mathrm{Re}\,\mu > 0`$ (behavior near the imaginary axis remains open). Superposing over a narrow band of non-zero transverse wavevectors produces a 3D finite-norm localized perturbation growing in a fixed spatial window (separating genuine instability from convective drift).*

4. *(Exact budget-preserving initial-velocity bend and fixed-window exponential upper rate.) On a return slice $`N = e_1`$, preparing the purely velocity-shifted Cauchy datum*

```math
N(0, x, x_\perp) = e_1, \qquad N_t(0, x, x_\perp) = a_{\mathrm{rot}}\bigl(0, \cos f(X + \delta u_{\mathrm{sh}}(x_\perp)), \sin f(X + \delta u_{\mathrm{sh}}(x_\perp))\bigr)
```

   *preserves $`D = s_{\mathrm{rot}}^2`$, $`E`$, $`P`$, $`\mathbf{Q}`$, and $`W`$ **identically on every fixed transverse line** $`x_\perp`$ (hence over any periodic transverse torus, or on open transverse space when $`u_{\mathrm{sh}}`$ decays) for every amplitude $`\delta`$ (no external walls or source). For a single transverse cosine harmonic, its $`\delta`$-derivative at $`0`$ is exactly $`Z`$, whose spectral projection onto the growing pole satisfies $`\mathcal{P}_m Z \to \tfrac{1}{2} Z`$ (a non-orthogonal residue coefficient, not an energy fraction). For any smooth compactly supported odd test weight $`\chi(X)`$ ($`\chi \ge 0`$ on $`X > 0`$), the return-slice axial-charge difference functional $`L(v)`$ satisfies $`LZ = 4k \int \chi\, b\,\mathrm{sech}^2(kX)\,dX > 0`$, and meromorphicity of $`L(\rho - M_{\mathrm{fl},m})^{-1} Z`$ on $`\lvert\rho\rvert > 1 + P_{\mathrm{cyc}} k m_{\mathrm{tr}}/4`$ proves the unconditional fixed-window exponential upper rate*

```math
\limsup_{n\to\infty} \lvert L M_{\mathrm{fl},m}^n Z\rvert^{1/n} \ge \rho_m > 1,
```

   *measurable by small-amplitude nonlinear releases in the order $`\delta \to 0`$ at each fixed finite cycle count $`n`$ (without asserting global unboundedness or nonlinear breakup at fixed finite $`\delta`$, which is investigated directly in Section 5).*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 11–13)

*Table 11. Two-grid convergence audit of the full 4D geodesic second variation (`packet_288/raw/metric.json`, 18 rows), Euler–Lagrange flux divergence on modes $`Y, Z`$ and acoustic waves (`packet_288/raw/flux.json`, 54 rows), and composite-Simpson symplectic/transverse quadratures (`packet_288/raw/integral.json`, 6 rows). Both central-difference checks converge at exact second order (`4.00x`), while quadrature error drops by `7326x` to $`\le 1.554 \times 10^{-7}`$ (Theorem 4.1(1)–(3)).*

| Verification | Step / $`N_1`$ | Step / $`N_2`$ | Max Error 1 | Max Error 2 | Convergence Ratio |
|---|---|---|---|---|---|
| `metric` | `0.01` | `0.005` | `0.00020842386122` | `5.2096778828e-05` | `4.0007053393` |
| `flux` | `0.01` | `0.005` | `0.0020689442517` | `0.00051740616847` | `3.9986849361` |
| `integral` | `128` | `256` | `0.0011378960013` | `1.5532931719e-07` | `7325.7001438` |

*Table 12. Fine-grid ($`N = 256`$, $`64`$ periodic time nodes) symplectic inertias $`I_- = 4/k`$, $`I_+ = -4/k^2`$, transverse costs $`J_- = 4k`$, $`J_+`$, and unweighted odd observable $`LZ = 8/3`$ (for weight $`\tanh(kX)`$) across all three preregistered breather pairs (`packet_288/raw/integral.json`). Every value matches independent 80-node Gauss–Legendre and closed-form Theorem 4.1(2)–(4) within $`\le 1.554 \times 10^{-7}`$.*

| $`a_{\mathrm{rot}}`$ | $`k`$ | $`I_-`$ | $`I_+`$ | $`J_-`$ | $`J_+`$ | $`LZ`$ |
|---|---|---|---|---|---|---|
| `0.6` | `0.8` | `5` | `-6.25` | `3.2` | `6.170490223` | `2.6666666667` |
| `0.8` | `0.6` | `6.6666666667` | `-11.111111111` | `2.4` | `19.477417968` | `2.6666666667` |
| `0.4` | `0.96` | `4.1666666667` | `-4.3402777778` | `3.8399998757` | `1.8594250763` | `2.6666666667` |

*Table 13. Free massive acoustic resolvent inversion $`(R_m (1 - W_0)(1, 0))`$ in Fourier space at $`m_{\mathrm{tr}} = 0.0125`$, $`\mu = k`$ across off-resonant wavenumbers $`p \in \{0.7, 1.3\}`$ and exact period-multiple wavenumbers $`p = \omega_{\mathrm{br}} = \sqrt{1 - k^2}`$ (`packet_288/raw/resolvent.json`, 9 rows at $`m_{\mathrm{tr}} = 0.0125`$; all `27` rows across $`m_{\mathrm{tr}} \in \{0.05, 0.025, 0.0125\}`$ match closed-form complex inversion within $`\le 1.150 \times 10^{-15}`$, and all `24` Darboux dispersive slice records of `packet_288/raw/probe.json` match within $`\le 3.141 \times 10^{-15}`$). At $`p = \omega_{\mathrm{br}}`$, the source $`(1 - W_0)(1, 0)`$ vanishes identically (leaving a zero-measure set in the strong $`L^2`$ integral limit of Theorem 4.1(3)).*

| $`k`$ | $`p`$ | $`m_{\mathrm{tr}}`$ | First Component | Second Component |
|---|---|---|---|---|
| `0.8` | `0.7` | `0.0125` | `0.93888530498` | `0.059819536303` |
| `0.8` | `0.6` | `0.0125` | `-2.7387975631e-17` | `-1.3309310772e-15` |
| `0.8` | `1.3` | `0.0125` | `0.93941255283` | `0.11094032867` |
| `0.6` | `0.7` | `0.0125` | `0.96658978693` | `-0.047827246061` |
| `0.6` | `0.8` | `0.0125` | `-5.1011454156e-17` | `-3.2288984441e-15` |
| `0.6` | `1.3` | `0.0125` | `0.97050282932` | `-0.015079780278` |
| `0.96` | `0.7` | `0.0125` | `0.86616819166` | `0.00065768964709` |
| `0.96` | `0.28` | `0.0125` | `-1.602635649e-17` | `-2.218225087e-16` |
| `0.96` | `1.3` | `0.0125` | `0.86288391722` | `-0.071645043221` |

---

<a id="p296"></a>
[Source 296](../studies/LXXIX.md#p296) · [Contents](#main)

## 4. Exact Two-Centre Neutral Histories, Deficit-Centre Acceleration, and Remote Front/Moment Readout (Package 296)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Exact Two-Centre Scattering, Threshold, and Bounded Periodic Histories and Deficit-Centre Acceleration Without Momentum Force at $`\alpha = 0`$):**
*Fix $`\alpha = 0`$, one active spatial axis $`x \in \mathbb{R}`$, $`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, and plateau coordinates $`T = at, X = ax/s`$ ($`h = 1/s, p = 0`$, $`I = (n \times n_T)_3`$, $`K = (n \times n_X)_3`$, $`f = 1 - I`$, $`q_3 - q_0 = -(a/s) f`$, $`j_3 = -a K`$, $`w\,dx = a f\,dX`$). Then the exact unmodified $`\mathcal{L}_0`$ system $`\lvert n\rvert = 1, \lvert n_T \pm n_X\rvert = 1, n_{TT} - n_{XX} = -(1 - 2\lvert n_X\rvert^2) n`$ admits a three-regime exact two-centre family ($`n = A u + J e + Z b`$, $`u = (\cos T, \sin T, 0), e = u_T, b = \mathbf{e}_3`$) with $`\mathbf{Q} = -4r\mathbf{e}_3`$, $`W = 4ar`$, $`E = P = 0`$, and exact universal deficit factorization $`f = f_+ + f_-`$, $`K = \dot X_c(f_+ - f_-)`$ ($`f_\pm = \mathrm{sech}^2(Y \mp L), X_c = r L, Y = X/r`$):*

1. *(Ballistic scattering, $`0 < v < 1, r = \sqrt{1 - v^2} < 1`$, independent height signs $`\sigma, \rho = \pm 1`$, $`\kappa = (1 + \sigma\rho)/2`$.) Setting $`z = v T/r`$, $`C = \cosh Y`$, $`S = \sinh Y`$, $`c = \cosh z`$, $`l = \sinh z`$,*

```math
B = v^2 C^2 + l^2 + \kappa r^2, \qquad A = 1 - \frac{2 r^2(l^2 + \kappa)}{B}, \qquad J = -\frac{2 v r l c}{B}, \qquad Z = \frac{v r\bigl[\sigma\cosh(Y + z) + \rho\cosh(Y - z)\bigr]}{B},
```

   *setting $`P = B(A, J, Z)^{\mathsf{T}}`$, $`R(P) = (-P_2, P_1, 0)^{\mathsf{T}}`$, $`L_T = v\partial_z + r R`$, $`L_X = \partial_Y`$ (dropping $`R`$ on scalars), and defining the cleared-denominator rotating-frame derivative numerators $`P_i = B L_i P - P L_i B`$, $`P_{ii} = B L_i P_i - 2 P_i L_i B`$ (so $`n_i = P_i/(r B^2)`$, $`n_{ii} = P_{ii}/(r^2 B^3)`$ in the co-rotating frame), verified identically by exact integer-coefficient polynomial identities ($`P^{\mathsf{T}} P = B^2, P_T^{\mathsf{T}} P_X = 0, \lvert P_X\rvert^2 = 4 r^2 v^2 H_\kappa^2 B^2, \lvert P_T\rvert^2 = r^2 B^4 - \lvert P_X\rvert^2, P_{TT} - P_{XX} = -r^2(B^2 - 8 v^2 H_\kappa^2) P`$ with $`H_0 = C l, H_1 = S c`$, together with $`f = \partial_Y^2\log B`$ and $`K = -v\,\partial_Y\partial_z\log B`$). The total characteristic winding is $`d = -\sigma - \rho`$. Extracting the unordered centre position directly from the field density via $`X_c^2 = (\int X^2 f\,dX/\int f\,dX) - \pi^2 r^2/12`$ (or $`f(T, 0) = 2\mathrm{sech}^2 L`$) gives $`L_0 = \mathrm{arsinh}(\sinh z/v)`$ (opposite heights, passing through $`X_c = 0`$ at $`T = 0`$) and $`L_1 = \mathrm{arcosh}(\cosh z/v)`$ (equal heights, turning back at minimum gap $`2r\,\mathrm{arcosh}(1/v)`$). Both share identical free asymptotes $`\lvert X_c\rvert = v\lvert T\rvert - r\log v + o(1)`$ (identical asymptotic trajectory shift $`-2r\log v`$), yet opposite relative accelerations:*

```math
\ddot X_c = \begin{cases} -r\mathrm{sech}^2 L\tanh L & (\sigma\rho = -1), \\ +r\mathrm{csch}^2 L\coth L & (\sigma\rho = +1), \end{cases} \qquad \frac{d^2 x_{\mathrm{right}}}{dt^2} = 4 a s r\,\sigma\rho\,\exp\!\left(-\frac{a R_{\mathrm{sep}}}{s r}\right) + O\!\left(\exp\!\left(-\frac{2 a R_{\mathrm{sep}}}{s r}\right)\right),
```

   *at physical separation $`R_{\mathrm{sep}} = 2sr\lvert L\rvert/a`$. Throughout the entire plateau, physical momentum density $`p = 0`$ and spatial momentum flux $`(p^2 - 1)/h = -s`$ are **strictly background**: this acceleration reflects axial-deficit transport, not a mechanical momentum-recoil force.*
2. *(Logarithmic threshold $`r = 1`$ and bounded periodic pair $`r = \sqrt{1 + u_0^2} > 1`$.) Setting $`v^2 = 0`$ in the opposite-height branch ($`\kappa = 0`$) gives the exact logarithmic escape solution $`(A, J, Z) = (1 - 2 T^2/(\cosh^2 X + T^2), -2 T/(\cosh^2 X + T^2), 2\sigma T\sinh X/(\cosh^2 X + T^2))`$, $`L = \mathrm{arsinh}\,T`$, whose work leaves every fixed window as $`T \to \infty`$. Continuing to $`v^2 = -u_0^2 < 0`$ ($`u_0 > 0, r = \sqrt{1 + u_0^2} > 1, z_0 = u_0 T/r`$) yields the real smooth bounded periodic solution*

```math
B_* = u_0^2\cosh^2 Y + \sin^2 z_0, \qquad (A, J, Z) = \left(1 - \frac{2 r^2\sin^2 z_0}{B_*},\ -\frac{2 u_0 r\sin z_0\cos z_0}{B_*},\ \frac{2\sigma u_0 r\sinh Y\sin z_0}{B_*}\right),
```

   *with $`L = \mathrm{arsinh}(\sin z_0/u_0)`$, $`\lvert X_c\rvert \le r\,\mathrm{arsinh}(1/u_0)`$, co-rotating period $`2\pi r/(a u_0)`$ (half-period for $`f`$), exact winding $`d = 0`$, and uniform window work fraction $`[\tanh(M - L) + \tanh(M + L)]/2`$. Across all three opposite-height regimes, $`\dot X_c^2 - r^2\mathrm{sech}^2(X_c/r) = 1 - r^2`$ separates ballistic escape ($`r < 1`$), logarithmic escape ($`r = 1`$), and bounded recurrence ($`r > 1`$).*

**Theorem 4.2 (Pointwise Axially Neutral Early-Slice Preparation, Fast-Front Fate Readout, and Finite-Station Mixed Moment Readout at $`\alpha = 0`$):**
*Embedding any solution $`n(T, X)`$ of Theorem 4.1 into the general conformal characteristic coordinates $`dx = (A_+ d\xi - A_- d\zeta)/2`$, $`dT = (C_+ d\xi + C_- d\zeta)/2`$, $`dX = (C_+ d\xi - C_- d\zeta)/2`$ ($`0 < A_\pm < 1, C_\pm = \sqrt{1 - A_\pm^2}`$) with an even initial curve $`T = T_i(X)`$, $`U = T_i'`$, $`M_{\mathrm{sl}} = I + K U`$, enforces pointwise axial neutrality $`q_3(0, x) = q_0`$ and global $`P = 0, \mathbf{Q} = 0`$ via*

```math
\tan m = \frac{q_0}{M_{\mathrm{sl}}}, \qquad \tan b_1 = \frac{q_0 U}{M_{\mathrm{sl}}}, \qquad \frac{d\sigma_0}{dX} = \frac{1}{\sin m\cos b_1}, \qquad W_{\mathrm{all}} = E_{\mathrm{all}} = \int_{\mathbb{R}} \frac{\sqrt{M_{\mathrm{sl}}^2 + q_0^2}\sqrt{1 + q_0^2 U^2/M_{\mathrm{sl}}^2} - M_{\mathrm{sl}}/s}{q_0}\,dX
```

*(the corrected Jacobian factor $`1/\cos b_1 = \sqrt{1 + q_0^2 U^2/M_{\mathrm{sl}}^2}`$ replacing the rejected first-attempt factor $`\sqrt{1 + q_0^2 U^2}`$), provided the strict regularity reserves $`M_{\mathrm{sl}} > 0, \lvert U\rvert < 1, q_0^2\lvert U\rvert < M_{\mathrm{sl}}^2`$ hold everywhere on $`\mathbb{R}`$. Then:*

1. *(Common-rotor existence across all three regimes and external fast-front readout.) Solving $`U = K/2`$ from $`T_i(0) = -T_0`$ ($`T_0`$ large for ballistic/threshold, $`T_i(0) = -\pi r/(4 u_0)`$ for bounded) satisfies all three regularity reserves globally on a **common rotor** ($`0 < q_0 < v^2/2`$ for the scattering branch, sufficiently small fixed $`u_0 > 0`$ in the bounded branch, and sufficiently small common $`q_0 > 0`$ for all three regimes simultaneously; moreover, adding a smooth compact plateau perturbation to $`U`$ in a quiet strip tunes all four preparations to any sufficiently large common total energy $`E_{\mathrm{all}}`$, showing total $`E`$ alone does not distinguish the regimes). After front separation ($`x \approx \pm s t`$), each symmetric fast front carries $`E_\pm = E_{\mathrm{all}}/2`$, positive work $`E_\pm - 2ar > 0`$, and exact axial excess $`Q_{3f} = a E_\pm + G_\pm/2 = 2r`$, reading out the interior fate within this exact family:*
   - $`Q_{3f} < 2`$: ballistic separation;
   - $`Q_{3f} = 2`$: logarithmic escape (work leaving every fixed window);
   - $`Q_{3f} > 2`$: spatially bounded periodic oscillation.
2. *(Front-subtracted mixed finite-station readout and vanishing infinity limit.) Subtracting the pure phase-front form $`q_0 dx - dX`$ isolates the exact 1-form $`\mathcal{J} = j_3 dt - (q_3 - q_0) dx - (q_0 dx - dX) = f\,dX - K\,dT = r\,d(\partial_Y\log B)`$, whose full-history integral $`\int_{-\infty}^\infty \mathcal{J} = 0`$ vanishes identically on every ballistic scattering station $`Y > 0`$. Forming the four-orientation mixed difference $`\Delta O = \tfrac{1}{2}(O_{++} + O_{--} - O_{+-} - O_{-+}) = O_1 - O_0`$ (canceling background and additive single-centre contributions) at synchronized $`(X, T)`$ gives for $`Y > 0`$ and $`A_* = v^2\cosh^2 Y`$:*

```math
\Delta\int_{T=0}^\infty \mathcal{J} = \frac{2 r^3\tanh Y}{A_* + r^2} > 0, \qquad \Delta\int_{-\infty}^\infty T\,\mathcal{J} = \frac{r^2}{v} A_*'\bigl[I_0(A_*) - I_0(A_* + r^2)\bigr] > 0, \qquad I_0(A) = \int_{-1}^1\frac{dp}{A + (1 - A)p^2}.
```

   *The first integral is a boundary/tail readout at $`T = 0`$; the full-history mixed first time moment requires no middle slice (and for neutral starts requires pushing $`T_i(0) \to -\infty`$ before sending $`Y \to \infty`$, specifically $`\lvert v T_i/r\rvert - 2Y \to +\infty`$), cleanly separating $`\sigma\rho = \pm 1`$ at every finite station $`Y > 0`$ while vanishing asymptotically as $`\frac{2r^4}{v A_*}[\log(4 A_*) - 1] + O_v(\log A_*/A_*^2)`$ as $`Y \to \infty`$ (zero persistent remote momentum flux).*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 9–13)

*Table 9. Exact integer-coefficient sparse polynomial verification of Theorem 4.1(1) (`packet_296/raw/polynomial.json`, both branches $`\kappa \in \{0, 1\}`$). All `9` polynomial defects (`4` norm/orthogonality identities, `3` Euler–Lagrange components, and `2` current-wedge identities) reduce identically to `0` monomials, while intentional corruption of the $`J`$-numerator produces non-zero polynomial defects on both branches.*

| Branch | $`\kappa`$ | Non-Zero Defects (of 9) | $`\lvert P^{\mathsf{T}} P\rvert`$ Terms | $`\lvert P_X\rvert^2`$ Terms | $`I`$ Wedge Terms | $`K`$ Wedge Terms |
|---|---|---|---|---|---|---|
| `through` | `0` | `0` | `6` | `18` | `10` | `3` |
| `turn` | `1` | `0` | `6` | `18` | `14` | `3` |

*Table 10. Finite-station mixed readout $`\Delta\int_0^\infty\mathcal{J}`$ and full-history mixed first time moment $`\Delta\int_{-\infty}^\infty T\mathcal{J}`$ of Theorem 4.2(2) (`packet_296/raw/controls.json`, key `stations`, $`v = 0.6`$, all `4` stations $`Y \in \{0.5, 2, 4, 6\}`$). Across all stations, total transfer and time-symmetry residuals are exact `0`, individual outgoing and first-moment errors satisfy $`\le 2.349 \times 10^{-13}`$ and $`\le 3.269 \times 10^{-13}`$, time-mesh spread satisfies $`\le 2.886 \times 10^{-13}`$, and mixed transfer / moment errors satisfy $`\le 6.129 \times 10^{-15}`$ / $`\le 6.118 \times 10^{-15}`$.*

| $`Y`$ | Nodes/Half | Mixed Outgoing $`\Delta\int_0^\infty\mathcal{J}`$ | Mixed First Moment $`\Delta\int T\mathcal{J}`$ |
|---|---|---|---|
| `0.5` | `128` | `0.431069025802` | `0.651459137092` |
| `2` | `128` | `0.172115309124` | `0.560058457364` |
| `4` | `256` | `0.00380263634397` | `0.0304245591486` |
| `6` | `256` | `6.99027105293e-05` | `0.000930081660005` |

*Table 11. Two-centre right-centre position $`X_c`$ and relative acceleration $`\ddot X_c`$ at $`v = 0.6`$ (`packet_296/raw/controls.json`, key `space`, positive times $`T \in \{4/3, 4\}`$, all `4` rows across `through` and `turn`; negative times and `limit`/`bound` slices $`T \in \{0, 2, 8\}`$ are also verified across all `14` space slices). Across all `14` slices, centre extraction error satisfies $`\le 4.546 \times 10^{-15}`$, total deficit error satisfies $`\le 3.371 \times 10^{-13}`$, second-moment error satisfies $`\le 1.356 \times 10^{-13}`$, current-moment error satisfies $`\le 2.396 \times 10^{-14}`$, space-mesh spread satisfies $`\le 3.764 \times 10^{-13}`$, Richardson acceleration error satisfies $`\le 3.473 \times 10^{-8}`$, bounded-period error is `0`, and co-rotating return residual satisfies $`\le 9.949 \times 10^{-16}`$.*

| Branch | $`T`$ | Right $`X_c`$ | $`\ddot X_c`$ |
|---|---|---|---|
| `through` | `1.33333333333` | `1.13999780511` | `-0.14732279352` |
| `through` | `4` | `2.80739150525` | `-0.00285434246609` |
| `turn` | `1.33333333333` | `1.27809030884` | `0.154667865626` |
| `turn` | `4` | `2.80992974444` | `0.00285658948348` |

*Table 12. Far-field asymptote recovery at $`z = +12`$ ($`v = 0.6`$; `packet_296/raw/controls.json` and preserved rejected `packet_296/raw/first.json`, key `far`, both scattering branches). The naive $`1 - I`$ extraction in `first.json` fails the $`10^{-7}`$ tolerance by catastrophic cancellation ($`\sim e^{-24}`$), whereas co-rotating $`f = Z^2 - A J_T + J A_T`$ achieves relative error $`\le 2.110 \times 10^{-8}`$ and algebraic cancellation (`stable`) achieves absolute error $`\le 1.934 \times 10^{-11}`$ against the exact common asymptote $`0.8(12 - \log 0.6) \approx 10.008660499`$.*

| Branch | Rejected `first.json` $`X_c`$ | Co-Rotating $`X_c`$ | Cancelled `stable` $`X_c`$ | Exact Asymptote |
|---|---|---|---|---|
| `through` | `10.0086619714` | `10.008660699` | `10.008660499` | `10.008660499` |
| `turn` | `10.0086599291` | `10.0086602668` | `10.008660499` | `10.008660499` |

*Table 13. Pointwise axially neutral early-slice preparations across all four two-centre regimes on a common rotor $`q_0 = 0.005`$ (`packet_296/raw/controls.json` and `packet_296/raw/first.json`, key `neutral`, cutoff $`X = 48`$, finest step, without energy-equalization plateau; off-grid global reserves across all $`X \in \mathbb{R}`$ are proved analytically in `packet_296/MARGIN.md`). Notice the exact fast-front charge hierarchy $`Q_{3f} = 1.6 < 2 = 2 < 2.06155281281`$ separating `through`/`turn`, `limit`, and `bound`, together with the preserved failure of the rejected old price formula vs. exact agreement of the corrected Jacobian formula ($`\le 8.982 \times 10^{-14}`$). Across all `4` regimes, ODE error satisfies $`\le 2.221 \times 10^{-16}`$, graph/neutrality/unitarity residuals satisfy $`\le 3.109 \times 10^{-15}`$, direct-energy preservation vs. `first.json` satisfies $`\le 2.081 \times 10^{-15}`$, slice-mesh spread satisfies $`\le 2.637 \times 10^{-7}`$, global $`\mathbf{Q}, P`$ residuals satisfy $`\le 2.297 \times 10^{-13}`$, left/right symmetry satisfies $`\le 2.115 \times 10^{-16}`$, energy split satisfies $`\le 2.005 \times 10^{-13}`$, and front-charge balance satisfies $`\le 2.947 \times 10^{-14}`$.*

| Regime | $`1/\Delta X`$ | $`\min D`$ | Min Reserve | Direct $`E`$ | Rejected Old Price | Corrected Price | Left $`Q_{3f}`$ | Inner $`W`$ |
|---|---|---|---|---|---|---|---|---|
| `through` | `16` | `0.999975000625` | `0.0325194011012` | `0.0348661998766` | `0.0329190459863` | `0.0348661998766` | `1.6` | `0.0159998000037` |
| `turn` | `16` | `0.999975000623` | `0.0325193977558` | `0.0348662005399` | `0.0329190466941` | `0.0348662005399` | `1.6` | `0.0159998000037` |
| `limit` | `64` | `0.999974996466` | `0.000167190207648` | `0.138381504327` | `0.137559922455` | `0.138381504327` | `2` | `0.0199997500047` |
| `bound` | `64` | `0.99997492702` | `0.000475904577979` | `0.113250307779` | `0.112061570558` | `0.113250307779` | `2.06155281281` | `0.0206152704388` |

---

<a id="p297"></a>
[Source 297](../studies/LXXIX.md#p297) · [Contents](#main)

## 5. Transverse Bending Instability of the Bounded Pair Transferred Through Both Escaping Neutral Fronts (Package 297)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Full-State Identification, Exact Graph-Metric Second Variation, and Spectral Gap Separation of the Bending Pole at $`\alpha = 0`$):**
*Fix $`\alpha = 0`$, $`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`u_0 > 0`$, $`r = \sqrt{1 + u_0^2}`$, $`k = 1/r`$, $`\omega = u_0/r`$, $`P = 2\pi/\omega`$, and transverse Fourier wavevector $`q`$ ($`m_q = s\lvert q\rvert/a`$) on any full non-periodic two-front history built over the bounded periodic core of Theorem 4.1(2) with smooth characteristics $`0 < A_\pm < 1`$ ($`C_\pm = \sqrt{1 - A_\pm^2}`$) whose deviations $`A_\pm - s`$ and derivatives decay exponentially (including in particular the pointwise neutral $`U = K/2`$ history of Theorem 4.2(1) in its small $`(u_0, q_0)`$ regime). Set $`L = (1 + A_+ A_- - C_+ C_-)/(2 C_+ C_-)`$, $`L_0 = s^2/a^2`$, $`\theta = 2\arctan[(k/\omega)\sin(\omega T)\mathrm{sech}(k X)]`$, $`C = \cos\theta`$, $`S = \sin\theta`$, $`F = L + S^2`$. Then:*

1. *(Exact state identification and quadratic graph Lagrangian.) At $`T = 0`$, the bounded periodic two-centre core has $`n = \mathbf{e}_1, n_X = 0, n_T = (0, 1 - 2\mathrm{sech}^2(k X), 2\sigma\mathrm{sech}(k X)\tanh(k X))`$, matching the exact flat oscillating breather state $`(N, \Pi)`$ identically (up to target reflection $`N_3 \mapsto -N_3`$). For a geodesic tangent variation $`V = v_1 e + v_2 h`$ ($`n_T = C e, n_X = S h, h = n \times e`$, $`u = D_T v = v_T + \theta_X J v`$, $`w = D_X v = v_X + \theta_T J v`$, $`J(v_1, v_2) = (-v_2, v_1)`$) at transverse mode $`e^{i q \cdot y}`$, the exact second variation of $`\mathcal{L}_0`$ and its Euler–Lagrange system on the **full** non-periodic neutral history are*

```math
2\ell = \lvert u\rvert^2 - \lvert w\rvert^2 + S^2 v_1^2 - C^2 v_2^2 + \frac{(C u_1 + S w_2)^2 - (C w_1 + S u_2)^2}{F} - \lvert q\rvert^2 v^{\mathsf{T}} B_q v, \qquad B_q = \mathrm{diag}(L + 1, L),
```

```math
D_T\pi + D_X\tau + \mathrm{diag}(-S^2, C^2) v + \lvert q\rvert^2 B_q v = 0, \qquad \pi = (B_q/F) u - (C S/F) J w, \qquad \tau = -(B_q/F) w + (C S/F) J u,
```

   *with strictly positive kinetic matrix $`B_q/F > 0`$, unit light-cone speed in $`X`$, exact tilted-slice covariant canonical momentum variation $`(\nabla_\epsilon\Pi)\,dx = \pi\,dX - \tau\,dT`$ (whose $`-\tau\,dT`$ flux term is mandatory in the general oblique-slice formula when $`A_+ \neq A_-`$, though $`\tau`$ may vanish for particular variations), and uniformly equivalent energy norms on physical $`t = \mathrm{const}`$ and $`T = \mathrm{const}`$ slices.*
2. *(Exact symplectic pairings and full-circle spectral gap on the periodic core.) On the constant-plateau periodic core ($`L = L_0`$), the odd/even zero and generalized modes $`Z_- = n_X`$, $`Z_+ = n_T - \mathbf{e}_3 \times n`$, $`G_-`$ (infinitesimal angle boost), $`G_+ = \partial_k n`$ satisfy $`l_- = -1, l_+ = -k/\omega^2`$, $`I_- = \Omega(Z_-, G_-) = 4/k > 0`$ (negative collective bending inertia $`I_-/l_- = -4/k < 0`$), $`I_+ = -4/k^2 < 0`$, and $`J_- = 4k > 0`$, giving $`\mu^2 - k^2 = 0`$ in the bending ($`-`$) sector and $`\mu^2 + k^3 J_+/(4\omega^2) = 0`$ in the phase ($`+`$) sector. Extending the resolvent bound uniformly across **all** arguments of $`\rho`$ on $`\lvert\rho\rvert \ge 1 + P k m_q / 4`$ proves that for every sufficiently small $`m_q > 0`$, the simple positive multiplier $`\rho_* = e^{P\lambda}`$ ($`\lambda = k m_q + o(m_q)`$) is the **unique** spectral point of the periodic monodromy $`M`$ in $`\lvert\rho\rvert \ge 1 + P k m_q / 4`$, with exponentially localized spectral projection $`\mathcal{P} = p_q \otimes l_q`$ and complementary gap bound*

```math
\|M^n\mathcal{Q}\| \le C_{m_q}\,e^{\lambda n P / 2}, \qquad \|M^n\| \le C_{m_q}\,e^{\lambda n P} \qquad (\mathcal{Q} = 1 - \mathcal{P}).
```

**Theorem 5.2 (Exact Single-Front Reduction, Transfer of Exponential Bending Growth Through Both Escaping Fronts, and Physical Window Readout at $`\alpha = 0`$):**
*Under the hypotheses of Theorem 5.1 on the full non-periodic neutral history with both escaping fronts:*

1. *(Exact auxiliary single-front wave reduction and uniform propagator bound.) On the full two-front history in each outer region $`\pm X \ge T/4`$ at large $`T > 0`$, the core angle $`\theta`$ and its derivatives together with the opposite characteristic's deviation ($`A_+ - s`$ on the right, $`A_- - s`$ on the left) are exponentially small ($`O(e^{-c T})`$), so the full linearized operator approaches the auxiliary isolated single-front operator obtained by setting $`\theta = 0`$ and replacing $`(A_+, C_+)`$ (respectively $`(A_-, C_-)`$) by $`(s, a)`$, leaving $`L = L_R(T - X)`$ (respectively $`L_L(T + X)`$) positive, bounded, and exponentially approaching $`L_0`$ at both ends. On this exact auxiliary single-front operator, setting $`b_0 = (L + 1)/L`$, $`\phi_0 = \sqrt{b_0}\,v_1`$ (amplitude weight mandatory: omitting $`\sqrt{b_0}`$ leaves an $`O(1)`$ first-derivative defect), and $`\phi_1 = v_2`$ decouples both polarizations identically into*

```math
4\partial_+\partial_- \phi_j + V_j(\zeta)\phi_j = 0, \qquad V_j(\zeta) = j + \lvert q\rvert^2 L(\zeta) \qquad (j = 0, 1).
```

   *For fixed $`q \neq 0`$, reparametrizing the single lightlike argument $`\zeta`$ by the antiderivative of $`V_j/(j + \lvert q\rvert^2 L_0)`$ maps each channel identically to a free constant-mass Klein–Gordon wave of mass $`\sqrt{j + \lvert q\rvert^2 L_0}`$ on a uniformly spacelike image of $`T = \mathrm{const}`$, giving the global-in-time uniform propagator bound $`\|\mathcal{U}_{R,L}(T_2, T_1)\| \le C_q`$ across all intervals.*
2. *(Asymptotic transfer through escaping fronts and front-charge growth-rate identity.) Combining the finite-block localization estimate $`\|(E_n^{(N)} - M^N)\mathcal{P}\| + \|\mathcal{P}(E_n^{(N)} - M^N)\| \le C_{q,N} e^{-\nu_q n P}`$, the domain-of-dependence three-part partition bound $`\|\mathcal{Q} E_n^{(N)} \mathcal{Q}\| \le e^{3\lambda N P / 4}`$ ($`n \ge n_0(q, N)`$), and geometric block assembly proves that for every sufficiently small fixed $`\lvert q\rvert > 0`$ there exists a **non-zero** continuous linear form $`\Lambda_q`$ on the full initial tangent state space $`\mathscr{E}`$ such that on slices $`T = n P`$ ($`n \to +\infty`$, free open-line Cauchy problem without walls)*

```math
V_n = \rho_*^n\,\Lambda_q(V_{\mathrm{in}})\,p_q + O_q\!\left(e^{(\lambda - \epsilon_q) n P}\|V_{\mathrm{in}}\|_{\mathscr{E}}\right) \qquad (\epsilon_q > 0),
```

   *with physical growth rate $`\Gamma(q) = a\lambda = \frac{s}{r}\lvert q\rvert + o(\lvert q\rvert)`$, laboratory period $`P_{\mathrm{lab}} = \frac{2\pi r}{a u_0}`$, per-cycle log-multiplier $`\log\rho_* = \frac{2\pi s}{a u_0}\lvert q\rvert + o(\lvert q\rvert)`$, and exact identity linking the remote fast-front charge $`Q_{3f} = 2r`$ of Theorem 4.2(1) to the bending instability slope:*

```math
\frac{Q_{3f}}{2 s}\lim_{\lvert q\rvert \downarrow 0}\frac{\Gamma(q)}{\lvert q\rvert} = 1.
```

3. *(Local physical window readout and exact fixed $`(E, P, \mathbf{Q})`$ torus perturbations.) For any smooth compact odd weight $`\chi`$ (non-negative and non-trivial on the right), the fixed physical window observable $`\mathcal{R}_n = \int \chi(ax/s + X_*)\,\delta q_3(t_n, x; q)\,dx`$ ($`t_n = (n P - T_*)/a`$) grows as $`\rho_*^{-n}\mathcal{R}_n \to C_q\Lambda_q(V_{\mathrm{in}})`$ with $`C_q \to 4k\int \chi(X)\tanh(k X)\mathrm{sech}^2(k X)\,dX > 0`$. The non-vanishing set $`\{\Lambda_q(V_{\mathrm{in}}) \neq 0\}`$ is open and dense (complement of a single closed hyperplane) in $`\mathscr{E}`$. On a periodic transverse torus, because the differential of $`(E, P_x, Q_1, Q_2, Q_3)`$ has exact rank `5` on 1D compact perturbations of the free two-front background, adding $`O(\varepsilon^2)`$ zero-harmonic corrections at $`t = 0`$ produces exact nonlinear initial data with strictly preserved global $`(E, P, \mathbf{Q})`$ and non-zero linear growth projection; on the open transverse plane, integrating over a narrow compact Fourier band around $`q`$ yields finite-norm exponential growth. Order of limits is essential: amplitude derivative $`\varepsilon \to 0`$ at fixed finite time first, then $`n \to \infty`$ at fixed $`q`$, then $`\lvert q\rvert \downarrow 0`$; linear growth rules out uniform-in-time Lipschitz stability without determining nonlinear saturation.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 14–16)

*Table 14. Periodic-core symplectic pairings $`I_-, J_-`$ and long-wavelength bending-instability limits of Theorems 5.1–5.2 (`packet_297/raw/controls.json`, keys `core` and `front296`, finest Simpson/trapezoidal grid, all `3` parameter sets). For the third row ($`u_0 = 0.25, q_0 = 0.005`$), the independent left fast-front charge from Package 296 (`front296`) is `2.06155281281`, satisfying $`(Q_{3f}/(2s))(\Gamma/\lvert q\rvert) = 1`$ within $`\le 2.188 \times 10^{-14}`$ and $`Q_{3f} = -Q_{3,\mathrm{core}}/2`$ within $`\le 1.451 \times 10^{-16}`$. Across all `3` cores, period and orientation-reflection errors are `0`, initial-state error satisfies $`\le 5.505 \times 10^{-16}`$, co-rotating return error satisfies $`\le 2.327 \times 10^{-15}`$, $`I_-, J_-, Q_3, I_+`$ errors satisfy $`\le 1.414 \times 10^{-14}`$, $`\le 5.606 \times 10^{-14}`$, $`\le 4.634 \times 10^{-16}`$, $`\le 1.570 \times 10^{-14}`$, odd-window readout constant error satisfies $`\le 1.212 \times 10^{-16}`$, slope error satisfies $`\le 2.136 \times 10^{-14}`$, and core balance error satisfies $`\le 2.902 \times 10^{-14}`$.*

| $`a`$ | $`u_0`$ | Core $`Q_3`$ | $`I_-`$ | $`J_-`$ | $`\lim\,\Gamma/\lvert q\rvert`$ | $`\lim\,\log\rho_*/\lvert q\rvert`$ |
|---|---|---|---|---|---|---|
| `0.6` | `0.75` | `-5` | `5` | `3.2` | `0.64` | `11.1701072128` |
| `0.8` | `1.33333333333` | `-6.66666666667` | `6.66666666667` | `2.4` | `0.36` | `3.53429173529` |
| `0.00499993750117` | `0.25` | `-4.12310562562` | `4.12310562562` | `3.88057000058` | `0.970130373591` | `5026.54824574` |

*Table 15. Direct physical-graph second variation of $`\mathcal{L}_0`$ versus analytic quadratic form of Theorem 5.1(1) and tilted-slice canonical momentum flux correction $`-\tau\,dT`$ (`packet_297/raw/controls.json`, key `graph`, $`u_0 = 0.75`$, all `6` $`(A_+, A_-, T, X)`$ test points, Richardson-extrapolated from steps `0.004` and `0.002`). Across all `6` points, background Lagrangian density and determinant match $`-F`$ and $`(F/J)^2`$ within $`\le 2.810 \times 10^{-16}`$ and $`\le 2.777 \times 10^{-16}`$, Hessian error satisfies $`\le 2.064 \times 10^{-10}`$, covariant momentum variation error satisfies $`\le 1.936 \times 10^{-11}`$, and omitting the slice-tilt term on $`A_+ \neq A_-`$ introduces an $`O(1)`$ error up to `0.223270329697`.*

| $`A_+`$ | $`A_-`$ | $`T`$ | $`X`$ | $`D`$ | Direct 2nd Deriv. | Analytic Form | Max Tilt Shift |
|---|---|---|---|---|---|---|---|
| `0.8` | `0.8` | `0.7` | `0.4` | `1.20903711583` | `-0.455648343741` | `-0.455648344041` | `0` |
| `0.8` | `0.8` | `0` | `-1` | `0.64` | `-0.695763888799` | `-0.695763888889` | `0` |
| `0.55` | `0.9` | `0.7` | `0.4` | `1.24151591952` | `-0.330577734464` | `-0.330577734317` | `0.0746758025821` |
| `0.55` | `0.9` | `0` | `-1` | `0.608357145957` | `-0.567175085971` | `-0.567175085901` | `0.165217142098` |
| `0.92` | `0.44` | `0.7` | `0.4` | `1.25148507881` | `-0.297393487836` | `-0.297393487784` | `0.0976565780314` |
| `0.92` | `0.44` | `0` | `-1` | `0.599324373458` | `-0.532426141046` | `-0.532426141094` | `0.223270329697` |

*Table 16. Single-front decoupled wave PDE verification of Theorem 5.2(1) on $`L(\zeta) = L_0(1 + \tfrac{1}{2}\mathrm{sech}^2\zeta)`$ ($`a = 0.6, \zeta = T - X`$, `packet_297/raw/controls.json`, key `front`, phase channel $`j = 0`$, all `12` $`(\lvert q\rvert, p, T, X)`$ evaluations; latitude channel $`j = 1`$ has identical `ok` and `bare` residuals with exact `0` discrepancy). Across all `24` front evaluations, $`A_- \in (0, 1)`$ reconstruction error satisfies $`\le 3.832 \times 10^{-16}`$ and Richardson-extrapolated componentwise PDE residual satisfies $`\le 5.988 \times 10^{-9}`$, whereas omitting the phase-channel amplitude weight $`1/\sqrt{b_0}`$ leaves an $`O(1)`$ Euclidean-norm defect up to `0.1545635902`.*

| $`\lvert q\rvert`$ | $`p`$ | $`T`$ | $`X`$ | $`A_-`$ | Exact-Weight $`\max\lvert\mathrm{Res}\rvert`$ | Omitted-Weight $`\lVert\mathrm{Res}\rVert`$ |
|---|---|---|---|---|---|---|
| `0.13` | `-0.6` | `0.1` | `0.2` | `0.8919208265` | `2.51208e-10` | `0.03040970568` |
| `0.13` | `-0.6` | `0.8` | `-0.5` | `0.8325879328` | `4.34708e-10` | `0.1199378769` |
| `0.13` | `-0.6` | `1.2` | `1.7` | `0.8790146139` | `1.16143e-09` | `0.1289656383` |
| `0.13` | `0.9` | `0.1` | `0.2` | `0.8919208265` | `3.83028e-10` | `0.0004107337136` |
| `0.13` | `0.9` | `0.8` | `-0.5` | `0.8325879328` | `5.72195e-11` | `0.001619960335` |
| `0.13` | `0.9` | `1.2` | `1.7` | `0.8790146139` | `2.6835e-10` | `0.001741895511` |
| `0.47` | `-0.6` | `0.1` | `0.2` | `0.8919208265` | `2.12674e-09` | `0.03644562504` |
| `0.47` | `-0.6` | `0.8` | `-0.5` | `0.8325879328` | `6.31273e-10` | `0.1437439388` |
| `0.47` | `-0.6` | `1.2` | `1.7` | `0.8790146139` | `1.71665e-09` | `0.1545635902` |
| `0.47` | `0.9` | `0.1` | `0.2` | `0.8919208265` | `5.98754e-09` | `0.004884333852` |
| `0.47` | `0.9` | `0.8` | `-0.5` | `0.8325879328` | `8.19815e-10` | `0.01926412734` |
| `0.47` | `0.9` | `1.2` | `1.7` | `0.8790146139` | `4.44225e-09` | `0.02071414807` |

---

<a id="p545"></a>
[Source 545](../continuation.md#p545) · [Contents](#main)

## 545. Turning the initial velocity

For the open line with coincident distant directions and fast tails, $`D\ge1-a^2`$. In the one monotone turn test, $`A_0(i)>0`$ retains positive content in a fixed window. For $`A_0(i)<0`$ the two windows move at $`\pm\sqrt{1-a^2}\sqrt{k^2-1}/k`$ in the stated coordinate, with the selected zero $`A_0(ik)=0`$. This gives lower bounds. A multiple zero and complete late fractions require other arguments.

<a id="p547"></a>
[Source 547](../continuation.md#p547) · [Contents](#main)

## 547. Neighbour exchange changes timing

For the selected longitudinal family and perturbation, the central reading has $`\Delta W=-\delta\gamma D_1/2+O(\delta^2)`$ and $`t_2-2t_1=2\Delta W/W_*'(P)+O(\delta^2)`$. With $`D_1>0`$ and $`W_*'<0`$ the first-order effects have opposite signs. This is a local exchange test after causal contact. A sign extrapolation to all times or large perturbations is unwarranted.

<a id="p345"></a>
[Source 345](../studies/XCI.md#p345) · [Contents](#main)

## 5. Dual 1D Conserved Currents, Nonlinear Orbital Locking, Close Opposite-Velocity Pairs, and Complete Work-Label Replacement (Package 345)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Dual 1D Conserved Currents, Exact Proportionality, Nonlinear Orbital Locking, and Joint-Necessity Counterexamples):**
*Work in $`1 + 1`$ active dimensions (per unit transverse area) of unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ over the uniform equatorial rotor $`N_\infty(t) = (\cos at, \sin at, 0)`$ ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, axis $`b = e_3`$), with $`V = N_t`$, $`Y = N_x`$, $`D = (1 + \lvert Y\rvert^2)(1 - \lvert V\rvert^2) + (V\cdot Y)^2 > 0`$, $`\Pi = \mathcal{L}_V`$, total energy density $`h = (1 + \lvert Y\rvert^2)/\sqrt{D} = e + 1`$, momentum density $`p = -\Pi\cdot Y`$, axial Noether current $`q = (N\times\Pi)_3`$, $`j = (N\times\mathcal{L}_Y)_3`$, excess work $`w = h - s - aq`$, and work flux $`F = p - aj`$, on the uniformly regular branch where $`A = (1 + p)/h`$ and $`B = (1 - p)/h`$ lie in a compact subinterval of $`(0, 1)`$ and equal $`s`$ outside finite free trains.*

> [Line omitted in this extract.]

```math
\frac{w_1\,dx - F_1\,dt}{a} = r\,dX - l\,dT, \qquad r = 1 - e_3\cdot(n\times n_T), \qquad l = e_3\cdot(n\times n_X), \qquad \mathcal{M} = \int r\,dX,
```

```math
\epsilon = \frac{\phi_T^2 + \phi_X^2}{2} + 1 - \cos\phi, \qquad \pi = -\phi_T\phi_X, \qquad \tau = \frac{\phi_T^2 + \phi_X^2}{2} - 1 + \cos\phi, \qquad \mathcal{H} = \int\epsilon\,dX, \qquad \mathcal{P} = \int\pi\,dX,
```

   *with $`r_T + l_X = 0`$, $`\lvert l\rvert \le r`$, $`\epsilon_T + \pi_X = 0`$, $`\pi_T + \tau_X = 0`$, and $`\lvert\pi\rvert \le \epsilon`$. For any moving window $`[Z(T) - L, Z(T) + L]`$ and either current $`(f, g) \in \{(r, l), (\epsilon, \pi)\}`$ with $`B_f = \int_{Z - L}^{Z + L}(X - Z)f\,dX`$, exact integration by parts gives*

```math
\int_{T_0}^{T_1}\int_{Z - L}^{Z + L}(g - Z' f)\,dX\,dT = \bigl[B_f\bigr]_{T_0}^{T_1} + \int_{T_0}^{T_1}\bigl[(X - Z)(g - Z' f)\bigr]_{Z - L}^{Z + L}\,dT.
```

2. *(Exact moving-transition proportionality and nonlinear orbital locking.) For smooth unit-winding states with finite $`(\mathcal{M}, \mathcal{H})`$ ($`\phi(-\infty) = 0, \phi(+\infty) = 2\pi`$, vanishing far fluxes), set $`v = \mathcal{P}/\mathcal{H}`$ ($`\lvert v\rvert < 1`$), $`R = \sqrt{1 - v^2}`$, $`\delta = \mathcal{H} - v\mathcal{P} - 8R`$, and $`\mu = \lvert\mathcal{M} - 2R\rvert`$. The exact Bogomolny identity*

```math
2\delta = \int_{\mathbb{R}}\bigl[(\phi_T + v\phi_X)^2 + (R\phi_X - 2\sin(\phi/2))^2\bigr]\,dX \ge 0
```

   *attains equality precisely, up to a constant axial phase, on the moving transition $`n_1 + i n_2 = e^{iT}(v + i R\tanh y)`$, $`n_3 = -R\,\mathrm{sech}\,y`$ ($`y = (X - vT - X_0)/R`$), on which **both currents are strictly proportional as differential forms**:*

```math
(r, l) = \mathrm{sech}^2 y\,(1, v) = \frac{R^2}{4}(\epsilon, \pi), \qquad \mathcal{M} = 2R, \qquad \mathcal{H} = \frac{8}{R}, \qquad \mathcal{P} = \frac{8v}{R},
```

   *travelling at physical speed $`sv`$ on cleared plateaus (zero excess $`E, P`$, axial charge $`-2R`$, internal work $`2aR`$). Now fix any speed margin $`\lvert v\rvert \le v_* < 1`$. For $`0 < \delta \ll 1`$, $`L = 2 + \lvert\log\delta\rvert`$, and $`\rho_L = L\sqrt{\delta}`$, the clipped first-moment equation $`\int \mathrm{clip}(X - Z, -L, L)\epsilon(T, X)\,dX = 0`$ defines a unique smooth centre $`Z(T)`$ (avoiding finite-first-moment assumptions) satisfying, with constants $`c = c(v_*)`$ independent of time, profile, and tail distance,*

```math
\lvert Z' - v\rvert \le c\delta, \qquad \int_{\lvert X - Z\rvert > L}\epsilon\,dX \le c\delta, \qquad \int_{\lvert X - Z\rvert > L} r\,dX \le \mu + c\rho_L,
```

   *and whenever $`\mu + \rho_L \ll 1`$,*

```math
\left\|\epsilon - \frac{4}{R^2} g_Z\right\|_1 + \left\|\pi - \frac{4v}{R^2} g_Z\right\|_1 \le c\sqrt{\delta}, \qquad \|r - g_Z\|_1 + \|l - v g_Z\|_1 \le c\sqrt{\mu + \rho_L}, \qquad g_Z = \mathrm{sech}^2\!\left(\frac{X - Z}{R}\right).
```

   *Because $`X = Z(T)`$ is strictly subluminal and constant $`t`$ slices have slope $`\lvert T'(X)\rvert \le \beta < 1`$, the exterior bounds transfer directly to laboratory slices $`t = \mathrm{const}`$ upon expanding the window radius to $`L/(1 - \beta)`$ (and physical length factor $`\sup(A + B)/(C_A + C_B)`$): all labels farther from the two extreme levels of their respective current than its exterior error bound remain inside the tube throughout any finite interval, even under total-work label replacement. (Global budget inputs $`\delta, \mu`$ or boundary flux accounting are required — a single local window snapshot does not determine global integrals.)*

3. *(Joint-necessity counterexamples.) Neither small $`\delta`$ alone nor small $`\mu`$ alone locks both currents. Taking a compactly truncated static transition ($`\mathcal{H} \to 8, \mathcal{M} \to 2`$) plus a distant right-hand perturbation $`\phi = 2\pi`$, $`\phi_T = -2 f'(X)`$ (odd compact smooth $`f`$ for zero transverse charge) adds $`r = 1 - \cos f, l = 0, \epsilon = 2(f')^2, \pi = 0`$. Scaling $`f = L^{-1/2} F((X - X_L)/L)`$ ($`L \to \infty`$) produces arbitrarily small $`\delta = O(L^{-2})`$ with finite exterior work $`\int r \to \frac{1}{2}\int F^2 > 0`$; conversely, scaling $`f = \sqrt{h} F((X - X_h)/h)`$ ($`h \downarrow 0`$) gives $`\int r = O(h^2)`$ ($`\mu \to 0`$) with finite exterior angular integral $`\int\epsilon = 2\int(F')^2 > 0`$.*

**Theorem 5.2 (Identical-Budget Phase-Matched Closure, Arbitrarily Close Opposite-Velocity Pairs with Antipodal Wake, and Complete Total-Work Replacement):**
> [Line omitted in this extract.]

```math
E_A = E_B = e > a(R + \alpha_v), \qquad h_A = h_B = -2se, \qquad g_A = 2R - 2ae - 2\alpha_v, \qquad g_B = 2R - 2ae + 2\alpha_v, \qquad T_0 = ae - R,
```

*yielding exact global budgets $`E = W = 2e`$, $`\mathbf{P} = \mathbf{Q} = 0`$ on every time slice (even during train overlap).*

1. *(Arbitrarily close opposite-velocity Cauchy pairs and antipodal equatorial wake.) Place the two trains at sufficiently negative arguments of $`\xi,\zeta`$ so that they leave the central strip for $`t\ge0`$. With primitives measured from minus infinity, the central strip has $`T=at+R-ae`$, $`x=s\sigma`$ and $`X=a\sigma-2\alpha_v+X_0`$. Here the translation $`X_0`$ is absorbed into the coordinate, so $`y=(X-vT)/R`$. Setting $`v = \pm u`$ ($`u > 0`$ arbitrarily small) with $`X_0 = 2\alpha_v + v(R - ae)`$ places both initial transitions at $`x = 0`$ with identical winding $`d = 1`$, identical $`E, \mathbf{P}, \mathbf{Q}, \mathcal{M}, \mathcal{H}`$, identical central initial densities $`w_1 = \frac{a^2}{s}\mathrm{sech}^2 y`$ and $`\epsilon`$, opposite $`\mathcal{P}, l`$, and for every integer $`j \ge 0`$*

```math
\|N_+(0) - N_-(0)\|_{H^{j+1}(\mathbb{R})} + \|\Pi_+(0) - \Pi_-(0)\|_{H^j(\mathbb{R})} \le C_j u.
```

   *At $`t = D_0/(s u)`$ ($`D_0 \gg L \gg s/a`$), the two transitions stand at $`\pm D_0`$: in the right window $`[D_0 - L, D_0 + L]`$, the $`+u`$ solution carries fraction $`\tanh(aL/(sR))`$ of both $`\mathcal{M}`$ and $`\mathcal{H}`$, while the $`-u`$ solution carries at most $`\frac{1}{2}[1 - \tanh(a(2D_0 - L)/(sR))]`$ — order-one separation in time $`O(1/u)`$ driven by opposite initial flux. As $`aD_0/(sR)\to\infty`$ at the vacated origin $`x = 0`$, both currents vanish exponentially while the equatorial longitudes differ by $`\alpha_u + \alpha_{-u} = \pi`$ (antipodal wake $`N_+ \cdot N_- \to -1`$) relative to identical outer rotors.*
2. *(Complete total-work label replacement during moving-transition crossing.) Splitting off a zero-charge right-moving free train $`C`$ with $`(h_C, g_C) = -2J(s, a)`$, $`J > 2aR`$ ($`E_C = W_C = J`$, $`P_C = sJ`$, $`Q_{3C} = 0`$, $`e > J + a(R + \alpha_v)`$) and adjusting $`B`$ by $`-(h_C, g_C)`$ preserves the exact global budgets $`E = W = 2e`$, $`\mathbf{P} = \mathbf{Q} = 0`$. Crossing the moving transition imparts*

```math
\Delta T = -aJ, \qquad \Delta X = 0, \qquad \Delta x_{\mathrm{center}} = -svJ,
```

   *and shifts the left-accumulated $`w_0`$ primitive across the transition window by $`-J`$ while leaving the $`w_1`$ primitive interval (length $`\le 2aR < J`$) unchanged. Therefore the initial and final **total-work ($`w = w_0 + w_1`$) label intervals are strictly disjoint** (positive label gap), whereas the cumulative internal labels are $`R(1+\tanh y)`$ and $`4(1+\tanh y)/R`$. Thus every level of either current initially in a tube $`y_1<y<y_2`$ stays in that tube throughout the encounter. (Choosing $`aJ = 2\pi n`$ eliminates the net asymptotic phase shift while leaving the spatial delay $`\Delta x_{\mathrm{center}} = -svJ`$ intact for $`v \neq 0`$.)*

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Package 345)

**Table 9.** Arbitrarily close opposite-velocity Cauchy pairs ($`v = \pm u`$, $`a = 0.8`$, $`s = 0.6`$, $`e = 6`$, $`J = 2.5`$, `packet_345/raw/data.json`: `pairs` at $`n = 18`$). At $`t = J + 10/(su)`$, the transitions sit at $`x = \pm 10`$; the right-window $`[7, 13]`$ share of the $`-u`$ branch is evaluated via the positive-square formula $`(a^2/s)(N_3/R)^2`$ (matching the analytic tail $`(1 + e^{34a/(sR)})^{-1} - (1 + e^{46a/(sR)})^{-1}`$ to relative error $`\le 1.100 \times 10^{-14}`$, whereas direct charge subtraction loses FP64 precision at $`\le 1.066 \times 10^{-15}`$). Late wake dot product $`N_+ \cdot N_-`$ at $`x = 0`$ certifies antipodal phase opposition ($`\alpha_u + \alpha_{-u} = \pi`$).

| $`u`$ | Initial max diff | Late time $`t`$ | Right share ($`+u`$) | Right share ($`-u`$) | Wake $`N_+ \cdot N_-`$ at $`x = 0`$ |
|---|---|---|---|---|---|
| `0.04` | `0.1066663248` | `419.1666667` | `0.9993335822` | `1.977944e-20` | `-0.99999999997949` |
| `0.02` | `0.05333316104` | `835.8333333` | `0.999330372` | `2.032566e-20` | `-0.99999999997914` |
| `0.01` | `0.02666658035` | `1669.166667` | `0.9993295679` | `2.046440e-20` | `-0.99999999997905` |

**Table 10.** Passing zero-charge free-train crossing ($`J = 2.5 > 2aR`$) and complete total-work label replacement across all six moving branches (`packet_345/raw/data.json`: `pairs` at $`n = 18`$). Across all slices and both quadrature orders ($`n = 12, 18`$), crossing-contact alignment holds to $`\le 2.177 \times 10^{-14}`$, pointwise unit/tangent/signed/work/current/angle/$`h`$ checks to $`\le 3.109 \times 10^{-15}`$, conserved global budgets ($`E = W = 12, P = 0, \mathbf{Q} = 0, W_1 = 2aR, \mathcal{H} = 8/R, \mathcal{P} = 8v/R, d = 1`$) to $`\le 9.557 \times 10^{-13}`$, grid agreement $`n = 12 \to 18`$ to $`\le 1.123 \times 10^{-12}`$, late-time exact match `0`, total/train label shifts $`= J`$ to $`\le 2.168 \times 10^{-13}`$, inner work-label invariance to $`\le 1.180 \times 10^{-13}`$, and exact inner label formula to $`\le 1.211 \times 10^{-13}`$.

| $`v`$ | Crossing time $`t_{\mathrm{cross}}`$ | Sampled $`\min D`$ | $`W_1`$ | Angular $`\mathcal{H}`$ | Angular $`\mathcal{P}`$ | Total-work label gap |
|---|---|---|---|---|---|---|
| `0.04` | `132.9896768` | `0.2102709543` | `1.598719488` | `8.00640769` | `0.3202563076` | `0.9023459275` |
| `-0.04` | `122.3533883` | `0.2102709525` | `1.598719488` | `8.00640769` | `-0.3202563076` | `0.9023459275` |
| `0.02` | `130.1678043` | `0.2102709514` | `1.599679968` | `8.00160048` | `0.1600320096` | `0.9013912226` |
| `-0.02` | `124.8560444` | `0.2102709513` | `1.599679968` | `8.00160048` | `-0.1600320096` | `0.9013912226` |
| `0.01` | `128.7996237` | `0.2102709513` | `1.599919998` | `8.00040003` | `0.0800040003` | `0.9011526397` |
| `-0.01` | `126.1445406` | `0.2102709513` | `1.599919998` | `8.00040003` | `-0.0800040003` | `0.9011526397` |

**Table 11.** Perturbed unit-winding transition clipped-moment centre velocity control (`packet_345/raw/data.json`: `shapes` at $`n = 18`$, $`v_0 = 0.3`$). The Bogomolny square identity matches $`\delta`$ to $`\le 2.513 \times 10^{-15}`$, gap identity is exact (`0`), window width $`L = 2 + \lvert\log\delta\rvert`$ holds to $`\le 8.882 \times 10^{-16}`$, $`n = 12 \to 18`$ shape grid agreement is $`\le 6.120 \times 10^{-12}`$ (matched by pure-stdlib Gauss–Legendre recomputation to $`\le 1.000 \times 10^{-12}`$), and every observed centre speed error $`\lvert Z' - v\rvert`$ lies strictly below the exterior-tail upper bound $`(1 + \lvert v\rvert)(\mathcal{H} - \mathcal{H}_{\mathrm{in}})/\mathcal{H}_{\mathrm{in}}`$.

| Amplitude $`d_{\mathrm{amp}}`$ | Type $`i`$ | $`v = \mathcal{P}/\mathcal{H}`$ | $`\delta`$ | Clipped centre $`Z`$ | Speed error $`\lvert Z' - v\rvert`$ | Exterior upper bound |
|---|---|---|---|---|---|---|
| `0.1` | `0` | `0.2662349162` | `0.001134060041` | `0` | `6.882258e-10` | `2.580937e-08` |
| `0.1` | `1` | `0.3032171187` | `0.001517220502` | `-0.003425396046` | `1.193365e-10` | `4.834181e-08` |
| `0.05` | `0` | `0.2832571588` | `0.0002902767064` | `0` | `1.950490e-11` | `1.494951e-09` |
| `0.05` | `1` | `0.3016236556` | `0.0003792958131` | `-0.001730198756` | `3.294642e-12` | `2.641164e-09` |

---

<a id="p346"></a>
[Source 346](../studies/XCII.md#p346) · [Contents](#main)

## 2. Moving-Layer Transverse Instability, Single-Rotor Separating-Front Realization, and Depth-Resolved Lateral Work Flow (Package 346)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Full Linear Transverse Instability Band $`0 < q < as`$, Long-Wave Asymptotics, and Single-History Excitation Between Separating Trains):**
> [Line omitted in this extract.]

```math
n = (v, R b, -R d), \qquad e = (R, -v b, v d), \qquad H = (0, -d, -b),
```

*which satisfies $`n_T = -b e`$, $`n_X = -d H`$, induced metric $`\mathrm{diag}(-F, F, 1, \dots)`$ in $`(\tau, z, y)`$, and $`\sqrt{D} = a^2 F/s \ge s > 0`$.*

1. *(Full two-component linearized operator, unique growing mode on $`0 < q < q_c = as`$, absence of growing normal modes at $`q = 0`$, and exact long-wavelength asymptotics.) Vary the full target map along geodesics with tangent vector $`V = f e + g_2 H`$, column $`U = (f, g_2)^{\mathsf{T}}`$, $`J(f, g_2) = (-g_2, f)`$, covariant derivatives $`D_\tau = \partial_\tau - d J`$, $`D_z = \partial_z`$, $`u = D_T U`$, $`w_{\mathrm{var}} = D_X U`$, and $`c = bd/F`$. On a real transverse Fourier harmonic of wave vector $`k`$ ($`q = \lvert k\rvert`$), expanding $`g + \lambda M + \lambda^2 K`$ yields the exact quadratic action density*

```math
2\ell = u^{\mathsf{T}} m u - w_{\mathrm{var}}^{\mathsf{T}} m w_{\mathrm{var}} - 2 c\,u^{\mathsf{T}} J w_{\mathrm{var}} + d^2 f^2 - b^2 g_2^2 - \lvert k\rvert^2 U^{\mathsf{T}} B U,
```

   *canonical momentum variation $`\delta\Pi = (a/s)(m u - c J w_{\mathrm{var}})_{\{e, H\}} - (\Pi\cdot V)n`$ ($`\Pi = (a/s) n_T`$), and Euler–Lagrange equation independent of $`v`$ in comoving coordinates:*

```math
m U_{\tau\tau} - G J U_\tau + \bigl[\mathrm{diag}(A_1, A_2) + \lvert k\rvert^2 B\bigr]U = 0, \qquad G = d(m_1 + m_2) - c' = 2 d m_1 m_2,
```

```math
A_1 = -\partial_z m_1 \partial_z - d G, \qquad A_2 = -\partial_z m_2 \partial_z + \frac{(m_2 d')'}{d},
```

   *with exact symmetry kernels $`A_2 d = 0`$ (translation) and $`A_1 b = 0`$ (rotor rotation, outside $`L^2`$). On $`H^1(\mathbb{R}_z)`$, $`A_2 \ge 0`$ has simple zero eigenvalue $`\mathbb{R} d`$ and a spectral gap below its essential spectrum $`[1, \infty)`$, while $`A_1`$ has essential spectrum $`[0, \infty)`$ and a unique simple negative eigenvalue (even in $`z`$). Setting $`K_i = A_i + q^2 B_i`$ and $`\lambda = \gamma^2`$, eliminating the second component for $`\Re\gamma > 0`$ yields the Schur pencil*

```math
\mathcal{P}_q(\lambda) = K_1 + \lambda m_1 + \lambda G (K_2 + \lambda m_2)^{-1} G.
```

   *For any non-real $`\lambda`$, $`\Im\langle f, \mathcal{P}_q(\lambda) f\rangle`$ has the sign of $`\Im\lambda`$ with modulus at least $`\lvert\Im\lambda\rvert\langle f, m_1 f\rangle`$, forcing any growing mode to have real $`\gamma > 0`$. On $`\lambda > 0`$, $`\mathcal{P}_q(\lambda)`$ is strictly increasing with essential spectrum bounded away from $`0`$, so a growing localized normal mode exists if and only if $`0 < q < q_c`$, where*

```math
q_c^2 = -\inf_{f \neq 0} \frac{\langle f, A_1 f\rangle}{(L + 1)\|f\|_2^2} = a^2 s^2 \implies q_c = a s,
```

   *and when it exists it is **unique**, even in $`z`$, and decays at every positive exponential rate below $`\rho = \sqrt{\gamma^2 + L q^2}`$. The two limiting uncoupled exponents are $`\rho`$ and $`\sqrt{1+\rho^2}`$. Indeed, direct evaluation gives $`(m_1 d^p)^{-1}(A_1 + q^2 B_1)d^p = p d^2 - p^2 b^2 + 2 p d^2 b^2/F - 2 L d^2/F + q^2 F`$, which vanishes identically at $`p = L/(L + 1) = s^2`$ and $`q^2 = L/(L + 1)^2 = a^2 s^2`$ since $`p b^2 - L = -p F`$, so the positive $`L^2`$ function $`d^{s^2}`$ factorizes $`A_1 + a^2 s^2 B_1 \ge 0`$ and closes $`q_c = as`$ exactly. At $`q = 0`$, letting $`\lambda \downarrow 0`$ adds the rank-one projection $`\lvert\int G d f\rvert^2 / \int m_2 d^2`$ to $`A_1`$; since $`A_1`$ has Morse index $`1`$ and a long cutoff of $`1`$ yields $`\langle 1, A_1 1\rangle = -I`$ with $`I = \int G d = \int m_2 d^2 + 2 > \int m_2 d^2`$, every $`f \in H^1`$ satisfies $`\langle f, A_1 f\rangle \ge -\lvert\int G d f\rvert^2 / I`$, so $`\mathcal{P}_0(\lambda) > 0`$ for all $`\lambda > 0`$ and **no growing normal mode exists at $`q = 0`$**. For small $`q \downarrow 0`$, writing $`U = e^{\gamma\tau}(\gamma f, g)`$ normalized by $`\int d g\,dz = 2`$, weighted inversion of the even-function system*

```math
(A_1 + \rho^2 m_1 + q^2 d^2 m_1)f = -G g, \qquad (A_2 + q^2 B_2 + \gamma^2 m_2)g = \gamma^2 G f
```

   *via $`f = C_0 e^{-\rho z} + u`$ ($`z \ge 0`$, $`u \in H^2(e^{\eta z})`$, $`0 < \eta < 1/2`$) yields $`g = d + O(\rho^2)`$, $`C_0 = 1 + O(\rho)`$, $`f - 1 = O(\rho(1 + \lvert z\rvert))`$, and $`\int G d(f - 1) = 2 m_{1\infty}\rho + O(\rho^2)`$ ($`m_{1\infty} = (L + 1)/L`$). Substituting into the projection onto $`d`$, $`2 L q^2 + \gamma^2(\int m_2 d g - \int G d f) = 0`$ (where $`\int(m_2 d^2 - G d) = -L\int(b/F)' = -2`$) gives the analytic expansion and laboratory growth rate $`\Gamma = a R \gamma`$ along the moving layer:*

```math
\gamma = \sqrt{L}\,q\left[1 - \frac{1}{2} m_{1\infty}\sqrt{2 L}\,q + O(q^2)\right], \qquad \Gamma = s R q\left[1 - \frac{q}{\sqrt{2}\,a s} + O(q^2)\right] \qquad (q \downarrow 0).
```

> [Line omitted in this extract.]

```math
[Y, Y] = \langle U_\tau, m U_\tau\rangle + \langle U, (K_1 \oplus K_2) U\rangle, \qquad Y = (U, U_\tau),
```

   *which is boundedly invertible with Morse index $`1`$. Its growing and decaying mode data $`Y_\pm`$ at $`\tau = 0`$ satisfy $`[Y_\pm, Y_\pm] = 0`$ and $`[Y_+, Y_-] \neq 0`$, and their orthogonal complement under $`[\cdot, \cdot]`$ is invariant and uniformly positive definite. Hence for any smooth compactly supported $`Y(0)`$, the remainder after subtracting $`c_+ Y_+ e^{\gamma\tau} + c_- Y_- e^{-\gamma\tau}`$ is uniformly bounded in all Sobolev norms over $`\tau \in \mathbb{R}`$, where*

```math
c_+ = \frac{[Y(0), Y_-]}{[Y_+, Y_-]}
```

   *is nonzero on any sufficiently wide smooth cutoff of $`Y_+`$. Because $`\tau = -v z`$ on $`T = 0`$ preserves compact support ($`\lvert z\rvert \le M/(1 - \lvert v\rvert)`$) and the principal symbol of the linearized equation has $`X`$ speed $`1`$ in $`T`$, choosing $`C_\pm`$ once so the $`T = 0`$ trace lies strictly inside $`(-C_-, C_+)`$ ensures that the linear perturbation remains strictly inside $`-T - C_- < X < T + C_+`$ for **all** $`t \ge 0`$, extends smoothly by zero across and beyond both separating trains as an exact tangent solution on a single common-far-rotor history, and converges along the moving layer upon division by $`e^{R\gamma T}`$ to $`c_+ e^{-v\gamma z}(\gamma f, g)`$ with all fixed derivatives on compact intervals of $`z`$ and for the linear plateau observables (13)–(18) of `READ.md`. Integrating consistently oriented cutoff modes with a nonzero smooth nonnegative even transverse weight on a sufficiently small compact annulus inside $`(0, as)`$ produces finite-norm open-plane growth with zero first-order global budget variations. (This establishes asymptotic exponential growth of the linearization on a single history; nonlinear characteristic shifts and arbitrary-time persistence at finite amplitude remain `OPEN`, and $`q \ge as`$ only excludes this infinite-plateau normal-mode branch, not general nonlinear instability.)*

**Theorem 2.2 (Opposite-Sign First-Order Reserve Splitting, Tilt-Invariant Depth Moment, and Exact Arbitrary $`q`$ Depth-Ratio Test):**
*In physical coordinates $`(t, x, y)`$ over the moving transition of Theorem 2.1, define the measurable excess-work current $`(w, \mathbf{F}_w) = (h - s - a Q, \mathbf{p} - a\mathbf{j})`$ (obeying $`\partial_t w + \mathrm{div}\,\mathbf{F}_w = 0`$), the lower bound $`w_1 = a\bigl(\frac{1}{2}(\lvert\Pi + Y\rvert + \lvert\Pi - Y\rvert) - Q\bigr)`$ ($`0 \le w_1 \le w`$, agreeing with $`w`$ to first order for any perturbation because $`w = w_1 = a^2 d^2/s`$ on the background), and along each longitudinal line the fixed-background-coordinate observables*

```math
W_1 = \int w_1\,dx, \qquad \mathcal{H}_x = \int \left[\frac{1}{2}(\phi_T^2 + \phi_X^2) + 1 - \cos\phi\right]dX \qquad \left(T = at,\; X = \frac{ax}{s}\right),
```

*where $`\phi`$ is the oriented angle from $`(\Pi + Y)/\lvert\Pi + Y\rvert`$ to $`(\Pi - Y)/\lvert\Pi - Y\rvert`$ around $`n`$ (no separate conservation of $`w_1`$ or $`\mathcal{H}_x`$ beyond first order is assumed).*

1. *(Opposite-sign long-wavelength reserve splitting for $`v \neq 0`$ vs. rest-frame vanishing.) Set $`A = e^{a R \gamma t}\cos(k\cdot y)`$ for the normalized growing mode of Theorem 2.1(1) ($`\int d g\,dz = 2`$). On the laboratory slice $`T = 0`$, $`\delta n = A e^{-v\gamma z}(\gamma f e + g H) = A[-n_X + \gamma R\,\partial_v n + O(q^2)]`$, where the expansion is local in $`z`$, the first term is a pure translation and the second differentiates the moving-transition family with respect to $`v`$. Evaluating the exact background integrals $`W_1^{(0)} = 2 a R`$ and $`\mathcal{H}_x^{(0)} = 8/R`$ gives*

```math
\frac{\delta W_1}{W_1^{(0)}} = A\left[-\frac{v\gamma}{R} + O(q^2)\right], \qquad \frac{\delta\mathcal{H}_x}{\mathcal{H}_x^{(0)}} = A\left[+\frac{v\gamma}{R} + O(q^2)\right].
```

> [Line omitted in this extract.]
2. *(Exact cancellation of $`f`$ in lateral work flux, work-balance identity, tilt-invariant centered depth moment, and arbitrary $`q`$ depth-ratio identity.) For every transverse index $`j`$ and any $`0 < q < as`$, direct linearization gives $`\delta p_j = -\Pi\cdot\partial_j\delta n`$, $`\delta\mathcal{L}_{n_j} = -(a^2/s) B\,\partial_j\delta n`$, and via $`e_3 \times n = n_T + v n_X`$ the first component $`f`$ cancels identically:*

```math
\delta F_{wj} = a s v\,n_X\cdot\partial_j\delta n = -a s v\,d g e^{-v\gamma z}\,\partial_j A.
```

   *Setting $`I_k = \int_{\mathbb{R}} z^k d g e^{-v\gamma z}\,dz`$, integrating the exact balance $`\partial_t\int w\,dx + \mathrm{div}_y\int\mathbf{F}_{w\perp}\,dx = 0`$ yields the exact arbitrary $`q`$ work identity*

```math
\int \delta\mathbf{F}_{w\perp}\,dx = -s^2 v R I_0 \nabla_y A, \qquad \delta W_1 = -A\,\frac{s^2 v q^2 I_0}{a\gamma}.
```

   *Because the leading lateral flux $`-F_{wx}^{(0)}\nabla_y Z`$ ($`Z = (s/a)A`$) is purely geometric tilting of the layer normal, define for $`v \neq 0`$ the tilt-invariant centered first depth moment*

```math
\mathcal{D} = \int z\mathbf{F}_{w\perp}\,dx - \frac{\int z F_{wx}\,dx}{\int F_{wx}\,dx}\int\mathbf{F}_{w\perp}\,dx,
```

   *which vanishes identically for any uniform-tilt flux $`\mathbf{c}(t, y) F_{wx}`$ across thickness and satisfies*

```math
\delta\mathcal{D} = -s^2 v R I_1\nabla_y A = s^2 v^2 R\gamma\left(\frac{\pi^2}{6}\right)\nabla_y A + O\bigl(q^3\lvert\nabla_y A\rvert\bigr) \qquad (q \downarrow 0),
```

   ***even** in $`v`$ and strictly nonzero for fixed $`v\ne0`$, $`\nabla_y A\ne0`$ and sufficiently small $`q>0`$ (reflecting opposite lateral current directions relative to the mean normal on the two faces of the layer). Moreover, for any single growing harmonic (or common $`q`$ superposition) at **arbitrary** $`0 < q < as`$ in fixed axes, evaluating $`\delta F_{wj}`$ at equal opposite depths $`\pm z`$ ($`J_\pm = \delta F_{wy}(\pm z)`$) eliminates $`d(z) g(z)`$ by evenness and gives the exact arbitrary $`q`$ depth-asymmetry ratio whenever $`J_- + J_+ \neq 0`$:*

```math
\frac{J_- - J_+}{J_- + J_+} = \tanh(v\gamma z).
```

---

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Package 346)

Tables 1–2 verify Theorems 2.1–2.2 at $`a = 0.6`$, $`s = 0.8`$, $`v = 0.5`$ ($`R = \sqrt{3}/2`$, exact upper threshold $`q_c = as = 0.48`$, exact long-wave correction target $`C_{\mathrm{corr}} = \frac{1}{\sqrt{2}\,as} = 1.47313912747\ldots`$) across two BVP domain truncations $`Z \in \{22, 30\}`$ (`packet_346/raw/data.json`, normalization $`g(0) = 1`$, $`A = 1`$, $`\partial_y A = -q`$ at $`t = 0`$), independently cross-checked by pure-stdlib RK4 multiple-shooting ODE integration of the coupled system across all 10 modes in `verify_paper_xcii.py`.

**Table 1.** Fine-grid ($`Z = 30`$, $`v = 0.5`$, $`a = 0.6`$, $`s = 0.8`$) growing-mode rates, first-order reserve variations, lateral work flux, centered depth moment, and equal-depth asymmetry $`(J_- - J_+)/(J_- + J_+)`$ at $`z = \pm 1`$ (`packet_346/raw/data.json`; across all 10 cases and all three observers $`v \in \{0, 0.5, -0.5\}`$: BVP RMS defect $`\le 1.999 \times 10^{-8}`$, $`\min D - s^2 \le 1.111 \times 10^{-16}`$, signed $`p`$ / signed-flow / tangent residuals $`\le 3.674 \times 10^{-16}`$, independent 4th-order Euler-current divergence residual $`\le 1.075 \times 10^{-8}`$ on coarse $`Z = 22`$ and $`\le 2.819 \times 10^{-10}`$ on fine $`Z = 30`$, work balance $`\le 5.691 \times 10^{-12}`$, exact formula work $`\le 1.655 \times 10^{-9}`$, depth-ratio residual vs. $`\tanh(v\gamma)`$ $`\le 3.192 \times 10^{-16}`$, rest-frame $`v = 0`$ zero control $`\le 7.402 \times 10^{-17}`$, $`v \mapsto -v`$ parity reversal $`\le 8.882 \times 10^{-16}`$, two-grid $`\gamma`$ mismatch $`\le 1.349 \times 10^{-9}`$, and observable two-grid mismatch $`\le 7.167 \times 10^{-9}`$).

| $`q`$ | $`\gamma`$ | $`\Gamma = a R \gamma`$ | $`\delta W_1`$ | $`\delta\mathcal{H}_x`$ | $`\int \delta F_{wy}\,dx`$ | $`\delta\mathcal{D}_y`$ | $`(J_- - J_+)/(J_- + J_+)`$ |
|---|---|---|---|---|---|---|---|
| `0.04` | `0.05021650829` | `0.02609326312` | `-0.03400756958` | `0.2641292069` | `0.02218421153` | `-0.000458528915` | `0.02510297919` |
| `0.02` | `0.02588518701` | `0.01345033772` | `-0.01648593694` | `0.1369333331` | `0.01108707098` | `-0.0001180519966` | `0.01294187088` |
| `0.01` | `0.01313750721` | `0.006826448993` | `-0.008119623359` | `0.0697596939` | `0.005542819473` | `-2.994774605e-05` | `0.006568659131` |
| `0.005` | `0.006617640617` | `0.003438626933` | `-0.004029681535` | `0.03521385087` | `0.002771314295` | `-7.541987584e-06` | `0.003308808233` |
| `0.3` | `0.2152145871` | `0.1118287798` | `-0.4496622005` | `1.212904785` | `0.1676172507` | `-0.01479823274` | `0.1071938682` |

**Table 2.** Long-wavelength asymptotic ratios ($`Z = 30`$, $`v = 0.5`$, `packet_346/raw/data.json`; across $`q \in \{0.04, 0.02, 0.01, 0.005\}`$, all four columns converge monotonically to their exact continuum limits: correction coefficient $`C_{\mathrm{corr}} = 1.47313912747\ldots`$ within $`2.358 \times 10^{-3}`$ at $`q = 0.005`$, work ratio to `1` within $`1.489 \times 10^{-2}`$, angle ratio to `1` within $`2.274 \times 10^{-3}`$, and moment ratio to `1` within $`3.114 \times 10^{-5}`$; the $`q = 0.3`$ row lies deep inside the finite $`q`$ band where the depth-ratio test remains exact to $`\le 3.192 \times 10^{-16}`$ while long-wave ratios deviate substantially).

| $`q`$ | Correction $`(1 - a\gamma/(sq))/q`$ | $`\delta W_1 / (-2 a v \gamma)`$ | $`R^2 \delta\mathcal{H}_x / (8 v \gamma)`$ | $`\delta\mathcal{D}_y / (-s^2 v^2 R \gamma q \pi^2/6)`$ |
|---|---|---|---|---|
| `0.04` | `1.461011737` | `1.128698202` | `0.9862140555` | `1.001523434` |
| `0.02` | `1.465274355` | `1.061478195` | `0.9918800259` | `1.000444324` |
| `0.01` | `1.468695904` | `1.030081687` | `0.9956183006` | `1.000119891` |
| `0.005` | `1.470781486` | `1.014883745` | `0.9977267458` | `1.000031134` |
| `0.3` | `1.539878441` | `3.482277903` | `1.056711119` | `1.005582682` |

---

<a id="p544"></a>
[Source 544](../continuation.md#p544) · [Contents](#main)

## 544. Two extended states

On the great-circle branch use the material coordinate $`d\sigma=h\,dz`$. Transport the two incoming angle components from opposite ends. Compare the joint initial law with the product obtained under space-time averaging in the limiting sectors. Marginal data need compatible lifts. An average on a single initial line cannot be exchanged freely with the space-time limit.

<a id="p391"></a>
[Source 391](../studies/C.md#p391) · [Contents](#main)

## 3. Package 391: Slow Localized Width Oscillation, Equal-Budget Pairs, Neutral Compensation, and Quantile Readout

### 3.1 Tier I — Exact Continuum Theorems (Package 391 `MODE.md`, `RETURN.md`, `NEUTRAL.md`, `READOUT.md`, `REJECTED.md`)

On the $`d = 2`$ cylinder relative-cycle branch of Paper XCIX §9 ($`q = k^2 > 1/2`$, $`\sigma = q - \omega^2 \downarrow 0`$, $`Y = \sqrt{\sigma}\,y`$, $`E = E_* + \sigma E_1 + O(\sigma^2)`$), restrict to the analytically certified interval $`1/2 < q \le (5 + \sqrt{13})/8`$ where $`E_1 > 0`$ is proved without numerical assumption, and consider the invariant sector of perturbations $`(a, b)`$ that are $`x`$-even, carry only odd $`x`$-harmonics (preserving half-period symmetry), and are radially symmetric in $`y`$. In this sector, time-reversal/meridian reflection gives the block system

```math
M_1 a_{tt} - B^* b_t + L_1 a = 0, \qquad M_2 b_{tt} + B a_t + L_2 b = 0,
```

with $`L_2 p = 0`$, $`L_1 p_\omega = B^* p`$, and $`Q_\omega = \langle p, M_2 p\rangle + \langle B^* p, p_\omega\rangle = -2\,dE/d\sigma = -2 E_1 + O(\sigma)`$. Setting $`e^{\lambda t}`$ and $`z = \lambda^2`$, eliminating $`a = \lambda(L_1 + z M_1)^{-1} B^* b`$ leaves $`(L_2 + z W(z)) b = 0`$ ($`W(z) = M_2 + B(L_1 + z M_1)^{-1} B^*`$). Decomposing $`b = p + b_\perp`$ ($`b_\perp \perp p`$, $`D_2 = (P L_2 P)^{-1}`$) yields the reduced analytic dispersion function $`f(z) = \langle p, W(z)(p + b_\perp)\rangle`$ on $`0 < \lvert z\rvert \le c\sigma^2`$, satisfying the exact identities $`f(0) = Q_\omega`$ and $`-f'(0) = \langle p_\omega, M_1 p_\omega\rangle + \langle P W(0)p, D_2 P W(0)p\rangle`$.

**Theorem 3.1 (Isolated $`O(\sigma^{3/2})`$ Width-Oscillation Eigenmode in $`d = 2`$, $`d = 1`$ Contrast, and Equal-Budget Antiphase Pairs).**
1. *(Exact $`d = 2`$ slow eigenmode.)* Let $`\Lambda A = A + Y\cdot\nabla A`$ and $`I_r = \int_{\mathbb{R}^2}\lvert Y\rvert^2 A^2\,dY`$. In $`d = 2`$, $`\langle A, \Lambda A\rangle_Y = 0`$ and $`L_-(\lvert Y\rvert^2 A) = -4\Lambda A`$ ($`L_- = -\Delta_Y + 1 - U^2`$) give $`\langle \Lambda A, L_-^{-1}\Lambda A\rangle_Y = I_r/4`$, hence $`-f'(0) = \frac{q^2 I_r}{2\sigma^3} + O(\sigma^{-2})`$ and $`f(\sigma^3\zeta) = -2 E_1 - \frac{q^2 I_r}{2}\zeta + O(\sigma)`$ uniformly on bounded $`\zeta`$. Consequently, there exists a unique simple isolated real eigenvalue $`z = -\Omega^2`$ inside $`0 < \lvert z\rvert \ll \sigma^2`$ strictly below the odd-harmonic continuous threshold $`k - \omega = \sigma/(k + \omega)`$, with exponentially localized eigenfunction and frequency
   ```math
   \Omega^2 = \frac{4 E_1}{q^2 I_r}\,\sigma^3[1 + O(\sigma)].
   ```
   By contrast, in $`d = 1`$, $`E = (2q/g)\sqrt{\sigma} + O(\sigma^{3/2})`$ yields $`f(0) = -(2q/g)\sigma^{-1/2} + O(\sqrt{\sigma})`$ and $`\lvert f(z) - f(0)\rvert \le C\sigma^{-1/2}\lvert z\rvert/\sigma^2`$, proving there is no additional eigenmode at frequency $`o(\sigma)`$ in this sector (without ruling out modes at the gap scale $`O(\sigma)`$).
2. *(Coherent quantile oscillation and equal-budget antiphase pairs.)* Scaling the real eigenmode $`(a, b) = (a_0\cos\Omega t, b_0\sin\Omega t)`$ so that $`a_0 = \sqrt{\sigma}[(\Lambda A)\cos kx + O(\sigma)]`$ ($`b_\perp = O(\sigma^{3/2})`$), the $`x`$-averaged work density obeys $`\rho_0(Y) = \frac{q}{2} A^2 + O(\sigma)`$, $`\rho_1(t, Y) = [q A\Lambda A + O(\sigma)]\cos\Omega t`$. Because $`2 A\Lambda A = \mathrm{div}_Y(Y A^2)`$, every work-quantile radius $`R_c(t)`$ ($`0 < c < 1`$) oscillates with universal relative slope `-1`:
   ```math
   \frac{R_c(t)}{R_c^0} = 1 - \eta[1 + O_c(\sigma)]\cos\Omega t + O_{\sigma, T, c}(\eta^2)
   ```
   over any fixed finite number of slow periods $`T`$ as $`\eta \to 0`$ (with fixed small $`\sigma`$). Fixing exact $`Q = Q_0`$ via an $`O_\sigma(\eta^2)`$ phase-generator momentum adjustment yields the exact quadratic excess work
   ```math
   E(\eta) = E_0 + C_\sigma\eta^2 + O_\sigma(\eta^3), \qquad C_\sigma = \frac{E_1}{q}\,\sigma^2[1 + O(\sigma)] > 0.
   ```
   While no nearby deformed state exists at the strict constrained minimum $`(E_0, Q_0)`$, at every sufficiently small $`\Delta E > 0`$ there exist two exact time-reversible preparations $`\eta_\pm = \pm\sqrt{\Delta E/C_\sigma} + O_\sigma(\Delta E)`$ sharing identical $`E = E_0 + \Delta E`$, full vector $`\mathbf{Q} = Q_0 e_3`$, zero momentum/angular momentum, zero initial centre, and trivial topology, yet differing in width at $`O(\eta)`$ and evolving in antiphase with inward restoring initial acceleration $`-\ddot R_c(0)/(R_c(0) - R_c^0) \to \Omega^2`$.

**Theorem 3.2 (Remote Budget & Neutrality Compensation and Quantile-Velocity Counterexample).**
1. *(Remote compensation over any fixed finite horizon $`T`$.)* Relaxing half-period symmetry outside a radial cutoff leaving the causal dependence cone of the observation disks intact over $`[0, T]`$, choosing a nearby cycle with $`E(\omega') = E_0 - 2\Delta`$ ($`\Delta \sim C_\sigma\eta^2`$) and placing a remote $`x`$-independent weak compensator $`N = (\sin f, 0, \cos f)`$, $`\Pi = (0, a\sin f, 0)`$ (two opposite-signed smooth compact bumps placed behind a causal gap $`> 2T`$ from the core data, with $`S = \int\sin^2 f\,dy`$, $`a = j/S`$, $`E_{\mathrm{out}} \to j^2/(2S)`$ as bump width $`L \to \infty`$) matches **exact** $`(E_0, Q_0 e_3)`$ or **exact** $`(E_0, \mathbf{Q} = 0)`$ with zero momentum, zero angular momentum, and zero initial work centre, preserving the first-order quantile oscillation inside the core. Explicitly: the core itself remains locally charged (no rigid rotation in the cap with $`\omega \neq 0`$ has zero charge), and the compensator size and gap are strictly non-uniform as $`T \to \infty`$ or $`\Delta \to 0`$.
2. *(Exact quantile-velocity identity and global-virial counterexample.)* Defining enclosed $`x`$-averaged work $`m(r, t) = \int_{\lvert y\rvert < r}\langle e\rangle_x\,dy`$ and outward boundary flux $`j(r, t) = \int_{\lvert y\rvert = r}\langle\mathbf{F}\rangle_x\cdot\hat y\,dS`$, any centered state with $`m(R_c, t) = c E`$ and $`m_r > 0`$ obeys
   ```math
   \dot R_c = \frac{j(R_c, t)}{m_r(R_c, t)}.
   ```
   On a single great circle in $`d = 1`$ ($`h(z)`$ even, compact, two disjoint positive-$`z`$ zones of nonzero $`h_z`$), choosing an even canonical momentum $`p`$ with zero total integral and zero global flux virial $`M = -\int z p h_z = 0`$ and comparing $`(h, +p)`$ against $`(h, -p)`$ produces identical pointwise energy density $`\sqrt{(1 + h_z^2)(1 + p^2)} - 1`$, identical zero charge and momentum, identical $`M = 0`$, and identical quantile radii $`R_c`$, yet **opposite signs** of $`\dot R_c`$ wherever the quantile radius meets $`p h_z \neq 0`$. Thus matching $`E`$, $`R_c`$, and $`M`$ does not certify velocity or state return. $`\square`$

### 3.2 Tier II — Verified Numerical Certificates (Package 391 `raw/data.json`, Tables 3–4)

All algebraic moment/frequency relations across all `4` `(R, n)` records are audited directly against `packet_391/raw/data.json`, and the $`R = 14, n = 1024`$ finite-volume radial saddle solve is independently verified from scratch via pure-stdlib RK4 shooting and tridiagonal/banded linear algebra in `verify_paper_c.py`.

**Table 3 (Package 391 — Slow Width-Oscillation Coefficients at $`q = 1`$ Across Box Radii $`R = 14, 18`$ and Grids $`n = 1024, 2048`$ (`cases`)).**
*At $`q = 1`$, $`A = \sqrt{2}\,U`$ and $`E_1 = \frac{17}{12} M + \frac{1}{96} I_6`$ ($`M = \int A^2 = 23.40198992`$ at $`R = 18, n = 2048`$). Audit maxima (`packet_391/raw/data.json`): `M` $`\le 2.525 \times 10^{-5}`$, `I6` $`\le 9.846 \times 10^{-5}`$, `Ir` $`\le 7.468 \times 10^{-9}`$, `E1` $`\le 3.634 \times 10^{-5}`$, `freq` $`\le 1.818 \times 10^{-5}`$, `work` $`\le 2.665 \times 10^{-15}`$, `frequency` `0` (exact), `inverse` $`\le 5.406 \times 10^{-4}`$ (`0.055%` max relative gap between $`4\langle X, Z\rangle`$ and $`I_r`$), `alternate` `0` (exact).*

| Box $`R`$ | Cells $`n`$ | $`E_1`$ | $`I_r`$ | Inverse $`4\langle X, Z\rangle`$ | $`\Omega/\sigma^{3/2}`$ (Direct) | $`\Omega/\sigma^{3/2}`$ (Via Inverse) |
|---:|---:|---:|---:|---:|---:|---:|
| `14` | `1024` | `39.077033` | `27.78972306` | `27.7988035` | `2.371639512` | `2.371252133` |
| `14` | `2048` | `39.07617406` | `27.78972308` | `27.7919888` | `2.371613446` | `2.371516771` |
| `18` | `1024` | `39.07778105` | `27.78972323` | `27.80474634` | `2.371662204` | `2.371021404` |
| `18` | `2048` | `39.07636103` | `27.78972327` | `27.7934768` | `2.371619111` | `2.371458961` |

**Table 4 (Package 391 — Radial Scale-Mode Residual $`\lVert X - \Lambda A\rVert/\lVert\Lambda A\rVert`$ and Work-Quantile Relative Slopes at $`q = 1`$ (`cases`)).**
*Reference quantile radii at $`R = 18, n = 2048`$: $`R_{0.25} = 0.4854261993`$, $`R_{0.50} = 0.7892409949`$, $`R_{0.75} = 1.202334235`$. Audit maxima (`packet_391/raw/data.json`): `mode` $`\le 5.119 \times 10^{-4}`$ (`0.052%`), `phase` $`\le 4.389 \times 10^{-15}`$, `projection` $`\le 2.062 \times 10^{-4}`$, `radius` $`\le 6.644 \times 10^{-5}`$, `slope` $`\le 5.009 \times 10^{-4}`$ (deviation from exact `-1`).*

| Box $`R`$ | Cells $`n`$ | Mode Error $`X`$ | Slope (`25%`) | Slope (`50%`) | Slope (`75%`) |
|---:|---:|---:|---:|---:|---:|
| `14` | `1024` | `0.0003143521279` | `-1.000296663` | `-1.000202518` | `-1.000161297` |
| `14` | `2048` | `9.469133072e-05` | `-1.000099409` | `-1.000045797` | `-1.000039092` |
| `18` | `1024` | `0.0005118776432` | `-1.000500832` | `-1.000404314` | `-1.000235442` |
| `18` | `2048` | `0.0001279172896` | `-1.000134989` | `-1.000089756` | `-1.000062105` |

---

<a id="p500"></a>
[Source 500](../studies/CXIII.md#p500) · [Contents](#main)

## 8. Package 500: Self-Generated Causal Radial Layer Return, Isolated-Zero Half-Turn Phase Flip, and Characteristic-Closure Obstruction

### 8.1 Tier I — Exact Self-Similar Patch, Iso-Mechanical Transverse Tilt, Half-Turn Flip, and Closure Obstruction (`PATCH.md`, `TURN.md`, `PHASE.md`, `FLIP.md`, `LIMIT.md`, `CERT.md`)

On the equatorial circle $`N = (\cos\phi, \sin\phi, 0)`$, prescribe compactly supported radial initial data with nonnegative outward mechanical flux, strictly positive where the cutoff is nonzero ($`D = 1, e = S = 64\chi^2, c_+ = 1`$):

```math
\phi_r(0, r) = 8\chi(r), \qquad \phi_t(0, r) = -8\chi(r),
```

with smooth cutoff $`0 \le \chi \le 1`$ equal to `1` on the plateau $`[0.20, 0.62]`$ and `0` outside $`(0.19, 0.64)`$ (note that $`N_t = -N_r`$ sets mechanical inward flux to zero everywhere, distinct from the linear $`r\phi`$ outgoing condition).

**Theorem 8.1 (Certified Self-Generated Causal Radial Return Exceeding `8.72%` of Initial Energy; `PATCH.md`, `CERT.md`).**
Inside the causal domain of dependence of the plateau, uniqueness forces the exact self-similar patch $`\phi(t, r) = \mathrm{const} + r F(\tau)`$ ($`\tau = t/r`$, $`V = F' = \phi_t`$, $`G = F - \tau V = \phi_r`$), governed by the exact ODE system
```math
V' = \frac{2 G D}{K}, \qquad G' = -\tau V', \qquad (G, V)(0) = (8, -8), \qquad D = 1 + G^2 - V^2, \qquad K = 1 + (G + \tau V)^2 - \tau^2,
```
with $`h=1+e`$ and characteristic speeds $`c_\pm = (S \pm 1)/h`$, backward ray-foot maps $`r_{0,\pm} = r \exp(-L_\pm(\tau))`$ ($`L_\pm' = c_\pm/(1 - \tau c_\pm),\ L_\pm(0)=0`$), and conserved radial flux-label potential $`U = e - \tau S`$ ($`U' = -3S`$, $`a = r(U/64)^{1/3}`$, $`r(\tau, a) = a(64/U)^{1/3}`$). Exact order-13 integer-arithmetic interval integration over `900` steps (`scale = 10^52`) certifies across $`\tau \in [0, 1.8]`$ that:
1. $`G, D, K, e, U > 0`$ everywhere, $`V`$ crosses zero strictly inside $`(0.9, 1.0)`$, and both ray-foot ratios satisfy $`r_{0,\pm}/a \in (0.57, 1.50)`$, keeping the initial domain of dependence of the strip $`a \in [0.36, 0.41]`$ strictly inside the plateau $`[0.20, 0.62]`$;
2. On $`r = 1`$, $`a(1, \tau)`$ falls from $`> 0.41`$ at $`\tau = 0.60`$ to $`< 0.36`$ at $`\tau = 0.80`$, then rises from $`< 0.36`$ at $`\tau = 1.40`$ to $`> 0.41`$ at $`\tau = 1.80`$, proving that the strip exits and returns across $`r = 1`$ carrying exact work $`64(0.41^3 - 0.36^3)/3 \approx 0.474986666667`$ per steradian — at least `73/837 ≈ 8.721625%` of the initial energy, by the upper bound on the latter — while $`S \le -1.127933004 < -1.05`$ on $`[1.4, 1.8]`$ and $`c_+ < -0.21`$ at $`\tau = 1.8`$.

**Theorem 8.2 (Iso-Mechanical Transverse Tilt Generation and Isolated-Zero Half-Turn Phase Flip; `TURN.md`, `PHASE.md`, `FLIP.md`).**
Write $`A_\pm = N_t + c_\pm N_r`$, $`D_\pm = \partial_t + c_\pm\partial_r`$, complex amplitudes in an oriented orthonormal tangent frame $`a_\pm = e_1\cdot A_\pm + i e_2\cdot A_\pm`$, $`u_\pm = \lvert a_\pm\rvert = \sqrt{1 - c_\pm^2}`$, and frame-invariant $`C = \overline{a_+} a_- = A_+\cdot A_- + i\omega`$, where $`\omega = N\cdot(A_+\times A_-)`$.
1. *Iso-mechanical transverse excitation:* Perturbing initial latitude by $`\lambda b(r)`$ ($`b(r) = \delta\psi((r - r_{0,+})/\delta)`$ with smooth compactly supported profile $`\psi \in C_c^\infty(-1, 1)`$ normalized by $`\psi(0) = 0`$ and $`\psi'(0) = 1`$, localized at the plus-ray foot of $`E = (1.5, 1)`$) while adjusting $`\phi_r^\lambda = \sqrt{(8\chi)^2 - \lambda^2 b'^2}/\cos(\lambda b)`$ and preserving $`N_t = -N_r`$ keeps initial $`e, S`$ and all stresses IDENTICAL at $`t = 0`$, yet linear normal-bundle transport yields strictly nonzero
```math
\lim_{\delta\to 0} \partial_\lambda\omega(E)\big|_0 = -\frac{2}{65}(V + c_+ G)_E \exp\!\left[\int_0^{1.5} \frac{c_-}{1 - \tau c_+}\,d\tau\right] \in (-0.052, -0.048),
```
producing an open returning region with both $`S < -1`$ and $`\omega \ne 0`$ (hence strictly altered transverse pressure $`1 - \sqrt{D}`$).
2. *Continuous $`\pm\pi`$ phase flip with vanishing mechanical leverage:* Along the mid-label $`a = 0.385`$, $`(V - G)' = (1+\tau)2GD/K > 0`$ enforces a unique planar zero $`V = G`$ at $`\tau_b \approx 1.79210220517`$ ($`D = 1, c_- = -1, a_- = 0`$). In a separate experiment, centering the iso-mechanical perturbation at the plus-ray foot of $`(\tau_b, a)`$ gives
```math
C(\tau, \lambda) = q(\tau - \tau_b) + i k_\delta \lambda + O_\delta\bigl((\lvert\tau - \tau_b\rvert + \lvert\lambda\rvert)^2\bigr), \qquad q > 0, \quad k_\delta < 0,
```
so the continuous relative-phase change over $`[1.5, 1.8]`$ tends to $`+\pi`$ as $`\lambda \to 0^+`$ and $`-\pi`$ as $`\lambda \to 0^-`$. Yet within $`O_\delta(|\lambda|)`$ of $`\tau_b`$ around the crossing $`\Re C=0`$, $`u_- = O_\delta(\lvert\lambda\rvert)`$, so the total phase-adjustable range $`2 u_+ u_-`$ of $`-r D_- c_+`$ collapses to $`O_\delta(\lvert\lambda\rvert)`$ (and its actual change to $`O_\delta(\lambda^2)`$).

**Theorem 8.3 (Radial Characteristic-Loss Identity, Parallel-Transport Turn Cost, and Smooth-Continuation Closure Obstruction; `PHASE.md`, `LIMIT.md`).**
For arbitrary smooth two-tangent radial $`S^2`$ solutions with $`D>0`$, $`c_+`$ tracked along the incoming characteristic $`r' = c_-`$ obeys identically
```math
-r D_- c_+ = \frac{2(\lvert N_r\rvert^2 - S)}{h^2} = u_+^2 - \Re C = u_+(u_+ - u_-) + B, \qquad B = u_+ u_- - \Re C = 2 u_+ u_- \sin^2\!\left(\frac{\theta}{2}\right) \ge 0,
```
and in a parallel-transported frame ($`\beta = \arg a_+`$), $`r u_+^2 D_- \beta = -c_+ \Im C`$ enforces on any strictly inward-flux interval $`[t_0, t_1]`$ outside the origin
```math
\lvert\beta(t_1) - \beta(t_0)\rvert^2 \le \left[c_+(t_0) - c_+(t_1) - \int \frac{u_+(u_+ - u_-)}{r}\,dt\right] \int \frac{2 c_+^2 u_-}{r u_+^3}\,dt.
```
Even at perfect phase alignment ($`B = 0`$), inward flux $`S < 0`$ strictly drains $`c_+`$. Once $`S < -1`$ at any event $`(t_*, r_*)`$ ($`c_+(t_*, r_*) = -b < 0`$), $`S < -1`$ persists along the incoming ray and forces
```math
r(t) \le r_* - b(t - t_*) - \int_{t_*}^t (t - s)\left(\frac{2\lvert S\rvert}{r h^2} + \frac{\omega^2}{2r}\right)(s)\,ds,
```
which cannot meet a smooth origin ($`c_+ > 0`$) past $`t_* + r_*/b`$. For the Theorem 8.1 data ($`t_* = 1.8, r_* = 1, b > 0.20`$, persisting under small non-planar perturbations), **no global smooth $`D > 0`$ solution exists on the interval `[0, 6.8]`**. Conversely, any globally smooth radial future satisfies $`S > -1`$ everywhere, capping inward transfer across a stationary sphere by $`E_{\mathrm{in}} < 4\pi R^2 T`$ while remaining subject to the Package `424` radial annulus-decay obstruction.

### 8.2 Tier II — Verified Integer Interval Enclosures and Independent Numerical Controls (Tables 25–30)

*Preserved preregistration & post-observation refinement record (`packet_500/PLAN.md`, `ADD.md`, `TEST.md`, `REJECTED.md`):* Exploratory `solve_ivp` runs selected the plateau $`[0.20, 0.62]`$ and labels $`[0.36, 0.41]`$ prior to interval certification; `ADD.md` / `FLIP.md` explicitly record that the zero-crossing of `minusA` between $`\tau = 1.5`$ and $`1.8`$ was noticed from the first certified table and investigated as an unpreregistered post-observation addendum. As stressed in `REJECTED.md`, smoothness of the exterior cutoff transitions up to $`t = 1.8`$ is not claimed globally: any global smooth continuation must coincide on the certified causal patch, and an earlier exterior breakdown already excludes a global smooth oscillator.

**Table 25 (Package 500 — Pure-Integer Order-13 Outward Interval Enclosures Across $`\tau \in [0, 1.8]`$ (`cert.ranges`)).**
*Computed in exact integer arithmetic (`900` steps, order `13`, internal denominator $`10^{52}`$, outwardly rounded to $`10^{-10}`$). Certifies strict positivity of `G, D, K, e, U`, ray-foot containment $`(0.57^3, 1.50^3)`$ (`plus3, minus3`), strong return flux $`S \le -1.127933004`$ on $`[1.4, 1.8]`$, and strictly nonzero transverse tilt `omega1` in `[-0.0514833262, -0.0489870945]` at event $`E`$. Audit ceiling (`packet_500/raw/data.json`): `cert_width` $`\le 1.000 \times 10^{-10}`$.*

| Quantity `name` | Certified `lower` | Certified `upper` |
|---|---:|---:|
| `G` | `1.262805663` | `8` |
| `D` | `0.986375215` | `19.8788480926` |
| `K` | `7.5651747515` | `65` |
| `e` | `1.2585999167` | `64.0002580285` |
| `U` | `1.912404791` | `64.0002580285` |
| `plus3` | `0.2877553004` | `1.0157429951` |
| `minus3` | `0.9941744597` | `2.8061062449` |
| `width` | `0` | `1e-10` |
| `inflow` | `-1.6136117442` | `-1.127933004` |
| `omega1` | `-0.0514833262` | `-0.0489870945` |

**Table 26 (Package 500 — Independent DOP853 Numerical Slice Comparison at $`\tau = 0 \dots 1.8`$ (`points`)).**
*All 8 slices agree with the integer interval enclosures within $`3 \times 10^{-9}`$; shows velocity sign reversal between `0.9` and `1.0`, characteristic closure $`c_+ < 0`$ for $`\tau \ge 1.4`$ (`-0.234444` at `1.8`), and sign change of `minusA` between `1.5` (`-0.247755`) and `1.8` (`+0.00539854`). Audit ceiling: `ray_error` $`\le 7.166 \times 10^{-10}`$.*

| $`\tau`$ | `G` | `V` | `S` | $`c_+`$ | `A` | `minusA` | `U` | `plus` | `minus` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `8` | `-8` | `64` | `1` | `0` | `-0.246153846154` | `64` | `1` | `1` |
| `0.6` | `6.75957707364` | `-5.38915502028` | `8.67124581304` | `0.870161258015` | `0.492767069769` | `-0.723606126354` | `4.91156692683` | `0.423386917538` | `0.475043521913` |
| `0.8` | `4.0747169766` | `-1.53225201826` | `1.59850541495` | `0.576557491951` | `0.817056582175` | `-0.991143306055` | `2.22812767608` | `0.313386031488` | `0.416115878138` |
| `0.9` | `3.11612034872` | `-0.398356720504` | `0.3821456318` | `0.419192449314` | `0.907897400832` | `-0.982285646861` | `1.9532314496` | `0.28752360633` | `0.417054927998` |
| `1` | `2.50873783347` | `0.244175501613` | `-0.227752838301` | `0.28477252983` | `0.95859512113` | `-0.891640541622` | `1.93955640363` | `0.272779087063` | `0.427425718913` |
| `1.4` | `1.54664575524` | `1.08626555317` | `-1.12958920608` | `-0.0568204716119` | `0.998384411941` | `-0.357919000771` | `2.86210300338` | `0.260191336547` | `0.499576161825` |
| `1.5` | `1.44759638901` | `1.15470948055` | `-1.25920061149` | `-0.11115411798` | `0.993803180744` | `-0.247754845574` | `3.22070383007` | `0.262153219423` | `0.51996847277` |
| `1.8` | `1.26280744187` | `1.26818757939` | `-1.61249308509` | `-0.234444318036` | `0.972129549875` | `0.0053985394361` | `4.51501870864` | `0.273030130814` | `0.582121716603` |

**Table 27 (Package 500 — Causal Flux-Label Trajectories Across $`r = 1`$ (`paths`)).**
*The three sampled flux labels $`a \in [0.36, 0.41]`$ exit $`r = 1`$ on $`[0.6205, 0.7048]`$, reach peak radius $`[1.1578, 1.3187]`$, and return across $`r = 1`$ on $`[1.4357, 1.7784]`$ while the initial domain of dependence of the entire strip lies strictly inside the initial plateau $`[0.20, 0.62]`$.*

| Label $`a`$ | Exit `out` | Peak radius `peak` | Peak time `at` | Return `back` |
|---:|---:|---:|---:|---:|
| `0.36` | `0.704717515361` | `1.15787482676` | `1.10588237291` | `1.4357954775` |
| `0.385` | `0.65866551436` | `1.23828280084` | `1.18267975992` | `1.60853440343` |
| `0.41` | `0.620564433964` | `1.31869077492` | `1.25947714693` | `1.77831833777` |

**Table 28 (Package 500 — Dual-Quadrature Exit/Return Flux vs. Exact Analytical Potential (`flux`)).**
*Confirms conservation of the returning strip work, approximately `0.474986666667` per steradian (`73/837 ≈ 8.721625%` of total upper-bound initial energy). Audit ceiling: `flux_err` $`\le 3.333 \times 10^{-12}`$.*

| Exit quadrature `out` | Return quadrature `back` | Exact potential `work` |
|---:|---:|---:|
| `0.47498666667` | `0.474986666667` | `0.474986666667` |

**Table 29 (Package 500 — Pointwise Relative-Phase Loss and Parallel-Transport Rotation Sweep at Event $`E`$ (`phases`)).**
*At fixed local mechanics `(h, S)` of event $`E`$, varying relative phase by quarters spans characteristic loss `loss = direct` from `0.741425` (aligned, `quarter = 0`) to `1.233864` (antiparallel, `quarter = +/-2`), with exact mirror antisymmetry in `area` and `rotation`. Audit ceilings: `phase_direct` $`\le 5.552 \times 10^{-16}`$, `phase_same` $`\le 1.333 \times 10^{-15}`$.*

| `quarter` | `dot` | `area` | `rotation` | `loss` | `direct` | `h` | `S` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `-2` | `-0.246219553577` | `-5.56446766025e-17` | `-6.26250974606e-18` | `1.23386431563` | `1.23386431563` | `2.33190291283` | `-1.25920061149` |
| `-1` | `4.27862139529e-17` | `-0.246219553577` | `-0.0277106894691` | `0.987644762056` | `0.987644762056` | `2.33190291283` | `-1.25920061149` |
| `0` | `0.246219553577` | `-9.66696180378e-18` | `-1.08796467528e-18` | `0.74142520848` | `0.74142520848` | `2.33190291283` | `-1.25920061149` |
| `1` | `-1.70692886536e-17` | `0.246219553577` | `0.0277106894691` | `0.987644762056` | `0.987644762056` | `2.33190291283` | `-1.25920061149` |
| `2` | `-0.246219553577` | `9.66696180378e-18` | `1.08796467528e-18` | `1.23386431563` | `1.23386431563` | `2.33190291283` | `-1.25920061149` |

**Table 30 (Package 500 — Isolated Planar Zero-Crossing Event $`V = G`$ on the Mid-Label Trajectory $`a = 0.385`$ (`flip`)).**
*At $`\tau_b = 1.79210220517`$, $`a_- = 0`$, $`D = 1`$, $`c_- = -1`$, $`q = 0.668570565206 > 0`$, and $`k = -0.0392570044866 < 0`$, certifying continuous $`\pm\pi`$ relative-phase flips under small transverse perturbations $`\lambda \to 0^\pm`$ precisely where mechanical phase leverage vanishes as $`O(\lvert\lambda\rvert)`$. Audit ceiling: `flip_loss_id` $`\le 2.221 \times 10^{-16}`$.*

| $`\tau_b`$ | $`r`$ | $`t`$ | `foot` | $`S`$ | $`c_-`$ | `q` | `k` | `loss` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1.79210220517` | `0.934388717227` | `1.67452008063` | `0.25478541401` | `-1.60342294415` | `-1` | `0.668570565206` | `-0.0392570044866` | `0.946277751309` |

---

<a id="p504"></a>
[Source 504](../studies/CXIV.md#p504) · [Contents](#main)

## 4. Package 504: Exact Two-Tangent Sine-Gordon Refocusing, All-Time Orbital Stability, and Finite-Strip Escape

### 4.1 Tier I — Sine-Gordon Reduction, Exact Elliptic Family, Higher-Integral Orbital Stability, and Non-Periodic Escape (`MEET.md`, `FOCUS.md`, `BOUND.md`, `EXIT.md`)

Take $`k > 0`$, $`0 < s < 1`$, $`H = (1 - s^2)^{-1/2}`$, $`K = k/H > s`$, $`\sigma = H x`$, $`L = 2\pi/K`$, and spatially periodic one-cell initial data with constant speed modulus $`s`$ and arbitrary smooth orientation map $`\beta(\sigma + L) = \beta(\sigma) + 2\pi`$:

```math
N(0, x) = e_3, \qquad N_{1,t}(0, x) + i N_{2,t}(0, x) = s e^{i\beta(\sigma)}.
```

All choices of $`\beta`$ share identical initial $`N`$, zero fluxes, zero area form, and constant vacuum-above-silence work density $`H - 1`$.

**Theorem 4.1 (Exact Sine-Gordon Reduction and All-Amplitude Periodic Refocusing Family; `MEET.md`, `FOCUS.md`).**
1. *Exact $`S^2`$ wave-map reduction:* With $`D_\pm = \partial_t \pm \partial_\sigma`$ and $`A_\pm = D_\pm N`$, the harmonic wave-map PDE $`\nabla_- A_+ = \nabla_+ A_- = 0`$, i.e. $`N_{tt} - N_{\sigma\sigma} = -(\lvert N_t\rvert^2 - \lvert N_\sigma\rvert^2)N`$, preserves $`\lvert A_\pm\rvert = s`$, $`N_t\cdot N_\sigma = 0`$, $`\sqrt{D} = H(1 - \lvert N_t\rvert^2) \ge 1/H`$, zero mechanical work flux identically for all time, and constant per-period internal angular momentum $`\int_0^L N \times N_t\,d\sigma`$, solving the exact determinantal $`S^2`$ Euler–Lagrange equation globally and smoothly. The meeting angle $`e^{iq} = (A_+\cdot A_- + i N\cdot(A_+\times A_-))/s^2`$ (continuous from $`q(0) = 0`$) satisfies the exact sine-Gordon equation without singular division:
```math
q_{tt} - q_{\sigma\sigma} = -s^2\sin q, \qquad q(0, \sigma) = 0, \qquad q_t(0, \sigma) = -2\beta'(\sigma).
```
2. *Exact elliptic refocusing family and variance conservation:* For any real $`\delta`$, define $`G(b) = \sqrt{\cosh(2\delta) + \sinh(2\delta)\cos b}`$, $`B = K\int_0^{2\pi} \frac{db}{2\pi G(b)}`$, $`\beta' = B G(\beta)`$ ($`\beta(0) = 0`$), $`g = G(\beta)`$, and $`M = s^2/B^2 - \sinh^2\delta < 1`$. Solving $`u(0) = 0`$, $`\dot{u} = B\sqrt{1 - M\sin^2 u}`$ gives the exact smooth solution
```math
q(t, \sigma) = -4\arg\bigl(\cos(u/2) + i g(\sigma)\sin(u/2)\bigr), \qquad P = \int_0^\pi \frac{du}{B\sqrt{1 - M\sin^2 u}}.
```
At every $`t = n P`$, $`q = -2\pi n`$ and $`N_\sigma = 0`$ simultaneously across the entire cell, restoring all relative orientations with a half-cell shift per pass (absent after $`2P`$) and a cumulative global sphere rotation. Between antipodal extremes $`\sigma = 0, L/2`$, the signed relative half-angle $`a = (\theta_0 - \theta_{L/2})/2`$ (whose modulus is the frame-independent chord half-angle $`\lvert a\rvert = \arcsin(\lvert N(t,0) - N(t, L/2)\rvert/2)`$) satisfies $`a(t+P) = -a(t)`$ with exact preserved peak $`a_* = \max\lvert a\rvert = \arcsin(s/(B\cosh\delta))`$ (trough-to-peak swing $`2 a_*`$, strictly smaller than $`2\arcsin(s/K)`$ for $`\delta \neq 0`$). Crucially, any simultaneous full refocusing $`q = -2\pi`$ preserving single spatial winding conserves both $`\langle q_t^2\rangle`$ and $`\langle q_t\rangle = -2K`$, forbidding variance erasure of angular-speed mismatch.

**Theorem 4.2 (All-Time $`H^2 \times H^1`$ Orbital Stability and Non-Periodic Strip Separation; `BOUND.md`, `EXIT.md`).**
1. *Higher-integral orbital control for arbitrary small perturbations:* Fix $`K > s > 0`$ on one spatial period $`L = 2\pi/K`$ (excluding enlarged periods or transverse $`y, z`$ dependence) with winding one. Write $`p=q_\sigma`$, $`r=q_t`$, $`Q=(sL)^{-1}\int_0^L N\times N_t\,d\sigma`$ and $`P_0=P(0)`$. Let $`\epsilon = \|\beta' - K\|_{H^1(0,L)}`$ be sufficiently small (with no special symmetry required, permitting strictly zero internal angular momentum $`Q = 0`$). Combining the sine-Gordon energy $`\mathcal{E} = \langle(r^2 + p^2)/2 - s^2\cos q\rangle`$ with the exact higher conserved integral $`I = \tfrac{1}{2}\sum_\pm \langle (D_\pm^2 q)^2 - \tfrac{1}{4}(D_\pm q)^4 + s^2\cos q\,(D_\pm q)^2\rangle`$ yields
```math
\mathcal{F} = I + \mathcal{E}^2 - s^4 = \left\langle 4 p_\sigma^2 + 4 r_\sigma^2 - (r^2/2 - s^2\cos q - \mathcal{E})^2 + (\mathcal{E} + 5 s^2\cos q - 3 r^2/2)p^2 - p^4/4\right\rangle,
```
whose quadratic expansion around $`(q + 2\pi n, r + 2K) = (0, 0)`$ is strictly coercive on all modes of $`p`$ and all modes $`\ge 2K`$ of $`w = r + 2K`$, while the missing first harmonic of $`w`$ is controlled by the conserved vector momentum via $`\lvert\langle w e^{i K\sigma}\rangle\rvert \le 2K\lvert Q\rvert + \lvert\langle w\rangle\rvert + C d_n^2`$. Consequently, there exist successive average-crossing times $`t_n`$ ($`\langle q(t_n)\rangle = -2\pi n`$) such that for ALL $`n \ge 0`$ with uniform constants independent of $`n`$,
```math
t_{n+1} - t_n = P_0 + O(\epsilon), \qquad d_n = \|q(t_n) + 2\pi n\|_{H^2} + \|q_t(t_n) + 2K\|_{H^1} \le C\epsilon,
```
where the angle is reset by $`2\pi n`$ at each pass, keeping pass chord peaks at $`\arcsin(s/K) + O(\epsilon)`$ forever (and for $`Q = 0`$, enforcing the persistent lower floor $`d_n \ge c\epsilon`$). On any prescribed finite horizon in open $`\mathbb{R}^3`$, wide slow radial cutoffs $`0\le \chi\le 1`$ of the velocity $`\chi(\mathbf{x}/R)`$ realize the exact interior history with finite initial energy.
2. *Exact non-periodic finite-strip escape:* Removing spatial periodicity on $`\mathbb{R}`$ with a constant initial map and smooth compactly supported initial velocity $`N_t(0, x) = V(x)`$ ($`\lvert V\rvert < 1`$) supported in $`[x_1, x_2]`$, the exact Lagrangian characteristic map $`d\sigma = dx/\sqrt{1 - \lvert V\rvert^2}`$, $`X(t, \sigma) = \tfrac{1}{2}(X_0(\sigma + t) + X_0(\sigma - t))`$ obeys $`(D_\pm X)^2 + \lvert A_\pm\rvert^2 = 1`$ globally with $`X_\sigma \ge \min c > 0`$. Hence for all
```math
2t > \ell_\sigma = x_2 - x_1 + \int_{x_1}^{x_2}\left[(1 - \lvert V\rvert^2)^{-1/2} - 1\right]dx,
```
the two counterpropagating characteristics cease to overlap anywhere, proving that spatial recurrence in Theorem 4.1 relies on periodicity (or a distinct open-space return geometry such as §5) to supply repeated encounters.

### 4.2 Tier II — Numerical Certificates and Tables 12–16

Primary JSON certificate (`packet_504/raw/data.json`, `364` audited rows across `exact, history, local, variants`, `13` mutations rejected) satisfies all nine strict outward-rounded error ceilings: `exact_angle` $`\le 1.269 \times 10^{-10}`$, `exact_arc` $`\le 4.551 \times 10^{-12}`$, `exact_center` $`\le 6.642 \times 10^{-11}`$, `exact_constraint` $`\le 3.182 \times 10^{-11}`$, `pert_refine` $`\le 1.510 \times 10^{-11}`$, `pert_identity` $`\le 7.143 \times 10^{-12}`$, `pert_change` $`\le 6.868 \times 10^{-10}`$, `pert_angle` $`\le 1.328 \times 10^{-10}`$, and `pert_constraint` $`\le 9.323 \times 10^{-11}`$. Note that `EXIT.md` was added as a pure analytic negative-control check after the numerical suite (`TEST.md`), and nodal maxima `qmax, rmax` are discrete grid extrema rather than interval enclosures.

**Table 12 (Package 504 — Exact Elliptic Sine-Gordon Collision Refocusing Family (`exact`)).**

Full vector $`S^2`$ PDE integrations over `4P` compared against the exact elliptic refocusing family ($`k = 2, s = 4/5, H = 5/3, K = 6/5, P_0 = 3.01611249248`$): relative chord half-angle peak $`a_* = \arcsin(s/(B\cosh\delta))`$ drops strictly from `0.729727656227` at $`\delta = 0`$ to `0.710389592261` at $`\delta = \pm 0.3`$, net per-pass rotation `drift` (`-0.377170415941` at `0.3`) and internal angular momentum `Qy` (`-0.117816615285`) flip cleanly under $`\delta \mapsto -\delta`$, and all complex-angle/chord/center/constraint errors stay below `1.269e-10`.

| $`\delta`$ | `n` | `B` | `P` | `peak` | `drift` | `Qy` | `turn` | `angle` | `arc` | `center` | `constraint` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `40` | `1.2` | `3.01611249248` | `0.729727656227` | `0` | `-9.49240686055e-16` | `5.45603443662e-14` | `1.43972706204e-11` | `4.55085968909e-12` | `6.05783182899e-12` | `1.05883080082e-11` |
| `0.15` | `40` | `1.19328460078` | `3.01113587631` | `0.724747331373` | `-0.192747020533` | `-0.0597208836597` | `0.294451274697` | `1.26802229553e-10` | `4.22549371873e-12` | `6.64100365584e-11` | `1.90659710242e-11` |
| `-0.3` | `40` | `1.17354407786` | `2.99702357153` | `0.710389592261` | `0.377170415941` | `0.117816615284` | `0.55735555232` | `4.83718172211e-11` | `3.66784380645e-12` | `1.56495096189e-11` | `3.09974268475e-11` |
| `0.3` | `40` | `1.17354407786` | `2.99702357153` | `0.710389592261` | `-0.377170415941` | `-0.117816615285` | `0.557355552332` | `5.77372089654e-11` | `3.57994189848e-12` | `2.74873830596e-11` | `3.18169934843e-11` |
| `0.3` | `64` | `1.17354407786` | `2.99702357153` | `0.710389592261` | `-0.377170415941` | `-0.117816615285` | `0.55735555233` | `5.044379983e-11` | `3.09180459013e-12` | `2.3148428541e-11` | `2.62703192533e-11` |

**Table 13 (Package 504 — Independent-Clock Negative Control at the Extreme Points of the `delta = 0.3` Profile (`local`)).**

Disabling spatial coupling $`q_{\sigma\sigma}`$ while keeping local sine curvature $`-s^2\sin q`$ gives strongly unequal local turnaround periods (`2.1317715481` vs. `5.47316745481`) and endpoint angles ($`-8.87381285841 < -2\pi < -3.32014850457`$) at the coupled refocusing time $`P = 2.99702357153`$.

| Initial `rate` | Local period `P` | Endpoint `q` at coupled $`P`$ |
|---:|---:|---:|
| `1.58411880958` | `2.1317715481` | `-8.87381285841` |
| `0.869382835655` | `5.47316745481` | `-3.32014850457` |

**Table 14 (Package 504 — Conserved Higher Sine-Gordon Integral and Vector-Angle Agreement for Zero-Momentum Perturbations (`variants`)).**

General non-special orientation perturbations $`\beta = K\sigma + \eta(\sin 2K\sigma + \tfrac{1}{4}\cos 4K\sigma)`$ with vanishing internal angular momentum (`Q < 1e-15`): conserved higher integral `F` scales quadratically (`0.179150911488` at $`\eta = \pm 0.02`$ vs. `0.044789251968` at $`\eta = 0.01`$, ratio `4.000`), identity defect `identity` $`\le 7.143 \times 10^{-12}`$, drift `change` $`\le 6.868 \times 10^{-10}`$, and vector-vs-scalar angle mismatch `angle` $`\le 1.328 \times 10^{-10}`$.

| $`\eta`$ | `n` | `Q` | `F` | `identity` | `change` | `angle` | `constraint` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.02` | `40` | `1.20920056805e-16` | `0.179150911488` | `3.85291798466e-12` | `6.8506647577e-10` | `1.11370935741e-10` | `7.58332285855e-11` |
| `-0.02` | `40` | `6.59778990026e-17` | `0.179150911488` | `6.41220410103e-12` | `6.86793566462e-10` | `1.18629522986e-10` | `7.60167484515e-11` |
| `0.01` | `40` | `5.30269527581e-17` | `0.044789251968` | `5.03952435338e-12` | `3.46148047725e-10` | `1.32790433523e-10` | `9.32293131584e-11` |
| `0.02` | `64` | `2.05281363114e-16` | `0.179150911488` | `7.14273085123e-12` | `6.83303913451e-10` | `1.31420377148e-10` | `8.8711371582e-11` |

**Table 15 (Package 504 — Eight-Pass Orbital Stability for Opposite-Sign Zero-Momentum Perturbations (`eta = ±0.02, n = 40`)).**

Average-crossing times `t`, pass chord maxima `peak` (splitting below and above `0.729727656227`: `0.722231601285` vs. `0.737098982905` on pass `1`), crossing residual `low`, nodal extrema `qmax, rmax`, and $`H^2 \times H^1`$ residual `norm` (remaining strictly bounded and strictly bounded away from zero, `0.334919974466` at pass `8`).

| $`\eta`$ | Pass `j` | `t` | `peak` | `low` | `qmax` | `rmax` | `norm` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.02` | `0` | `0` | `0` | `0` | `0` | `0.123316344242` | `0.242578152355` |
| `0.02` | `1` | `3.01597863452` | `0.722231601285` | `0.00338581271299` | `0.0337127274386` | `0.0644219524791` | `0.323928417122` |
| `0.02` | `2` | `6.03194915798` | `0.728222383549` | `0.00404342855547` | `0.0377500646537` | `0.0568892131598` | `0.329570921003` |
| `0.02` | `3` | `9.04792391127` | `0.735236743576` | `0.00164476309026` | `0.0166390447563` | `0.109698782497` | `0.325403746719` |
| `0.02` | `4` | `12.0639046188` | `0.737902092167` | `0.0022830675668` | `0.0243863500219` | `0.0863455139577` | `0.33786154615` |
| `0.02` | `5` | `15.0798778875` | `0.734289474057` | `0.00412240615734` | `0.037081802801` | `0.0548322661668` | `0.333361781919` |
| `0.02` | `6` | `18.0958491626` | `0.727024380123` | `0.00298834223504` | `0.0301283744565` | `0.0758619679225` | `0.332429169833` |
| `0.02` | `7` | `21.1118289348` | `0.72174944302` | `0.000828410039313` | `0.0104976215157` | `0.111989871968` | `0.324480761478` |
| `0.02` | `8` | `24.1278061703` | `0.722882484093` | `0.00364780957364` | `0.0341256540284` | `0.0764861040148` | `0.334919974466` |
| `-0.02` | `0` | `0` | `0` | `0` | `0` | `0.123316344242` | `0.242578152355` |
| `-0.02` | `1` | `3.01597863452` | `0.737098982905` | `0.00341363982114` | `0.0337127274385` | `0.0644219524792` | `0.323928417122` |
| `-0.02` | `2` | `6.03194915798` | `0.731395743347` | `0.0040281968068` | `0.0377500646538` | `0.0568892131598` | `0.329570921003` |
| `-0.02` | `3` | `9.04792391127` | `0.724228332635` | `0.0016257726283` | `0.0166390447563` | `0.109698782497` | `0.325403746719` |
| `-0.02` | `4` | `12.0639046188` | `0.721357041179` | `0.00225959558892` | `0.024386350022` | `0.0863455139607` | `0.33786154615` |
| `-0.02` | `5` | `15.0798778875` | `0.725232222418` | `0.00411507310057` | `0.0370818028008` | `0.054832266169` | `0.333361781918` |
| `-0.02` | `6` | `18.0958491626` | `0.732563202136` | `0.00301613054256` | `0.0301283744566` | `0.0758619679234` | `0.332429169831` |
| `-0.02` | `7` | `21.1118289348` | `0.73754113578` | `0.000834464098781` | `0.0104976215149` | `0.111989871968` | `0.324480761475` |
| `-0.02` | `8` | `24.1278061703` | `0.736500016271` | `0.0036735186901` | `0.0341256540276` | `0.0764861040199` | `0.334919974469` |

**Table 16 (Package 504 — Eight-Pass Orbital Stability Under Halved Amplitude (`eta = 0.01, n = 40`) and Grid Refinement (`eta = 0.02, n = 64`)).**

Halving $`\eta`$ halves `norm` linearly across all eight passes (`0.167457395545` vs. `0.334919974466` at pass `8`); refining `n = 40 -> 64` at $`\eta = 0.02`$ changes `t, peak, low, norm` by at most `1.510e-11` across all nine slices.

| $`\eta`$ | `n` | Pass `j` | `t` | `peak` | `low` | `qmax` | `rmax` | `norm` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.01` | `40` | `0` | `0` | `0` | `0` | `0` | `0.0616581721211` | `0.121289076178` |
| `0.01` | `40` | `1` | `3.01607902362` | `0.725994708908` | `0.00169669418545` | `0.0168578586988` | `0.0322003363487` | `0.161964454883` |
| `0.01` | `40` | `2` | `6.03215601891` | `0.728955471821` | `0.00201965833633` | `0.0188738103452` | `0.0284419165794` | `0.164776888416` |
| `0.01` | `40` | `3` | `9.0482340738` | `0.732484114274` | `0.00081857747593` | `0.00830246176473` | `0.0548748937281` | `0.162650903627` |
| `0.01` | `40` | `4` | `12.0643136157` | `0.733839283765` | `0.00114025511848` | `0.0122056917766` | `0.0431045895626` | `0.168916096042` |
| `0.01` | `40` | `5` | `15.0803912953` | `0.731998052874` | `0.0020606287322` | `0.0185399557615` | `0.0273569118251` | `0.166679276322` |
| `0.01` | `40` | `6` | `18.096468481` | `0.728353353131` | `0.00149554585976` | `0.0150424073756` | `0.0379990662894` | `0.166269500422` |
| `0.01` | `40` | `7` | `21.1125477917` | `0.725756772902` | `0.000418189131692` | `0.00528037819358` | `0.0559361034466` | `0.162354284872` |
| `0.01` | `40` | `8` | `24.1286264614` | `0.72631733902` | `0.00182884051088` | `0.0170657100557` | `0.0382162375103` | `0.167457395545` |
| `0.02` | `64` | `0` | `0` | `0` | `0` | `0` | `0.124167300342` | `0.242578152355` |
| `0.02` | `64` | `1` | `3.01597863452` | `0.722231601285` | `0.00338581271305` | `0.034020970369` | `0.0646574339507` | `0.323928417122` |
| `0.02` | `64` | `2` | `6.03194915798` | `0.728222383549` | `0.0040434285554` | `0.0376011012332` | `0.0564176870593` | `0.329570921004` |
| `0.02` | `64` | `3` | `9.04792391127` | `0.735236743576` | `0.00164476309017` | `0.0168966445956` | `0.110620133432` | `0.32540374672` |
| `0.02` | `64` | `4` | `12.0639046188` | `0.737902092167` | `0.00228306756729` | `0.0245548787588` | `0.0861325717384` | `0.33786154615` |
| `0.02` | `64` | `5` | `15.0798778875` | `0.734289474057` | `0.00412240615967` | `0.0370818028012` | `0.0559993017737` | `0.333361781918` |
| `0.02` | `64` | `6` | `18.0958491626` | `0.727024380123` | `0.00298834223891` | `0.0305169702188` | `0.0760783452162` | `0.332429169832` |
| `0.02` | `64` | `7` | `21.1118289348` | `0.721749443021` | `0.000828410034076` | `0.0104499984614` | `0.113799132069` | `0.324480761482` |
| `0.02` | `64` | `8` | `24.1278061703` | `0.722882484093` | `0.00364780956306` | `0.0340438918733` | `0.076424242627` | `0.334919974465` |

---

<a id="p562"></a>
[Source 562](../recent.md#p562) · [Contents](#main)

## 562. Can two motions pull inward?

The moving-cut balance isolates a signed inward contribution generated by two internal motions in open space. A restoring equilibrium would additionally need the response to a displacement on either side and the complete outgoing flux.

<a id="p563"></a>
[Source 563](../recent.md#p563) · [Contents](#main)

## 563. What returns after the direct waves leave?

The constructed transverse contraction can return after direct passage. The extent and the stored work fail the joint retention test in the class studied. Keep the observation window fixed while comparing successive episodes.

<a id="p564"></a>
[Source 564](../recent.md#p564) · [Contents](#main)

## 564. Did a distant response visit every layer?

A sign can be detected arbitrarily far away. The mixed response involving each selected layer is nonzero, but paths skipping layers account for most of the distant signal. Detectability cannot determine the route.

<a id="p571"></a>
[Source 571](../recent.md#p571) · [Contents](#main)

## 571. Does the transition site supply the next passage?

A locus can mediate a finite area of target values and have zero contribution as an independent volume source. Trace the contribution of the surrounding solution to the next passage before attributing storage to the transition site.

<a id="p573"></a>
[Source 573](../recent.md#p573) · [Contents](#main)

## 573. Does the second passage erase the first?

The input ratio is updated by a signed curvature of the log amplitude. An earlier term can survive that update. Deciding a third passage requires both terms with their signs in the same frame.

<a id="p576"></a>
[Source 576](../recent.md#p576) · [Contents](#main)

## 576. Where was the next section prepared?

One free release permits a chain from an interior output through a changed surrounding field to a new section. The finite reconstruction theorem uses the equatorial map on a rotating exterior. The same proof does not produce persistent rank-two motion.

<a id="p584"></a>
[Source 584](../recent.md#p584) · [Contents](#main)

## 584. Does each turn reduce its error?

For either sign the error shrinks strongly on the first return and grows on two later returns. This contradicts monotone correction in this test. It leaves bounded motion possible.

<a id="p585"></a>
[Source 585](../recent.md#p585) · [Contents](#main)

## 585. How is the reference selected?

In the specified spectral band an isolated decaying line selects a parameter from the initial data. Any limiting nearby cycle in the stated class must have that value. Existence of a limit is separate.

<a id="p586"></a>
[Source 586](../recent.md#p586) · [Contents](#main)

## 586. Can successive peaks validate that selection?

Among 23 successive comparisons for each sign, 11 absolute errors grow and 12 shrink. Maxima over three blocks of eight decrease. Finite resolution favours the new interval over the original interval. No extrapolation to infinite time is used.

<a id="p587"></a>
[Source 587](../recent.md#p587) · [Contents](#main)

## 587. What can be bounded for all turns?

For the symmetric decaying line with the selected root, the nonnegative defect controls the angle uniformly and bounds the rate of an internal clock. With both strict margins positive the central slope alternates indefinitely. No statement past transverse contact in a finite three-dimensional realization follows.

<a id="p588"></a>
[Source 588](../recent.md#p588) · [Contents](#main)

## 588. Can a small residual recur?

A second oscillation can recur. The two nonnegative residuals in G and the second reduced integral show why a small defect in G alone is insufficient. The second exact example requires a different global preparation.

<a id="p589"></a>
[Source 589](../recent.md#p589) · [Contents](#main)

## 589. What fixes the sign of transverse transfer?

The corrected derivative of the angular action is positive. The symplectic projection consequently decreases at order squared transverse wave number on a fixed whole number of turns. The zero wave number time shift is neutral.

<a id="p590"></a>
[Source 590](../recent.md#p590) · [Contents](#main)

## 590. Where does the missing projection go?

A two-component linear calculation checks the coefficient at small wave number. At a larger wave number the projection almost vanishes while a large component outside the two distinguished directions remains.

<a id="p601"></a>
[Source 601](../recent.md#p601) · [Contents](#main)

## 601. What remains outside a returning ball?

For each finite number of visits one can arrange a single zero-momentum history with separated arrivals, nearly empty intervening intervals and exact repetition of the specified ball integrals, followed by dispersal. Equality at sample times cannot exclude replenishment. Measure incoming flux and incoming exterior data before claiming persistence.

<a id="p602"></a>
[Source 602](../recent.md#p602) · [Contents](#main)

## 602. A signed radial balance

In a smooth spherical history the vector momentum cancels between opposite rays. Integrate the radial momentum equation without the area weight instead. When the central and exterior states match the reference, the boundary term cancels and the remaining derivative is strictly negative wherever the radial profile varies. This rules out exact full returns of a nonuniform shell in that class.

<a id="p603"></a>
[Source 603](../recent.md#p603) · [Contents](#main)

## 603. A moving central state

Changing the central boundary term allows the radial integral to repeat. Prepare a large central ball whose map and momentum repeat before the transition arrives. Vary the transition width to match the radial integral at three times. The orientation error in the transition adds with the same leading sign on successive turns. Small absolute error as the radius grows costs an unbounded total budget.

<a id="p614"></a>
[Source 614](../recent.md#p614) · [Contents](#main)

## 614. Exchange inside a moving window

For the open line with bounded through times in both directions, persistent mean work requires conversion with opposite signs. The signed test uses a bounded separation and the same path. It does not label permanent constituents.

<a id="p615"></a>
[Source 615](../recent.md#p615) · [Contents](#main)

## 615. Deformation cost and growth

Oscillations can disappear from the limiting map and retain a cost under compression. Matching mean stress and deformation cost leaves distinct growth for prescribed errors.

<a id="p616"></a>
[Source 616](../recent.md#p616) · [Contents](#main)

## 616. What a delay can measure

An exact repeating centre transmits an asymptotic delay that resolves intrinsic frequencies in this family. Distinguish the phase information accessible during overlap from information lost at separation.

<a id="p697"></a>
[Source 697](../recent.md#p697) · [Contents](#main)

## 697. Can an internal phase survive unchanged total readings?

A relative phase survives the restoration of two frequencies, magnitudes and integrated stores. Use a later calibrated probe to read the phase in its quadratic measure and compare inputs with the same longitudinal readings.

The reading is perturbative. A full volume calculation is absent.

The table groups are `cone`, `frame`, `ray`, `record`. Run `python3 -IB -O repeat.py 697` from the survival directory. This checks the recorded calculation within the stated tolerances.

<a id="p699"></a>
[Source 699](../recent.md#p699) · [Contents](#main)

## 699. When does a recurring pattern lose its internal clock?

For phase `Ωt + Kx` the sign of `Ω² − K²` distinguishes three longitudinal regimes. For positive sign transform to a spatially uniform rotation. At zero sign the exhibited profile drops to a curve. For negative sign a visible repeat can travel outside the characteristic interval while a nontrivial interior relative repeat is excluded.

A repeating value at a fixed coordinate need not travel with a localized perturbation.

The table groups are `edge`, `rows`. Run `python3 -IB -O repeat.py 699` from the survival directory. This checks the recorded calculation within the stated tolerances.

<a id="p700"></a>
[Source 700](../recent.md#p700) · [Contents](#main)

## 700. Can the first arc change the response of the next one?

Two finite inputs can amplify a small directional change into a finite rotation of a later arc. Hold the lengths and arrival times fixed and vary the relative directions. Each separate strip has unit square root of the determinant. The overlap depends on both directions.

The finite amplification requires its prepared overlap and has a time cost.

The table groups are `grid`, `thresholds`. Run `python3 -IB -O repeat.py 700` from the survival directory. This checks the recorded calculation within the stated tolerances.

<a id="p703"></a>
[Source 703](../recent.md#p703) · [Contents](#main)

## 703. Can a fixed region turn with exactly zero work travel?

With vanishing work travel and no input in every direction the map in the bounded region is constant. Use vanishing of the nonnegative integrated current magnitude over an open time interval. Cancellation of vector components in the total impulse is insufficient.

Exact vanishing cannot be inferred from small measured drift.

The table groups are `jets`, `rows`. Run `python3 -IB -O repeat.py 703` from the survival directory. This checks the recorded calculation within the stated tolerances.

<a id="p705"></a>
[Source 705](../recent.md#p705) · [Contents](#main)

## 705. Can an outgoing field turn an initially quiet centre again?

After direct waves leave, a prepared outgoing solution can return a complete projected turn to the centre. Compare the two endpoint values of the map and separately track the tangent-plane projection along the path. Fix the resolution before counting late events.

The construction concerns small smooth data on a quiet exterior. Fixed distinguishability limits the observation time.

The table groups are `realized`, `refined`, `targets`. Run `python3 -IB -O repeat.py 705` from the survival directory. This checks the recorded calculation within the stated tolerances.

<a id="p706"></a>
[Source 706](../recent.md#p706) · [Contents](#main)

## 706. How long is a local turn visible on a rotating exterior?

A nonzero conserved transverse integral Q forces decaying returns for small smooth data on the rotating branch. Set `b = √(1 − a²)` and `m = a/b`. The radius in the plane of height and scaled conjugate momentum is asymptotic to `K t^(−3/2)` with `K = √m norm(Q)/(2πb)^(3/2)`. Equating it to resolution ρ gives a visible horizon asymptotic to `(K/ρ)^(2/3)`. At zero Q the bound improves to order `t^(−5/2)`.

A turn approaching the background period at vanishing amplitude is insufficient evidence of retention.

The table groups are 2 rows. Run `python3 -IB -O repeat.py 706` from the survival directory. This checks the recorded calculation within the stated tolerances.

<a id="p708"></a>
[Source 708](../recent.md#p708) · [Contents](#main)

## 708. When do mechanical histories fix a linear height response?

Compact smooth changes of one great circle on a quiet exterior have a uniqueness property that extended layers can lose. Compare the full histories of the work density and three currents. Keep the compact-support hypothesis when inferring the linear height equation.

Equal integrated readings alone are weaker. Extended preparations admit ambiguity.

The table groups are `cycles`, `jets`, `pulse`. Run `python3 -IB -O repeat.py 708` from the survival directory. This checks the recorded calculation within the stated tolerances.

<a id="p710"></a>
[Source 710](../recent.md#p710) · [Contents](#main)

## 710. Can a finite encounter sustain unlimited resolved turning?

A finite encounter can complete one switch and carry its difference away. Keep the work, spatial resolution and equatorial organization fixed when applying the accumulated angle and coverage bounds.

Changing the resolution or continually supplying new inputs changes the bound.

The table groups are `algebra`, `histories`, `strips`. Run `python3 -IB -O repeat.py 710` from the survival directory. This checks the recorded calculation within the stated tolerances.

<a id="p711"></a>
[Source 711](../recent.md#p711) · [Contents](#main)

## 711. Do two internal clocks record the same accumulated angle?

For a small compact perturbation of a rotating exterior, relative longitude can remain bounded while a scaled height pair keeps turning. Compare the lifted longitude with the angle of the height and its conjugate variable. Track the radius as well as the turn count.

The two angles are distinct observables. Turn count alone does not fix a unit of action.

The table groups are `algebra`, `local`, `rays`, `signs`. Run `python3 -IB -O repeat.py 711` from the survival directory. This checks the recorded calculation within the stated tolerances.

<a id="p712"></a>
[Source 712](../recent.md#p712) · [Contents](#main)

## 712. Can the centre repeat while a longitudinal channel remains open?

A return of the leading core coordinates is compatible with a forced exterior wave. Resolve the even perturbation of the exact repeat. With shape k and `ω² = 1 − k²` the leading coupling `4ω²/k` is nonzero. For scaled frequency above unity an open channel obstructs a normalized finite-norm continuation converging to the clock shift.

The exclusion applies to the specified weighted limit of this family. It is not a general exclusion of moving rings.

The table groups are `a`, `rows`. Run `python3 -IB -O repeat.py 712` from the survival directory. This checks the recorded calculation within the stated tolerances.

<a id="p713"></a>
[Source 713](../recent.md#p713) · [Contents](#main)

## 713. Can closing the first outgoing channel protect a local clock?

The second harmonic gives a nonzero outgoing projection across the interior of the periodic family. Take an exact longitudinal repeat with shape 0 < k < 1 and frequency squared 1 − k². If a family of localized variations continued its clock shift as the transverse wavenumber tended to zero, pairing with every open channel would give zero. In the longitudinal equation test harmonic two. Its pairing contains a strictly positive integral with a fixed sign from the rotation current. Reducing the first frequency below the threshold of study 712 cannot cancel that term. Finite tests of the integral check the coefficient and its dependence on the end limits.

This excludes continuations with the stated weighted convergence, finite spatial norm and unit-modulus period multiplier. It does not exclude other oscillations or decide the fate of a compact ring.

The table groups are `a`, `exact`, `residues`, `rows`. Run `python3 -IB -O repeat.py 713` from the survival directory. This checks the recorded calculation within the stated tolerances.

<a id="p715"></a>
[Source 715](../recent.md#p715) · [Contents](#main)

## 715. How much mechanical history fixes the hidden shape?

Under a rank and curvature condition, two time derivatives of momentum in addition to energy and momentum determine the state up to one target isometry. On a connected region of one slice assume spatial rank one and rank two after including time. Use the nonzero momentum direction or an independently known common normal to identify the leaves. On each leaf require nonzero mean curvature somewhere. A compact boundaryless leaf meets this last condition. The first time derivative of momentum gives a stress divergence. The second detects a difference in how internal directions turn. In the constructed pairs even the complete initial stress and the listed integrated budgets agree, yet the second derivatives separate. This supplies a test of the information missing from a single mechanical snapshot.

Reconstruction in this class uses spatially resolved derivatives and regularity. Neither a global integral nor a reading at the centre provides those data.

The table groups are `R`, `a`, `c`, `ms`, `ps`, `rows`. Run `python3 -IB -O repeat.py 715` from the survival directory. This checks the recorded calculation within the stated tolerances.

<a id="p716"></a>
[Source 716](../recent.md#p716) · [Contents](#main)

## 716. Can one variation recover an outgoing curve after separation?

In a protected region the response over a full set of ordered pairs supplies a Gram matrix for the transported tangent vectors. Write a travelling solution as N = C(u), u = t − x. Equal squared tangent speeds give equal mechanical readings. A transverse linear variation with constant probe amplitude on the support transports a derivative along C. Resolve tangents in a parallel orthonormal frame. Their measured kernel is U(u) dot U(v). Symmetry completes the sampled triangle. At most two independent vectors determine coordinates for every remaining tangent up to one common orthogonal transformation. Integrate the frame equations C′ = U₁E₁ + U₂E₂ and Eᵢ′ = −UᵢC from an orthonormal triple to recover the curve up to one target isometry.

This requires the full continuum response on the stated support and its linear variation. A single number, the curvature magnitude alone or a few samples cannot guarantee the reconstruction.

The table groups are `bound`, `cost`, `rho`, `rows`. Run `python3 -IB -O repeat.py 716` from the survival directory. This checks the recorded calculation within the stated tolerances.
