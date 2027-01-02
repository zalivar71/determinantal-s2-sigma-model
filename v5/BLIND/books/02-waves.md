# S2D-02 · Waves, fronts and packets · extended reading

### Reading through 1105 · What survives a common front?

The outgoing signal depends on the earlier configuration. A clipped observation window cannot determine the origin of its work (1105).

Equal incoming paths can have zero first response and leave a nonzero response after meeting. Removing the endpoint contribution still leaves a leading term for the circular family.

The two transverse displacements in the smooth launch have distinct reflection characters. Symmetry fixes sign changes without requiring nonzero amplitudes.

Studies 947–949 test outgoing signals and the limits of matching one-point data. Equal local statistics need not give the same transmitted probe.

For successive linear transfers A and B the difference between the two orders on a probe u is (BA−AB)u. A readout can annihilate this vector even when the maps fail to commute.

For two disjoint inputs A and B on one exterior evaluate ΔY = Y(A,B) − Y(A,0) − Y(0,B) + Y(0,0). At leading order a small time displacement δ of a passing signal produces −δY′. Its integral over a complete front vanishes if the endpoint values agree. Its first time moment can remain nonzero by integration by parts. A peak in a restricted time window therefore needs a delayed single-input control.

In the weak rotating construction with two transverse inputs, a generated common phase contributes to the slower output even without a supplied initial phase perturbation. An output that spreads can change its centre velocity. This is insufficient to identify a localized receiver. Check residence in balls of fixed size separately. The number of measured amplitudes need not equal the dimension of a propagating sector. Change the direction of observation and test the rank again.

An arrival delay can change an instantaneous difference. Test a symmetry-forbidden component separately from the travel time. [Joint-origin test](../origin.md)

**[Transfer test](../transfer/README.md)** · Identical angular rates along one measured direction do not settle the limit of vanishing wave number.

**Environment supplement.** For two tangent modes measured at the same positive k, k times the square root of the squared frequency ratio minus one gives the magnitude of the axial density. The sign needs a separate orientation measurement. A common time conversion cancels. [Derivation and scope](../variation/README.md).

The elementary exact front makes a useful control. It lets us calculate transport without scattering, demonstrate how cancellation can conceal structure and determine precisely what must change before a confined wave could be inferred.

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. [Short edition](../02-waves.md) · [All volumes](README.md) · [Notation](../base/CORE.md)

Start at [the common calculation](#input). Read the prerequisites in order or go to [the main argument](#main). The [selected studies](#details) keep their own notation, hypotheses and level of evidence. A study may compare actions. Its stronger premises apply only inside that comparison.

- [2.1 · Can a front propagate without a distinguished curve?](#s2.1)
- [2.2 · Can a handed pattern have zero total integral?](#s2.2)
- [2.3 · Which wave already has a support?](#s2.3)
- [2.4 · Can an outgoing front replenish the interior?](#s2.4)
- [2.5 · When does one scalar describe a whole group?](#s2.5)
- [2.6 · What survives a change of scale and duration?](#s2.6)

[261](#p261) · [278](#p278) · [211](#p211) · [342](#p342) · [376](#p376) · [443](#p443) · [550](#p550) · [578](#p578) · [607](#p607) · [609](#p609)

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

### E. A lower bound and a second equality test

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

## Reading order including prerequisites

- [0.1 · What is given?](#s0.1)
- [0.2 · How can one restart a solution?](#s0.2)
- [2.1 · Can a front propagate without a distinguished curve?](#s2.1)
- [2.2 · Can a handed pattern have zero total integral?](#s2.2)
- [2.3 · Which wave already has a support?](#s2.3)
- [2.4 · Can an outgoing front replenish the interior?](#s2.4)
- [0.6 · Which work pays for a return?](#s0.6)
- [1.1 · Which uniform states solve the equation?](#s1.1)
- [1.5 · Which time does a background select?](#s1.5)
- [2.5 · When does one scalar describe a whole group?](#s2.5)
- [0.3 · Which features can be read from a map?](#s0.3)
- [1.2 · What does a change of frame preserve?](#s1.2)
- [1.3 · Do equal means imply equal response?](#s1.3)
- [0.4 · When does a pattern persist?](#s0.4)
- [1.4 · What is finite after subtraction?](#s1.4)
- [1.6 · Which field has its own initial data?](#s1.6)
- [2.6 · What survives a change of scale and duration?](#s2.6)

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

Further arguments with their own hypotheses · [261](#p261)

<a id="s2.2"></a>
## 2.2 · Can a handed pattern have zero total integral?

**Construction** · translation invariance in two directions and work per area · dependence on the specified null coordinate.

Previous steps [2.1](#s2.1). Common results B, C.

Consider a pulse $`U=(\sin f,0,\cos f)`$, with $`f`$ increasing smoothly from zero to $`2\pi`$ and flat at both ends. Its integrated vector charge per area is $`2\pi e_2`$. Concatenate three disjoint copies rotated about $`e_3`$ by $`0,2\pi/3,4\pi/3`$. They join at the same constant value with all derivatives matching. Since the three rotated $`e_2`$ vectors sum to zero, the integrated charge vanishes. The work is three times the work of one pulse. Reversing the order keeps the scalar work trace for equally spaced identical pulses and changes the ordered list of vector readings.

The construction cancels an integral over the pulse. It does not cancel the instantaneous section current. The stronger section-neutral construction and the distinction between homotopy of data and time evolution in 278 require a transverse map. The two tests must be reported separately.

**Boundary.** Integrated cancellation is weaker than section neutrality.

Further arguments with their own hypotheses · [278](#p278)

<a id="s2.3"></a>
## 2.3 · Which wave already has a support?

**Construction** · open transverse plane and prescribed support, with axial period where stated · dependence on the specified null coordinate.

Previous steps [2.1](#s2.1). Common results B, C, E.

A second exact family helps identify what a support contributes. Write $`N=R_3(\psi(t-z))m(x,y)`$ with $`m`$ a smooth conformal harmonic map of positive orientation. In the tangent frame $`\sum_{i=x,y}G_iG_i^T=jI`$, where $`j=|m_x|^2`$. The null derivatives cancel in $`M`$, so $`M=(1+j)I`$ and $`\Lambda=I`$. The equation reduces to the transverse harmonic map equation at each $`u`$. Put $`I_m=\int(1-m_3^2)\,dxdy`$. For a compactly supported $`\psi'`$ the added work is $`I_m\int(\psi')^2du`$ and the axial charge is $`I_m\int\psi'\,du`$, provided $`I_m`$ is finite.

The unperturbed section itself costs $`4\pi d`$ per unit length at degree $`d`$. Neither finiteness of this difference nor the pulse speed pays for an infinite column. Study 211 instead fixes a periodic support and a relation between two small parameters. Its expansion cannot be interchanged with this open-plane construction.

**Boundary.** The prescribed support is part of the input.

Further arguments with their own hypotheses · [211](#p211) · [342](#p342)

<a id="s2.4"></a>
## 2.4 · Can an outgoing front replenish the interior?

**Counterexample** · great-circle restriction · translation invariance in two directions and work per area.

Previous steps [2.1](#s2.1). Common results B.

Take two pulses on the same null coordinate with disjoint supports. Their support intervals translate together and the gap between them never closes. They cannot produce an incoming front by this mechanism. For a counterpropagating control on a great circle choose $`\phi=F(t-z)+G(t+z)`$. Then $`D=1-4F'G'`$. On overlap the nonlinear residual after multiplication by $`D^{3/2}`$ is $`4[(F')^2G''+(G')^2F'']`$. Even admissible overlapping data generally do not evolve as a linear superposition.

To claim inward replenishment integrate the signed flux through a specified surface. Distinguish an inward crossing generated after emission from an incoming branch already present in the data. A radial outgoing shell (376) and a periodic multiplet (550) have different geometries and different contact mechanisms.

**Boundary.** A nonlinear residual does not predict an outgoing component.

Further arguments with their own hypotheses · [376](#p376) · [443](#p443) · [550](#p550)

<a id="s0.6"></a>
## 0.6 · Which work pays for a return?

Prior steps · [0.2](#s0.2)

Write $`c=\sqrt{1-a^2}`$ with $`0<a<1`$, $`G=d_x N`$, $`K=e_3\times N`$ and $`H^2=\det(I+GG^t)+|\Pi|^2+|G^t\Pi|^2`$ using two tangent coordinates. Then $`w=H-aK\cdot\Pi-c`$. Drop the nonnegative spatial terms and minimize over tangent momentum. The minimizer of the remaining expression is $`\Pi=aK/\sqrt{1-a^2|K|^2}`$. Consequently
```math
w\ge\sqrt{c^2+a^2 N_3^2}-c\ge(1-c)N_3^2 .
```
The second inequality is the chord bound for a concave function of $`N_3^2`$. A region B with root mean square height A needs $`W_B\ge(1-c)|B|A^2`$. At rate 0.6 and A=0.8 this requires 0.128 per unit volume. For a moving boundary add the transported density times its normal speed to the negative outward work flux. Use the flux of H minus a times the axial flux. As $`a\to0`$ this particular estimate loses its content.

**Limit.** A central peak cannot substitute for an integral over the original region.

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

<a id="s1.5"></a>
## 1.5 · Which time does a background select?

Prior steps · [0.6](#s0.6) · [1.1](#s1.1)

An imposed equatorial exterior has a signed rate a in radians per unit time. In turns use $`a/(2\pi)`$ and conjugate density $`2\pi q`$. Their product and the available work agree. Write $`c=\sqrt{1-a^2}`$, the quantity denoted by $`s`$ in §1.1. The two linear branches satisfy $`\omega^2=c^2|k|^2`$ and $`\omega^2=a^2+c^2|k|^2`$. Thus $`c/|a|`$ compares terms in the second dispersion relation. It diverges on approaching rest and cannot serve as a fixed calibration across exteriors. In particular a peak in a rotating experiment and a crossing of a spatially twisted initial state do not by themselves define successive stages of one history. Test the latter by evolving one common initial state and monitoring all spatial components of the phase gradient. An axial component alone can fall while a transverse component grows.

**Limit.** No common exterior or clock is selected by these examples.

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

Further arguments with their own hypotheses · [578](#p578)

<a id="s0.3"></a>
## 0.3 · Which features can be read from a map?

**Identity** · specified regular locus and rank.

Previous steps [0.1](#s0.1). Common results A.

The differential into the tangent plane has at most two independent columns after transposition. At rank two the implicit function theorem leaves one spatial parameter in dimension three. At constant rank one a regular value *within the image curve* can instead have a two-dimensional level. At a critical point neither count follows. For example $`N=(\cos at,\sin at,0)`$ has spatial rank zero although its values over a cycle span a plane. A non-equatorial small circle $`U(t-z)`$ has spatial rank one where $`U'\ne0`$ and its values can span all three ambient directions. Thus the span of many values and the differential rank at one point are different measurements. See [nine records](../records.md).

**Boundary.** The dimension of a critical level is undecided by rank alone.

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

<a id="s1.6"></a>
## 1.6 · Which field has its own initial data?

Prior steps · [0.3](#s0.3) · [1.3](#s1.3) · [1.4](#s1.4)

Start with a smooth map N and tangent momentum Π. On the regular branch the inverse gives the velocity. The induced metric and the oriented area $`F_{\mu\nu}=N\cdot(N_\mu\times N_\nu)`$ can then be read without prescribing another initial value. In a tangent frame write $`dN=e_1 u+e_2 v`$ with the orientation chosen consistently. Thus $`F=u\wedge v`$, $`F\wedge F=0`$ and $`dF=0`$ by pullback. With temporal components U and cyclic spatial components B this gives $`U\cdot B=0`$.

Averages of products need not be products of averages. For example, averaging the simple forms $`dt\wedge dx`$ and $`dy\wedge dz`$ gives a form whose square is nonzero. This is an algebraic example. Realization by a smooth map in a fixed window and the compactness result for a limiting spacetime measurement are separate assertions in 608.

Keep the centre convention fixed. For W=E−aQ the unnormalized first moment is $`M_W=M_E-aM_Q`$. When the denominators are nonzero, $`X_W-X_E=a(QX_E-M_Q)/W`$. Redistribution of the axial density can move the two readings in opposite directions. A single projected centre cannot define the motion of the entire map.

**Limit.** Coarse data can lose local constraints. A family of six independent readings does not establish six independent local variables.

<a id="s2.6"></a>
## 2.6 · What survives a change of scale and duration?

Prior steps · [1.6](#s1.6) · [1.5](#s1.5) · [2.5](#s2.5)

Keep a fixed rotating exterior, 0<a<1. Use a smooth spatial average with fixed test shape dilated by R. Distinguish the perturbation of the temporal row of $`\sqrt D\,g^{-1}`$ from the oriented area $`F_{0i}`$. For the two leading one-time thresholds in 609 the respective orders are $`R^{-3/2}`$ and $`R^{-5/2}`$. At bounded work the leading area contribution reverses sign after a half-turn. The row can change very little. Requiring both original signed thresholds throughout a fixed interval of at least a half-turn raises the minimum work to order $`R^{1/2}`$. Requiring only a persistent sign allows an area signal of order $`R^{-3}`$ at bounded work. Scaling orders alone do not supply exact ratios at finite R.

Now change the preparation. In 607 the wave amplitude scales as the inverse width and the observation time as its square. An internal contrast and its current almost repeat. To test size one must instead integrate $`|x-X_W|^2 w/W`$ over all space, including outgoing work. That quantity grows on the stated slow interval. The two examples show why the aperture, observation time and choice of component must travel with the exponent.

**Limit.** The orders are conditional on the specified probes and families. They are not point-source force exponents.

Further arguments with their own hypotheses · [607](#p607) · [609](#p609)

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

<a id="p278"></a>
[Source 278](../studies/LXXV.md#p278) · [Contents](#main)

## 2. Chiral Section-Neutral Colour Waves, $`\mathbb{Z}/6\mathbb{Z}`$ Triple-Copy Homotopy, and Saturation Freezing (Package 278)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Excess-Energy Freezing Identity, Global $`L^1`$ Drift Bound, Minimal Degree-3 Chiral Bundle, and Gapless Horizontal $`SU(2)`$ Closure):**
*Let $`Y = X \times S^1`$ where $`X = \mathbb{C}/(\mathbb{Z} + i\mathbb{Z})`$ is the unit square flat torus and $`S^1`$ has longitudinal period $`L_{\mathrm{z}} > 0`$, and let $`\alpha \ge 0`$, $`\beta = \alpha/(1 + 2\alpha)`$, $`l_\alpha = 1 - 2\beta`$. For any smooth unit-sphere solution $`N : \mathbb{R} \times Y \to S^2`$ with $`D > 0`$, transverse degree $`d = \int_X j\,dx\,dy/(4\pi) > 0`$, and zero mixed degrees $`\int_{S^1 \times S^1} F_{xz} = \int_{S^1 \times S^1} F_{yz} = 0`$, define $`G_{\mathrm{sp}} = I_2 + V V^{\mathsf{T}}`$, $`A_{\mathrm{sp}} = \mathrm{adj}(G_{\mathrm{sp}})`$, $`u = N_t`$, $`v = -N_z`$, $`r_D = \sqrt{D} = \sqrt{\det G_{\mathrm{sp}} - u^{\mathsf{T}} A_{\mathrm{sp}} u}`$, $`s_\perp = \sqrt{\det G_{\mathrm{sp}} - v^{\mathsf{T}} A_{\mathrm{sp}} v} = \sqrt{1 + \lvert N_x\rvert^2 + \lvert N_y\rvert^2 + j^2}`$, and global excess $`\Delta_{\mathrm{sat}} = E - P_z - 4\pi d L_{\mathrm{z}}`$. Then:*

1. *(Exact saturation identity and $`\alpha = 0`$ traveling-wave freezing.) Pointwise on $`Y`$, using $`2 u^{\mathsf{T}} A_{\mathrm{sp}} (u - v) = (u - v)^{\mathsf{T}} A_{\mathrm{sp}} (u - v) + s_\perp^2 - r_D^2`$,*

```math
e - S_z - j = (s_\perp - 1 - j) + \beta (s_\perp - 1)^2 + \frac{l_\alpha}{2 r_D}\Bigl[(u - v)^{\mathsf{T}} A_{\mathrm{sp}} (u - v) + (r_D - s_\perp)^2\Bigr] + \beta (u - v)^{\mathsf{T}} A_{\mathrm{sp}} (u - v) \ge 0,
```

   *where $`s_\perp \ge 1 + \lvert j\rvert`$ (vanishing iff $`N_y = N \times N_x`$) and both eigenvalues of $`A_{\mathrm{sp}}`$ are $`\ge 1`$. Integrating over $`Y`$ gives $`\Delta_{\mathrm{sat}} \ge \beta (4\pi d)^2 L_{\mathrm{z}}`$, which cannot vanish for $`\beta > 0, d > 0`$. At $`\alpha = 0`$, $`\Delta_{\mathrm{sat}} = 0`$ holds if and only if $`N_t = -N_z`$ and $`N_y = N \times N_x`$ everywhere on $`Y`$; by conservation of $`E, P_z, d`$, every smooth evolution starting at $`\Delta_{\mathrm{sat}} = 0`$ stays frozen in the moving frame $`\xi = z - t`$. Conversely, every smooth loop of holomorphic maps $`N = m(x, y, z - t)`$ is an exact smooth solution of the full $`\alpha = 0`$ PDE with $`D = (1 + j)^2`$, $`M = I_2`$, $`e = j + \lvert m'\rvert^2`$, $`S_z = \lvert m'\rvert^2`$, $`T_{xx} = T_{yy} = T_{xy} = 0`$, $`T_{zz} = \lvert m'\rvert^2 - j`$, and $`\mathbf{q} = \mathbf{j}_z = -m \times m'`$.*
2. *(Global $`L^1`$ shape-drift bound and fixed $`\Pi`$ positive $`\alpha`$ increment.) For every $`\alpha \ge 0`$ and every smooth history on $`Y`$, $`e \ge l_\alpha r_D - 1`$ and Cauchy–Schwarz yield*

```math
\|N(t, x, y, z + t) - N(0, x, y, z)\|_{L^1(Y)} \le \frac{\lvert t\rvert\,\sqrt{2\Delta_{\mathrm{sat}}(E + L_{\mathrm{z}})}}{l_\alpha}.
```

   *Hence reaching any target configuration at minimum isometry-reduced $`L^1`$-distance $`h > 0`$ requires time at least $`h l_\alpha / \sqrt{2\Delta_{\mathrm{sat}}(E + L_{\mathrm{z}})}`$. Moreover, keeping the exact root-wave canonical momentum $`\Pi`$ on the same initial map $`N`$ at $`\alpha > 0`$ preserves $`P, Q`$ identically, uniquely determines $`u`$ by monotonicity of $`r_D^2 + (\Pi^{\mathsf{T}} A_{\mathrm{sp}}^{-1} \Pi) r_D^2/(l_\alpha + 2\beta r_D)^2 = \det G_{\mathrm{sp}}`$, and satisfies*

```math
0 \le e_\alpha(\Pi) - e_0(\Pi) \le \beta \max\bigl\{1, (\sqrt{\det G_{\mathrm{sp}}} - 1)^2\bigr\},
```

   *so $`\Delta_{\mathrm{sat}} = O(\beta)`$ for a fixed smooth wave and the $`L^1`$ drift vanishes over times $`o(\beta^{-1/2})`$ **conditionally** on smooth existence over that interval (without claiming derivative control, protection of thin preimages, or uniformity along concentrating families; sectionwise neutrality is proved initially while global $`\mathbf{Q} = 0`$ is conserved).*
3. *(Relative $`SU(2)`$ chiral invariant, minimality of $`d = 3`$ in the saturated class, horizontal lift, and gapless cost.) Comparing $`N`$ to any $`z`$-independent degree $`d`$ reference map $`M_{\mathrm{ref}}`$ via normalized local spinor lifts $`\psi, \chi`$ ($`B(\psi) = [\psi, (-\bar\psi_2, \bar\psi_1)^{\mathsf{T}}]`$) defines a global $`U = B(\psi) B(\chi)^* : Y \to SU(2)`$ and homotopy invariant $`\nu_{\mathrm{ch}} = \deg(U) \bmod 2d`$ (stabilizer phase shifts add multiples of $`2d`$). Global target rotations and orientation-preserving torus isometries preserving the $`z`$-axis leave $`\nu_{\mathrm{ch}}`$ invariant; spatial reflection multiplies $`\nu_{\mathrm{ch}}`$ by $`-1`$, so joint $`(z, t)`$ reflection flips $`\nu_{\mathrm{ch}} \mapsto -\nu_{\mathrm{ch}}`$ at identical $`E, P_z, \mathbf{Q} = 0`$, whereas reversing $`\Pi \to -\Pi`$ at fixed $`N`$ reverses $`P_z`$ and the temporal cross-section readout $`-\nu_{\mathrm{ch}}`$ while preserving spatial $`\nu_{\mathrm{ch}}`$. In the saturated holomorphic class with zero mixed degrees, $`d = 1`$ is impossible on a torus and $`d = 2`$ reduces via the sheet-exchange involution $`w_{\mathrm{c}} \mapsto c - w_{\mathrm{c}}`$ and polar retraction to pure target rotations yielding only $`\nu_{\mathrm{ch}} \in \{0, 2\} \pmod{4}`$. Thus $`d = 3`$ is the **first positive degree** admitting distinct mirror classes $`\nu_{\mathrm{ch}} = \pm 1 \pmod{6}`$ in the saturated class, explicitly realized by the holomorphic theta pencil*

```math
f_m(w_{\mathrm{c}}) = \sum_{l \equiv m \bmod 3} e^{-\pi l^2/3 + 2\pi i l w_{\mathrm{c}}}, \qquad \Psi = (f_1 + b_{\mathrm{p}} f_2, f_0), \qquad B_m = -\frac{f_1(a_m)}{f_2(a_m)} = e^{2\pi i(1 - m)/3}, \quad a_m = \frac{1}{6} + \frac{m}{3} + \frac{i}{2},
```

   *where $`\nu_{\mathrm{ch}} \bmod 6`$ equals the sum of winding numbers of $`b_{\mathrm{p}}(\xi)`$ around $`B_0, B_1, B_2`$, the base $`b_{\mathrm{p}} = 0`$ has zero mean $`\int_X p = 0`$, and exact periodicity of $`a_\xi, \partial_\xi \log\lvert\Psi\rvert^2`$ forces $`\int_X S_x = \int_X S_y \equiv 0`$ at every $`\xi`$ (preserved under $`\xi`$-dependent $`SL(2, \mathbb{C})`$ transformations). Applying the horizontal rotation $`m = R p`$, $`R' = R[\omega]_\times`$, $`\omega = -I_{\mathrm{mom}}^{-1} K_{\mathrm{mom}}`$ ($`C_{\mathrm{mom}} = \int_X p p^{\mathsf{T}}`$, $`I_{\mathrm{mom}} = I_3 - C_{\mathrm{mom}} > 0`$, $`K_{\mathrm{mom}} = \int_X p \times p'`$) gives $`\int_X \mathbf{q} = \int_X \mathbf{j}_z \equiv 0`$ on every cross-section and longitudinal density $`\int_X \lvert m'\rvert^2 = \int_X \lvert p'\rvert^2 - K_{\mathrm{mom}}^{\mathsf{T}} I_{\mathrm{mom}}^{-1} K_{\mathrm{mom}}`$. Closing the lift **strictly inside** $`SU(2)`$ (to avoid adding $`d = 3`$ to $`\nu_{\mathrm{ch}}`$) via small conformal boosts $`B_{\mathbf{a}}(p) = \mathbf{a} + (1 - \lvert\mathbf{a}\rvert^2)(p + \mathbf{a})/\lvert p + \mathbf{a}\rvert^2`$ around the zero-mean base generates local holonomy logarithm $`-8\epsilon^2 I_{\mathrm{mom}}^{-1} C_{\mathrm{mom}}(h \times k) + O(\epsilon^3)`$, whose three cyclic rectangles have invertible Jacobian at the origin and close any $`SU(2)`$ defect smoothly without altering $`\nu_{\mathrm{ch}}`$. Shrinking the circle radius around $`B_0`$ to $`\rho_{\mathrm{circ}} \downarrow 0`$ yields $`\|\partial_\xi p\|_{L^2(X)} \le C\delta_{\mathrm{circ}}`$ ($`\delta_{\mathrm{circ}} = \rho_{\mathrm{circ}}\sqrt{1 + \lvert\log\rho_{\mathrm{circ}}\rvert}`$) and gapless memory cost*

```math
0 < P_z = E - 12\pi L_{\mathrm{z}} \le C_{L_{\mathrm{z}}}(\delta_{\mathrm{circ}}^2 + \delta_{\mathrm{circ}}) \to 0 \qquad (\rho_{\mathrm{circ}} \downarrow 0),
```

   *while uniform chord distance between distinct classes remains $`2`$ (and rescaling the active interval into a fraction $`c \in (0, 1]`$ of $`L_{\mathrm{z}}`$ multiplies $`P_z`$ by $`1/c`$, achieving both mirror classes at every $`P_z > 0`$ with identical $`E, P, Q = 0`$; for non-holomorphic data at $`d = 2`$, relative $`\pm 1`$ remain distinguishable, so the minimality theorem is strictly scoped to the saturated holomorphic class).*

**Theorem 2.2 ($`\pi_1(\mathcal{P}_3) \cong \mathbb{Z}/6\mathbb{Z}`$, Identical Triple-Copy Homotopy, Pure-Rotation Conversion Selection, and Dynamic Non-Switching):**
*Let $`\mathcal{P}_3`$ be the space of rank-2 linear maps $`A : \mathbb{C}^3 \to \mathbb{C}^2`$ (modulo nonzero scalar) such that $`A(f_0, f_1, f_2)^{\mathsf{T}}`$ has no common zeros on $`X`$. Then:*

1. *(Exact fundamental group via smooth plane cubic.) The image $`C = \{[f(w_{\mathrm{c}})] : w_{\mathrm{c}} \in X\} \subset \mathbb{CP}^2`$ is a smooth plane cubic (separated by products of three shifts of the unique-zero theta function $`h(w_{\mathrm{c}}) = \sum_k e^{-\pi k^2 + 2\pi i k w_{\mathrm{c}}}`$, with no singular point since projection from a singularity would give a degree-1 map $`X \to S^2`$). Deforming $`C`$ through the smooth locus of a pencil to the Fermat cubic $`X_1^3 + X_2^3 + X_3^3 = 0`$ whose complement has the 3-sheeted simply connected cover $`Z = \{x^3 + y^3 + z^3 = 1\} \subset \mathbb{C}^3`$ proves $`\pi_1(\mathbb{CP}^2 \setminus C) \cong \mathbb{Z}/3\mathbb{Z}`$. Since $`A \mapsto [\ker A]`$ fibres $`\mathcal{P}_3`$ over $`\mathbb{CP}^2 \setminus C`$ with connected fibre $`PGL(2, \mathbb{C}) \simeq SO(3)`$ ($`\pi_1 \cong \mathbb{Z}/2\mathbb{Z}`$) and $`\nu_{\mathrm{ch}} : \pi_1(\mathcal{P}_3) \to \mathbb{Z}/6\mathbb{Z}`$ hits $`1`$, one obtains the exact isomorphism*

```math
\pi_1(\mathcal{P}_3) \cong \mathbb{Z}/6\mathbb{Z}.
```

2. *(Obstruction for $`k = 1, 2`$ vs identical triple homotopy for $`k = 3`$.) Reversing $`k`$ copies of $`\nu_{\mathrm{ch}} = 1`$ requires $`2k \equiv 0 \pmod{6}`$. For $`k = 1, 2`$, no smooth deformation — even non-holomorphic and at any $`\alpha \ge 0`$ — connects $`\gamma^k`$ to $`(\gamma^{-1})^k`$. For $`k = 3`$, **three literally identical copies** admit a smooth based homotopy $`\gamma^3 \simeq (\gamma^{-1})^3`$ inside $`\mathcal{P}_3`$; lifting horizontally, closing the $`SU(2)`$ defect smoothly on the third pause, and compressing all three blocks uniformly to match $`P_* \ge \max W(s)`$ yields a continuous path of exact $`\alpha = 0`$ traveling-wave initial data at constant $`P = (0, 0, P_*)`$, $`Q = 0`$, $`E = 12\pi L_{\mathrm{z}} + P_*`$ and exact sectionwise $`\int_X \mathbf{q} \equiv 0`$. Because the two endpoints carry distinct $`L_{\mathrm{z}}/3`$-factor invariants $`\pm 1 \pmod{6}`$, every smooth path between them **must break exact $`L_{\mathrm{z}}/3`$-periodicity** along the way.*
3. *(Conversion into opposite pure rotations and dynamic non-switching.) For an opposite-sign pair $`(\gamma, \gamma^{-1})`$ ($`\nu_{\mathrm{ch}} = 0`$), freeing sectionwise neutrality at fixed $`(E, P, Q = 0)`$ admits a smooth homotopy (for sufficiently large $`P`$) into two disjoint pure target rotations around an eigenvector $`e`$ of $`I_{\mathrm{mom}}`$ carrying opposite charges $`\pm 2\pi\lambda e`$. For a same-sign pair $`(\gamma, \gamma)`$ ($`\nu_{\mathrm{ch}} = \pm 2`$), complete conversion into pure rotations is **excluded** (pure rotations yield only $`\nu_{\mathrm{ch}} \in \{0, 3\} \pmod{6}`$), although adding an auxiliary opposite-rotation pair elsewhere on the period still allows local charged segments at fixed $`Q = 0`$. Finally, under actual PDE evolution at $`\Delta_{\mathrm{sat}} = 0`$, Theorem 2.1(1) **forbids spontaneous switching** even for $`k = 3`$, and by uniqueness of smooth Cauchy evolution exact $`L_{\mathrm{z}}/3`$-periodicity is also preserved above saturation unless broken in the initial data.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 1–3)

*Table 1. Horizontal $`SU(2)`$ lift, conformal-boost closure ($`8`$ blocks of $`3`$ cyclic rectangles, $`L_{\mathrm{z}} = 97`$), work reversal symmetry, and curvature convergence on the degree-3 square-torus pencil (`packet_278/raw/lift.json`). Across both grids, lifted cross-sectional charge remains $`\le 4.472 \times 10^{-15}`$, while the $`N = 24`$ heights transferred verbatim to $`N = 48`$ retain a grid-controlled closure defect $`\le 1.955 \times 10^{-3}`$ (exact continuum closure is proved in Theorem 2.1(3)).*

| $`N`$ | Circle Work | Block Cost | Total $`P_z`$ | Reverse $`P_z`$ | Raw $`\max\lvert\langle\mathbf{q}\rangle\rvert`$ | Lifted $`\max\lvert\langle\mathbf{q}\rangle\rvert`$ | $`\min\lambda(I_{\mathrm{mom}})`$ | Pre-Close $`SU(2)`$ Defect | Post-Close Defect | Reverse Defect | Curv. Rel. Err. ($`0.02`$) | Curv. Rel. Err. ($`0.01`$) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `24` | `24.382093485` | `1.1024151514` | `33.201414697` | `33.201414697` | `1.8756619129` | `2.0546883663e-15` | `0.46812187681` | `0.79200700456` | `2.6305101063e-15` | `3.3681594001e-15` | `0.0017712138183` | `0.00052896628799` |
| `48` | `24.359738534` | `1.1024149208` | `33.179057901` | `33.179057901` | `1.875595942` | `4.4710771678e-15` | `0.46796404102` | `0.79245375875` | `0.0019540804025` | `0.0019540804025` | `0.0017712374064` | `0.00052897168338` |

*Table 2. Transverse derivative resolution along the primary circle (`packet_278/raw/lift.json` at $`N = 24`$ and `packet_278/raw/aperture.json` at $`N = 48, 72`$). The coarse $`24^2`$ grid fails the $`0.02`$ preregistered gate (worst node $`t = 0.45613203265`$, degree error $`0.11671592385`$, mixed flux $`0.78371899115`$, preserved verbatim), whereas $`48^2`$ ($`\le 2.538 \times 10^{-3}`$) and $`72^2`$ (degree error $`\le 4.935 \times 10^{-5}`$, mixed flux $`\le 2.513 \times 10^{-4}`$, lifted section charge $`\le 6.933 \times 10^{-15}`$) pass cleanly.*

| $`N`$ | Path Nodes | Max Degree Err. | Max Mixed Flux | $`\min D`$ | Max $`\lvert\langle\mathbf{q}\rangle\rvert`$ | Mean Circle Work | Resolution Gate |
|---|---|---|---|---|---|---|---|
| `24` | `192` | `0.11671592385` | `0.78371899115` | `1.0155908249` | `2.0546883663e-15` | `24.382093485` | `rejected (underresolved)` |
| `48` | `384` | `0.0025372263358` | `0.012522178902` | `1.0001823431` | `4.2117307173e-15` | `24.359738534` | `passed` |
| `72` | `384` | `4.9348077661e-05` | `0.00025126171781` | `1.0002066151` | `6.9328666601e-15` | `24.359523376` | `passed` |

*Table 3. Pointwise fixed $`\Pi`$ energy-excess identity across `4` spatial tangent matrices $`\times 3`$ momentum shifts $`\times 3`$ values of $`\alpha`$ (`packet_278/raw/lock.json`, `36` total rows; all `36` individual rows verified directly in `verify_paper_lxxv.py`). Every row satisfies $`D > 0`$, $`e - S_z - s_\perp + 1 = \text{gap} \ge 0`$ to $`\le 6.662 \times 10^{-15}`$, and $`0 \le e_\alpha(\Pi) - e_0(\Pi) \le \beta \max\{1, (\sqrt{\det G_{\mathrm{sp}}} - 1)^2\}`$.*

| $`\alpha`$ | Cases | $`\min D`$ | $`\max D`$ | Min Excess $`e - S_z - s_\perp + 1`$ | Max Excess | Max $`e_\alpha(\Pi) - e_0(\Pi)`$ | Max Analytic Bound |
|---|---|---|---|---|---|---|---|
| `0` | `12` | `0.16666666667` | `29.985007496` | `0` | `4.2152999652` | `0` | `0` |
| `0.003095` | `12` | `0.16565393829` | `30.641880142` | `0` | `4.2157465266` | `0.062449840087` | `0.11337330946` |
| `0.04` | `12` | `0.15427164479` | `36.971974434` | `0` | `4.2210694898` | `0.85436552777` | `1.365106088` |

---

<a id="p211"></a>
[Source 211](../studies/LVIII.md#p211) · [Contents](#main)

## 3. Nonlinear Longitudinal Exchange, Exact 3+1D Solitary-Pulse Continuation, Budgets & Compensation, and Integrable Slow Dynamics (Package 211)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Nonlinear Slow Longitudinal System, Exact Continuation to Smooth 3+1D PDE Solutions, Exact Rest/Boosted Budgets, Compensation Obstruction vs. Free Cauchy Closure, and Opposite First Area Moment).**
*Consider the unmodified determinantal $`S^2`$ action on $`T^2_L \times \mathbb{R}_z`$ in the quarter-turn-with-shift invariant subspace (preserving $`X`$ and $`C`$ out of the 8 static zeros; criticality inside this finite symmetry subspace implies full Euler–Lagrange criticality by averaging, without implying stability):*
1. *(Unfrozen slow longitudinal Lagrangian and canonical densities.) Setting $`\alpha = \lambda\epsilon^2`$, $`T = \epsilon t`$, $`S = \epsilon z`$, $`D_\pm = \partial_T \pm \partial_S`$, phase $`\epsilon r`$, conformal height $`\epsilon c`$, and unfrozen normal corrector $`\epsilon^2 h = -a H^+ G(X D_+ r + C D_+ c)`$ yields at order $`\epsilon^4`$ (divided by $`I\epsilon^4`$)*

```math
\mathscr{L} = \frac{1}{2}\sum_{w=r,c} D_+ w (D_- + g D_+) w - A c^2 D_+ r - \frac{1}{2} m_0^2 c^2, \qquad U = \langle (1 - Z^2)(1 - 3 Z^2)\rangle > 0, \quad A = \frac{a U}{I}, \quad m_0^2 = \frac{\lambda G_c}{I},
```

   *with full relaxed $`g = a^2 B_*/I`$ ($`B_* = \langle(1 - Z^2)^2/(1 + j)\rangle + \langle G X, H^+ G X\rangle`$; the second term cannot be dropped even at arbitrarily long wavelength). Background-subtracted canonical densities (minus the $`m_\alpha`$ background at identical $`a`$, up to $`O(\epsilon)`$ in scaled units) are*

```math
\frac{\Delta\langle q\rangle}{\epsilon^2 I} = r_T + g D_+ r - A c^2, \qquad \frac{\Delta\langle J^z\rangle}{\epsilon^2 I} = -r_S + g D_+ r - A c^2, \qquad \frac{\Delta\langle p\rangle}{\epsilon^2 I} = \frac{\Delta\langle E\rangle}{\epsilon^2 I} = a\bigl[(D_- + g D_+) r - A c^2\bigr],
```

   *and $`\langle\mathcal{F}_{tz}\rangle = \epsilon^2 a I D_+ c + O(\epsilon^3)`$. Reversing $`c \mapsto -c`$ reverses $`\langle\mathcal{F}_{tz}\rangle`$ while preserving $`q, J^z, p, E`$.*
2. *(Exact continuation to smooth solitary-pulse solutions of the unmodified 3+1D PDE.) For **every** fixed square side $`L > 0`$ and $`\lambda > 0`$, sufficiently small fixed $`0 < \lvert a\rvert`$, and then sufficiently small $`\epsilon > 0`$ with $`\alpha = \lambda\epsilon^2`$ (no explicit numerical existence radius computed), there exist **exact smooth solutions** of the full unmodified 3+1D PDE on $`T^2_L \times \mathbb{R}_z`$ of the form*

```math
N(t, x, y, z) = R_e\bigl(a(t - z) + \epsilon r(\epsilon z)\bigr)\,n(\epsilon z, x, y)
```

   *with cross-sectional degree 2, $`D > 0`$ everywhere, exponential decay $`n(s, \cdot) \to m_\alpha`$ as $`s = \epsilon z \to \pm\infty`$, and distinct asymptotic phase angles $`\Delta\phi = \epsilon\int l\,ds = \epsilon\Delta r_0 + O(\epsilon^2) \neq 0`$, continuing the leading critical profile ($`d_0 = 1 - g > 0`$)*

```math
l_0 = -\frac{A c_0^2}{d_0}, \qquad c_0(s) = \pm\frac{m_0\sqrt{d_0}}{\lvert A\rvert}\,\mathrm{sech}\!\left(\frac{m_0 s}{\sqrt{d_0}}\right), \qquad \Delta r_0 = -\frac{2 m_0\sqrt{d_0}}{A}.
```

   *Eliminating singular normal forcing via $`n = M(\epsilon c, w_\alpha(\epsilon c) + \epsilon^2 h)`$ ($`h \perp X, C`$), retaining $`D_s = \epsilon\partial_s`$ in the uniformly coercive operator $`B_\epsilon`$ under $`\lVert Y\rVert_\epsilon^2 = \lVert c\rVert_{H^1_s}^2 + \lVert l\rVert_{L^2_s}^2 + \lVert h\rVert^2 + \lVert\nabla_\perp h\rVert^2 + \lVert D_s h\rVert^2`$ and exponentially weighted higher norms ($`e^{\delta\sqrt{1 + s^2}}, j \ge 4`$), uniform invertibility of the bordered linearization follows from compactness of the cubic Hessian plus exact Pöschl–Teller factorization of $`-\partial_y^2 + 1 - 6\,\mathrm{sech}^2 y`$ (one negative eigenvalue and one translation kernel), closing by contraction with Lagrange multiplier $`\nu = 0`$ by shift invariance. Stability is **not** proved, and longitudinal localization does not make the infinite background energy finite.*
3. *(Exact budgets, subluminal boosts, phase-step obstruction vs. Cauchy closure, and opposite first area moment.) On the exact rest-frame branch, $`\Delta\langle J^z\rangle = \Delta\langle p\rangle = 0`$ on every $`z`$-slice ($`P = 0`$ exact), and the boundary-adjusted action $`\mathcal{R} = \int(-\Delta\langle\mathcal{L}\rangle)\,dz + a I_\alpha\Delta\phi`$ ($`I_\alpha = \langle K X, X\rangle_{m_\alpha}`$) satisfies exact $`\mathcal{R} = E - a Q + a I_\alpha\Delta\phi`$, $`\partial_a\mathcal{R} = -Q + I_\alpha\Delta\phi`$, and $`E = \mathcal{R} - a\partial_a\mathcal{R}`$, yielding*

```math
\mathcal{R} = \epsilon^3 R_* + O(\epsilon^4), \quad R_* = \frac{2 I m_0^3 (1 - g)^{3/2}}{3 A^2}, \qquad E = \epsilon^3\frac{3 R_*}{1 - g} + O(\epsilon^4), \qquad Q - I_\alpha\Delta\phi = \frac{\epsilon^3 R_*}{a}\frac{2 + g}{1 - g} + O(\epsilon^4),
```

   *while $`Q = \epsilon I\Delta r_0 + O(\epsilon^2)`$ is first-order; all four quantities are **exactly** invariant under $`c \mapsto -c`$. Boosting to any fixed subluminal speed $`\lvert V\rvert < 1`$ (after reducing $`\lvert a\rvert`$ if needed so $`\lvert a_*\rvert = \lvert a\rvert\sqrt{(1 - V)/(1 + V)}`$ lies in the existence interval) gives exact $`Q = Q_*`$, $`\Delta\phi = \Delta\phi_*`$, $`E = \gamma E_*`$, and $`P = V E`$ (since $`a_*`$ varies with $`V`$, $`E^2 - P^2`$ is not constant along fixed lab $`a`$). Any finite collection of separated pure null phase waves $`R_e(a u + f(u)) m_\alpha`$ obeys $`Q_f = -I_\alpha J`$, $`E_f = P_f = -2 a I_\alpha J + I_\alpha\int f_u^2\,dz`$, making simultaneous closure of $`\Delta\phi`$ and $`Q`$ **impossible** in that class, whereas free compactly supported Cauchy data formed by the smoothly truncated pulse core plus three disjoint compensator intervals simultaneously achieve $`\Delta\phi = 0, Q = 0, P = 0`$ with excess energy upper bound $`E - P \in [E_{\mathrm{core}} - P_{\mathrm{core}}, E_{\mathrm{core}} - P_{\mathrm{core}} + O(\epsilon^3) + o(1)]`$ (upper bound only, not optimality or long-time dynamics). On the exact constant-$`V`$ branch, $`\mathcal{F}_{tz} = a(1 - V)\partial_z(e \cdot N)`$ integrates to **exact zero** along $`z`$ for every $`(x, y)`$, yet its first spatial moment*

```math
\int (z - z_0)\langle\mathcal{F}_{tz}\rangle\,dz = -a(1 - V)\int \langle Z - Z_{\mathrm{bg}}\rangle\,dz = \mp\frac{\pi a(1 - V) I(1 - g_*)}{\gamma\lvert A_*\rvert} + O(\epsilon)
```

   *remains **finite and opposite** for the two mirror branches as $`\epsilon \downarrow 0`$ (at the cost of diverging width, not in a fixed window).*

**Theorem 3.2 (Exact Sine-Gordon Integrability of the Slow System, Phase-Step Positivity, Kink-Antikink & Breather Solutions, and Folded Two-Phase Slow Solutions).**
*All statements below are exact for the leading nonlinear slow system of Theorem 3.1 (persistence in the full PDE at finite $`\epsilon`$ over long times is open):*
1. *(Characteristic reduction to sine-Gordon and phase-step positivity.) In local coordinates $`x_{\mathrm{ch}} = (T - S)/2`$, $`y_{\mathrm{ch}} = (T + S - g(T - S))/2`$, the slow equations are $`r_{x_{\mathrm{ch}}} = A c^2 + F(x_{\mathrm{ch}})`$, $`c_{x_{\mathrm{ch}} y_{\mathrm{ch}}} = -(m_0^2 + 2 A r_{y_{\mathrm{ch}}}) c`$. Setting $`H_{\mathrm{sg}} = m_0^2 + 2 A r_{y_{\mathrm{ch}}}`$ and $`K_{\mathrm{sg}} = 2 A c_{y_{\mathrm{ch}}}`$ gives $`H_{\mathrm{sg}}^2 + K_{\mathrm{sg}}^2 = R(y_{\mathrm{ch}})^2`$. On $`R > 0`$, writing $`H_{\mathrm{sg}} + i K_{\mathrm{sg}} = R e^{i\theta}`$ yields $`c = -\theta_{x_{\mathrm{ch}}}/(2 A)`$, $`\theta_{x_{\mathrm{ch}} y_{\mathrm{ch}}} = -R(y_{\mathrm{ch}})\sin\theta`$, and $`r_{y_{\mathrm{ch}}} = (R\cos\theta - m_0^2)/(2 A)`$. For $`F = 0`$ and $`R = m_0^2 > 0`$ in $`\tau = m_0(x_{\mathrm{ch}} + y_{\mathrm{ch}})`$, $`\xi = m_0(y_{\mathrm{ch}} - x_{\mathrm{ch}})`$, one obtains $`\theta_{\tau\tau} - \theta_{\xi\xi} + \sin\theta = 0`$, and every smooth localized history with vacuum ends obeys*

```math
\Delta r = -\frac{m_0}{4 A}\bigl(\mathcal{E}_s + \mathcal{P}_s\bigr), \qquad \mathcal{E}_s = \int \left[\frac{1}{2}(\theta_\tau^2 + \theta_\xi^2) + 1 - \cos\theta\right] d\xi, \qquad \mathcal{P}_s = -\int \theta_\tau \theta_\xi\,d\xi.
```

   *Hence vanishing total $`\theta`$-winding does **not** force $`\Delta r = 0`$, and exact spatial phase return ($`\Delta r = 0`$ at $`F = 0, R = m_0^2`$) forces the trivial solution.*
2. *(Exact kink-antikink collision and localized breather.) For $`0 < b_{\mathrm{sg}} < 1`$ ($`\gamma_b = (1 - b_{\mathrm{sg}}^2)^{-1/2}`$), $`\theta = 4\arctan[\sinh(\gamma_b b_{\mathrm{sg}}\tau)/(b_{\mathrm{sg}}\cosh(\gamma_b\xi))]`$ has zero total winding, $`\mathcal{E}_s = 16\gamma_b, \mathcal{P}_s = 0`$, $`\Delta r = -4 m_0\gamma_b/A`$, vanishing $`\theta`$ and area signal at $`\tau = 0`$ while $`c, q \neq 0`$, and slow lab velocity $`V(v) = [g + (2 - g)v]/[2 + g - g v]`$ (counter-propagating in $`S`$ for $`g < 1, b_{\mathrm{sg}} > g/(2 - g)`$). For $`0 < \Omega < 1`$ ($`\eta = \sqrt{1 - \Omega^2}`$), the breather $`\theta = 4\arctan[\eta\sin(\Omega\tau)/(\Omega\cosh(\eta\xi))]`$ has $`\mathcal{E}_s = 16\eta, \mathcal{P}_s = 0`$, nonvanishing step $`-4 m_0\eta/A`$, and slow period shift $`(2 + g, g)\pi/(m_0\Omega)`$ (full-PDE persistence at finite $`\epsilon`$ is open).*
3. *(Folded two-phase nonlinear slow solutions and rational two-step resonant coefficients.) In the normalized slow system $`c_{xy} + (1 + 2 r_y) c = 0`$, $`r_{xy} - 2 c c_y = 0`$, the explicit family $`z = Y(y) - x`$, $`Y(y) = y + b_{\mathrm{w}}\tanh y`$, $`c = \mathrm{sech}(z)`$, $`r = -\tanh z + \tfrac12 b_{\mathrm{w}}\tanh y + 0.3\sin x`$ is an exact solution both when $`Y'(y) > 0`$ ($`b_{\mathrm{w}} = 0.4`$) and when the phase argument folds with $`Y'(y) < 0`$ ($`b_{\mathrm{w}} = -2`$), confirming that argument folding alone implies neither irreversibility nor post-exit gain. Independently, the two-step resonant rational sums yield exact diagonal sum `0` (`-1/32, -1/32, +1/32, +1/32`) and off-diagonal coupling `-1/16` (`-1/32, -1/32`, rate `1/32`).*

### Tier II — Primary-Verified Data Tables (Package 211)

#### Table 3. Package 211: Solitary-Pulse Rest & Boosted Budgets ($`\lambda = 1, a = 1/2`$, $`n = 512`$) and Sine-Gordon Collision / Breather Checks (`slow.json`)

| Mode / Geometry (`packet_211/raw/slow.json`) | Parameters ($`L, V`$ or $`\tau`$) | Rest Rate $`a_*`$ / $`g_*`$ or $`(\mathcal{E}_s, \mathcal{P}_s)`$ | Phase Step / Charge ($`\Delta\phi/\epsilon, Q/\epsilon`$ or $`A\Delta r/m_0`$) | Budgets ($`E/\epsilon^3, P/\epsilon^3, (Q - I_\alpha\Delta\phi)/\epsilon^3`$) or Peak / Residual |
|---|---|---|---|---|
| `cells` ($`n = 128`$) | $`L = 1`$, $`L_{\mathrm{iso}} = 1.95652784`$ | $`I = 0.791199822`$, $`U = 0.498132622`$ | $`G_c = 3871.13585`$ | $`B_0 = 0.370268085`$, $`B_2 = 0.00290432231`$ |
| `pulses` ($`L = 1, V = 0`$) | $`a = +0.5`$, `+` branch | $`a_* = 0.500000`$, $`g_* = 0.117913451`$ | $`\Delta\phi/\epsilon = -417.381220`$, $`Q/\epsilon = -330.231947`$ | $`E = 5132660.15`$, $`P = 0.00`$, offset `7247019.98`, moment `-2704.776101` |
| `pulses` ($`L = 1, V = -1/3`$) | $`a = +0.5`$, `+` branch | $`a_* = 0.707107`$, $`g_* = 0.235826903`$ | $`\Delta\phi/\epsilon = -274.699696`$, $`Q/\epsilon = -217.342350`$ | $`E = 2533547.48`$, $`P = -844515.83`$, offset `2517588.27` |
| `pulses` ($`L = 1, V = +1/3`$) | $`a = +0.5`$, `+` branch | $`a_* = 0.353553`$, $`g_* = 0.058956726`$ | $`\Delta\phi/\epsilon = -609.673193`$, $`Q/\epsilon = -482.373322`$ | $`E = 11245997.01`$, $`P = +3748665.67`$, offset `20582241.04` |
| `pulses` ($`L_{\mathrm{iso}}, V = 0`$) | $`a = +0.5`$, `+` branch | $`a_* = 0.500000`$, $`g_* = 0.120508696`$ | $`\Delta\phi/\epsilon = -108.873207`$, $`Q/\epsilon = -86.140462`$ | $`E = 91366.40`$, $`P = 0.00`$, offset `129162.16`, moment `-184.581084` |
| `pulses` ($`L_{\mathrm{iso}}, V = -1/3`$) | $`a = +0.5`$, `+` branch | $`a_* = 0.707107`$, $`g_* = 0.241017391`$ | $`\Delta\phi/\epsilon = -71.516484`$, $`Q/\epsilon = -56.583829`$ | $`E = 45012.48`$, $`P = -15004.16`$, offset `44832.77` |
| `pulses` ($`L_{\mathrm{iso}}, V = +1/3`$) | $`a = +0.5`$, `+` branch | $`a_* = 0.353553`$, $`g_* = 0.060254348`$ | $`\Delta\phi/\epsilon = -159.156874`$, $`Q/\epsilon = -125.924890`$ | $`E = 200346.67`$, $`P = +66782.22`$, offset `366902.32` |
| `waves` (`pair`, $`n = 1024`$) | $`\tau = 0 / 1 / 6 / 7.853982`$ | $`\mathcal{E}_s = 20.000000`$, $`\mathcal{P}_s = 0`$ | $`A\Delta r/m_0 = -5.000000`$ | peak height: `2.497023` / `2.141783` / `1.999731` / `1.999981`; res `.005`: `1.529e-05` ($`\tau = 1`$) |
| `waves` (`osc`, $`n = 1024`$) | $`\tau = 0 / 1 / 6 / 7.853982`$ | $`\mathcal{E}_s = 9.600000`$, $`\mathcal{P}_s = 0`$ | $`A\Delta r/m_0 = -2.400000`$ | peak height: `1.199670` / `0.827738` / `0.413583` / `1.199670`; res `.005`: `1.066e-10` ($`\tau = 2.5\pi`$) |

#### Table 4. Package 211: Full-Determinant Normal-Corrector vs. Frozen Audit (`normal.json`) and Two-Phase Folded Slow Solutions (`axis.json`)

| Certificate / Run (`packet_211/raw/`) | Parameters / Corrector | Charge / Curvature or $`Y'(y)`$ | Momentum $`p`$ or Step Residuals | Admissibility $`\min D`$ or Resonant Sums |
|---|---|---|---|---|
| `normal.json` ($`n = 32 / 64 / 96`$) | spectral eq residual | `eq = 1.427e-08` / `1.008e-11` / `1.008e-11` | $`g = 0.117913451`$ vs. frozen $`g_0 = 0.020114910`$ (`n = 96`) | $`\lambda = 2.296118\mathrm{e}{-05}`$, $`l = -0.356876218`$ |
| `normal.json` ($`n = 64, \epsilon = 0.025`$) | `correct = False / True` | $`q = -0.321884 / -0.356769`$, curv `0.979507 / 0.881831` | $`p = +3.485\mathrm{e}{-02} / -5.195\mathrm{e}{-05}`$ | $`\min D = 1.192778 / 1.192791`$ (accepted pair) |
| `normal.json` ($`n = 96, \epsilon = 0.1`$) | `correct = False / True` | $`q = -0.320536 / -0.355171`$, curv `0.973856 / 0.878012` | $`p = +3.406\mathrm{e}{-02} / -8.261\mathrm{e}{-04}`$ | $`\min D = 1.079222 / 1.079307`$ |
| `normal.json` ($`n = 96, \epsilon = 0.025`$) | `correct = False / True` | $`q = -0.321884 / -0.356769`$, curv `0.979507 / 0.881831` | $`p = +3.485\mathrm{e}{-02} / -5.195\mathrm{e}{-05}`$ | $`\min D = 1.083458 / 1.083463`$ (matches $`n = 64`$ to $`10^{-6}`$) |
| `normal.json` ($`n = 96, \epsilon = 0.0125`$) | `correct = False / True` | $`q = -0.321952 / -0.356849`$, curv `0.979791 / 0.882030` | $`p = +3.489\mathrm{e}{-02} / -1.299\mathrm{e}{-05}`$ | $`\min D = 1.083673 / 1.083675`$ (cancellation control) |
| `normal.json` ($`n = 96, \epsilon = 0.00625`$) | `correct = False / True` | $`q = -0.321969 / -0.356870`$, curv `0.979912 / 0.882175` | $`p = +3.490\mathrm{e}{-02} / -3.248\mathrm{e}{-06}`$ | $`\min D = 1.083728 / 1.083728`$ (cancellation control) |
| `axis.json` (isotropic & rational) | $`b_{\mathrm{iso}} = 0.85495519`$, $`\Delta/\epsilon = 10.5497805`$ | diag sum `0` (`-1/32, -1/32, 1/32, 1/32`) | off-diag sum `-1/16` (`-1/32, -1/32`) | resonant rate `1/32` |
| `axis.json` ($`b_{\mathrm{w}} = 0.4`$, 3 pts) | $`(x, y) = (0.4, -1.2) / (0.8, 0.1) / (0.2, 1.4)`$ | $`Y' = 1.122008 / 1.396027 / 1.086461`$ | max res (`0.005`): `4.890e-06` / `2.711e-05` / `6.557e-06` | `4x` refinement per halving (`0.02 -> 0.01 -> 0.005`) |
| `axis.json` ($`b_{\mathrm{w}} = -2.0`$, 3 pts) | $`(x, y) = (0.4, -1.2) / (0.8, 0.1) / (0.2, 1.4)`$ | $`Y' = +0.389960 / -0.980133 / +0.567695`$ | max res (`0.005`): `7.805e-06` / `1.410e-05` / `7.297e-06` | folded phase ($`Y' < 0`$) exact in slow PDE |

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

<a id="p376"></a>
[Source 376](../studies/XCVIII.md#p376) · [Contents](#main)

## 4. Package 376: Free Outgoing Radial Shells, Exterior Cubic Reentry, and Arbitrary Finite Sign Alternation

### 4.1 Tier I — Exact Continuum Theorems (Package 376 `OUT.md`, `CONE.md`, `SIGN.md`, `CONTROL.md`, `MANY.md`)

On quiet flat vacuum in $`\mathbb{R}^3`$, restrict to the exact reflection-invariant great-circle radial class $`N = (\cos u, \sin u, 0)`$, $`u = u(t, r)`$ ($`r = \lvert\mathbf{x}\rvert`$), governed by

```math
D = 1 + u_r^2 - u_t^2 > 0, \qquad \partial_t\!\left(\frac{u_t}{\sqrt{D}}\right) - \frac{1}{r^2}\partial_r\!\left(\frac{r^2 u_r}{\sqrt{D}}\right) = 0, \qquad e = \frac{1 + u_r^2}{\sqrt{D}} - 1, \qquad S = -\frac{u_t u_r}{\sqrt{D}},
```

with fixed-ball energy $`E_R(t) = 4\pi\int_0^R e\,r^2\,dr`$ and exact balance $`\dot{E}_R = -4\pi R^2 S(t, R)`$ (no boundary condition on $`r = R`$, no second polarization inside the great circle). Given smooth compactly supported $`F \not\equiv 0`$ on $`(a, b) \subset (0, R)`$, consider two outgoing initial slices (plus arbitrary smooth compact $`O(\epsilon^3)`$ perturbations in $`(a, b)`$ with bounded higher Sobolev norms): (i) free-wave outgoing $`u(0, r) = \epsilon F(r)/r`$, $`u_t(0, r) = -\epsilon F'(r)/r`$ (so $`(\partial_t + \partial_r)(ru) = 0`$ identically and $`w(t, r) = F(r - t)/r`$), or (ii) exact nonlinear characteristic transport $`(\partial_t + c_+\partial_r)(ru) = 0`$ on $`t = 0`$, realized by $`u_t(0, r) = -\epsilon F'(r)/(r\sqrt{1 + \epsilon^2 F(r)^2/r^4})`$. Total initial energy is $`E_\infty = 4\pi\epsilon^2\int (F')^2\,dr + O(\epsilon^4)`$, and $`E_R(2R) = O(\epsilon^6)`$ after the linear front exits. Note that $`4 r^2\sqrt{D}\,S = [(\partial_t - \partial_r)(ru) + u]^2 - [(\partial_t + \partial_r)(ru) - u]^2`$ contains geometric $`u/r`$ terms, so incoming amplitude $`(\partial_t + \partial_r)(ru) \neq 0`$ alone does not imply $`\dot{E}_R > 0`$.

**Theorem 4.1 (Unavoidable Exterior Cubic Return, Single-Sign Outflow Obstruction, and Two-Shell Energy Reentry).**

1. *(Exterior origin and non-vanishing of the cubic return signal.)* Expanding $`u = \epsilon w + \epsilon^3 z + \cdots`$, the cubic term obeys $`P z = -w^\mu w^\nu w_{\mu\nu}`$. For $`t > 3R + b`$ and $`\lvert\mathbf{x}\rvert \le R`$, every source point $`(\tau, \mathbf{y})`$ on the past light cone satisfies $`\rho = \lvert\mathbf{y}\rvert \ge (t - \lvert\mathbf{x}\rvert + s)/2 > R`$ and $`\tau \ge (t - \lvert\mathbf{x}\rvert - s)/2 > R - b`$, i.e., **strictly outside $`B_R`$ after full linear exit**. The centre profile $`Z(t) = z(t, 0)`$ ($`t > b`$) is real-analytic and given by
   ```math
   Z(t) = -16\int \frac{F(F')^2}{(t + s)^4}\,ds + \frac{128}{3}\int \frac{F^3}{(t + s)^6}\,ds = \int \frac{G(s)}{(t + s)^4}\,ds, \qquad G = \frac{16}{5} F(2 F F'' - F'^2),
   ```
   and inside $`t > r + b`$, $`z(t, r) = \frac{1}{2}\int_{-1}^1 Z(t + \nu r)\,d\nu`$, $`z_t = \frac{1}{2}\int_{-1}^1 Z'(t + \nu r)\,d\nu`$, $`z_r = \frac{r}{4}\int_{-1}^1 (1 - \nu^2) Z''(t + \nu r)\,d\nu`$. For every smooth compact $`F \not\equiv 0`$, $`Z(t) \not\equiv 0`$ on any open late interval (otherwise $`G \equiv 0`$ would force $`\sqrt{\lvert F\rvert}`$ to be affine on every support component while vanishing at both endpoints), so $`Z(t) \sim C_* t^{-m}`$ for a finite integer $`m \ge 4`$, $`C_* \neq 0`$, enforcing eventual late outflow on $`r = R`$ for every fixed $`F`$ under $`\epsilon^2(1 + t)^{m + 4} \to 0`$.
2. *(Single-sign outflow obstruction.)* Whenever $`F \ge 0`$ (or $`F \le 0`$) and $`F \not\equiv 0`$ on $`(a, b)`$, put $`x=h+s`$, $`h>b`$, $`I_p=\int |F|(F')^2 x^{-p}\,ds`$ and $`J_p=\int |F|^3 x^{-p-2}\,ds`$. The logarithmic Poincaré inequality $`I_p \ge [(p + 1)^2/9 + 4\pi^2/(9\ell^2)] J_p`$ ($`\ell = \log((h + b)/(h + a)) < \log 2`$ for $`h > b`$) yields $`Z < 0`$, $`Z' > 0`$, $`Z'' < 0`$ (or reversed signs for $`F \le 0`$). Thus for $`t > R + b`$, despite nonzero incoming amplitude $`Z(t + R) \neq 0`$, $`z_t z_r < 0`$ on $`r = R`$ and net energy flux is strictly **outward** on every fixed compact interval at sufficiently small $`\epsilon`$.
3. *(Genuine full-PDE energy reentry from two opposite-sign shells.)* Fix a nonzero smooth hump $`f \ge 0`$ and disjoint translates $`r_1 < r_2`$ ($`h = r_2 - r_1 > 0`$) inside $`(a, b) \subset (0, R)`$, and set $`F_\delta(s) = (1 - \delta)^{1/3} f(s - r_1) - f(s - r_2)`$ ($`0 < \delta < 1`$, $`C = 16\int f(f')^2 > 0`$, $`\xi = \delta t/h`$). Because the linear supports never intersect, cubic sources add linearly and interference occurs purely between returning tails:
   ```math
   [\epsilon^6]\dot{E}_R = 4\pi R^2 z_t(t, R) z_r(t, R) = \frac{320\pi}{3} C^2 R^3 t^{-11}\delta^2\bigl[(5/\xi - 1)(1 - 6/\xi) + O(\delta)\bigr],
   ```
   giving outflow on compact subintervals of $`0 < \xi < 5`$ and $`\xi > 6`$, and strict **inflow** on every closed subinterval of $`5 < \xi < 6`$. Using the full-PDE $`H^{10}`$ energy estimates $`E_{j - 2}(u - \epsilon w - \epsilon^3 z) \le C\epsilon^5(1 + t)^2`$ on $`0 \le t \le c_*/\epsilon^2`$, in the joint limit $`\delta \downarrow 0`$, $`\epsilon^2/\delta^9 \to 0`$, the exact full-PDE solution satisfies $`\dot{E}_R > 0`$ on every closed subinterval of $`5 < \xi < 6`$, with $`E_R / (\epsilon^6\delta^{12}) \to \frac{32\pi C^2 R^3}{3 h^{10}}(5/\xi - 1)^2/\xi^{10}`$ for fixed $`\xi \neq 5`$ (vs. $`E_R \asymp \epsilon^6\delta^{14}`$ at $`\xi = 5`$, so $`E_R(\xi = 6)/E_R(\xi = 5) \asymp \delta^{-2}`$ while the returned fraction of $`E_\infty`$ is $`O(\epsilon^4\delta^{12}) \to 0`$).

*Proof sketch.* Integration by parts on the past cone $`\rho = (t + s)/2`$ transforms $`P z`$ into $`Z(t)`$. For $`F \ge 0`$, substituting $`y = \log(h + s)`$ and $`U = F^{3/2} e^{-(p + 1)y/2}`$ gives $`I_p = \frac{4}{9}\int(U_y + \frac{p+1}{2} U)^2\,dy`$ and the Poincaré lower bound exceeds $`8/3, 4, 28/5`$ for $`p = 4, 5, 6`$. For $`F_\delta`$, the leading $`t^{-4}`$ coefficient cancels down to $`C\delta`$, balancing the $`-4 C h t^{-5}`$ shift term at $`\xi = 4, 5, 6`$ for $`Z, z_t, z_r`$. For the full PDE, $`g^{\mu\nu} - \eta^{\mu\nu} = O(\lvert\partial u\rvert^2)`$ gives $`\mathcal{E}_j' \le C\mathcal{E}_j^3`$ on $`t \le c_*/\epsilon^2`$ and remainder $`O(\epsilon^5 t^2) = o(\epsilon^3\delta^7)`$ whenever $`\epsilon^2/\delta^9 \to 0`$. $`\square`$

**Theorem 4.2 (Arbitrary Finite Prescribed Sequences of Flux Sign Reversals Without Boundary Data).**
*For any nonempty open interval $`I \subset (a, b)`$, any integer $`n \ge 1`$, any $`n`$ times $`t_1 < \cdots < t_n`$ with $`t_1 > 3R + b`$ and $`t_{i + 1} - t_i > 2R`$, and any prescribed nonzero sign sequence $`(\sigma_1, \dots, \sigma_n) \in \{\pm 1\}^n`$, there exists a single smooth compact outgoing profile $`F_\sigma`$ supported in $`I`$ and a threshold $`\epsilon_0 > 0`$ such that for all $`0 < \epsilon < \epsilon_0`$ the exact full-PDE solution satisfies $`\mathrm{sgn}\,\dot{E}_R(t_i) = \sigma_i`$ on open intervals around every $`t_i`$ (with zero free incoming wave on $`t = 0`$ and no boundary forcing on $`r = R`$). This achieves prescribed finite alternation by profile preparation rather than autonomous cycling: for every fixed profile, the leading late cubic flux eventually turns outward.*

*Proof sketch.* For the kernel $`k(t, R; s) = [(t + s - R)^{-3} - (t + s + R)^{-3}]/(6R)`$, the $`2n`$ rational functions $`\partial_t k(t_i, R; s)`$, $`\partial_R k(t_i, R; s)`$ have disjoint pole pairs $`-t_i \pm R`$ with opposite vs. equal leading coefficients at the fourth-order poles, hence are linearly independent on $`I`$. Choosing $`2n`$ nodes $`s_j \in I`$ with invertible evaluation matrix yields real weights $`a_j`$ matching target pairs $`(z_t, z_r)`$; smoothing with an even bump centred at zero via $`F_\sigma(s) = \sum_j (-a_j\sigma/C)^{1/3} f((s - s_j)/\sigma)`$ gives $`O(\sigma^2)`$ error from the $`(t + s)^{-6}`$ term, and small $`\epsilon`$ control transfers strict signs to exact $`\dot{E}_R`$. $`\square`$

### 4.2 Tier II — Verified Numerical Certificates (Package 376 `raw/data.json`, Tables 5–6)

All `12` exact `starts` states, the complete `many` linear system and `n = 96` Gauss–Legendre `trials`, and the coarse `n = 24` `study` block are recomputed independently in pure Python stdlib; the fine `n = 48, 96, 144` `study` blocks are audited directly against `packet_376/raw/data.json`.

**Table 5 (Package 376 — Outgoing-Shell Quadrature Convergence for $`n = 24, 48, 96, 144`$ and Two-Shell Energy Reentry at $`R = 3, n = 144`$ ).**
*Initial `starts` (`12` states at $`r \in \{0.81, 0.95, 0.98, 1, 1.02, 1.22\}`$, both modes; negative initial flux verified at $`r = 0.98`$): `D` `0` (float64 exact), `transport` $`\le 1.388 \times 10^{-17}`$, `characteristic` $`\le 3.331 \times 10^{-16}`$, `stress` $`\le 2.776 \times 10^{-17}`$, `radial` $`\le 3.071 \times 10^{-16}`$. Study convergence: `C` $`\le 1.768 \times 10^{-5}`$, `energy` $`\le 4.248 \times 10^{-6}`$, `source 24` $`\le 2.134 \times 10^{-5}`$, `source 48` $`\le 2.572 \times 10^{-10}`$, `source 96` $`\le 1.358 \times 10^{-11}`$, `source 144` $`\le 1.949 \times 10^{-12}`$, `moments 144` $`\le 2.221 \times 10^{-16}`$, `derivatives 144` $`\le 1.618 \times 10^{-6}`$, `rate` `0` (float64 exact), `boundary` $`\le 2.294 \times 10^{-13}`$, `late work` (at $`\delta = 0.0025`$) $`\le 1.248 \times 10^{-2}`$.*

| Block / Grid or $`\delta`$ | Col 1 ($`C`$ / $`E_R(\xi=5)`$) | Col 2 ($`E_\infty/\epsilon^2`$ / $`E_R(\xi=6)`$) | Col 3 (Max Source Diff / $`E_6 / E_5`$) | Col 4 (Inflow Integral) | Col 5 ($`E_R(\xi=6)/\delta^{12}`$) |
|---|---:|---:|---:|---:|---:|
| Grid `n=24` | `82.32530416` | `152.1259149` | `2.13379e-05` | `—` | `—` |
| Grid `n=48` | `82.32384909` | `152.1265621` | `2.57108e-10` | `—` | `—` |
| Grid `n=96` | `82.32384906` | `152.126561` | `1.35771e-11` | `—` | `—` |
| Grid `n=144` | `82.32384906` | `152.126561` | `1.94855e-12` | `—` | `—` |
| `delta=0.04` | `9.3019534e-21` | `5.6404838e-20` | `6.0637627` | `4.7102884e-20` | `0.00336199032` |
| `delta=0.02` | `6.2166103e-25` | `1.2673627e-23` | `20.386716` | `1.2051966e-23` | `0.00309414721` |
| `delta=0.01` | `3.9756122e-29` | `2.9566861e-27` | `74.370585` | `2.91693e-27` | `0.00295668608` |
| `delta=0.005` | `2.484644e-33` | `7.0485739e-31` | `283.68546` | `7.0237274e-31` | `0.00288709585` |
| `delta=0.0025` | `1.5346905e-37` | `1.6999784e-34` | `1107.7011` | `1.6984437e-34` | `0.0028520905` |

**Table 6 (Package 376 — Scaled Growth Rate $`\dot{E}_R/(\epsilon^6\delta^{13})`$ at $`n = 144`$ and Two-Time Prescribed Alternation at $`t = 13, 21`$ ).**
*Prescribed alternation (`many`, nodes $`s_j \in \{0.32, 1.04, 1.86, 2.64\}`$, target $`(1, 1, 1, -1)`$): condition number `778754.3227`, max $`\lvert a_j\rvert = 2.616913312 \times 10^{10}`$, linear `solve` $`\le 2.183 \times 10^{-11}`$, `residual` $`\le 2.911 \times 10^{-11}`$, `narrowest` ($`\sigma = 0.001`$) $`\le 2.368 \times 10^{-6}`$.*

| Block / $`\delta`$ or $`\sigma`$ | Col 1 ($`\xi=4`$ / $`z_t(13)`$) | Col 2 ($`\xi=5`$ / $`z_r(13)`$) | Col 3 ($`\xi=5.5`$ / $`z_t(21)`$) | Col 4 ($`\xi=6`$ / $`z_r(21)`$) | Col 5 ($`\xi=7`$) |
|---|---:|---:|---:|---:|---:|
| Rate `delta=0.04` | `-1.17559` | `0.00552594` | `0.00268975` | `-0.000850282` | `-0.001444` |
| Rate `delta=0.02` | `-1.46448` | `0.00333835` | `0.00322794` | `-0.000424751` | `-0.00135727` |
| Rate `delta=0.01` | `-1.63551` | `0.00183204` | `0.00345152` | `-0.000211952` | `-0.00131213` |
| Rate `delta=0.005` | `-1.72869` | `0.000959391` | `0.00354963` | `-0.000105823` | `-0.0012891` |
| Rate `delta=0.0025` | `-1.77735` | `0.000490889` | `0.00359495` | `-5.28668e-05` | `-0.00127747` |
| Alt `sigma=0.1` | `1.02368986` | `0.978694482` | `1.00017133` | `-0.99999214` | `—` |
| Alt `sigma=0.03` | `1.00213077` | `0.998083516` | `1.00001542` | `-0.999999293` | `—` |
| Alt `sigma=0.01` | `1.00023674` | `0.999787067` | `1.00000171` | `-0.999999921` | `—` |
| Alt `sigma=0.003` | `1.00002131` | `0.999980836` | `1.00000015` | `-0.999999993` | `—` |
| Alt `sigma=0.001` | `1.00000237` | `0.999997871` | `1.00000002` | `-0.999999999` | `—` |

---

<a id="p443"></a>
[Source 443](../studies/CVI.md#p443) · [Contents](#main)

## 7. Package 443: Four-Wave Resonant Exchange on a Rotor and Two Exact Cancellation Loci

### 7.1 Tier I — Exact Continuum Theorems (Package 443 `FRAME.md`, `VERTEX.md`, `BEAT.md`, `TIME.md`, `MEAN.md`, `REJECTED.md`)

On a spatially periodic cell (explicitly declared periodicity) over the uniform equatorial rotor $`N = (\cos f\cos\phi, \cos f\sin\phi, \sin f)`$ with background $`f = 0, \phi = at`$ ($`0 < a < 1, s = \sqrt{1 - a^2}, m = a/s, g = a/s^2`$), let $`W = \langle h - s - aq\rangle`$ be the conserved rotor-subtracted work per unit volume (Paper CV, Package `431`). Introducing graph coordinates $`\tau = (t - a\phi)/s, u = (\phi - at)/s`$ (invertible for $`1 + a u_\tau > 0`$) gives exact induced metric $`\tilde g = \eta + du^2 + df^2 - s^{-2}\sin^2 f(du + a\,d\tau)^2`$ and Taylor expansion ($`U = du, F = df`$):

```math
L_2 = -\tfrac{1}{2}(U^2 + F^2 + m^2 f^2), \qquad L_3 = -g f^2 \dot u, \qquad L_{22} = \tfrac{1}{2}(U\cdot F)^2 - \tfrac{1}{4}U^2 F^2 + \frac{f^2 U^2}{2 s^2} - m^2 f^2\bigl(\tfrac{1}{2}\dot u^2 + \tfrac{1}{4}U^2\bigr).
```

Phase waves have graph-frame dispersion $`w = \lvert k\rvert`$ and latitude waves $`w = \sqrt{\lvert p\rvert^2 + m^2}`$ (multiplied by $`s`$ in laboratory time). A nonzero phase wave cannot resonate with two latitude waves. The pure phase branch has no cubic interaction term. In the zero-mean-momentum sector the exact Noether constraint $`\langle L_{\dot u}\rangle = \langle q - ah\rangle/s = 0`$ fixes the mean phase drift $`\langle\dot u\rangle = g\langle f^2\rangle + O(\varepsilon^3)`$ (translating to the laboratory frame by adding $`a(I_u + I_f)`$ to the unshifted second-order laboratory mean velocity).

**Theorem 7.1 (Exact Marked Mixed Quartic Amplitude and Two Exact Cancellation Loci).**
For four incoming on-shell waves $`K_{1,2} = (w_{1,2}, k_{1,2})`$ (phase, $`K_{1,2}^2 = 0`$) and $`K_{3,4} = (w_{3,4}, k_{3,4})`$ (latitude, $`K_{3,4}^2 = -m^2`$) with $`\sum_{i=1}^4 K_i = 0`$, $`X = K_1\cdot K_3`$, $`Y = K_1\cdot K_4`$ ($`XY \neq 0`$ whenever $`w_1 w_2 \neq 0`$), eliminating the forced second-order response $`y_2 = D_0^{-1}\mathcal{E}L_3(y_1)`$ in $`\mathcal{A}_4 = \overline{L_4(y_1) + J\cdot D_0^{-1}J/2}`$ gives the exact combined mixed vertex $`M = M_{\mathrm{dir}} + M_{\mathrm{seq}}`$:
```math
M = 2(XY - m^2 w_1 w_2)\left(\frac{X + Y}{s^2 XY} - 1\right).
```
For two counter-propagating pairs $`K_{1,2} = (w, \pm k)`$ and $`K_{3,4} = (-w, \mp p)`$ with common frequency $`w = \lvert k\rvert = \sqrt{\lvert p\rvert^2 + m^2}`$ and transverse squared wavenumber $`b = \lvert p\rvert^2 - (k\cdot p)^2/w^2`$, this simplifies to
```math
M = 2 w^2 b\left(\frac{2}{a^2 + s^2 b} - 1\right),
```
which vanishes identically on **two exact cancellation loci** — collinear $`b = 0`$ (and indeed across all 1D mixed 4-wave encounters, even at unequal frequencies) and the oblique node $`s^2 b = 2 - a^2`$ — despite both direct and sequential pieces being individually nonzero on both loci, and changes sign across $`s^2 b = 2 - a^2`$.

**Theorem 7.2 (Slow-Time Work Exchange on a Fixed Periodic Cell and Analytic-Norm Justification).**
For perpendicular ($`p\ne0, p \perp k`$) or commensurate collinear ($`p \parallel k, 0 < \lvert p\rvert < \lvert k\rvert`$) counter-propagating standing pairs on a fixed periodic cell, no new 3-wave or 4-wave harmonics enter the resonant set at order $`\varepsilon^3`$, and the modulated amplitudes $`A_\pm, B_\pm(T)`$ ($`T = \varepsilon^2\tau`$) satisfy $`-2iw\,\partial_T C = \partial_{\bar C}\mathcal{A}_4`$ with $`I_f = 2w^2(\lvert B_+\rvert^2 + \lvert B_-\rvert^2)`$, $`I_u = 2w^2(\lvert A_+\rvert^2 + \lvert A_-\rvert^2)`$, $`Z = A_+ A_-\bar B_+\bar B_-`$:
```math
\partial_T I_f = -4w M\,\mathrm{Im}\,Z = -\partial_T I_u.
```
Using a normal-form cutoff at $`N_* = \kappa/\varepsilon`$ on the mean-subtracted state $`Y = (\lvert\nabla\rvert u, P_*\dot u, \Omega f, \dot f)`$ in shrinking analytic norms $`\lvert\cdot\rvert_{r(\tau)}`$ ($`r(\tau) = r_0 - L\varepsilon^2\tau \ge r_0/2`$), there exist $`T_0 > 0`$ and $`\varepsilon_0 > 0`$ (depending on $`a`$, cell periods, and initial amplitudes) such that for all $`0 \le t \le T_0/(s\varepsilon^2)`$, laboratory branch energies track the modulation ODE uniformly:
```math
W_j(t) = s\varepsilon^2 I_j(\varepsilon^2 s t) + O(\varepsilon^3), \qquad j \in \{u, f\}.
```
In particular, launching matched-budget opposite-phase pairs ($`A_\pm(0) = i, B_\pm(0) = e^{i\sigma\pi/4}, \sigma = \pm 1`$, identical pointwise initial $`h`$ and $`q`$, $`P = 0, Q_\perp = 0`$) transfers an $`O(1)`$ fraction of work in opposite directions with initial slow-time rates $`\partial_T I_f(0)=-4wM\sigma`$ and $`\partial_T I_u(0)=4wM\sigma`$ whenever $`M \neq 0`$, whereas on both cancellation loci ($`M = 0`$) the transfer remains $`O(\varepsilon^3)`$, and on pure-latitude initial data ($`A_\pm = 0`$) the forced phase branch stays $`O(\varepsilon^4)`$ in work despite a visible $`O(\varepsilon^2)`$ harmonic of amplitude $`g w/(2m^2)`$. $`\square`$

### 7.2 Tier II — Verified Numerical Certificates (Package 443 `raw/data.json`, Tables 15–16)

**100%** of closed-form identities across all `96` rows (`n = 9, 11`, both frames) AND `10` independent pure-stdlib 3D Fourier-grid complex-step Euler-projection runs at `n = 9` (all `5` geometries in both `graph` and `lab` frames at $`a = 0.6, \sigma = +1`$) are recomputed from scratch; the remaining `86` 3D FFT rows are audited directly against `packet_443/raw/data.json`.

**Table 15 (Package 443 — Graph-Frame Four-Wave Exchange Rates Across Five Geometries at Finest Grid $`n = 11`$ (`cases`)).**
*Demonstrates exact direct-vs.-sequential cancellation on `line` (`-16.23797632 + 16.23797632 = 0` at $`a = 0.6`$) and `node` (`-24.85922278 + 24.85922278 = 0`), sign reversal with phase $`\sigma = \pm 1`$ on `cross` (`-3.085215501` vs. `+3.085215501`) and `skew`, sign flip above the node (`+111.6360872` at $`a = 0.6`$, `+420.539085` at $`a = 0.8`$), and zero work rate on real phase ($`\sigma = 0`$) and pure-latitude starts ($`\sigma = 2`$). Audit maxima (`packet_443/raw/data.json`): `geometry` `0` (exact), `source` $`\le 3.614 \times 10^{-14}`$, `work sum` $`\le 2.729 \times 10^{-12}`$, `parts` $`\le 2.843 \times 10^{-14}`$, `rate` $`\le 2.274 \times 10^{-12}`$, `direct` $`\le 1.081 \times 10^{-12}`$, `sequential` $`\le 4.548 \times 10^{-13}`$, `zero` $`\le 4.548 \times 10^{-13}`$.*

| Kind | $`a`$ | $`\sigma`$ | $`w`$ | Direct | Sequential | Total $`\partial_T I_f`$ | $`\partial_T I_u`$ | Mean $`\dot u`$ | Forced Harm. |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `line` | `0.6` | `1` | `0.8660254038` | `-16.23797632` | `16.23797632` | `-2.131628207e-14` | `3.552713679e-15` | `3.75` | `0.7216878365` |
| `line` | `0.6` | `-1` | `0.8660254038` | `16.23797632` | `-16.23797632` | `1.065814104e-14` | `0` | `3.75` | `0.7216878365` |
| `cross` | `0.6` | `1` | `0.8660254038` | `-15.26369774` | `12.17848224` | `-3.085215501` | `3.085215501` | `3.75` | `0.7216878365` |
| `cross` | `0.6` | `-1` | `0.8660254038` | `15.26369774` | `-12.17848224` | `3.085215501` | `-3.085215501` | `3.75` | `0.7216878365` |
| `cross` | `0.6` | `0` | `0.8660254038` | `6.833168308e-16` | `-1.195804454e-15` | `-5.124876231e-16` | `1.366633662e-15` | `3.75` | `0.7216878365` |
| `cross` | `0.6` | `2` | `0.8660254038` | `6.833168308e-16` | `-6.833168308e-16` | `0` | `0` | `3.75` | `0.7216878365` |
| `node` | `0.6` | `1` | `1.767766953` | `-24.85922278` | `24.85922278` | `0` | `-7.105427358e-15` | `3.75` | `1.473139127` |
| `node` | `0.6` | `-1` | `1.767766953` | `24.85922278` | `-24.85922278` | `3.552713679e-15` | `2.131628207e-14` | `3.75` | `1.473139127` |
| `above` | `0.6` | `1` | `2.165063509` | `81.1898816` | `30.4462056` | `111.6360872` | `-111.6360872` | `3.75` | `1.804219591` |
| `above` | `0.6` | `-1` | `2.165063509` | `-81.1898816` | `-30.4462056` | `-111.6360872` | `111.6360872` | `3.75` | `1.804219591` |
| `skew` | `0.6` | `1` | `0.8660254038` | `-15.37195092` | `12.52643888` | `-2.845512041` | `2.845512041` | `3.75` | `0.7216878365` |
| `skew` | `0.6` | `-1` | `0.8660254038` | `15.37195092` | `-12.52643888` | `2.845512041` | `-2.845512041` | `3.75` | `0.7216878365` |
| `line` | `0.8` | `1` | `1.539600718` | `-162.1966188` | `162.1966188` | `-5.684341886e-14` | `-8.526512829e-14` | `8.888888889` | `0.9622504486` |
| `line` | `0.8` | `-1` | `1.539600718` | `162.1966188` | `-162.1966188` | `5.684341886e-14` | `8.526512829e-14` | `8.888888889` | `0.9622504486` |
| `cross` | `0.8` | `1` | `1.539600718` | `-144.8956462` | `121.6474641` | `-23.24818203` | `23.24818203` | `8.888888889` | `0.9622504486` |
| `cross` | `0.8` | `-1` | `1.539600718` | `144.8956462` | `-121.6474641` | `23.24818203` | `-23.24818203` | `8.888888889` | `0.9622504486` |
| `cross` | `0.8` | `0` | `1.539600718` | `1.093306929e-14` | `-1.229970295e-14` | `-1.366633662e-15` | `-1.503297028e-14` | `8.888888889` | `0.9622504486` |
| `cross` | `0.8` | `2` | `1.539600718` | `1.093306929e-14` | `-5.466534646e-15` | `5.466534646e-15` | `0` | `8.888888889` | `0.9622504486` |
| `node` | `0.8` | `1` | `2.357022604` | `-186.2338848` | `186.2338848` | `0` | `8.526512829e-14` | `8.888888889` | `1.473139127` |
| `node` | `0.8` | `-1` | `2.357022604` | `186.2338848` | `-186.2338848` | `4.547473509e-13` | `0` | `8.888888889` | `1.473139127` |
| `above` | `0.8` | `1` | `2.886751346` | `192.4500897` | `228.0889952` | `420.539085` | `-420.539085` | `8.888888889` | `1.804219591` |
| `above` | `0.8` | `-1` | `2.886751346` | `-192.4500897` | `-228.0889952` | `-420.539085` | `420.539085` | `8.888888889` | `1.804219591` |
| `skew` | `0.8` | `1` | `1.539600718` | `-146.8179765` | `125.123106` | `-21.6948705` | `21.6948705` | `8.888888889` | `0.9622504486` |
| `skew` | `0.8` | `-1` | `1.539600718` | `146.8179765` | `-125.123106` | `21.6948705` | `-21.6948705` | `8.888888889` | `0.9622504486` |

**Table 16 (Package 443 — Laboratory-Frame Cross-Check and Noether-Integral Mean-Velocity Translation at $`n = 11`$ (`cases`)).**
*Individual direct and sequential pieces depend on coordinates (even flipping sign on `above`), yet total exchange rates agree across both frames to $`\le 2.956 \times 10^{-12}`$, and translating the zero-mode integral $`\langle L_{\dot u}\rangle = \langle q - ah\rangle/s = 0`$ converts the unshifted lab mean `old` (`0.15` at $`a = 0.6`$, `cross`) to the exact graph-frame mean `3.75` (`8.888888889` at $`a = 0.8`$) without altering total exchange (`unchanged` $`\le 9.095 \times 10^{-13}`$). Audit maxima (`packet_443/raw/data.json`): `mean` $`\le 1.244 \times 10^{-14}`$, `translation` $`\le 7.106 \times 10^{-15}`$, `unchanged` $`\le 9.095 \times 10^{-13}`$, `harmonic` $`\le 3.331 \times 10^{-15}`$, `clocks` $`\le 2.956 \times 10^{-12}`$, `grid` $`\le 2.956 \times 10^{-12}`$.*

| Kind | $`a`$ | $`\sigma`$ | Direct | Sequential | Total $`\partial_T I_f`$ | Unshifted Mean | Translated Mean | Forced Harm. |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `line` | `0.6` | `1` | `-19.04389863` | `19.04389863` | `-3.552713679e-15` | `0.15` | `3.75` | `0.7216878365` |
| `line` | `0.6` | `-1` | `19.04389863` | `-19.04389863` | `7.105427358e-15` | `0.15` | `3.75` | `0.7216878365` |
| `cross` | `0.6` | `1` | `-18.06962005` | `14.98440455` | `-3.085215501` | `0.15` | `3.75` | `0.7216878365` |
| `cross` | `0.6` | `-1` | `18.06962005` | `-14.98440455` | `3.085215501` | `0.15` | `3.75` | `0.7216878365` |
| `cross` | `0.6` | `0` | `0` | `-3.416584154e-16` | `-3.416584154e-16` | `0.15` | `3.75` | `0.7216878365` |
| `cross` | `0.6` | `2` | `1.366633662e-15` | `0` | `1.366633662e-15` | `1.95` | `3.75` | `0.7216878365` |
| `node` | `0.6` | `1` | `-124.2961139` | `124.2961139` | `0` | `-11.25` | `3.75` | `1.473139127` |
| `node` | `0.6` | `-1` | `124.2961139` | `-124.2961139` | `0` | `-11.25` | `3.75` | `1.473139127` |
| `above` | `0.6` | `1` | `-192.8259688` | `304.462056` | `111.6360872` | `-18.75` | `3.75` | `1.804219591` |
| `above` | `0.6` | `-1` | `192.8259688` | `-304.462056` | `-111.6360872` | `-18.75` | `3.75` | `1.804219591` |
| `skew` | `0.6` | `1` | `-18.17787323` | `15.33236118` | `-2.845512041` | `0.15` | `3.75` | `0.7216878365` |
| `skew` | `0.6` | `-1` | `18.17787323` | `-15.33236118` | `2.845512041` | `0.15` | `3.75` | `0.7216878365` |
| `line` | `0.8` | `1` | `-250.7775989` | `250.7775989` | `-8.526512829e-14` | `-6.281481481` | `8.888888889` | `0.9622504486` |
| `line` | `0.8` | `-1` | `250.7775989` | `-250.7775989` | `2.842170943e-14` | `-6.281481481` | `8.888888889` | `0.9622504486` |
| `cross` | `0.8` | `1` | `-233.4766263` | `210.2284442` | `-23.24818203` | `-6.281481481` | `8.888888889` | `0.9622504486` |
| `cross` | `0.8` | `-1` | `233.4766263` | `-210.2284442` | `23.24818203` | `-6.281481481` | `8.888888889` | `0.9622504486` |
| `cross` | `0.8` | `0` | `1.77662376e-14` | `-2.733267323e-15` | `1.503297028e-14` | `-6.281481481` | `8.888888889` | `0.9622504486` |
| `cross` | `0.8` | `2` | `5.466534646e-15` | `1.639960394e-14` | `2.186613859e-14` | `1.303703704` | `8.888888889` | `0.9622504486` |
| `node` | `0.8` | `1` | `-931.1694238` | `931.1694238` | `0` | `-26.66666667` | `8.888888889` | `1.473139127` |
| `node` | `0.8` | `-1` | `931.1694238` | `-931.1694238` | `2.273736754e-13` | `-26.66666667` | `8.888888889` | `1.473139127` |
| `above` | `0.8` | `1` | `-1860.350867` | `2280.889952` | `420.539085` | `-44.44444444` | `8.888888889` | `1.804219591` |
| `above` | `0.8` | `-1` | `1860.350867` | `-2280.889952` | `-420.539085` | `-44.44444444` | `8.888888889` | `1.804219591` |
| `skew` | `0.8` | `1` | `-235.3989566` | `213.7040861` | `-21.6948705` | `-6.281481481` | `8.888888889` | `0.9622504486` |
| `skew` | `0.8` | `-1` | `235.3989566` | `-213.7040861` | `21.6948705` | `-6.281481481` | `8.888888889` | `0.9622504486` |

---

<a id="p550"></a>
[Source 550](../continuation.md#p550) · [Contents](#main)

## 550. Repeated exchange along three axes

For the specified small six-component periodic preparation the slow variable is $`\epsilon^2 k^3 t`$. The cross coefficient is $`2/k^2-1`$ for orthogonal directions and 3 for common directions. These coincide at $`k=1/\sqrt2`$. For the symmetric reduction of unit total, write $`y=(1-x)/2`$, $`\delta=2(\arg B-\arg A)`$. Then $`H=x^2+5y^2+6xy\cos\delta`$, $`x'=-6x(1-x)\sin\delta`$, $`\delta'=5-9x+6(2x-1)\cos\delta`$. Eliminating the angle gives $`(x')^2=4(H_+-H)(H-H_-)`$ with $`H_+=5/4+x/2-3x^2/4`$, $`H_-=5/4-11x/2+21x^2/4`$. Starting at $`x=1/2,\delta=0`$, solve $`H_+=H`$ and integrate one round trip. The cosine substitution removes the endpoint singularities. The script recomputes the roots and period. The lift requires small smooth data at fixed scale and $`\epsilon^2 k^3 t\le c_*\log(1/\epsilon)`$. This allows a growing number of exchanges as amplitude decreases. Perpetual recurrence at fixed amplitude remains open.

<a id="p578"></a>
[Source 578](../recent.md#p578) · [Contents](#main)

## 578. When can a group be replaced by one number?

Co-propagating equatorial profiles have an additive transmitted linear response at fixed external geometry. Mixed responses of two oblique latitude inputs can distinguish groups with the same integrated linear cost. In the axial test the additional contribution cancels.

<a id="p607"></a>
[Source 607](../recent.md#p607) · [Contents](#main)

## 607. A return inside a spreading envelope

Two overlapping small waves with common carrier admit a slow description on times of order the squared width. Internal contrast and its current nearly recur, and the nonlinear interaction shifts the turn time. The central second moment of all the work grows on the same interval for this family. The contrast is insufficient to identify a bound state.

<a id="p609"></a>
[Source 609](../recent.md#p609) · [Contents](#main)

## 609. Holding a sign over an exterior turn

On a fixed rotating exterior a smooth probe of size R can detect a temporal row perturbation of order R^(−3/2) and a temporal area component of order R^(−5/2) at one time with bounded work. Keeping the same signed thresholds for a fixed half-turn or longer costs work of order √R. At bounded work the smaller order R^(−3) remains attainable over a fixed number of turns.
