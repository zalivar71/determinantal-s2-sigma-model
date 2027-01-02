# S2D-01 · Reference states and changes of frame

### Reading through 1105 · Which frame carries a sign?

The two endpoint cones constrain preparation time from both ends (1103). A new steady rate cannot be inserted across an arbitrary smooth seam (1100).

Changing the remote data at one instant gives a new initial value problem. Time in such a branch must be reported separately.

In the four-tube comparison reversing the supplied rotation exchanges the outcomes of two orders. Each evolution starts separately. Continuation across a rate change remains open.

Studies 962–963 distinguish an arbitrarily long finite preparation from a single history that persists for all times. A larger transverse support can carry a larger cost.

For a nonconstant rigid translator of finite work with rotating limit 0 < a < 1 and uniform far-field falloff of the map and first derivatives, the moving branch requires 0 < v < √(1−a²). This bound supplies no preferred speed.

Use a rotating exterior of rate a about the third axis. Write U = R₃(−at)N and p = R₃(−at)Π. The cross product transforms by the same rotation. The first two components of U × p, combined as a complex number, must be multiplied by exp(iat) before summing in the fixed frame. For integrable transverse current with no boundary flux the full fixed-frame sum is constant.

An exact global return after T, up to spatial translation and a height reflection of sign σ, then requires (1 − σ exp(iaT)) C₀ = 0 for initial transverse sum C₀. This condition is empty at C₀ = 0. A moving aperture needs its own flux balance. A sign measured on an aperture cannot be promoted to a new conserved integral by changing frames. At one instant two currents can have matching centre speeds and opposite intrinsic moments. Fix a common origin before comparing their first moments.

An exterior rate labels the prepared data. Signed excess inside a moving region can change even after the uniform reference has returned. [Joint-origin test](origin.md)

**[Transfer test](transfer/README.md)** · Exchange two remote profiles. Check the local return of both rate and gradient in a separate reference history.

**Environment supplement.** The divergence of q(t,x)(t,x)/τ on a proper-time profile is q′ + 3q/τ. A constant laboratory rate and a conserved τ³q thus refer to different data and slicings. Identify the slice before transporting a scale. [Derivation and scope](variation/README.md).

[Common input and balances](base/CORE.md) · [Calculations](base/NUMERICS.md) · [All studies](studies.md) · [Nine records](records.md)

A constant exterior, a revolving exterior and a travelling exterior give different answers to the question of what is at rest. We first calculate their local spectra, then construct a stationary modulation in one moving frame and finish with the subtraction needed for two-region measurements.

[Conditions and dependencies](DEPENDENCIES.md) · [Reading order](README.md)

<a id="s1.1"></a>
## 1.1 · Which uniform states solve the equation?

**Identity** · specified uniform great-circle reference with absolute rate below one.

Previous steps [0.2](00-field.md#s0.2). Common results B, C.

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

Further arguments with their own hypotheses · [261](studies/LXX.md#p261)

<a id="s1.2"></a>
## 1.2 · What does a change of frame preserve?

**Construction** · translation invariance in two directions and work per area · great-circle restriction.

Previous steps [1.1](01-medium.md#s1.1). Common results B, C.

On a great circle of phase $`\phi`$ the equation becomes $`\partial_t(\phi_t/\sqrt D)=\partial_z(\phi_z/\sqrt D)`$, $`D=1+\phi_z^2-\phi_t^2`$. Choose $`\phi=t-\int_0^z w(u)\,du`$ with $`w>0`$ smooth and equal to $`k\in(0,1)`$ off a compact interval. Then $`D=w^2`$, the temporal term is stationary and the spatial quotient is identically $`-1`$. Thus an arbitrary such modulation persists in these coordinates. If one also wants equal phases on both sides, impose $`\int(w-k)\,dz=0`$ modulo $`2\pi`$.

For constant $`w=k`$, the longitudinal line element is $`-2k\,dt\,dz+(1+k^2)dz^2`$. Its speeds are $`0`$ and $`2k/(1+k^2)`$. The coordinate $`t'=(t-kz)/\sqrt{1-k^2}`$ gives a uniform rate $`\sqrt{1-k^2}`$ in the boosted frame. A stationary pattern here extends over the entire transverse plane. Its excess per area is not a localized three-dimensional rest energy.

**Boundary.** Only a per-area disturbance on an assigned exterior.

Further arguments with their own hypotheses · [280](studies/LXXV.md#p280)

<a id="s1.3"></a>
## 1.3 · Do equal means imply equal response?

**Counterexample** · translation invariance in two directions and work per area · great-circle restriction.

Previous steps [1.2](01-medium.md#s1.2). Common results B, C.

A simple diagnostic of information lost by averaging comes from the same exact family. In an interval of length $`L`$ fix the mean of $`w`$ at $`k`$. The pointwise axial density is $`1/w`$. Its excess integral is
```math
\int(1/w-1/k)\,dz=\int\frac{(w-k)^2}{k^2w}\,dz.
```
The cancelled first moment does not cancel the second reading. Conversely, rearrange disjoint smooth bumps while preserving all values and their multiplicities. Every integral of a local function of $`w`$ is unchanged but the order sampled by a moving probe changes. A stability conclusion would require linearizing about the actual profile and specifying the allowed perturbations. Study 324 treats a distinct compensated preparation. No growth rate for the present example is inferred from it.

**Boundary.** An integral does not reconstruct an ordered profile.

Further arguments with their own hypotheses · [324](studies/LXXXVI.md#p324) · [542](continuation.md#p542) · [543](continuation.md#p543)

<a id="s1.4"></a>
## 1.4 · What is finite after subtraction?

**Identity** · moving boundaries, finite integrals and valid traces · same subtraction on both sides.

Previous steps [0.4](00-field.md#s0.4). Common results C.

For a fixed rotation axis $`u`$, $`q=u\cdot(N\times\Pi)`$ and $`j_i=-u\cdot(N\times\Lambda G_i)`$ satisfy a local conservation law because $`(VV^T-\sum_iG_iG_i^T)\Lambda`$ is symmetric. Subtract another solution and multiply the charge law by a constant $`a`$. The resulting density and flux are $`w=\Delta e-a\Delta q`$ and $`F=\Delta S-a\Delta j`$. Replacing $`a`$ by a varying field produces the source $`-a_t\Delta q-\nabla a\cdot\Delta j`$. Even the constant subtraction only makes sense globally after checking the tails.

In 551 the mechanical flux vanishes, so the change of relative work in a fixed interval is $`a[\Delta j]_{\rm left}^{\rm right}`$. A nonzero change is possible with no mechanical energy crossing. The result for this open line has finite work per transverse area in a planar extension. Sections 9.4 and 10.2 give two checks on what can be inferred from this measurement.

**Boundary.** Separate convergence, and the connection between different exteriors, require proof.

Further arguments with their own hypotheses · [520](studies/CXVI.md#p520) · [540](studies/CXVIII.md#p540) · [541](studies/CXVIII.md#p541) · [551](continuation.md#p551)

<a id="s1.5"></a>
## 1.5 · Which time does a background select?

Prior steps · [0.6](00-field.md#s0.6) · [1.1](01-medium.md#s1.1)

An imposed equatorial exterior has a signed rate a in radians per unit time. In turns use $`a/(2\pi)`$ and conjugate density $`2\pi q`$. Their product and the available work agree. Write $`c=\sqrt{1-a^2}`$, the quantity denoted by $`s`$ in §1.1. The two linear branches satisfy $`\omega^2=c^2|k|^2`$ and $`\omega^2=a^2+c^2|k|^2`$. Thus $`c/|a|`$ compares terms in the second dispersion relation. It diverges on approaching rest and cannot serve as a fixed calibration across exteriors. In particular a peak in a rotating experiment and a crossing of a spatially twisted initial state do not by themselves define successive stages of one history. Test the latter by evolving one common initial state and monitoring all spatial components of the phase gradient. An axial component alone can fall while a transverse component grows.

**Limit.** No common exterior or clock is selected by these examples.

Further arguments with their own hypotheses · [557](recent.md#p557) · [558](recent.md#p558) · [576](recent.md#p576)

<a id="s1.6"></a>
## 1.6 · Which field has its own initial data?

Prior steps · [0.3](00-field.md#s0.3) · [1.3](01-medium.md#s1.3) · [1.4](01-medium.md#s1.4)

Start with a smooth map N and tangent momentum Π. On the regular branch the inverse gives the velocity. The induced metric and the oriented area $`F_{\mu\nu}=N\cdot(N_\mu\times N_\nu)`$ can then be read without prescribing another initial value. In a tangent frame write $`dN=e_1 u+e_2 v`$ with the orientation chosen consistently. Thus $`F=u\wedge v`$, $`F\wedge F=0`$ and $`dF=0`$ by pullback. With temporal components U and cyclic spatial components B this gives $`U\cdot B=0`$.

Averages of products need not be products of averages. For example, averaging the simple forms $`dt\wedge dx`$ and $`dy\wedge dz`$ gives a form whose square is nonzero. This is an algebraic example. Realization by a smooth map in a fixed window and the compactness result for a limiting spacetime measurement are separate assertions in 608.

Keep the centre convention fixed. For W=E−aQ the unnormalized first moment is $`M_W=M_E-aM_Q`$. When the denominators are nonzero, $`X_W-X_E=a(QX_E-M_Q)/W`$. Redistribution of the axial density can move the two readings in opposite directions. A single projected centre cannot define the motion of the entire map.

**Limit.** Coarse data can lose local constraints. A family of six independent readings does not establish six independent local variables.

Further arguments with their own hypotheses · [606](recent.md#p606) · [608](recent.md#p608)


<a id="s1.7"></a>
## 1.7 · When does translation measure the axial excess?

Prior steps · [1.4](01-medium.md#s1.4) · [10.12](10-tests.md#s10.12)

Let the integrated excess of laboratory energy be E. Suppose the longitudinal first moment exists, the boundary term vanishes and a complete return translates the field by L in time τ, allowing rotation about the same axis. By the energy balance its first moment changes by $`P\tau`$ for the conserved longitudinal momentum P. By translation it changes by $`EL`$. Thus $`P=Ev`$ for $`v=L/\tau`$. If the family continues differentiably through rest at fixed a, with sufficiently rapid decay, then
```math
 M_\parallel=(\partial_v P)_0=E_0=W_0+aQ_0 .
```
A speed inferred from one instantaneous work centroid need not be v. The carrier may exchange work with its exterior and the two moments may move differently.

For fixed nonzero a, if all states also share one ratio $`W_0/M_\parallel=c`$, then $`Q_0/M_\parallel=(1-c)/a`$. Hence different positive masses and equal nonzero absolute moments cannot coexist with those assumptions. This is an exclusion of a joint hypothesis. No universal ratio has been derived. At a=0 the identity cannot read the sign.

When the longitudinal boundary contribution is nonzero write $`P^*(v)=vE^*(v)+B_{\rm tail}(v)`$. Differentiating adds $`B'_{\rm tail}(0)`$ even if the boundary value itself vanishes at rest. The compensated and uncorrected momenta must be distinguished. Never combine a derivative from one exterior with a return on another.

**Limit.** Differentiability through rest, finite first moments or justified cutoffs and full compatible recurrence are hypotheses. No such family is constructed by this identity.

Further arguments with their own hypotheses · [622](recent.md#p622)
