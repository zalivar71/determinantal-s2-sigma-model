# S2D-02 · Waves, fronts and packets

### Reading through 1105 · What survives a common front?

The outgoing signal depends on the earlier configuration. A clipped observation window cannot determine the origin of its work (1105).

Equal incoming paths can have zero first response and leave a nonzero response after meeting. Removing the endpoint contribution still leaves a leading term for the circular family.

The two transverse displacements in the smooth launch have distinct reflection characters. Symmetry fixes sign changes without requiring nonzero amplitudes.

Studies 947–949 test outgoing signals and the limits of matching one-point data. Equal local statistics need not give the same transmitted probe.

For successive linear transfers A and B the difference between the two orders on a probe u is (BA−AB)u. A readout can annihilate this vector even when the maps fail to commute.

For two disjoint inputs A and B on one exterior evaluate ΔY = Y(A,B) − Y(A,0) − Y(0,B) + Y(0,0). At leading order a small time displacement δ of a passing signal produces −δY′. Its integral over a complete front vanishes if the endpoint values agree. Its first time moment can remain nonzero by integration by parts. A peak in a restricted time window therefore needs a delayed single-input control.

In the weak rotating construction with two transverse inputs, a generated common phase contributes to the slower output even without a supplied initial phase perturbation. An output that spreads can change its centre velocity. This is insufficient to identify a localized receiver. Check residence in balls of fixed size separately. The number of measured amplitudes need not equal the dimension of a propagating sector. Change the direction of observation and test the rank again.

An arrival delay can change an instantaneous difference. Test a symmetry-forbidden component separately from the travel time. [Joint-origin test](origin.md)

**[Transfer test](transfer/README.md)** · Identical angular rates along one measured direction do not settle the limit of vanishing wave number.

**Environment supplement.** For two tangent modes measured at the same positive k, k times the square root of the squared frequency ratio minus one gives the magnitude of the axial density. The sign needs a separate orientation measurement. A common time conversion cancels. [Derivation and scope](variation/README.md).

[Common input and balances](base/CORE.md) · [Calculations](base/NUMERICS.md) · [All studies](studies.md) · [Nine records](records.md)

The elementary exact front makes a useful control. It lets us calculate transport without scattering, demonstrate how cancellation can conceal structure and determine precisely what must change before a confined wave could be inferred.

[Conditions and dependencies](DEPENDENCIES.md) · [Reading order](README.md)

<a id="s2.1"></a>
## 2.1 · Can a front propagate without a distinguished curve?

**Construction** · translation invariance in two directions and work per area · dependence on the specified null coordinate.

Previous steps [0.2](00-field.md#s0.2). Common results B, C.

Let $`u=t-z`$ and let $`U`$ be any smooth spherical path constant outside a finite interval. Set $`N=U(u)`$. We have $`V=U'`$, $`G_z=-U'`$, $`M=I`$ and $`D=1`$. The two projected second derivatives cancel, including the terms normal to the sphere. The exact solution has
```math
\Pi=U',\qquad e=S_z=|U'|^2,\qquad q=j_z=u_0\cdot(U\times U')
```
for a fixed axis $`u_0`$. Integrating gives finite work per unit area. Multiplying by the area of a growing transverse disk makes the full work diverge for a nonconstant path. Cutting off the path in that disk introduces extra derivatives and ceases to be this solution.

**Boundary.** Total work diverges in an infinite transverse plane.

Further arguments with their own hypotheses · [261](studies/LXX.md#p261)

<a id="s2.2"></a>
## 2.2 · Can a handed pattern have zero total integral?

**Construction** · translation invariance in two directions and work per area · dependence on the specified null coordinate.

Previous steps [2.1](02-waves.md#s2.1). Common results B, C.

Consider a pulse $`U=(\sin f,0,\cos f)`$, with $`f`$ increasing smoothly from zero to $`2\pi`$ and flat at both ends. Its integrated vector charge per area is $`2\pi e_2`$. Concatenate three disjoint copies rotated about $`e_3`$ by $`0,2\pi/3,4\pi/3`$. They join at the same constant value with all derivatives matching. Since the three rotated $`e_2`$ vectors sum to zero, the integrated charge vanishes. The work is three times the work of one pulse. Reversing the order keeps the scalar work trace for equally spaced identical pulses and changes the ordered list of vector readings.

The construction cancels an integral over the pulse. It does not cancel the instantaneous section current. The stronger section-neutral construction and the distinction between homotopy of data and time evolution in 278 require a transverse map. The two tests must be reported separately.

**Boundary.** Integrated cancellation is weaker than section neutrality.

Further arguments with their own hypotheses · [278](studies/LXXV.md#p278)

<a id="s2.3"></a>
## 2.3 · Which wave already has a support?

**Construction** · open transverse plane and prescribed support, with axial period where stated · dependence on the specified null coordinate.

Previous steps [2.1](02-waves.md#s2.1). Common results B, C, E.

A second exact family helps identify what a support contributes. Write $`N=R_3(\psi(t-z))m(x,y)`$ with $`m`$ a smooth conformal harmonic map of positive orientation. In the tangent frame $`\sum_{i=x,y}G_iG_i^T=jI`$, where $`j=|m_x|^2`$. The null derivatives cancel in $`M`$, so $`M=(1+j)I`$ and $`\Lambda=I`$. The equation reduces to the transverse harmonic map equation at each $`u`$. Put $`I_m=\int(1-m_3^2)\,dxdy`$. For a compactly supported $`\psi'`$ the added work is $`I_m\int(\psi')^2du`$ and the axial charge is $`I_m\int\psi'\,du`$, provided $`I_m`$ is finite.

The unperturbed section itself costs $`4\pi d`$ per unit length at degree $`d`$. Neither finiteness of this difference nor the pulse speed pays for an infinite column. Study 211 instead fixes a periodic support and a relation between two small parameters. Its expansion cannot be interchanged with this open-plane construction.

**Boundary.** The prescribed support is part of the input.

Further arguments with their own hypotheses · [211](studies/LVIII.md#p211) · [342](studies/XCI.md#p342)

<a id="s2.4"></a>
## 2.4 · Can an outgoing front replenish the interior?

**Counterexample** · great-circle restriction · translation invariance in two directions and work per area.

Previous steps [2.1](02-waves.md#s2.1). Common results B.

Take two pulses on the same null coordinate with disjoint supports. Their support intervals translate together and the gap between them never closes. They cannot produce an incoming front by this mechanism. For a counterpropagating control on a great circle choose $`\phi=F(t-z)+G(t+z)`$. Then $`D=1-4F'G'`$. On overlap the nonlinear residual after multiplication by $`D^{3/2}`$ is $`4[(F')^2G''+(G')^2F'']`$. Even admissible overlapping data generally do not evolve as a linear superposition.

To claim inward replenishment integrate the signed flux through a specified surface. Distinguish an inward crossing generated after emission from an incoming branch already present in the data. A radial outgoing shell (376) and a periodic multiplet (550) have different geometries and different contact mechanisms.

**Boundary.** A nonlinear residual does not predict an outgoing component.

Further arguments with their own hypotheses · [376](studies/XCVIII.md#p376) · [443](studies/CVI.md#p443) · [550](continuation.md#p550)

<a id="s2.5"></a>
## 2.5 · When does one scalar describe a whole group?

Prior steps · [1.5](01-medium.md#s1.5) · [2.1](02-waves.md#s2.1)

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

Further arguments with their own hypotheses · [578](recent.md#p578)

<a id="s2.6"></a>
## 2.6 · What survives a change of scale and duration?

Prior steps · [1.6](01-medium.md#s1.6) · [1.5](01-medium.md#s1.5) · [2.5](02-waves.md#s2.5)

Keep a fixed rotating exterior, 0<a<1. Use a smooth spatial average with fixed test shape dilated by R. Distinguish the perturbation of the temporal row of $`\sqrt D\,g^{-1}`$ from the oriented area $`F_{0i}`$. For the two leading one-time thresholds in 609 the respective orders are $`R^{-3/2}`$ and $`R^{-5/2}`$. At bounded work the leading area contribution reverses sign after a half-turn. The row can change very little. Requiring both original signed thresholds throughout a fixed interval of at least a half-turn raises the minimum work to order $`R^{1/2}`$. Requiring only a persistent sign allows an area signal of order $`R^{-3}`$ at bounded work. Scaling orders alone do not supply exact ratios at finite R.

Now change the preparation. In 607 the wave amplitude scales as the inverse width and the observation time as its square. An internal contrast and its current almost repeat. To test size one must instead integrate $`|x-X_W|^2 w/W`$ over all space, including outgoing work. That quantity grows on the stated slow interval. The two examples show why the aperture, observation time and choice of component must travel with the exponent.

**Limit.** The orders are conditional on the specified probes and families. They are not point-source force exponents.

Further arguments with their own hypotheses · [607](recent.md#p607) · [609](recent.md#p609)
