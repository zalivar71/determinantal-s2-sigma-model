# S2D-04 · Transitions, layers and local returns

### Reading through 1105 · What crosses a moving boundary?

Two distinct nontrivial rigid rotations cannot in general be patched across a smooth interface. A time-dependent transition region is a separate problem (1100).

In a separate trim, the range of the stock between 10 and 24 falls below one percent of its mean for two late windows. This does not select a natural period.

One can add three separate regional responses. In the repeated test this reproduces one current combination much better than it reproduces a radius. A joint transfer remains a separate operation.

Studies 950–953 separate an observed response from its cause. Compare joint and separate transfers before treating two layers as additive.

A smooth cut at 14 with width 2 retains the mixed signal in twelve comparisons. At width 4 only five survive. Both the radius and the interpolation enter the test.

For ∂t q + div j = 0 and a smooth compact mask χ(x − X(t)), integrate by parts to get d∫χq/dt = ∫∇χ·j − X′·∫q∇χ. The two terms distinguish current through the mask from the effect of translation. Subtract a constant exterior from q before integrating and keep the sign convention fixed. For a changing radius include its explicit mask derivative.

For two conserved densities a surface comoving with both must satisfy j₁·ν = vₙq₁ and j₂·ν = vₙq₂ pointwise. Elimination gives q₂ j₁·ν = q₁ j₂·ν. At a zero of one density check the original normal current directly. Instantaneous compatibility does not produce a closed surface for a whole time interval. If the two angular rates match on a circle but only one radial flux vanishes, no common motion of both densities follows from the angular condition alone.

Order of incidence can change the next recorded onset at fixed total initial work. A local reading need not remain on the same side of zero. [Joint-origin test](origin.md)

**[Transfer test](transfer/README.md)** · At time 64 the sign at radius 8 distinguishes histories. At 16 both signs agree.

**Environment supplement.** Keep the far subtraction fixed through a transition. A reference with identical energy density and different axial density gives a work difference of −cΔq at reference rate c. A growing region can collect work without trapping it in a bounded part. [Derivation and scope](variation/README.md).

[Common input and balances](base/CORE.md) · [Calculations](base/NUMERICS.md) · [All studies](studies.md) · [Nine records](records.md)

A layer can be held by its ends, travel along a prescribed exterior or recur on a restricted symmetry class. The distinction matters even before taking a spectrum. We start with the smallest boundary problem and follow its changes of admissible variation.

[Conditions and dependencies](DEPENDENCIES.md) · [Reading order](README.md)

<a id="s4.1"></a>
## 4.1 · How many stationary joins are admissible?

**Construction** · great-circle restriction · fixed endpoints and chosen lift.

Previous steps [0.2](00-field.md#s0.2). Common results B.

On a static great circle with coordinate $`z\in[0,L]`$ write $`N=(\cos\phi,\sin\phi,0)`$. For a chosen lift of the endpoints the functional is $`\int(\sqrt{1+\phi_z^2}-1)dz`$. Its first integral $`\phi_z/\sqrt{1+\phi_z^2}`$ is strictly increasing in $`\phi_z`$, so the stationary lift is affine. The second variation at slope $`c`$ is $`\int |\delta\phi_z|^2(1+c^2)^{-3/2}dz`$. It is positive at fixed endpoints within this lift. Distinct signed lifts connecting antipodal data can have the same energy.

Now allow the latitude $`f`$. The quadratic form becomes proportional to $`\int(f_z^2-c^2f^2)dz`$ in that direction. Taking $`f=\sin(\pi z/L)`$ exhibits a negative direction for $`|c|L>\pi`$ and a zero direction at equality. Thus the original positivity did not settle unrestricted stability. The two continued arcs of 220 and 222 use a different periodic variational class and a positive correction. The elementary interval argument illustrates the distinction without claiming their existence in the pure limit.

**Boundary.** The lift and its endpoints restrict the competitors.

Further arguments with their own hypotheses · [220](studies/LX.md#p220) · [222](studies/LXI.md#p222)

<a id="s4.2"></a>
## 4.2 · Can a return be unstable?

**Construction** · specified uniform great-circle reference with absolute rate below one · translation invariance in two directions and work per area.

Previous steps [1.1](01-medium.md#s1.1). Common results B, C.

On a revolving background choose at $`t=0`$ the equatorial map and uniform momentum plus a small, compact transverse momentum $`\pm p(z)e_3`$ added to the same axial momentum. The two energies agree pointwise since $`A=I`$ and $`h=\sqrt{1+|\Pi|^2}`$. The change of vector charge is $`\mp p e_2`$. With $`\int p=0`$ all integrated excess charges agree. The transverse velocities are opposite. Therefore even matching the map and all these integrals does not select a future trace.

Here the two launches are reflection partners. They establish nonuniqueness of reconstruction from totals, without proving that one remains and the other escapes. Study 287 gives the stronger comparison in its planar class. A periodic oscillation in that class may be unstable when bending modes are admitted, as in 288. To test that change one must propagate a transverse variation over a full return and examine its multiplier.

**Boundary.** The example has reflection partners, with no long-time split proved here.

Further arguments with their own hypotheses · [287](studies/LXXVII.md#p287) · [288](studies/LXXVII.md#p288) · [296](studies/LXXIX.md#p296) · [297](studies/LXXIX.md#p297) · [545](continuation.md#p545) · [547](continuation.md#p547)

<a id="s4.3"></a>
## 4.3 · Does a returning region contain the same labels?

**Identity** · moving boundaries, finite integrals and valid traces.

Previous steps [0.4](00-field.md#s0.4). Common results C.

For $`w_t+j_z=0`$ set $`M=\int_{a(t)}^{b(t)}w\,dz`$ and $`X=M^{-1}\int_{a(t)}^{b(t)}zw\,dz`$ when $`M\ne0`$. Let $`j_a^*=j(a)-\dot a\,w(a)`$ and likewise at $`b`$. Differentiation gives
```math
\dot M=j_a^*-j_b^*,\qquad M\dot X=\int_a^b j\,dz+(a-X)j_a^*-(b-X)j_b^*.
```
Both readings may return while a nonzero common throughput crosses the region. Even for a fixed aperture the velocity inferred by dividing an integrated current by a content is biased by leakage. For signed densities $`X`$ need not lie inside the window. To interpret it as a centre use a positive density and control both faces.

**Boundary.** Motion of a centre need not equal integrated flux divided by content.

Further arguments with their own hypotheses · [345](studies/XCI.md#p345) · [346](studies/XCII.md#p346) · [544](continuation.md#p544)

<a id="s4.4"></a>
## 4.4 · What turns around?

**Counterexample** · great-circle restriction · translation invariance in two directions and work per area.

Previous steps [1.2](01-medium.md#s1.2). Common results B.

In the planar great-circle restriction a rigid profile $`\phi=F(z-ct)`$ obeys
```math
(1-c^2)F''/[1+(1-c^2)F'^2]^{3/2}=0.
```
A localized profile with slope vanishing at infinity is therefore trivial unless $`|c|=1`$. At unit speed every smooth profile translates. A crossing of a fixed level by its leading and trailing edges is compatible with strictly one-way work transport. A second crossing by the *same flux label* asks a stronger question. The radial construction in 6.5 uses spatial spreading to obtain such a test. Neither test returns the full pair $`(N,\Pi)`$ to its starting value.

**Boundary.** Two crossings of a fixed level do not certify a return.

Further arguments with their own hypotheses · [391](studies/C.md#p391) · [500](studies/CXIII.md#p500) · [504](studies/CXIV.md#p504)

<a id="s4.5"></a>
## 4.5 · Can contraction resume after the direct pulse?

Prior steps · [0.6](00-field.md#s0.6) · [4.2](04-layers.md#s4.2)

For a fixed region define the cumulative boundary inflow as the negative outward relative-work flux integrated over time. Subtract the initial stock and this inflow from the measured work. This residual should vanish while the regular balance applies. Repeat for nested regions. If an inward force resumes after the direct pulse, check whether the outer region lost the work that the inner region gained. A delayed response at a distant layer can bypass intermediate layers. Separate the contribution of every specified layer by inclusion and exclusion over preparations in which those layers are present or absent. A nonzero mixed term establishes dependence on them all. Its fraction of the total must still be measured. A new extremum or a repeated change of connection does not by itself identify a reservoir.

**Limit.** Recovery of a sign leaves the magnitude, support and next source to be checked.

Further arguments with their own hypotheses · [562](recent.md#p562) · [563](recent.md#p563) · [564](recent.md#p564) · [571](recent.md#p571) · [573](recent.md#p573) · [576](recent.md#p576)

<a id="s4.6"></a>
## 4.6 · When does a slope change sign indefinitely?

Prior steps · [4.5](04-layers.md#s4.5) · [1.1](01-medium.md#s1.1)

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
If $`\Delta<\Omega`$, each successive half turn takes between $`\pi/(\Omega+\Delta)`$ and $`\pi/(\Omega-\Delta)`$ in T. One turn is $`2\pi`$ radians. If also $`b<\min(2\arcsin\kappa,\pi-2\arcsin\kappa)`$, the slope $`N_{3,X}=-\sin\theta`$ at the centre has opposite signs at successive readings. The argument gives neither a fixed phase offset nor decay of the residual. In [the four numerical examples](intervals.json), the fixed positive perturbation gives the interval 3.92015 to 3.93387 in T. The FP64 inputs are illustrative, without interval certification.

**Limit.** The argument requires the symmetric line and an isolated root. It does not extend through transverse contact in a finite three-dimensional realization.

Further arguments with their own hypotheses · [584](recent.md#p584) · [585](recent.md#p585) · [586](recent.md#p586) · [587](recent.md#p587) · [588](recent.md#p588)

<a id="s4.7"></a>
## 4.7 · Does a decreasing phase projection measure all the error?

Prior steps · [4.6](04-layers.md#s4.6) · [2.5](02-waves.md#s2.5)

Write $`\omega=\sqrt{1-k^2}`$, $`c=\sqrt{1-a^2}`$ and $`\nu=a\omega`$. One turn lasts $`2\pi/\nu`$ in laboratory time. In the rotating frame the cycle average of the canonical phase pairing is $`J=4\omega/k`$, so $`J_\nu=4/(ak^3)>0`$. The integral around a turn per transverse area in this convention is $`2\pi J`$. It differs from a Lagrangian action. Set $`Q_0=-J_\nu`$.

Let u be the phase variation, w the frequency variation at fixed phase, and δ the full linear response starting at u with transverse wave number q. The bracket is the integrated canonical pairing. With $`\lambda=q^2`$, $`I=[u,\delta]`$, $`Q=[w,\delta]`$, the common longitudinal generator cancels, leaving $`I'=-\lambda\int u_n\cdot A\delta_n dz`$, $`Q'=-I-\lambda\int w_n\cdot A\delta_n dz`$. Here A has tangent eigenvalues $`1/c,c`$. On a whole number of turns the second integrand at $`\lambda=0`$ has zero mean by phase reflection. The first is even. Integrating twice gives
```math
 b_q(t)=Q/Q_0=1+t^2 q^2\,\overline S/(2Q_0)+O_t(q^4).
```
For an independent quadrature put $`h=\mathrm{sech}(kX)`$, $`p=\cos\chi/\omega`$, $`f=2h/[\omega(1+k^2p^2h^2)]`$. Average $`(c/a)\int f^2[h^2/c+c\sin^2\chi\tanh^2(kX)]dX`$ over $`\chi`$ for $`\overline S`$. This is positive.

At $`a=k=0.6`$ [the arithmetic](outcomes.py) gives −0.3196572. The single first-turn difference at q=0.02 gives −0.3182479. At q=0.24 after two turns the projection is −0.03291 while the relative norm outside the two selected directions is 0.97946. A small projected error can hide a large remainder.

**Limit.** The coefficient is a derivative at zero amplitude and small transverse wave number for a fixed number of turns.

Further arguments with their own hypotheses · [589](recent.md#p589) · [590](recent.md#p590)

<a id="s4.8"></a>
## 4.8 · How much of a whole state returns?

Prior steps · [4.6](04-layers.md#s4.6) · [4.7](04-layers.md#s4.7) · [10.9](10-tests.md#s10.9)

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

Further arguments with their own hypotheses · [601](recent.md#p601) · [602](recent.md#p602) · [603](recent.md#p603)

<a id="s4.9"></a>
## 4.9 · Do the constituents have to return?

Prior steps · [4.7](04-layers.md#s4.7) · [4.8](04-layers.md#s4.8)

Follow a moving interval and balance the two directed contributions through its ends. Under bounded through times neither direction alone can maintain a positive long-time mean by preserving the same passing pieces. Integrate the directed balances with opposite signs on opposite sides. The entering and leaving terms require conversion of opposite signs within bounded separation in the localization test of 614. Compare this with the limit in 615. Removing the short variation before computing deformation cost loses information even for a constant limiting map. Conversely the mean tensor and deformation cost together need not determine the growing perturbation. In 616 one can recover frequencies of a repeating centre from passing delays within the specified exact family. Changing phase during overlap need not change final delay. These tests resolve distinct information in a return.

**Limit.** An open line, a limit of oscillations and a repeating family have separate hypotheses.

Further arguments with their own hypotheses · [614](recent.md#p614) · [615](recent.md#p615) · [616](recent.md#p616)

<a id="s4.10"></a>
## 4.10 · Can an internal phase survive unchanged total readings?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [4.9](04-layers.md#s4.9). Common results B, C.

A relative phase survives the restoration of two frequencies, magnitudes and integrated stores. Use a later calibrated probe to read the phase in its quadratic measure and compare inputs with the same longitudinal readings.

For the quantitative test use study 697 and inspect `cone`, `frame`, `ray`, `record`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The reading is perturbative. A full volume calculation is absent.

[Reproduction](survival/README.md) · [Study 697](recent.md#p697)

<a id="s4.11"></a>
## 4.11 · When does a recurring pattern lose its internal clock?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [4.10](04-layers.md#s4.10). Common results B, C.

For phase `Ωt + Kx` the sign of `Ω² − K²` distinguishes three longitudinal regimes. For positive sign transform to a spatially uniform rotation. At zero sign the exhibited profile drops to a curve. For negative sign a visible repeat can travel outside the characteristic interval while a nontrivial interior relative repeat is excluded.

For the quantitative test use study 699 and inspect `edge`, `rows`. Keep the limiting argument separate from the sampled calculation.

**Limit.** A repeating value at a fixed coordinate need not travel with a localized perturbation.

[Reproduction](survival/README.md) · [Study 699](recent.md#p699)

<a id="s4.12"></a>
## 4.12 · Can the first arc change the response of the next one?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [4.11](04-layers.md#s4.11). Common results B, C.

Two finite inputs can amplify a small directional change into a finite rotation of a later arc. Hold the lengths and arrival times fixed and vary the relative directions. Each separate strip has unit square root of the determinant. The overlap depends on both directions.

For the quantitative test use study 700 and inspect `grid`, `thresholds`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The finite amplification requires its prepared overlap and has a time cost.

[Reproduction](survival/README.md) · [Study 700](recent.md#p700)

<a id="s4.13"></a>
## 4.13 · Can a fixed region turn with exactly zero work travel?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [4.12](04-layers.md#s4.12). Common results B, C.

With vanishing work travel and no input in every direction the map in the bounded region is constant. Use vanishing of the nonnegative integrated current magnitude over an open time interval. Cancellation of vector components in the total impulse is insufficient.

For the quantitative test use study 703 and inspect `jets`, `rows`. Keep the limiting argument separate from the sampled calculation.

**Limit.** Exact vanishing cannot be inferred from small measured drift.

[Reproduction](survival/README.md) · [Study 703](recent.md#p703)

<a id="s4.14"></a>
## 4.14 · Can an outgoing field turn an initially quiet centre again?

**Conditional** · small smooth releases in open space with a constant far field.

Previous step [4.13](04-layers.md#s4.13). Common results B, C.

After direct waves leave, a prepared outgoing solution can return a complete projected turn to the centre. Compare the two endpoint values of the map and separately track the tangent-plane projection along the path. Fix the resolution before counting late events.

For the quantitative test use study 705 and inspect `realized`, `refined`, `targets`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The construction concerns small smooth data on a quiet exterior. Fixed distinguishability limits the observation time.

[Reproduction](survival/README.md) · [Study 705](recent.md#p705)

<a id="s4.15"></a>
## 4.15 · How long is a local turn visible on a rotating exterior?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [4.14](04-layers.md#s4.14). Common results B, C.

A nonzero conserved transverse integral Q forces decaying returns for small smooth data on the rotating branch. Set `b = √(1 − a²)` and `m = a/b`. The radius in the plane of height and scaled conjugate momentum is asymptotic to `K t^(−3/2)` with `K = √m norm(Q)/(2πb)^(3/2)`. Equating it to resolution ρ gives a visible horizon asymptotic to `(K/ρ)^(2/3)`. At zero Q the bound improves to order `t^(−5/2)`.

For the quantitative test use study 706 and inspect 2 rows. Keep the limiting argument separate from the sampled calculation.

**Limit.** A turn approaching the background period at vanishing amplitude is insufficient evidence of retention.

[Reproduction](survival/README.md) · [Study 706](recent.md#p706)

<a id="s4.16"></a>
## 4.16 · When do mechanical histories fix a linear height response?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [4.15](04-layers.md#s4.15). Common results B, C.

Compact smooth changes of one great circle on a quiet exterior have a uniqueness property that extended layers can lose. Compare the full histories of the work density and three currents. Keep the compact-support hypothesis when inferring the linear height equation.

For the quantitative test use study 708 and inspect `cycles`, `jets`, `pulse`. Keep the limiting argument separate from the sampled calculation.

**Limit.** Equal integrated readings alone are weaker. Extended preparations admit ambiguity.

[Reproduction](survival/README.md) · [Study 708](recent.md#p708)

<a id="s4.17"></a>
## 4.17 · Can a finite encounter sustain unlimited resolved turning?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [4.16](04-layers.md#s4.16). Common results B, C.

A finite encounter can complete one switch and carry its difference away. Keep the work, spatial resolution and equatorial organization fixed when applying the accumulated angle and coverage bounds.

For the quantitative test use study 710 and inspect `algebra`, `histories`, `strips`. Keep the limiting argument separate from the sampled calculation.

**Limit.** Changing the resolution or continually supplying new inputs changes the bound.

[Reproduction](survival/README.md) · [Study 710](recent.md#p710)

<a id="s4.18"></a>
## 4.18 · Do two internal clocks record the same accumulated angle?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [4.17](04-layers.md#s4.17). Common results B, C.

For a small compact perturbation of a rotating exterior, relative longitude can remain bounded while a scaled height pair keeps turning. Compare the lifted longitude with the angle of the height and its conjugate variable. Track the radius as well as the turn count.

For the quantitative test use study 711 and inspect `algebra`, `local`, `rays`, `signs`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The two angles are distinct observables. Turn count alone does not fix a unit of action.

[Reproduction](survival/README.md) · [Study 711](recent.md#p711)

<a id="s4.19"></a>
## 4.19 · Can the centre repeat while a longitudinal channel remains open?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [4.18](04-layers.md#s4.18). Common results B, C.

A return of the leading core coordinates is compatible with a forced exterior wave. Resolve the even perturbation of the exact repeat. With shape k and `ω² = 1 − k²` the leading coupling `4ω²/k` is nonzero. For scaled frequency above unity an open channel obstructs a normalized finite-norm continuation converging to the clock shift.

For the quantitative test use study 712 and inspect `a`, `rows`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The exclusion applies to the specified weighted limit of this family. It is not a general exclusion of moving rings.

[Reproduction](survival/README.md) · [Study 712](recent.md#p712)

<a id="s4.20"></a>
## 4.20 · Can closing the first outgoing channel protect a local clock?

**Conditional** · uniform rotation at both longitudinal ends.

Previous step [4.19](04-layers.md#s4.19). Common results B, C.

The second harmonic gives a nonzero outgoing projection across the interior of the periodic family. Take an exact longitudinal repeat with shape 0 < k < 1 and frequency squared 1 − k². If a family of localized variations continued its clock shift as the transverse wavenumber tended to zero, pairing with every open channel would give zero. In the longitudinal equation test harmonic two. Its pairing contains a strictly positive integral with a fixed sign from the rotation current. Reducing the first frequency below the threshold of study 712 cannot cancel that term. Finite tests of the integral check the coefficient and its dependence on the end limits.

For the quantitative test use study 713 and inspect `a`, `exact`, `residues`, `rows`. Keep the limiting argument separate from the sampled calculation.

**Limit.** This excludes continuations with the stated weighted convergence, finite spatial norm and unit-modulus period multiplier. It does not exclude other oscillations or decide the fate of a compact ring.

[Reproduction](survival/README.md) · [Study 713](recent.md#p713)

<a id="s4.21"></a>
## 4.21 · How much mechanical history fixes the hidden shape?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [4.20](04-layers.md#s4.20). Common results B, C.

Under a rank and curvature condition, two time derivatives of momentum in addition to energy and momentum determine the state up to one target isometry. On a connected region of one slice assume spatial rank one and rank two after including time. Use the nonzero momentum direction or an independently known common normal to identify the leaves. On each leaf require nonzero mean curvature somewhere. A compact boundaryless leaf meets this last condition. The first time derivative of momentum gives a stress divergence. The second detects a difference in how internal directions turn. In the constructed pairs even the complete initial stress and the listed integrated budgets agree, yet the second derivatives separate. This supplies a test of the information missing from a single mechanical snapshot.

For the quantitative test use study 715 and inspect `R`, `a`, `c`, `ms`, `ps`, `rows`. Keep the limiting argument separate from the sampled calculation.

**Limit.** Reconstruction in this class uses spatially resolved derivatives and regularity. Neither a global integral nor a reading at the centre provides those data.

[Reproduction](survival/README.md) · [Study 715](recent.md#p715)

<a id="s4.22"></a>
## 4.22 · Can one variation recover an outgoing curve after separation?

**Conditional** · a finite observation before signals from the transverse edge arrive.

Previous step [4.21](04-layers.md#s4.21). Common results B, C.

In a protected region the response over a full set of ordered pairs supplies a Gram matrix for the transported tangent vectors. Write a travelling solution as N = C(u), u = t − x. Equal squared tangent speeds give equal mechanical readings. A transverse linear variation with constant probe amplitude on the support transports a derivative along C. Resolve tangents in a parallel orthonormal frame. Their measured kernel is U(u) dot U(v). Symmetry completes the sampled triangle. At most two independent vectors determine coordinates for every remaining tangent up to one common orthogonal transformation. Integrate the frame equations C′ = U₁E₁ + U₂E₂ and Eᵢ′ = −UᵢC from an orthonormal triple to recover the curve up to one target isometry.

For the quantitative test use study 716 and inspect `bound`, `cost`, `rho`, `rows`. Keep the limiting argument separate from the sampled calculation.

**Limit.** This requires the full continuum response on the stated support and its linear variation. A single number, the curvature magnitude alone or a few samples cannot guarantee the reconstruction.

[Reproduction](survival/README.md) · [Study 716](recent.md#p716)
