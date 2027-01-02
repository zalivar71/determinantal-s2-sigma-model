# S2D-07 · A unit link and its internal states

### Reading through 1105 · Can an exterior variation change a global moment?

Counting planar windings does not supply a three-dimensional linking invariant. A finite record cannot certify the limiting number of concentrations (1093).

Counting components and summing absolute links describes a sampled inverse image. The test alone cannot give a complete signed invariant on the entire history.

The signed cross sum for four initially linked tubes is the square of half the alternating sum of polarities for the specified handedness. See the worked four-position problem.

A north-pole face count gives no linking number without an oriented reconstruction and the required boundary control.

Reflection of a target component reverses orientation of the target sphere. The linking invariant of a compact map is multiplied by the square of this degree. A reversed local reading therefore need not change the global index.

At fixed N, use a tangent direction e with (N × e)₃ = 0, supported outside a specified core. Remove unwanted integrated linear variations by projection in the allowed subspace. If a direction u remains with nonzero derivative of integrated H, strict convexity of H(Π + λu) and growth as the absolute parameter increases give a second intersection with the initial level. For nonzero u, strict convexity follows from C > 0 and Cauchy–Schwarz in the S metric. A change of sign of any selected moment still needs a quantitative test.

In one discrete reconstruction the core up to 13.4 and the exterior from 28 were held fixed. The third spatial angular moment changed from +2711.60 to −684.71. The two current moments stayed positive. The inner sign and the sign of the whole answer different questions. This is a fixed-map construction, without a proof of spontaneous preparation. The same integrated internal vector can accompany opposite current moments on one meridional map. The map in that construction has trivial linking.

Count signed windings, area integrals and linking separately. The sign of a local area integral also depends on the chosen pole. [Joint-origin test](origin.md)

**[Transfer test](transfer/README.md)** · A signed winding on a meridian supplies no spatial linking number by itself.

**Environment supplement.** Ten attempted linked histories on a single grid all fail a monitor before the late comparison. A near-integer diagnostic beyond failure cannot measure retention. Compare at the earlier common cutoff and seek independent refinement. [Derivation and scope](variation/README.md).

[Common input and balances](base/CORE.md) · [Calculations](base/NUMERICS.md) · [All studies](studies.md) · [Nine records](records.md)

A nonzero homotopy class is a strong constraint. This volume asks exactly how much of a localized structure it fixes. The construction below separates its orientation from its energy, size and initial currents.

[Conditions and dependencies](DEPENDENCIES.md) · [Reading order](README.md)

<a id="s7.1"></a>
## 7.1 · How can a unit be constructed?

**Construction** · smooth compact disturbances of a constant exterior in three dimensions.

Previous steps [0.2](00-field.md#s0.2). Common results G, J.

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

Previous steps [7.1](07-hopf.md#s7.1). Common results D, J.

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

Further arguments with their own hypotheses · [264](studies/LXXI.md#p264) · [299](studies/LXXX.md#p299)

<a id="s7.3"></a>
## 7.3 · Which internal state was prepared?

**Construction** · smooth compact disturbances of a constant exterior in three dimensions.

Previous steps [7.1](07-hopf.md#s7.1). Common results B.

Keep the compact map fixed on the slice and let $`\Pi_\sigma=\sigma\chi(u\times N)`$ with constant unit axis $`u`$ and a smooth nonnegative cutoff $`\chi`$ supported away from the exterior. Then
```math
Q_u=\sigma\int\chi|u\times N|^2,\qquad
E(\sigma)-E(0)=\int\frac{\sigma^2\chi^2(u\times N)^TA(u\times N)}
{\sqrt{\det A+\Pi_\sigma^TA\Pi_\sigma}+\sqrt{\det A}}.
```
The charge changes sign under $`\sigma\mapsto-\sigma`$ while the work remains the same. The initial determinant is positive by 0.2. The two velocities are opposite. These are admissible data, with no assertion of a stationary branch, a discrete spectrum or a common late remnant.

**Boundary.** No stationary internal levels follow from these data.

Further arguments with their own hypotheses · [359](studies/XCV.md#p359)

<a id="s7.4"></a>
## 7.4 · Do all signed records follow from totals?

**Construction** · smooth compact disturbances of a constant exterior in three dimensions.

Previous steps [7.3](07-hopf.md#s7.3). Common results B, C.

One can even keep the integrated vector charge zero. Choose four disjoint smooth tangent pulses $`P_j`$ supported where the map is nonconstant. The four integrated vectors $`\int N\times P_j`$ are linearly dependent in dimension three. A nonzero linear combination of the pulses has zero integrated charge and, by disjoint support, nonzero local momentum somewhere. Negating it leaves the whole work density unchanged. To cancel three spatial momenta as well, use seven pulses and the six corresponding linear functionals. This constructs a nullspace at one slice. Additional constraints such as angular momentum need their own functionals. No relaxation law or persistence follows from the count.

**Boundary.** Finite totals do not determine the pulse order.

Further arguments with their own hypotheses · [359](studies/XCV.md#p359) · [448](studies/CVII.md#p448) · [490](studies/CXII.md#p490)

<a id="s7.5"></a>
## 7.5 · How long can two fixed regions share all values?

Prior steps · [5.5](05-tubes.md#s5.5) · [7.1](07-hopf.md#s7.1)

Take energy density $`e=H-1`$ and total E on the quiet exterior. With z normal to two planes separated by g write $`s=S_z`$, $`Z=|N\cdot(N_x\times N_y)|`$ and $`U=|N_x|^2+|N_y|^2`$. The stress identity
```math
e-2Z-T_{zz}=\frac{(e-Z)^2-s^2+U-2Z}{H}\ge0
```
uses $`e\ge Z+|s|`$ and $`U\ge2Z`$. The former follows by minimizing $`H\mp s`$ in momentum and bounding the transverse area factor by $`1+Z`$. For every value carried across the gap by one closed component, almost every intervening plane has at least two intersections. If their target area is m, the integral of Z in the slab is at least $`2gm`$.

Clamp z to the interval $`[-g/2,g/2]`$ to form ψ. Then $`|\int\psi s|\le gE/2`$ and its derivative is the slab integral of $`T_{zz}`$, at most $`E-4gm`$. Full coverage means $`m=4\pi`$. It costs at least $`8\pi g`$ at an instant. If maintained for time τ at $`E<16\pi g`$, integration yields $`\tau\le gE/(16\pi g-E)`$. In units of target area these two thresholds are 2g and 4g. Neither sufficient energy nor a large linking number ensures retention.

**Limit.** The duration bound uses a quiet exterior and simultaneous full coverage across a fixed gap.

Further arguments with their own hypotheses · [554](recent.md#p554) · [568](recent.md#p568) · [569](recent.md#p569)

<a id="s7.6"></a>
## 7.6 · Can a mechanical tensor determine the linking integer?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [7.5](07-hopf.md#s7.5). Common results B, C.

A nonvanishing internal moment and an extendible far frame permit reconstruction. Use the tensor to reconstruct the plane data and lift the frame through the exterior. Test the necessity of the nonvanishing condition by allowing two simple zero curves. Equal tensor histories can then hide different parities.

For the quantitative test use study 656 and inspect `bundle`, `curve`, `fold`, `jets`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The reconstruction requires the frame hypotheses everywhere used.

[Reproduction](survival/README.md) · [Study 656](recent.md#p656)

<a id="s7.7"></a>
## 7.7 · Does the local degree travel with work?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [7.6](07-hopf.md#s7.6). Common results B, C.

The minimum speed of a regular value can differ from the work velocity. Solve the linear constraint DN times velocity equals minus the time derivative using the least norm solution. Compare with current divided by work at the same event. Failure of the signal bound for a level velocity concerns an intersection of level sets.

For the quantitative test use study 657 and inspect `budgets`, `far`, `points`, `wall`. Keep the limiting argument separate from the sampled calculation.

**Limit.** An integer supplies no common material trajectory.

[Reproduction](survival/README.md) · [Study 657](recent.md#p657)

<a id="s7.8"></a>
## 7.8 · Can opposite local integers appear across a zero-work cut?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [7.7](07-hopf.md#s7.7). Common results B, C.

A constant initial map can lead to integers +1 and −1 on separate sides with total zero. Cap each ball through a direction missed on its boundary. To change the integer the boundary must at some instant cover the target. Its degree is zero since it extends inside. Almost every regular value must then be covered at least twice with opposite signs. Integrating the area bound costs at least 8π in surface work.

For the quantitative test use study 659 and inspect `rays`, `wall`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The cut can carry topological change with zero normal work. Equal initial budgets also allow a zero-output control.

[Reproduction](survival/README.md) · [Study 659](recent.md#p659)

<a id="s7.9"></a>
## 7.9 · Do equal budgets predict the next acceleration?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [7.8](07-hopf.md#s7.8). Common results B, C.

Two separated outputs with equal marks and integrated budgets can accelerate differently. Differentiate the first moment twice. The second derivative samples the change of current. At a fixed separating plane compare traction with normal work flux. The former can be nonzero when the latter vanishes.

For the quantitative test use study 660 and inspect `disk`, `jet`, `pulse`. Keep the limiting argument separate from the sampled calculation.

**Limit.** A late snapshot does not select an equation for a point centre.

[Reproduction](survival/README.md) · [Study 660](recent.md#p660)

<a id="s7.10"></a>
## 7.10 · Can a zero-index probe read a remote sign?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [7.9](07-hopf.md#s7.9). Common results B, C.

A short transmitted arc sampled across the source can recover the integer in a controlled family. Retain both transverse components and their ordering on the arc. Compare the reconstructed winding with the source while reversing its orientation and keeping the probe index zero.

For the quantitative test use study 661 and inspect `jets`, `local`, `sweep`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The method needs spatially resolved data and the stated probe regime.

[Reproduction](survival/README.md) · [Study 661](recent.md#p661)

<a id="s7.11"></a>
## 7.11 · Can one smooth angle produce arbitrary opposite integers?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [7.10](07-hopf.md#s7.10). Common results B, C.

For each prescribed integer k a constant map and compact variation of velocity direction at constant speed give k and −k after one far-field turn. On a transverse disk choose an axis map of degree −k with constant rim. Undo the background in the associated rotation through 2π. Its lifted history has index k. Approximate the path by short cycles of rotations of unit tangent speed. Reconstruct the initial angle from the characteristic problem and enlarge the transverse support to preserve the index under continuous dependence.

For the quantitative test use study 685 and inspect `pulses`, `rays`, `walls`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The compact initial angle is designed. Neither the integer nor its probability is selected dynamically.

[Reproduction](survival/README.md) · [Study 685](recent.md#p685)

<a id="s7.12"></a>
## 7.12 · Does the sign of a local link determine three moment signs?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [7.11](07-hopf.md#s7.11). Common results B, C.

All sixteen strict sign choices for linking, two components of internal excess and one spatial moment occur at fixed direction of transport. Fix the coordinate axes and compare simultaneous signs on a common positive interval. Count the joint sign tuples rather than combining separate one-component examples.

For the quantitative test use study 686 and inspect `cut`, `rays`, `signs`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The signs do not determine universal magnitudes or an interaction law.

[Reproduction](survival/README.md) · [Study 686](recent.md#p686)

<a id="s7.13"></a>
## 7.13 · Can an outgoing linked portion have a stationary centre?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [7.12](07-hopf.md#s7.12). Common results B, C.

A marked outer output can have zero impulse, nonzero internal moment and a stationary work centre for a radius-scale time. Exclude the inner counterpropagating band when computing the outer portion. Compare its centre with the radial second moment. Symmetry can hold the former fixed as the latter increases.

For the quantitative test use study 687 and inspect `angles`, `cap`, `transport`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The outer portion expands. The time bound scales with its initial size.

[Reproduction](survival/README.md) · [Study 687](recent.md#p687)

<a id="s7.14"></a>
## 7.14 · Can the leading work loss vanish throughout an interval?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [7.13](07-hopf.md#s7.13). Common results B, C.

For the outgoing thin spherical band that condition forces zero integer and zero internal moment along each ray. Compare cancellation on an open interval with vanishing of a prescribed finite number of derivatives on one slice. The latter is possible with a different input for each order.

For the quantitative test use study 690 and inspect `evolution`, `integral`, `mono`. Keep the limiting argument separate from the sampled calculation.

**Limit.** Cancellation at one time cannot be extrapolated to a lossless interval.

[Reproduction](survival/README.md) · [Study 690](recent.md#p690)
