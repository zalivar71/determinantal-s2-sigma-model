# S2D-10 · Tests of sign, transport and persistence

### Reading through 1105 · What can an exterior measurement distinguish?

Pair and triple proximity measurements distinguish one asymptotic concentration under the stated limits (1093). Exchanging the limits loses the distinction.

Test one-sided crossing counts, conditional exit fractions and simultaneous stocks separately. Finite probes can miss a change of interface (1053).

Use an independent momentum response after selecting a ratio of initial works. With zero initial velocity the trace equals three times the work minus its derivative under logarithmic dilation. A deformable preparation need not have the same ratio of responses.

Studies 974–975 separate repeated measurements on chords from a complete spherical observation. Finite tests of a formula do not certify its full inverse problem.

If interior and exterior reflections are related by a full reflection, the two readings may differ exactly by sign. Count a single independent comparison. Vary the width of the transition as well as the radius.

At a rotating exterior distinguish the unweighted internal integral from its first spatial moment. For the smooth profile of volume 06, a paired perturbation ±λ(∂zφ)∂θN keeps the integrated transverse increment zero because the z derivative of exp(iφ) has equal limits. Integration by parts gives a change of −2λ∫(1 − cos φ) in the z-weighted first component. The two preparations thus agree in an integral while differing in a spatial moment.

With zero transverse total change the first-moment difference survives a common shift of origin. In one axial discretization the intervals between two detections were 77.2 and 78.8. The comparison was selected after reading the histories. The step in observation time was 0.4. Only one spatial resolution is available for this matched pair. An external readout or a second grid must be tested separately. If a comparison discards a different set of pairs at each setting, its four means need not arise from one common sample. Recover the complete list before applying a common-sample bound.

For intervals covered by sample times, erode the moving observation region by the maximum relative travel distance before bounding continuous residence. [Joint-origin test](origin.md)

**[Transfer test](transfer/README.md)** · Form the intersection over grids and preparations before reading a late sign. Never extend the interval past a failed guard.

**Environment supplement.** Full containment of the difference of two histories places a bound on the first spatial moment of the energy difference. A change of viewing centre cannot remove a nonzero first moment when the integrated difference vanishes. [Derivation and scope](variation/README.md).

[Common input and balances](base/CORE.md) · [Calculations](base/NUMERICS.md) · [All studies](studies.md) · [Nine records](records.md)

The last question is what one can certify about a moving concentration without guessing its identity. We give three tests that survive changes of representation, show how signed windows can mislead and derive an upper speed bound under a strict majority hypothesis.

[Conditions and dependencies](DEPENDENCIES.md) · [Reading order](README.md)

<a id="s10.1"></a>
## 10.1 · How long can an imitation last?

**Identity** · moving boundaries, finite integrals and valid traces · translation invariance in two directions and work per area.

Previous steps [0.4](00-field.md#s0.4), [2.1](02-waves.md#s2.1). Common results C.

Let the nonnegative work measure on each slice have mass $`E`$. Suppose a fixed ball contains at least $`m`$ for a set of times of length $`\tau`$. By integration,
```math
m\tau\le\int_0^T\!\int_{B_R}e\,dx\,dt.
```
If an independent estimate bounds the right side by $`C(R)E`$, this gives $`\tau\le C(R)E/m`$. Without such an estimate the inequality is just bookkeeping. The weak-field and geometric assumptions in 326 and 342 are part of the estimate. A moving aperture can track a pulse after the fixed window has emptied.

As a check, for a right-moving nonnegative planar density $`f(z-t)`$ of finite mass per area, integration over all times and a fixed interval of length $`2R`$ gives exactly $`2R\int f`$ by changing variables. A translating interval of the same length can instead keep the full pulse for all time. This counterexample explains why the window rule must precede the measurement.

**Boundary.** A residence estimate needs a specified aperture.

Further arguments with their own hypotheses · [326](studies/LXXXVII.md#p326) · [342](studies/XCI.md#p342) · [543](continuation.md#p543) · [545](continuation.md#p545)

<a id="s10.2"></a>
## 10.2 · Which sign is measured?

**Identity** · two chosen observation times in the commensurate planar family.

Previous steps [7.3](07-hopf.md#s7.3), [9.4](09-encounters.md#s9.4). Common results C, G.

Under reflection of the spatial domain a scalar volume integral with unsigned measure has no orientation Jacobian, while the integral of a pulled-back oriented three-form changes sign. Reversing $`\Pi`$ at fixed $`N`$ reverses the charge density and mechanical energy flux but leaves the spatial index, spatial internal current and energy unchanged. These two operations already separate the signs at one slice. For a response measured by an outgoing probe, compute its own parity by applying the same transformation to the apparatus and incident state.

In 551 the reduced fraction is odd under $`(Y,h_0)\mapsto(-Y,-h_0)`$. At $`h_0=0`$ the central transfer vanishes, but for $`Y>0`$ the inequality $`\sinh(\delta Y)<\delta\sinh Y`$ gives negative transfer there, and positive transfer on the opposite side. A zero at the centre does not exclude redistribution. All these statements are about signed readings, not a particular conserved species.

**Boundary.** The transformation of a probe requires a separate calculation.

Further arguments with their own hypotheses · [330](studies/LXXXVIII.md#p330) · [349](studies/XCII.md#p349) · [350](studies/XCIII.md#p350)

<a id="s10.3"></a>
## 10.3 · What follows a moving region?

**Identity** · differentiable critical family at fixed constraints.

Previous steps [1.4](01-medium.md#s1.4). Common results B.

Let $`F(v)`$ be the extremal value of $`W-vP`$ on a differentiable branch with exterior, action and constraints fixed. If the branch is critical with respect to the varied field, differentiating gives $`F'=-P`$. Consequently $`W'=vP'`$ and at zero $`W''=P'(0)`$ provided the derivatives exist. For a scalar component $`P(0)`$ need not vanish by this algebra. A constant offset drops out of the derivative. Matching values of $`W`$ and $`P`$ at a point does not fix a tangent slope.

For example two smooth curves $`F_i=F_0-P_0v-M_iv^2/2`$ obey the same identities with different slopes. They give a counterexample to inference from the identities alone. Existence of two solution branches in an actual variational class needs its own construction. Subtraction depending on the velocity adds further derivative terms. Study 320 specifies which quantity is kept fixed.

**Boundary.** A differentiable family must be proved or supplied.

Further arguments with their own hypotheses · [317](studies/LXXXIV.md#p317) · [320](studies/LXXXV.md#p320)

<a id="s10.4"></a>
## 10.4 · Can two windows disagree?

**Counterexample** · smooth compact disturbances of a constant exterior in three dimensions.

Previous steps [0.2](00-field.md#s0.2). Common results B, C.

Choose disjoint smooth nonnegative bumps $`f,g`$ of integral one supported respectively in an inner ball and its surrounding shell. For the signed density $`q=f-2g`$, the readings are $`+1`$ and $`-1`$. This can even be realized on a quiet initial slice. Put $`N=e_1,\Pi=q e_2`$ so $`q_3=q`$, $`e=\sqrt{1+q^2}-1`$ and $`D=1/(1+q^2)`$. No index is involved.

For bounded amplitudes spread $`g`$ to a much larger shell by $`g_L(x)=L^{-3}g(x/L)`$. The shell reading remains $`-2`$ while its work is at most $`2L^{-3}\int g^2`$. Both apertures can register essentially the same work with opposite charge. This is a sequence of initial states. Study 351 establishes a stronger phenomenon within its evolving, subtracted setting.

**Boundary.** Signed aperture agreement is independent of work coverage.

Further arguments with their own hypotheses · [351](studies/XCIII.md#p351)

<a id="s10.5"></a>
## 10.5 · How is a result recorded?

**Construction** · smooth compact disturbances of a constant exterior in three dimensions.

Previous steps [10.4](10-tests.md#s10.4). Common results C.

Record geometry, input, units, conserved totals, observation region, uncertainty and first failure. As a worked record for the preceding construction take $`f`$ supported in a unit ball and $`g`$ at radii two to three. At $`t=0`$ use radii $`1`$ and $`3L`$, $`L>1`$. The vector charge equals $`-e_3`$ after integration. The momentum vanishes since the map is constant. The exact work difference is nonnegative and bounded by $`2L^{-3}\|g\|_2^2`$. The support restriction is checked before integration. No late-time ownership or restoration is certified by this record.

For discrete data repeat with several radii, spatial and temporal refinements and an enlarged domain. Stop at lost determinant margin, loss of a required cap, first boundary contamination or failure of the stated error budget. Report that time even when later frames appear regular.

**Boundary.** A slice does not certify later ownership.

<a id="s10.6"></a>
## 10.6 · How far can a majority move?

**Reduction** · quiet exterior, finite energy, strict work majority and positive area on every slice.

Previous steps [0.4](00-field.md#s0.4). Common results D, F.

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

Further arguments with their own hypotheses · [531](studies/CXVII.md#p531) · [533](studies/CXVII.md#p533) · [548](continuation.md#p548)

<a id="s10.7"></a>
## 10.7 · How can the ring comparison be falsified?

Prior steps · [6.6](06-rings.md#s6.6) · [9.6](09-encounters.md#s9.6)

Run [survey.py](survey.py) on [the selected records](observations.json). Fit a straight line with intercept from 7.2 through 36. The base slopes are 0.753509 for the oriented line and 0.754059 for the intensity centre. The finer report gives 0.751211 and 0.754027. The relative changes differ by a factor of about 73 in absolute value. The terminal radius measured by pierced faces changes by 0.325 percent under joint space and time refinement and by 3.881 percent when the transverse box is enlarged. The initial truncation also changes in the latter test.

At 67.5 a disturbed run and its control each record one loop. Their radii differ by +7.1 percent and widths by −15.8 percent. In another experiment the final integral near two coexists with growing centre separation. Neither count fixes a shape or proves binding. An unmatched sweep cannot test uniqueness at fixed momentum. For actual selection repeat disturbances of both signs at matched momentum after outgoing radiation clears the window.

**Limit.** The samples support a finite episode. A raw field replay and a lifetime bound require more data.

Further arguments with their own hypotheses · [567](recent.md#p567) · [570](recent.md#p570) · [577](recent.md#p577)

<a id="s10.8"></a>
## 10.8 · Can an early slice exclude later collection?

Prior steps · [10.3](10-tests.md#s10.3) · [8.7](08-assemblies.md#s8.7)

Let e, S and T be excess energy, momentum and spatial stress on the quiet branch. The current $`(e,S)`$ and the directional contraction $`(d,j)=(e-n\cdot S,S-Tn)`$ for a unit vector n are conserved and causal. The latter follows by contracting the stress tensor with a future null vector, using the energy-flux inequality in every inertial frame. Use a final ball B at time t=L and set $`s=n\cdot x-t-b`$. Intersect $`s>0`$ with the backwards expansion of B by radius L−t. The integral of d is nonincreasing there, since each smooth boundary moves inward at speed one and $`d+j\cdot\nu\ge0`$. Call its initial value $`D_*`$.

For $`h>0`$ take
```math
 \psi=\min\{1,s_+/h,\mathop{\mathrm{dist}}\nolimits(x+(L-t)n,B^c)^2/[2h(L-t)]\}.
```
Where $`e>0`$ put $`v=S/e`$. On the active branches $`(\partial_t+v\cdot\nabla)\psi\ge-(1-n\cdot v)/h`$, using $`|v-n|^2\le2(1-n\cdot v)`$. Integrate the energy law against this weight. The final forward part of B must contain at least $`(\int\psi(0)e(0)-LD_*/h)_+`$. If two such final regions have distance greater than the proposed diameter, any candidate misses at least the smaller of the two lower bounds.

A separate return test in 599 assumes zero momentum and a full cycle of duration T with energy E. For its normalized paired increments of work redistribution and oriented area, the sum of lengths obeys $`L_n\le\sqrt{I(ET-I)}\le ET/2`$. Here I is the canonical line integral. The second inequality follows by completing the square. For example, two simultaneous components of length 0.4 ET each pass separate half-budget comparisons but their vector length exceeds 0.56 ET. This last example is arithmetic alone.

**Limit.** The energy cap below uses finite total energy and a quiet exterior. Subtracting a rotating background need not preserve its inequalities.

Further arguments with their own hypotheses · [594](recent.md#p594) · [599](recent.md#p599)

<a id="s10.9"></a>
## 10.9 · Is repeated equality of the ledger sufficient?

Prior steps · [10.8](10-tests.md#s10.8) · [4.6](04-layers.md#s4.6) · [9.7](09-encounters.md#s9.7)

With $`W=E-aQ`$, matching E and Q matches W exactly. A fourth column adds no independent constraint. For the rotating construction of 600 a finite number of simultaneous matches of E, Q, J and W inside a ball is compatible with alternating derivatives and compensating changes outside. One way to see the interpolation issue is to write a scalar difference proportional to $`\prod_{j=0}^k(t-j\tau)`$. It vanishes at every sampled time, but the derivatives there are proportional to $`(-1)^{k-j}j!(k-j)!\tau^k`$. This polynomial illustrates the logical gap. Its realization in the field requires the rank and data construction of 600. The order of the excursion is $`\tau^{k+1}`$ for fixed k and small step. Increasing k changes the preparation.

The stronger test keeps one preparation fixed. Follow the same connected region with a buffer and measure the field and its canonical momentum modulo one permitted symmetry. Record the outward flux and the change of current inside nested windows. Remove each part in matched controls and repeat the same later probe. In 597, even restoring signs and nonlinear transfer coexist with escape from every bounded moving ball. In 587 the indefinite alternation depends on a symmetric line. Neither result decides the unrestricted three-dimensional case.

**Limit.** A failure of this inference does not rule out a localized relative cycle. No complete three-dimensional example passes all tests here.

Further arguments with their own hypotheses · [597](recent.md#p597) · [600](recent.md#p600)

<a id="s10.10"></a>
## 10.10 · Does an exterior signal record internal order?

Prior steps · [9.3](09-encounters.md#s9.3) · [9.6](09-encounters.md#s9.6) · [1.6](01-medium.md#s1.6)

In the radial test begin with matching exterior data. Use the same incoming direction at relative angle β and compare two signs of internal motion. Read the selected component after both direct passages and before a reflected contribution can arrive. For common amplitude h the difference has leading term $`h^3\sin(2\beta)\mathcal K`$ with remainder $`O(h^5)`$. Reversing β changes the leading sign. Halving h divides the leading difference by eight at a nonzero reading. A cancellation at one position is compatible with a nontrivial source. Moving the probe and comparing a family of readings is stronger.

In the ordered-path test transport tangent axes along the first four paths. Opposite orders generate opposite signed areas in the developed plane. A separate path crosses all four and then the distant receiver. For the selected shapes the leading signed curvatures at that receiver are $`\mp4\pi^3\delta^3+O(\delta^4)`$. Taking half their difference and dividing by the signed leading term gives a unit limit with an order-δ correction. Removing the first paths and retracing the crossing path are distinct controls. Reuse of the crossing path is possible in the construction, while the receiver does not transfer the imprint by a complete crossing of its two halves.

**Limit.** The radial and ordered-path preparations are distinct. Neither result proves that every receiver can regenerate the recorded signal.

Further arguments with their own hypotheses · [610](recent.md#p610) · [611](recent.md#p611)

<a id="s10.11"></a>
## 10.11 · How much of a returning state must be measured?

Prior steps · [10.9](10-tests.md#s10.9) · [10.10](10-tests.md#s10.10) · [6.9](06-rings.md#s6.9)

Measure the state as the pair of the map and its conjugate momentum. After removing exterior rotation compare both fields under a single spatial displacement and rotation. In 620 the restriction to a moving ball returns for the base history. The first variation can escape the ball completely while a quadratic correction survives readjustment of the return. In 621 an exact global match would extend by uniqueness to repeated matches. The transverse weighted edge estimate for a smooth compact disturbance excludes such a nontrivial match, including translation along the rotation axis. The infinitesimal test uses the variational equation shared by time and symmetry derivatives. Read the edge argument under its full smoothness hypotheses. A Gaussian tail lies outside compact support. Its finite-time contour data cannot be rejected by that argument, nor can a repeated radius alone demonstrate global recurrence.

**Limit.** Exact global recurrence for a smooth compact disturbance is excluded in the stated class. Noncompact tails, tolerance tests and local returns remain distinct.

Further arguments with their own hypotheses · [620](recent.md#p620) · [621](recent.md#p621)


<a id="s10.12"></a>
## 10.12 · Which return measurements resolve an internal sign?

Prior steps · [0.5](00-field.md#s0.5) · [10.11](10-tests.md#s10.11) · [8.9](08-assemblies.md#s8.9)

Fix a nonzero exterior rate a. In the rotating frame assume a smooth family of full returns of map and momentum up to translation L and spatial rotation Θ about a common axis through the chosen origin. Set $`W=E-aQ`$ with E and Q the integrated laboratory excess and axial excess under the same subtraction. Use $`A=\int_0^\tau\!\int(\sqrt D-b)\,dx\,dt`$, the negative of the subtracted Lagrangian integral. This is distinct from the integral of conjugate momentum along a cycle.

On a solution the interior first variation vanishes. Variation of the starting pair cancels between matched endpoints. At the final time the displacement at fixed time contains $`-m_t\,\delta\tau`$ and the negative spatial generators of the matching motion. In the variation of A the first combines with the upper limit to give $`W\,\delta\tau`$. The two generators contribute $`-P\,\delta L-J\,\delta\Theta`$, where P and J are the axial momentum and spatial angular momentum. Denote the remaining side contribution by B. Therefore
```math
 \delta A=W\delta\tau-P\delta L-J\delta\Theta+B,\qquad
 aQ\delta\tau=E\delta\tau-P\delta L-J\delta\Theta-\delta A+B.
```
If duration is constant, this gives a compatibility condition without determining Q. A shift in the time origin does not vary the duration. Independent variations with nonzero duration derivative must agree.

Study 622 uses a normalized annular average on radii 8 through 12 with a=0.4. The phase has coefficients $`(\omega,m,k)=\pm(0.72,2,0.14)`$ in time, azimuth and z. Sign reversal preserves mechanical quadratic data, but subtraction of the background shifts both signed readings. Direct Q values are 0.541894 and −1.414765. Vary duration, displacement and frequency, then vary the axial slope too. In the last test the moving ends contribute B. Omitting B can reverse the inferred sign. Use the independent integral and centred differences in s622.py to test this at three radial orders.

**Limit.** A full return is assumed. The annular calculation tests the boundary formula. It gives no existence result for a free localized branch.

Further arguments with their own hypotheses · [622](recent.md#p622)

<a id="s10.13"></a>
## 10.13 · How long must the boundary be observed?

**Theorem** · specified uniform great-circle reference with absolute rate below one.

Previous step [10.11](10-tests.md#s10.11). Common results B, C.

Fix a ball of radius L and the rate $`0\le a<1`$. A measurement consists of N and **all** its first derivatives on the entire lateral wall. Put $`b=\sqrt{1-a^2}`$. Every duration $`T>2L/b`$ admits a sufficiently small neighbourhood in the twice continuously differentiable norm on this cylinder where the record stably determines the interior history. The size of that neighbourhood can shrink as T approaches the threshold.

To test sharpness, replace the local reference at the middle time by a slightly faster rotation. Its cone is narrower. A small smooth perturbation supported near the centre now misses the wall in both time directions, even at equality for the original rate. The obstruction is uniform over neighbourhoods. It does not imply failure for every individual reference trajectory.

**Limit.** The theorem concerns a fixed sphere and a full trace. Integrated fluxes alone and a moving sphere require separate tests.

[Reproduction](feedback/README.md) · [Study 623](recent.md#p623)

<a id="s10.14"></a>
## 10.14 · Which part of an observed return survives the resolution test?

**Numerical** · sampled periodic cube with declared preparation and observation interval.

Previous step [10.13](10-tests.md#s10.13). Common results B, C.

On an axisymmetric reference of rate 0.25, start from a smooth map with positive lower bound on squared equatorial projection. Follow the moving meridional disk of radius 4.1 centred at cylindrical radius 6.5 and height 0.75t − 1.3. Over times 18 to 54 the computed boundary winding stays one under the recorded interpolation bounds. The original cap tests 0.77 and 0.95 fail. The stated bound 0.99 was chosen **after** inspection. Read mechanical integrals in a separate smooth moving weight with plateau radius 14 and taper length 3. At both spacings the mean internal action rate is positive, work decreases and the local excess changes sign. These are simultaneous observations on each trajectory.

In another experiment subtract the independent travelling background and free pulse before reading the even part in amplitude. On all five records containing the linked configuration the interval ending at 6.72 first exceeds the angle gate. The apparent late transfer between 19 and 24 is therefore excluded. Small errors in total work did not detect the resolution failure.

**Limit.** The disk is a symmetry reduction. Its winding is distinct from a three-dimensional linking number. A finite internal rate does not give a discrete action unit.

[Reproduction](feedback/README.md)

<a id="s10.15"></a>
## 10.15 · Can a layer recover the interior path in one period?

**Conditional** · open smooth solutions observed on a bounded cylinder.

Previous step [10.13](10-tests.md#s10.13). Common results B, C.

Record N and all spatial and temporal first derivatives on the entire sphere. Require both competing continuations to return in N and Π throughout the ball. Test one continuation using the induced metric g and a smooth time-periodic weight φ. With $`X=\nabla_g\phi`$, $`H=\nabla_g^2\phi`$ and a positive constant c require
```math
H-cg>0,\qquad H(X,X)+c g(X,X)>0 .
```
The first inequality is positive definiteness on all real vectors. These hypotheses allow uniqueness on the time cylinder even when the observation is shorter than a diameter crossing.

**Limit.** The weight is a condition on an interior solution. A repeated trace supplies neither existence nor a full interior return.

[Reproduction](limits/README.md) · [Study 628](recent.md#p628)

<a id="s10.16"></a>
## 10.16 · Which centre does a conserved impulse move?

**Conditional** · open three-space with a constant exterior.

Previous step [10.15](10-tests.md#s10.15). Common results B, C.

Define $`K=\int x E\,d^3x-tP`$ for the excess energy density E and total momentum P. Integrate the divergence law once with weight x. With integrable moments and vanishing boundary terms the resulting position is $`(K+tP)/\int E`$. A finite moving aperture contributes a surface term. A position obtained by matching the map has a different differential. At rest on a fixed template its best translation satisfies $`I\,\delta\dot Y=\delta P`$ in the normal graph metric.

**Limit.** These are short-time responses. The template is part of the measurement. Long-time motion requires another test.

[Reproduction](limits/README.md) · [Study 633](recent.md#p633)

<a id="s10.17"></a>
## 10.17 · When does a long time average resolve the response?

**Conditional** · uniform rotation at both longitudinal ends.

Previous step [10.16](10-tests.md#s10.16). Common results B, C.

Separate a drift from a bounded periodic displacement. For each fixed launch the endpoint displacement divided by duration vanishes. Varying the launch before taking the long-time limit differentiates the internal phase as well. If a relative position is $`f(\omega(u)t,u)`$ with launch parameter u, its derivative divided by t contains $`\omega'(u)f_1(\omega t,u)`$. This term can oscillate without decay. Comparing equal laboratory durations can therefore hide agreement on matched events.

**Limit.** The extended example has finite excess per transverse area. The three-dimensional construction realizes predetermined finite intervals with increasing support.

[Reproduction](limits/README.md) · [Study 634](recent.md#p634)

<a id="s10.18"></a>
## 10.18 · Can the mean period conceal a nonlinear departure?

**Conditional** · uniform rotation at both longitudinal ends.

Previous step [10.17](10-tests.md#s10.17). Common results B, C.

In $`X=ax/b`$, $`T=at`$ use the standing profile with shape parameter $`0<k<1`$ and recurrence interval $`2\pi/\sqrt{1-k^2}`$ in T. Add a long transverse variation of wave number q. Its growing branch has laboratory exponent $`kb\lvert q\rvert+o(\lvert q\rvert)`$. Starting earlier on the same nonlinear history gives arbitrarily small initial deviations with a fixed later departure in the same windows. This is an existence result for particular perturbations.

**Limit.** Saturation, recovery, generic instability of compact three-dimensional carriers and the fate of a moving pair remain open.

[Reproduction](limits/README.md) · [Study 637](recent.md#p637)

<a id="s10.19"></a>
## 10.19 · Can a layer of different clocks repair the planar repeat?

**Conditional** · uniform rotation at both longitudinal ends.

Previous step [10.18](10-tests.md#s10.18). Common results B, C.

Allow both arguments of the exact repeating section to be affine in the longitudinal coordinate and time, with coefficients and shape varying smoothly across one or two entire transverse directions. Require positive localization rate, nonzero internal rate and the same rotating far reference. Compare the two longitudinal ends independently. The absent constant harmonic obstructs centre motion in this family. The second tail order fixes both the magnitude and the sign of the clock rate. A test solely in the tail still allows an apparent phase tilt.

**Limit.** The obstruction concerns this section ansatz. More general varying profiles and finite transverse boundaries remain open.

[Reproduction](limits/README.md) · [Study 638](recent.md#p638)

<a id="s10.20"></a>
## 10.20 · How much time can fixed work buy inside a ball?

**Conditional** · open three-space with a constant exterior.

Previous step [10.19](10-tests.md#s10.19). Common results B, C.

Let W be finite total excess over the constant reference and $`W_R(t)`$ its part inside a fixed ball. In the equatorial reduction impose $`\lvert\sqrt D-1\rvert/(\sqrt D+1)\le R/[16(R+r)]`$ along the observed history, with distance r from the centre. The weighted space-time balance yields
```math
\int_0^T W_R(t)\,dt\le144RW,\qquad T\le144RW/m
```
whenever the time mean in the ball is at least m greater than zero. Repeated entries count against the same budget.

**Limit.** The hypothesis controls the actual history. This does not exclude strong configurations outside the inequalities or impose the same bound on a rotating exterior.

[Reproduction](limits/README.md) · [Study 640](recent.md#p640)

<a id="s10.21"></a>
## 10.21 · Does a rotating exterior change the cost of residence?

**Conditional** · specified uniform great-circle reference with absolute rate below one.

Previous step [10.20](10-tests.md#s10.20). Common results B, C.

Fix $`0<a<1`$, $`b=\sqrt{1-a^2}`$ and subtract $`aq_3+b`$ from the Hamiltonian density. The tangent estimates have scales $`R/b`$ for longitude and $`R/b+aR^2/b^2`$ for latitude. For the nonlinear wide family take a smooth localized latitude profile of width R and amplitude of order $`R^{-3/2}`$. Adjust its normalization to hold W fixed. The resulting longitudinal response must be evolved as well. For large R there are histories with positive relative occupancy on a time scale proportional to $`R^2`$.

**Limit.** The limit changes both the initial data and the observation radius. Persistent work for arbitrarily long times at one fixed radius is a separate problem.

[Reproduction](limits/README.md) · [Study 641](recent.md#p641)

<a id="s10.22"></a>
## 10.22 · Can a section cover both poles with zero rim winding?

**Conditional** · specified uniform great-circle reference with absolute rate below one.

Previous step [10.21](10-tests.md#s10.21). Common results B, C.

Take initially constant N with velocity $`a(0,\cos f,\sin f)`$ for a smooth compactly supported direction change f. Choose the finite observation period before choosing the preparation width. On an oriented disk put $`Z=N_1+iN_2`$. Keep Z nonzero on the rim at the observation. The signed degrees at the two poles use the oriented sphere. Excision gives
```math
m=d_+-d_-,\qquad \int N^*\Omega=2\pi(d_++d_-)-\oint N_3\,d\arg Z .
```
The constructed sequence passes from zero through equal negative degrees, zero, equal positive degrees and back to zero. At a rim passage the corresponding degree need not exist. A complementary region compensates the disk.

**Limit.** These are section degrees. They determine neither three-dimensional linking nor a persistent separated pair. A prescribed preparation does not select a universal unit of work.

[Reproduction](limits/README.md) · [Study 642](recent.md#p642)

<a id="s10.23"></a>
## 10.23 · Can all initial lines disappear while the two degrees stay fixed?

**Conditional** · open smooth solutions observed on a bounded cylinder.

Previous step [10.22](10-tests.md#s10.22). Common results B, C.

On each normal disk of a closed tube count both polar values. If the lateral boundary avoids them for the whole interval, each degree is constant in disk angle and time. A nonzero degree for a regular value forces a curve with nonzero longitudinal winding. For a regular space-time inverse image, a component with nonzero net winding joins the two time slices. Test next whether any path on it has nondecreasing time. That extra requirement distinguishes the survival of a branch from the survival of its oriented count.

**Limit.** A fold can preserve both degrees while reversing temporal order. An observed level can also move outside the signal cone.

[Reproduction](circulation/README.md) · [Study 644](recent.md#p644)
