# S2D-09 · Encounters, release and memory

### Reading through 1105 · Can a sign pass without net work transfer?

A fixed disk can show an early excess and nearly lose it after transit. Compare with and without a pulse on each preparation separately.

For a symmetric longitudinal encounter, the linear coefficient of the leading transfer polynomial is 15 while its evaluation at one is 8. The residual ratio is family specific. A subsequent probe can distinguish histories with matched first readings (1055 and the two-contact test).

In study 1034 the return of a shape need not return the three internal values to the same orientation. The result requires the permitted paths and does not specify their free production.

Study 973 treats arrival counts. For a signed second input, use the mixed difference of four histories to separate order sensitivity from either label alone.

For signs ordered (++ , −+ , +− , −−), the weights (1,−1,−1,1)/4 remove both single-input terms and the constant. The weights (1,−1,1,−1)/4 isolate the first input averaged over the second.

For a mirror preparation the normal work current can be odd under the reflection and hence vanish on its fixed plane. A target reflection of height has determinant −1. The internal cross product transforms as an axial vector in target coordinates. Its transverse sign can compensate the spatial normal reversal. A transverse flux is therefore allowed by symmetry even when the work current is zero. This argument permits the flux and does not by itself prove it is nonzero.

In a separate axial trial, equal-height inputs at ±64 on h = 0.10 again show two lines at 102.4. Each isolated run shows a line at the same sample. From 108 to 124 the share inside central radius 14 is below 0.000064. Only one of eight paired runs reaches the late interval. The symmetry argument and this trial are distinct witnesses. Two separated inputs can leave a mixed fourth harmonic in an evolving receiver. Check both single-input controls and translations of the measuring frame.

With the specified reflection and target restrictions a nonzero transverse current can require both inputs. The sign alone carries no fraction of the work. [Joint-origin test](origin.md)

**[Transfer test](transfer/README.md)** · A pair can have a local transfer root when neither isolated input has one in the stated one-dimensional construction.

**Environment supplement.** Changing the approach time alone can reverse an oscillatory contribution to transferred work even when a common phase drops out. A relative sign at a single delay is insufficient evidence for a persistent interaction. [Derivation and scope](variation/README.md).

[Common input and balances](base/CORE.md) · [Calculations](base/NUMERICS.md) · [All studies](studies.md) · [Nine records](records.md)

A passage can change the set of regular fibres, release a component already in the incident spectrum, or leave a measurable difference in later probes. We separate these mechanisms by inspecting the initial data and comparing fluxes on a complete time interval.

[Conditions and dependencies](DEPENDENCIES.md) · [Reading order](README.md)

<a id="s9.1"></a>
## 9.1 · What was actually created?

**Identity** · persistent separation in a contractible chart · smooth data on D>0.

Previous steps [8.3](08-assemblies.md#s8.3), [6.3](06-rings.md#s6.3). Common results B.

Take a smooth solution from $`t_0`$ to $`t_1`$. For the root action the substitution $`\widehat N(t)=N(t_0+t_1-t)`$ gives $`\widehat\Pi=-\Pi`$ at the reversed time, unchanged $`D,e`$ and opposite $`S`$. This follows because $`V`$ changes sign while $`M`$ does not. Reversal of a prescribed moving exterior must also reverse that exterior. Reversing only the inner pulse generally produces different data.

If a reversed history begins with one connected preimage and ends with two capped components, it proves that such a separation is possible for prepared data. It does not show production from two unlinked remote waves. In particular $`H_{\rm total}=0`$ permits already separated local $`+1,-1`$ at the start. Inspect the initial restrictions and the regularity of the whole intervening history. Study 310 makes the saddle event explicit.

**Boundary.** Prepared separation is different from a general incident-wave threshold.

Further arguments with their own hypotheses · [310](studies/LXXXIII.md#p310)

<a id="s9.2"></a>
## 9.2 · Was a pair already encoded?

**Numerical** · equivariant ansatz and separate scattering input · prescribed periods or a chosen cover.

Previous steps [2.4](02-waves.md#s2.4). Common results B, N2.

The equivariant preparation below has an assigned azimuthal slope $`\kappa`$ and transverse periods. Its reduced scalar equation follows exactly by differentiation of the determinant. Passing from that equation to a focusing envelope is a separate approximation at small amplitude. A spectral zero in the incoming envelope is present before contact. A subsequent localized fraction can be the release of such a component. Compare the incident potentials at different phases before interpreting the outgoing picture.

For a one-level output, the ratio between the work collected in $`[-R,R]`$ and that in the expanding window equals $`\tanh(2\eta R)`$ because the common input norm cancels. In particular the ratio tends to zero as $`\eta\downarrow0`$ for fixed $`R`$. Two small fractions with different windows can describe a single state. In 339 the lift to the full equation is controlled in its stated regime. A single sign change found by bisection does not by itself prove spectral completeness, and 340 tests departures from the stripe symmetry.

### Supporting argument 2 · Spectral input to a window formula

For $`N=(\sin f\cos\kappa x,\sin f\sin\kappa x,\cos f)`$ on prescribed transverse periods, the determinant factors into $`(1+\kappa^2\sin^2 f)(1+f_z^2-f_t^2)`$. Put $`U=\sqrt{1+\kappa^2\sin^2 f}`$ and $`S=\sqrt{1+f_z^2-f_t^2}`$. The reduced equation is $`\partial_t(U f_t/S)-\partial_z(U f_z/S)+U'S=0`$.

**Additional premise for this calculation.** Use the focusing envelope $`iq_T+q_{XX}+2|q|^2q=0`$ and its one-level window rule. This extract does not prove the long-time approximation from the preceding equation, the number of discrete levels or the nonlinear scattering theorem. Those are distinct dependencies.

Let $`m=17/20`$, $`b=3/2`$, $`\ell=p=1/50`$. With $`y=(1-|x|)/\ell`$, take $`h(x)=s(y)/(2-\ell)`$ where $`s=0`$ below zero, $`s=1`$ above one and $`s(y)=(1+\exp(1/y-1/(1-y)))^{-1}`$ inside. The input is $`q(X)=q_l(X)+q_l(-X)`$, $`q_l(X)=m h(X+b)e^{ip(X+b)}`$. At a spectral parameter $`i\eta`$, remove a common growing exponential from the two amplitudes. The equations become
```math
 u'=qv,\qquad v'=-\bar q u-2\eta v .
```
Start with $`(1,0)`$ at the left endpoint. Propagate across both pulses by RK4 with $`n`$ steps per smooth edge and $`2n`$ per flat section. Propagate freely in the gap. Bisect the sign change of $`\Re u`$ on $`[0,1/2]`$ for 46 steps. Check the full complex residual. Integrate $`M=\int|q|^2`$ by Simpson panels. The assumed limiting profile $`4\eta^2\mathop{\mathrm{sech}}\nolimits^2(2\eta X)`$ integrates to $`4\eta\tanh(2\eta R)`$ on $`[-R,R]`$. Divide by $`M`$, first at $`R=0.4`$, then in the expanding-window limit. These are fractions, multiplied by 100 for display in percent.

**Boundary.** One isolated root is insufficient for spectral completeness.

Further arguments with their own hypotheses · [339](studies/XC.md#p339) · [340](studies/XC.md#p340)

<a id="s9.3"></a>
## 9.3 · Can a probe register a departed disturbance?

**Reduction** · ordered small probe transport.

Previous steps [2.4](02-waves.md#s2.4). Common results B.

A probe can distinguish histories even when their net accumulated input vanishes. For linearized transport let two short steps act by $`e^{\epsilon A}`$ and $`e^{\epsilon B}`$ on a column. Multiply their power series around the closed rectangle
```math
e^{\epsilon A}e^{\epsilon B}e^{-\epsilon A}e^{-\epsilon B}=I+\epsilon^2(AB-BA)+O(\epsilon^3).
```
For $`A_{12}=1,B_{21}=1`$ with other entries zero, the commutator is $`\mathop{\mathrm{diag}}\nolimits(1,-1)`$. Reversing traversal reverses the second-order term. The individual first-order inputs sum to zero. This finite-dimensional calculation identifies the order to look for. Realization by two actual histories and the bounds on the probe require 337. It would be invalid to count the changed probe itself as proof of remaining work at the encounter.

**Boundary.** The matrix calculation alone does not realize a scattering experiment.

Further arguments with their own hypotheses · [337](studies/LXXXIX.md#p337)

<a id="s9.4"></a>
## 9.4 · Which quantity returns?

**Reduction** · translation invariance in two directions and work per area · two chosen observation times in the commensurate planar family.

Previous steps [4.3](04-layers.md#s4.3), [1.4](01-medium.md#s1.4). Common results C.

For a conserved density on a line, define $`F(x)=\int_{t_0}^{t_1}j(t,x)\,dt`$. Integrating the balance on $`[a,b]`$ gives $`\Delta W_{[a,b]}=F(a)-F(b)`$. If the map returns with its velocity over a full period, all these differences vanish. A common flux can persist on a periodic line. If each end has vanishing integrated flux on an open line, the common value is zero. Nonzero transfer on half-periods remains possible.

In the two-region example below, an infimum over cuts prevents crediting storage in the gap as transfer all the way through it. The upper bound concerns two specified times. For a finite budget on a line it gives a distance penalty in rescaled coordinates. It does not measure work carried by individually labelled components.

### 551. Two separated regions and the cost of distance

On the open line with matching uniform rotation at both ends, a special commensurate two-frequency solution returns with its velocity. Its mechanical flux vanishes. The relative work $`W=\Delta E-a\Delta Q_3=4a(1/k_1+1/k_2)`$ is redistributed through the internal current. For two prescribed cuts in time define the positive through-transfer as the positive part of the infimum of rightward net fractions over all spatial cuts in $`[-Y_0,Y_0]`$, with $`Y_0=(k_1+k_2)aR/\sqrt{1-a^2}`$ for physical half-width $`R`$. Write $`Q=\delta^2`$, $`0<\delta<1`$, $`h=h_0+\delta Y`$. The reduced fraction is $`(1-Q)(\delta\sinh h-Q\sinh Y)/[(\cosh h+Q\cosh Y)^2-(1-Q)^2]`$. At the far cut $`Y=Y_0`$ expand the denominator into $`\sinh^2 h+2Q(1+\cosh h\cosh Y)+Q^2\sinh^2Y`$. For positive transfer set $`u=\sinh h/\delta>\sinh Y`$. Dropping positive terms bounds the fraction by $`(1-Q)(u-\sinh Y)/(u^2+2(1+\cosh Y))`$. Differentiation gives the maximum at $`u=1+e^Y`$. Thus the fraction through every cut is at most $`(1-Q)/[2(1+e^{Y_0})]`$, strictly below a quarter even at $`Y_0=0`$. Reversing $`Y,h_0`$ covers the opposite sign. This bound uses a particular family and time pair. An unrestricted choice of times and finite total work in three open directions remain open.

**Boundary.** A two-time inequality is not a uniform-in-time maximization.

Further arguments with their own hypotheses · [335](studies/LXXXIX.md#p335) · [343](studies/XCI.md#p343) · [549](continuation.md#p549) · [551](continuation.md#p551)

<a id="s9.5"></a>
## 9.5 · Can several encounters belong to one solution?

**Identity** · complete corrected table after independently establishing its product law.

Previous steps [9.3](09-encounters.md#s9.3). Common results G.

Suppose the corrected readouts of two incoming and two outgoing branches are $`C_{ij}=u_i v_j`$. With $`C_{11}\ne0`$ the first three determine $`C_{22}=C_{12}C_{21}/C_{11}`$. The table with entries $`1,2,3,7`$ in row order is impossible in this model even though each entry separately is an admissible product. Near a zero pivot this division is ill conditioned. Use the largest magnitude entry and the undivided minor test. A complete all-zero table is separate. For a sparse graph of observations one must check cycles rather than treating missing entries as zeros.

A product factorization is necessary only once the independently derived contact correction and incidence geometry apply. It leaves rescaling $`u\mapsto cu,v\mapsto v/c`$ free. Actual gluing still requires compatible phases, times, positions, and any rank or sign restrictions. Compare the area correction in 535 with the regional limit in 548. They solve different inverse problems.

**Boundary.** A complete product table is insufficient for a common history.

Further arguments with their own hypotheses · [535](studies/CXVIII.md#p535) · [537](studies/CXVIII.md#p537) · [544](continuation.md#p544) · [548](continuation.md#p548) · [549](continuation.md#p549)

<a id="s9.6"></a>
## 9.6 · Which part of a two-input response belongs to the encounter?

Prior steps · [9.1](09-encounters.md#s9.1) · [0.3](00-field.md#s0.3)

For the same reference define a measurement M on each history at a common time, in common axes. Compute $`M_{AB}-M_A-M_B+M_0`$. An additive response cancels identically. A quadratic detector can give a nonzero result even for a linear field. For example $`|u+v|^2-|u|^2-|v|^2=2\Re(\bar u v)`$. Use the actual field differences and a detector control before inferring interaction. In a tandem window at time 15.84 the rear relative residual norm is 4.725 percent. Emission from the leading centre at 7.92 cannot cover the required distance to that window at unit speed. Initial tails and earlier interactions remain possible. A later directional test needs matched incoming perturbations and exposure times at the two receivers. One terminal ratio cannot supply them.

A stronger test uses the output of one encounter in a second encounter. In 579 the equatorial graph of 2.5 admits such a relay in open space. In transformed time s write $`p=u_s,\ l=\nabla u,\ R^2=1+|l|^2-p^2>0`$. For any unit direction v the density $`e'=(1+|l|^2)/R-1`$ and flux $`S'=-pl/R`$ obey
```math
e'-v\cdot S'=\frac{|l+vp|^2+(R-1)^2}{2R}.
```
Thus both choices of sign are nonnegative. Let $`E'_U`$ be the integral over the selected output and $`\rho_U`$ its integrated deficit in direction v divided by $`E'_U`$. Integrating the opposite sign on the complement gives $`(2-\rho_U)E'_U\le E'+v\cdot P`$. At zero total momentum a nearly perfectly directed output takes at most one half in the limit. The calculation uses one transformed time slice. The finite experiment still needs two more prepared inputs for the next encounter. The weak construction supplies no sustained amplification.

**Limit.** Equal initial totals alone cannot match the incident states.

Further arguments with their own hypotheses · [552](recent.md#p552) · [559](recent.md#p559) · [560](recent.md#p560) · [561](recent.md#p561) · [579](recent.md#p579)

<a id="s9.7"></a>
## 9.7 · Which differences survive a common reading?

Prior steps · [9.6](09-encounters.md#s9.6) · [1.4](01-medium.md#s1.4)

Fix the exterior, the initial slice, the coordinates of the target and the incoming test. The Cauchy state is the pair $`(N,\Pi)`$. A list of integrals $`m`$ would be sufficient for the next measurement $`Y`$ if $`m(f)=m(g)`$ always implied $`Y(f)=Y(g)`$. This is a quantifiable requirement on the chosen class. A single pair of histories disproves it.

In 580 the pre-contact stress tensors agree pointwise, along with work, momentum and vector internal moment. The difference is read in the front and rear of a later probe. For a current with density q and flux j, integrate over two adjacent cells. An internal face contributes the same integral with opposite signs. The sum erases it. A weighted difference with weights +1 and −1 counts it twice. Account for the exterior faces as well. This explains how the observed distinction is compatible with a conserved total. Constructing the incoming data is an additional step in 580.

In a shared tangent frame write each nonzero outgoing component as $`z_i=r_i e^{i\theta_i}`$. Under a common rotation the complex products $`\bar z_i z_j`$ are unchanged. Knowledge of all $`r_i`$ and the products on a spanning tree reconstructs each phase difference by multiplying normalized edge products along a path. A single missing connection leaves an independent rotation of a component. An isolated zero has no phase. Intensities alone lose this test. The separated windows in 595 realize the ambiguity at the level of outgoing data. The slower mean term in 596 has different hypotheses.

A probe reading, the replenishment of an amplitude and the return of ordinary energy require three separate flux balances. In 583 even the same influx can accompany correction or doubling of a squared error.

**Limit.** An observable internal orientation need not stay in a compact region once the probe leaves.

Further arguments with their own hypotheses · [580](recent.md#p580) · [581](recent.md#p581) · [582](recent.md#p582) · [583](recent.md#p583) · [595](recent.md#p595) · [596](recent.md#p596)

<a id="s9.8"></a>
## 9.8 · Can separated envelopes alter each other through the same map?

Prior steps · [9.7](09-encounters.md#s9.7) · [2.5](02-waves.md#s2.5)

**Forward signal.** Write $`N_1+iN_2=\cos f\,e^{i\phi}`$, $`N_3=\sin f`$, $`b^2=1-a^2>0`$, $`X=x/L,\ T=bt/L`$. Begin with zero longitude disturbance and zero initial disturbance speed. In the weak family with amplitude δ, use the unwrapped longitude $`(\phi-at)/(b\delta^2L)`$. Its leading limit Φ and the directional latitude densities satisfy
```math
 (\partial_T+v\cdot\nabla)n_v=0,\qquad
 (\partial_T^2-\Delta)\Phi=g\partial_T\sum_v n_v,\qquad g=a/b^2.
```
The retarded solution integrates the source at $`T-|X-Y|`$ with weight $`1/(4\pi|X-Y|)`$ over the past cone. Thus a gap in the current support does not empty the past cone. Reversing a third angular harmonic leaves moments through degree two unchanged by orthogonality. It reverses a measured mean flux in the gap. A streamline of the mean and an integral curve of the instantaneous velocity answer different questions. The earlier common-axis calculation serves only as a comparison.

**Feedback.** Compare the joint history to each isolated history at identical times. For disjoint packets the first mutual impulse on times of order L is of order $`\delta^4 L^3`$, against budgets of order $`\delta^2 L^3`$. For a common subunit velocity v after the initial front, put $`A=(1-|v|^2)I+vv^t,\ q=z^tAz`$. The unit kernel is
```math
 G=(4\pi\sqrt q)^{-1},\quad
 F=-g^2\nabla(v\cdot\nabla)^2G.
```
Indeed $`Av=v`$, so the second derivative is $`(3(z\cdot v)^2 q^{-5/2}-|v|^2 q^{-3/2})/(4\pi)`$. Taking the gradient shows a transverse inward response and an axial outward response. Doubling a fixed offset divides the kernel by 16. Away from the source $`G`$ is harmonic in $`A^{-1/2}z`$. The weighted trace $`\mathrm{tr}[(I-vv^t)DF]`$ vanishes there because $`I-vv^t=(1-|v|^2)A^{-1}`$. The same harmonicity excludes a strict interior minimum of the potential in a source-free neighbourhood. Finite envelopes require convolution and finite starts also require the initial front.

**Limit.** This is an asymptotic response in an open weak family. The controlled path has vanishing total excess. It supplies neither a universal sign nor a second bound turn.

Further arguments with their own hypotheses · [604](recent.md#p604) · [605](recent.md#p605)

<a id="s9.9"></a>
## 9.9 · Can a directional ratio eliminate the unknown amplitude?

Prior steps · [9.8](09-encounters.md#s9.8) · [1.6](01-medium.md#s1.6)

The derivation from the action follows the directional test below. Take a common speed s strictly between zero and one, in the coordinates of 9.8. Use the same nonzero source weights for each orientation. Write $`\lambda=1-s^2,\ A=\cos^2\theta+\lambda\sin^2\theta,\ B=2\cos^2\theta-\lambda\sin^2\theta`$. The angle is measured from the velocity axis. With r the Euclidean separation and C a positive common factor proportional to $`g^2s^2`$, the interaction coefficient is
```math
 V=C r^{-3}B A^{-5/2},\qquad F_r=3C r^{-4}B A^{-5/2},\quad
 F_\theta=-C r^{-4}\partial_\theta(B A^{-5/2}).
```
Radial signs are outward on the axis and inward at the equator. At a fixed angle away from the radial zero, doubling distance gives 1/16 of the radial response. At equal distance form
```math
 K=-F_r(0)/F_r(\pi/2)=2\lambda^{3/2},\quad
 \tan^2\theta_0=2/\lambda,\quad K\tan^3\theta_0=4\sqrt2 .
```
This eliminates speed as well as amplitude. It does not eliminate the choice of distance metric. At the zero, $`A=3\lambda/(2+\lambda)`$ and $`B'=-2\sqrt{2\lambda}`$. The transverse component survives. An independent check is
```math
 F_\theta(\theta_0)/F_r(0)=\sqrt{2\lambda}\left[(2+\lambda)/(3\lambda)\right]^{5/2}/3.
```
At s=0 the coefficient vanishes. The limiting shape ratio then cannot be measured from zero responses. Near s=1 the equatorial approximation is nonuniform.

**A countertest.** Replace λ by any independently chosen positive shape parameter. The product still agrees. In particular λ=1 gives a fixed angular law $`3\cos^2\theta-1`$. Also multiply V by $`1+\eta\sin^2(2\theta)`$ with η positive. Both axial values, the radial zero, homogeneity and the product survive, but the transverse ratio changes. Thus test the two signed axial readings, the full angular curve and several independently known speeds.

For centred smooth source supports of radius at most d, the first corrections are quadratic in d/r by cancellation of the first moments in the Taylor expansion. The force correction is of order $`d^2/r^6`$ at fixed speed and weights. Near a simple radial zero compare absolute errors or the zero position, never a relative error against zero.

### Derivation · from the determinant to the directional test

Read [the conditional starting point](base/CORE.md) first. This argument derives a coefficient in a particular family of small solutions. It does not derive the choice of exterior, packet preparation, centre convention or probe. The family and order of limits below are necessary parts of the statement.

#### 1. Input and change of variables

Take $`\eta=\mathrm{diag}(-1,1,1,1)`$, $`N\in S^2,\ D=-\det(\eta+dN^t dN)>0,\ \mathcal L=1-\sqrt D`$. Use a latitude f and longitude φ on a chart about the equator. Prescribe $`0<a<1,\ b=\sqrt{1-a^2}`$, $`\phi=at,\ f=0`$ at infinity. On the regular local graph set
```math
 \tau=(t-a\phi)/b,\quad u=(\phi-at)/b,\quad
 t=(\tau+au)/b,\quad \phi=(a\tau+u)/b .
```
Then $`-dt^2+d\phi^2=-d\tau^2+du^2`$. The full induced metric becomes
```math
 \eta_{\tau,x}+du^2+df^2-b^{-2}\sin^2 f(du+a\,d\tau)^2 .
```
The volume term changes by the Jacobian $`(1+a u_\tau)/b`$, a constant plus a divergence. The square-root volume density transforms with the determinant. Count both a field and its first derivatives as degree one. The metric perturbation starts at degree two, so all products of two perturbations start at degree four. Using half the metric trace through degree three gives
```math
 \mathcal L_{2+3}=\tfrac12(u_\tau^2-|\nabla u|^2+f_\tau^2-|\nabla f|^2-m^2 f^2)-g f^2u_\tau,\qquad
 m=a/b,\quad g=a/b^2.
```
In particular the mixed coefficient comes from the time component of the **same determinant**. No coupling is assigned. In this chapter g is a scalar.

#### 2. Cauchy data, scale and extracted order

Start with $`u=u_\tau=0`$. Then $`t=\phi=0,\ \phi_t=a,\ f_t=b f_\tau`$ initially. Convert to Π by the inverse relation in the common input. For each of two disjoint groups choose a real smooth compact envelope $`A_i`$, phase βᵢ and $`0<|v_i|<1`$. Put $`X=x/L,\ T=\tau/L,\ \omega_i=m/\sqrt{1-|v_i|^2},\ k_i=\omega_i v_i`$. The initial values and speeds are the sums with independent amplitudes $`\delta_i`$ of
```math
 \mathop{\mathrm{Re}}\nolimits\,e^{i(k_i\cdot x+\beta_i)} A_i(X),\qquad
 \mathop{\mathrm{Re}}\nolimits\,e^{i(k_i\cdot x+\beta_i)}
 [-i\omega(k_i-i\nabla_X/L)]_{\le40} A_i(X),
 \quad\omega(p)=\sqrt{m^2+|p|^2}.
```
The bracket is the Taylor polynomial in the indicated differential increment. This is a choice of initial data. Keeping just the transport derivative leaves an opposite branch of order $`L^{-2}`$, outside the estimates used below. On the fixed interval up to T₂ require a positive gap between the transported supports. From T₁ to T₂ require $`|X-Y|<T`$ with a positive margin for X near the moving first group and every Y of the second initial support. Impose the reverse condition to compare both forces.

For a functional, average its values over independent input signs at magnitude δ, subtract both sign-averaged single inputs, add the background and divide by $`\delta^4`$. Take δ to zero at fixed L, then L to infinity. This extracts the coefficient [22] of $`\delta_A^2\delta_B^2`$. At each fixed L the regular smooth small-data evolution over the finite time interval is used only near the reference solution. Finally shrink the relative source sizes at fixed separation. Do not exchange these limits with long-time evolution.

#### 3. Source and feedback

Variation gives $`u_{\tau\tau}-\Delta u=g\partial_\tau(f^2)+\cdots`$ and
```math
 (\partial_\tau^2-\Delta+m^2) f=-2g f u_\tau+\mathcal C_3(f)+\cdots .
```
The pure cubic terms from the quartic action affect each isolated packet. They drop out of the separated mixed measurement in the limit. The linear latitude $`F_i`$ travels to leading order as $`A_i(X-v_i T)\cos(k_i\cdot x-\omega_i\tau+\beta_i)`$. Its squared weak density is $`n_i(X-v_i T)`$, $`n_i=A_i^2/2`$. The coefficient $`U_i`$ of $`\delta_i^2`$ in u solves the zero-data wave equation forced by $`g\partial_\tau F_i^2`$. The slow reading $`\Phi_i= \lim U_i(LT,LX)/L`$ obeys $`\Box\Phi_i=g\partial_T n_i(X-v_iT)`$, $`\Box=\partial_T^2-\Delta_X`$.

**Why multiplication here is permitted.** A weak average alone would not justify a feedback law. In the exact positive frequency representation the envelope multiplier after removing the carrier is $`\exp(ip\cdot X-iLT[\omega(k+p/L)-\omega(k)])`$. Taylor expansion at fixed T through degree 24 in $`1/L`$ leaves an $`O(L^{-25})`$ error in smooth norms and volume-normalized Sobolev norms. Indeed derivatives of ω are bounded at fixed positive m, polynomial weights in p are integrable against the rapidly decaying envelope transform, and the prepared derivative differs from the exact multiplier by $`O(L^{-41})`$. Every coefficient is supported on the translated envelope. This suppresses local mixed products and their forced wave terms through the orders used here.

On the first support the retarded integral of the second has no front endpoint on its leading support. Its oscillatory square has phase $`2L[k_B\cdot Y-\omega_B(T-|X-Y|)]`$ with gradient bounded below in magnitude by $`2L(\omega_B-|k_B|)`$. The gap excludes the kernel singularity on that support. Repeated integration by parts removes the fast terms even after two slow derivatives. The remainder can be differentiated in $`Y=X+r\hat n`$ before integrating the locally integrable radial kernel. The slow part thus converges strongly there through two derivatives with $`O(1/L)`$ error. This argument fails if the source overlaps the test region or its initial front reaches the window.

Use a smooth window equal to one around group A, with its derivative supported in the gap. For $`P_A^f=-\int f_\tau\nabla f\,dx`$ the free terms are boundary fluxes. At the extracted order the surviving integrand from $`-2g f u_\tau`$ is $`g\partial_i(F_A^2)U_{B,\tau}`$. Parts integration puts the derivative on the strongly convergent factor. The gap also removes window derivatives at this order, since the free factor vanishes there to the required accuracy. Thus
```math
 \lim L^{-3}[22]\,\Delta P_A^f
 =-g\int_{T_1}^{T_2}\!\!\int n_A(X-v_AT)\nabla_X\partial_T\Phi_B\,dX\,dT .
```
The measure contributes $`L^3`$, the time interval contributes L and the spatial derivative contributes $`L^{-1}`$. This is the change of a component momentum under a specified subtraction, not a balance law for an isolated body. The normalized elapsed time uses the graph clock. It agrees with the unperturbed $`bt/L`$ at leading order. For an original-time measurement the endpoint convention must also be fixed.

#### 4. Retardation and differentiation

The three-dimensional retarded kernel is $`\delta(T-|X|)/(4\pi|X|)`$ for positive time. Pull $`-v_B\cdot\nabla_X`$ outside the integral for the translated density. For an initial point Y put $`Z=X-v_BT-Y`$. The delay satisfies $`\ell=|Z+v_B\ell|`$. Squaring gives $`\lambda\ell^2-2(v_B\cdot Z)\ell-|Z|^2=0,\ \lambda=1-|v_B|^2`$. The positive root and its Jacobian give
```math
 G_v(Z)=[4\pi\sqrt{\lambda|Z|^2+(v\cdot Z)^2}]^{-1},\qquad
 \Phi_B=-g(v_B\cdot\nabla_X)\int G_{v_B}(Z)n_B(Y)dY .
```
The initial-front indicator is one throughout the stated measurement. Now $`\partial_T Z=-v_B`$, so the coefficient per pair of unit weights is $`-g^2\nabla(v_B\cdot\nabla)^2G_{v_B}`$. For common speed s on the z axis, two z derivatives yield the potential
```math
 V={g^2 s^2\over4\pi}\,
 {2z^2-\lambda(x^2+y^2)\over[z^2+\lambda(x^2+y^2)]^{5/2}} .
```
For extended groups integrate against both profiles. Taylor expansion about the two centroids cancels the first moments. Only in the point limit is the ratio in this section exact for these weights. The test [from the retarded root](from_root.py) constructs derivatives by series arithmetic without consulting a stored answer. It checks the coefficient algebra and does not prove the asymptotic estimates.

[Measurement protocol](FIELDS.md) · [rebuild numerical examples](rebuild/README.md)

**Limit.** The invariant belongs to the leading common-velocity point kernel after the fronts. An entire class of angular potentials has the same invariant.

Further arguments with their own hypotheses · [604](recent.md#p604) · [605](recent.md#p605) · [606](recent.md#p606)

<a id="s9.10"></a>
## 9.10 · Can the carrier change during transmission?

Prior steps · [9.8](09-encounters.md#s9.8) · [9.9](09-encounters.md#s9.9)

In 612 compare the outgoing shape in E after W alone with the chain W to C to D to E. Remove a common rotation and delay before assessing the direct path. The changed curvature in D reverses a bend in E relative to the control, and D recovers after this encounter. The later carrier can thus differ from the original one. Follow the local change separately from the balancing distant copies. In 613 test an initially scalar description by differentiating the map and its momentum together. Two independent variations of curvature combinations along a level surface can supplement the original normal variation. A nonzero three-row minor for the pair survives invertible coordinate changes. The rank of the map alone cannot exceed two. Neither calculation implies that every acquired difference is transmitted.

**Limit.** A finite sequence is demonstrated. Arbitrarily long transmission within one initial compact support is open.

Further arguments with their own hypotheses · [612](recent.md#p612) · [613](recent.md#p613)

<a id="s9.11"></a>
## 9.11 · What information survives a local return?

**Construction** · a prepared path and a first variation on a broad transverse support.

Previous step [9.3](09-encounters.md#s9.3). Common results B, C.

Write $`u=t-z,\ v=t+z`$. A path runs over $`0<u<U`$. The small incoming test has support at $`v>2U`$ and is already present at launch. Thus the original section has completed its path when the encounter takes place elsewhere. Compare opposite paths of degree three with turns (1, −2, 1) and (−1, 2, −1) at squared relative sizes 1, 2 and 3. Both total turns and their first moments in squared size vanish. The profiles can have equal integrated costs and return every regular label.

The same initial test at normalized radius $`\sqrt 2`$ comes back rotated by $`\mp74/315`$ turns relative to one shared basis. The distance between the unit answers is 1.99103 out of 2. A local repetition can therefore conceal a spatial record. The full data on the subsequent domain of dependence differ.

**Limit.** The incoming test is prepared. The numerical separation is a broad-support linear-response limit. No spontaneous repetition follows.

[Reproduction](feedback/README.md) · [Study 624](recent.md#p624)

<a id="s9.12"></a>
## 9.12 · Can two outgoing shells restore work to a ball?

**Construction** · small smooth releases in open space with a constant far field.

Previous step [9.4](09-encounters.md#s9.4). Common results B, C.

Place two smooth radial pulses on distinct target meridians. Each is outgoing in its angle coordinate. The direct linear fronts remain disjoint. The outer pulse generates an inward correction at cubic order. Its constant part disappears from the relevant reading. The next deformation of the other pulse contributes to the late field at order $`\epsilon^7t^{-3}`$. The ordinary separate tails scale as $`\epsilon^3t^{-4}`$. Balance them at $`t=\tau\epsilon^{-4}`$ on a fixed compact interval of positive scaled time.

For perpendicular directions choose the positive mixed coefficient and set $`\beta=\kappa/k`$. The derivative of the leading work, up to a positive constant, is
```math
\frac{d}{dx}\frac{(1-x)^2+\beta^2}{x^{10}}=
2x^{-11}\big[(x-1)(5-4x)-5\beta^2\big].
```
The bracket reaches its maximum at 9/8. Strict growth somewhere requires $`\beta^2<1/80`$. The uniform remainder preserves strict signs on a smaller closed interval for sufficiently small amplitude. Singles and the common-meridian control lose work there.

**Limit.** The recovered fraction scales as the 44th power of amplitude. Both shells escape. There is no surviving centre in this example.

[Reproduction](feedback/README.md) · [Study 625](recent.md#p625)

<a id="s9.13"></a>
## 9.13 · Can angular momentum come back with the work?

**Construction** · small smooth releases in open space with a constant far field.

Previous step [9.12](09-encounters.md#s9.12). Common results B, C.

At the quiet reference prescribe both normal coordinates and their time derivatives from three separated outgoing dipoles. On each active off-axis point at launch the exact work flux and positive axial angular flux are outward. On a fixed sphere the two inward rates are the negatives of the integrals of $`S_r=-\Pi\cdot N_r`$ and $`\mathcal J_r=-P^r\cdot N_\phi`$, with $`P^\mu=-\sqrt D\,g^{\mu\nu}N_\nu`$. Symmetry keeps the linear momentum inside zero.

After the direct fronts leave, exterior cubic sources give a returning field. Set $`t=T\tau,\ s=\tau-1,\ A=\epsilon^3\lvert K\rvert T^{-6}`$. The leading transverse field divided by A is a constant unit phase times $`(x_1+i x_2)\tau^{-6}(s-i\eta s^2)`$. Integrate its gradient and angular density over volume V of radius R.
```math
\frac{E_R}{VA^2}\sim\frac{s^2(1+s^2)}{\tau^{12}},\qquad
\frac{5T J_R}{2VR^2 A^2}\sim\eta\frac{s^2}{\tau^{12}} .
```
The common factor has derivative $`2s(1-5s)/\tau^{13}`$. On 1.05 through 1.15 in τ the work rises and the sign of the moment increment is η. The exterior pays the balance. Here the spatial moment equals the negative axial internal moment.

**Limit.** First choose T large, then the amplitude small. Moving the window changes the preparation. Both contents eventually decay.

[Reproduction](feedback/README.md) · [Study 626](recent.md#p626)

<a id="s9.14"></a>
## 9.14 · Must the two angular transfers have opposite signs?

**Construction** · small smooth releases in open space with a constant far field.

Previous step [9.13](09-encounters.md#s9.13). Common results B, C.

The single azimuthal channel in the preceding construction enforces J = −Q. Use two groups of eight disjoint outgoing shells instead. Keep each modulus fixed across the comparisons. Changing the constant phase on a disjoint shell preserves its initial pointwise mechanical tensor and axial current. Use the two opposite azimuthal orientations. Their leading energy contributions add. The spatial and internal moments use their sum and difference because the azimuthal derivative changes sign between orientations.

Write $`s=\tau-1`$, $`G=s^2/\tau^{12}`$ and use the phase polynomials $`s-i a_\pm s^2`$. To leading order in the separate normalizations,
```math
\mathcal E=G(2+(a_+^2+a_-^2)s^2),\quad
\mathcal J=G(a_++a_-),\quad
\mathcal Q=G(a_- -a_+).
```
For each of the four choices $`(j,q)=(\pm1,\pm1/2)`$ set $`a_\pm=(j\mp q)/2`$. The work derivative is positive on the same closed interval 1.05 through 1.15. The other rates have the prescribed signs there for sufficiently large scale and then sufficiently small amplitude.

**Limit.** These are distinct prepared solutions. Zero net transfer on a time interval can conceal nonzero rates. No universal conversion factor or repeated self-excitation is inferred.

[Reproduction](feedback/README.md) · [Study 627](recent.md#p627)

<a id="s9.15"></a>
## 9.15 · Whose work crossed the surface twice?

**Conditional** · a finite observation before signals from the transverse edge arrive.

Previous step [9.14](09-encounters.md#s9.14). Common results B, C.

In a plane region with two counterpropagating families and a gap in front of the launch, use normal flux S and normal stress T in unit-speed coordinates. Set $`j_+=(S+T)/2`$. Along the observation plane integrate
```math
r(t)=t-\int_0^t T\,dt',\qquad s(t)=t-\int_0^t j_+\,dt'.
```
These label crossings by their starting coordinates in this construction. Count the same departing label at its inward crossing and separately subtract the delayed input. An Eulerian difference of two influxes mixes these contributions.

**Limit.** The incoming family is prepared. The label formula uses the plane reduction and its starting gap.

[Reproduction](limits/README.md) · [Study 629](recent.md#p629)

<a id="s9.16"></a>
## 9.16 · Can a later encounter read an integer mechanically?

**Conditional** · a finite observation before signals from the transverse edge arrive.

Previous step [9.15](09-encounters.md#s9.15). Common results B, C.

Use two great-circle inputs through a common point with orthogonal initial tangents. Use signed angular coordinates X,Y along the inputs. The mixed equation is invariant under reciprocal rescaling of the coordinates, so the normalized scalar product of tangents takes the form $`C=S(XY)`$. In the regular straight part of the second input let $`X=2\pi m+x`$, $`0<x<2\pi`$. Then
```math
B=C_X C_{XY}-C_Y C_{XX},\qquad m=\left\lfloor\frac{C_X C_Y}{2\pi B}\right\rfloor .
```
Retain the orientation of the second input throughout the comparison.

**Limit.** Requires the specified input directions, calibrated derivatives and a regular point with nonzero B. A reflection of the whole preparation preserves the mechanical record.

[Reproduction](limits/README.md) · [Study 632](recent.md#p632)

<a id="s9.17"></a>
## 9.17 · Can separated outgoing groups retain an orientation signal?

**Conditional** · small smooth releases in open space with a constant far field.

Previous step [9.16](09-encounters.md#s9.16). Common results B, C.

On a constant initial map choose two small, radially separated velocity profiles F and G with fixed lengths. Rotate one tangent direction. Write c for the dot product of the unit directions and ε for the common amplitude. The pointwise initial stress is unchanged. For the constructed profiles the change of outgoing work in each F band relative to its isolated continuation has expansion
```math
\epsilon^4(C_0+c C_1+c^2 C_2)+O(\epsilon^6),\qquad C_2<0 .
```
The direct G exit is outside causal reach. The later G exit balances the change up to the remainder.

**Limit.** This construction compares escaping groups. It provides no bound-state survival or static force. The portable calculation checks coefficients.

[Reproduction](limits/README.md) · [Study 635](recent.md#p635)

<a id="s9.18"></a>
## 9.18 · Can a returned shape have a different orientation at zero total moment?

**Conditional** · small smooth releases in open space with a constant far field.

Previous step [9.17](09-encounters.md#s9.17). Common results B, C.

Set $`N_1+iN_2=e^{iu}`$ on the equator and $`p=u_t/\sqrt{1+\lvert\nabla u\rvert^2-u_t^2}`$. The evolution is $`p_t=\mathrm{div}(\nabla u/\sqrt D)`$. Prescribe two angular harmonics with indices 1 and 3 on a continuation plane. With rates λ and $`3\lambda-1`$ they repeat after time $`2\pi`$ up to the same spatial rotation $`2\pi\lambda`$ modulo a full turn. Their relative phase changes during the interval.

**Limit.** The release is prepared outside the ball as well. This gives a finite local return, with no recurrence of the whole open release.

[Reproduction](limits/README.md) · [Study 639](recent.md#p639)

<a id="s9.19"></a>
## 9.19 · Does an inverse square impulse identify a steady force?

**Conditional** · specified uniform great-circle reference with absolute rate below one.

Previous step [9.18](09-encounters.md#s9.18). Common results B, C.

Use a rotating exterior with $`0<a<1`$, $`b=\sqrt{1-a^2}`$. Add two copies of a smooth compact third velocity component at $`x=\pm R`$. The initial map is constant. Take equal signs minus opposite signs. The initial mechanical densities agree. For $`H=1+T^{tt}`$, $`S=T^{tx}`$ define $`G=T^{xx}-b^2H-(1-2b)`$. Bars integrate over the transverse plane. The difference in right-half impulse at T obeys
```math
I(T)=\frac12\sum_{\pm}\int_0^T \overline{\Delta G}(t,\pm b(T-t))\,dt .
```
Indeed, apply the two conservation laws to the differences of $`S\pm bH`$. The sources are both $`-\partial_x\Delta G`$. Integrate the translated sources on the right half-line. This part is exact. The two moving sections were identified after the finite-time checks.

**Limit.** The asymptotic result takes the weak coefficient first, full passage second and large separation last. At fixed time the contrast vanishes for sufficiently distant compact data. The observable includes waves.

[Reproduction](limits/README.md) · [Study 643](recent.md#p643)

<a id="s9.20"></a>
## 9.20 · Which target values travel with positive work?

**Conditional** · open smooth solutions observed on a bounded cylinder.

Previous step [9.19](09-encounters.md#s9.19). Common results B, C.

Let $`w>0`$ and $`J`$ be the work density and current in the chosen frame. A value of the map is carried along $`\dot x=J/w`$ in axes rotating at $`\omega(t)`$ exactly if
```math
w(N_t-\omega\times N)+\sum_i J_i\partial_i N=0
```
along that path. At a given time set $`Y=N_t+(J/w)\cdot\nabla N`$. Solve $`(\int(I-NN^t))\omega=\int N\times Y`$ with the same positive weight in both integrals. These are the normal equations for a common rotation. Check the residual, including the null space when the matrix is singular.

**Limit.** Fitting the axes independently on each trajectory would remove the test. A single target coordinate can travel even when this test fails.

[Reproduction](circulation/README.md) · [Study 645](recent.md#p645)

<a id="s9.21"></a>
## 9.21 · Can height be carried while the angular rate reverses?

**Conditional** · open smooth solutions observed on a bounded cylinder.

Previous step [9.20](09-encounters.md#s9.20). Common results B, C.

Use latitude f, longitude $`\theta`$, height $`H=\sin f`$, $`C=\cos f`$, $`b^2=1-a^2`$ and $`\gamma=(1-u^2)^{-1/2}`$. Take
```math
X=\gamma(x-ut),\quad q=z-\gamma(t-ux),\quad
f=F(X),\quad (F')^2=P=(a^2+k^2 C^2)/b^2,\quad \theta=ky+g(q).
```
The two gradients are orthogonal with squared norms P and $`k^2`$. Substituting gives $`J_x=uw`$ and $`w H_t+J\cdot\nabla H=0`$. With $`p=g'`$ the angular rate along the current is $`a(C^2k^2-a\gamma p)/(bw)`$. Height thus survives both crossings of the threshold.

**Limit.** This translating example is local. The compact regular levels constructed separately have stationary surfaces. At a pole the height test loses first-order sensitivity.

[Reproduction](circulation/README.md) · [Study 646](recent.md#p646)

<a id="s9.22"></a>
## 9.22 · Can a positive volume of work complete a spatial turn?

**Conditional** · open smooth solutions observed on a bounded cylinder.

Previous step [9.21](09-encounters.md#s9.21). Common results B, C.

Measure f from the northern axis and set $`N_1+iN_2=\sin f(r)e^{i(\phi+\Omega t)}`$, $`N_3=\cos f`$. Write $`s=\sin f`$, $`p=f'`$, $`L=r^{-2}-\Omega^2`$ and $`\ell^2=(1+Ls^2)/(1+p^2)`$. Varying the radial area density gives
```math
(r\ell p)'=rLs\cos f/\ell,\qquad
1-\ell^2=\frac{2\Omega^2}{r^2}\int_0^r x\sin^2 f(x)\,dx .
```
The second identity follows by differentiating $`r^2(1-\ell^2)`$. It bounds the regular branch for $`0<\lvert\Omega\rvert<1`$. On the band the current is purely azimuthal. Integrate the current divided by the density to count turns.

**Limit.** The construction gives one finite release for each prescribed duration. It does not give indefinite recurrence on one fixed input or stability after the edge signal arrives.

[Reproduction](circulation/README.md) · [Study 647](recent.md#p647)

<a id="s9.23"></a>
## 9.23 · Does zero side traction balance the whole cylinder?

**Conditional** · open smooth solutions observed on a bounded cylinder.

Previous step [9.22](09-encounters.md#s9.22). Common results B, C.

In the unboosted radial solution, $`T_{rr}=b-\ell`$ and $`T_{zz}=b-(1+p^2)\ell`$. Integrate over a solid cylinder C and write $`\Sigma_i=\int_C T_{ii}`$. At first order in a common boost of the complete data, the integrated impulse responses satisfy
```math
M_x-M_z=\Sigma_x-\Sigma_z=K_C
=\tfrac12\int_C(\ell p^2+s^2/(r^2\ell))\,dV>0.
```
Azimuthal averaging supplies the factor one half. Stationarity gives $`\Sigma_x=\lvert C\rvert(b-\ell(R))`$ by the surface moment. Therefore cancellation on the side leaves $`\Sigma_z=-K_C`$. The difference persists when the exterior rate is changed.

**Limit.** An instantaneous common boost probes a prepared volume. Its response is not an inertial law for a freely moving family.

[Reproduction](circulation/README.md) · [Study 648](recent.md#p648)

<a id="s9.24"></a>
## 9.24 · Can a single connected cell turn and balance all three axes?

**Conditional** · open smooth solutions observed on a bounded cylinder.

Previous step [9.23](09-encounters.md#s9.23). Common results B, C.

Let $`\zeta=kz`$ and replace the radial angle by $`f(r,\zeta)`$ with phase $`\phi-\lambda t`$. Set $`P=f_r^2+k^2 f_\zeta^2`$, $`s=\sin f`$, $`L=r^{-2}-\lambda^2`$, $`\ell^2=(1+Ls^2)/(1+P)`$ and $`d=\ell(1+P)`$. The profile obeys
```math
r^{-1}(r\ell f_r)_r+k^2(\ell f_\zeta)_\zeta=L s\cos f/\ell .
```
Work still flows only around the axis. The first nodal faces bound a connected cell. Off-diagonal stresses cancel after angular integration. All integrated components vanish when
```math
\int_C\ell k^2f_\zeta^2\,dV
=\tfrac12\int_C(\ell f_r^2+s^2/(r^2\ell))\,dV
=\int_C(d-b)\,dV .
```
The axial gradient supplies the contribution missing from the radial profile. The traction on a smooth face with outward normal n is $`(b-1/\sqrt{1+(\partial_n f)^2})n`$. Zero work flux across it allows nonzero traction.

**Limit.** The adjacent continuation is present at launch and causally accessible before a full turn. Its regeneration, robustness after the remote edge arrives and autonomous localization remain open.

[Reproduction](circulation/README.md) · [Study 649](recent.md#p649)

<a id="s9.25"></a>
## 9.25 · Can an indefinitely stationary exterior support the turning cell?

**Conditional** · open space with uniform far rotation, finite work and stationary exterior mechanics.

Previous step [9.24](09-encounters.md#s9.24). Common results B, C.

Keep $`0<a<1`$ and write $`m(s,y)=N(s,y+vs)`$ with $`\lvert v\rvert<\sqrt{1-a^2}`$. Require a connected smooth exterior containing all sufficiently distant points, convergence to the rotating background with first derivatives at spatial infinity at each fixed time, and exact time independence of h, S and the entire stress tensor in these translating coordinates for all future times. The stationary metric then forces $`m_s=ae_3\times m`$ eventually on compact subsets, up to a smooth compact boundary. At rest this gives $`J=0`$. At a regular nodal face of the cell in 649 the normal internal current rotates at $`-\lambda`$ instead. The mismatch has magnitude $`(\lambda+a)\lvert\mathcal J\rvert`$ for nonzero face current $`\mathcal J`$. Smooth stationary matching fails even though the work flux through the face vanishes.

**Limit.** This obstruction needs full pointwise stationarity in a connected exterior with the stated far limit. A moving or time-dependent support, averaged balance alone and a finite preparation are different tests.

[Reproduction](circulation/README.md) · [Study 650](recent.md#p650)

<a id="s9.26"></a>
## 9.26 · Can a changing exterior return work without radiating it away?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [9.25](09-encounters.md#s9.25). Common results B, C.

A periodic exterior exchanges positive work in both directions through a sphere. Integrate the radial current over the boundary for each half cycle. Compare the signed integral over the full period with the outward current at infinity. A vanishing net transfer can coexist with two strictly positive one-way amounts.

For the quantitative test use study 651 and inspect `ball`, `ext`, `points`, `strong`. Keep the limiting argument separate from the sampled calculation.

**Limit.** Only a finite interval is realized in a full smooth release. See study 691 for the obstruction at the inner boundary.

[Reproduction](survival/README.md) · [Study 651](recent.md#p651)

<a id="s9.27"></a>
## 9.27 · Does a work map at zero total impulse fix its drift?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [9.26](09-encounters.md#s9.26). Common results B, C.

Even the same pointwise work admits opposite transport. For compact excesses integrate the continuity equation against each coordinate. The derivative of the first moment is the integral of the current. Vary the tangent momentum while preserving the density and cancelling the total impulse. The allowed current set includes a ball for the constructed data.

For the quantitative test use study 652 and inspect `ball`, `cylinder`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The centre velocity is an instantaneous first moment. It does not determine the history.

[Reproduction](survival/README.md) · [Study 652](recent.md#p652)

<a id="s9.28"></a>
## 9.28 · How can the centre stay fixed while everything leaves?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [9.27](09-encounters.md#s9.27). Common results B, C.

A symmetry with no common invariant vector fixes the centre for the smooth lifetime. Combine the spatial and target symmetries of both initial variables. Uniqueness preserves the symmetry and the first moment must be an invariant vector. A dispersive example loses work from every sublinearly growing ball even with that constraint.

For the quantitative test use study 653 and inspect `groups`, `kick`, `layer`, `links`, `tilt`. Keep the limiting argument separate from the sampled calculation.

**Limit.** Stationary position gives no lower bound on local work.

[Reproduction](survival/README.md) · [Study 653](recent.md#p653)

<a id="s9.29"></a>
## 9.29 · When does changing the clock preserve the far rotation?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [9.28](09-encounters.md#s9.28). Common results B, C.

On a great circle a simultaneous change of time and space on the solution graph preserves the rotor. Transform the graph and compute the corrected first moment before differentiating it. Compare its velocity with that of the uncorrected work centroid. The discrepancy detects the clock contribution.

For the quantitative test use study 654 and inspect `graph`, `pair`, `sequence`, `source`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The great-circle transformation has no universal local extension of the tested type to moving planes.

[Reproduction](survival/README.md) · [Study 654](recent.md#p654)

<a id="s9.30"></a>
## 9.30 · Can a section repeat while its surroundings change?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [9.29](09-encounters.md#s9.29). Common results B, C.

The full local pair can repeat with nonzero exchange through a cut. Compare both the map and its momentum after one turn. Then include the compact continuation and compare the density of internal moment after common alignment. The continuation can break the return already in this one observable.

For the quantitative test use study 655 and inspect `clock`, `cycle`, `eigen`, `jets`, `quad`, `wave`. Keep the limiting argument separate from the sampled calculation.

**Limit.** Longer guaranteed windows use new preparations.

[Reproduction](survival/README.md) · [Study 655](recent.md#p655)

<a id="s9.31"></a>
## 9.31 · Can a plane pattern initiate its own drift?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [9.30](09-encounters.md#s9.30). Common results B, C.

Even initially meridional normals with zero connection can generate transverse transport. Project the product of the Laplacian of the tilt and its gradient onto divergence-free fields. Its curl contains the cross product of the two gradients. Nonparallel gradients leave a nonzero projection.

For the quantitative test use study 658 and inspect `cycle`, `fields`, `periods`, `roots`, `virial`, `weak`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The calculation concerns the slow equation on the quadratic time scale.

[Reproduction](survival/README.md) · [Study 658](recent.md#p658)

<a id="s9.32"></a>
## 9.32 · Can a narrow near-front region keep a finite relative mass?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [9.31](09-encounters.md#s9.31). Common results B, C.

A region carrying a fixed work fraction at sublinear lag needs linear width to retain a positive mass fraction. Compare the impulse along the outward direction with the work. For a narrow region approaching the front the directional deficit vanishes relative to the work. Factor the invariant square into sum and difference to bound the relative mass.

For the quantitative test use study 662 and inspect `local`, `price`, `wall`. Keep the limiting argument separate from the sampled calculation.

**Limit.** This tests the leading edge, not slower interior motion.

[Reproduction](survival/README.md) · [Study 662](recent.md#p662)

<a id="s9.33"></a>
## 9.33 · Can a strong interior prolong the exact exterior of study 651?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [9.32](09-encounters.md#s9.32). Common results B, C.

For small nonzero amplitude and a centred leading maximum, matching fails on any fixed interval longer than twice the reference radius divided by the far speed. Match the full map and vector normal flux on the sphere. The inward continuation turns over before giving a smooth single-valued graph. For arbitrary phase the sufficient exclusion time gains half a period. Radial interiors already obey the shorter bound.

For the quantitative test use study 691 and inspect `convex`, `inverse`, `jets`, `near`, `quadrature`. Keep the limiting argument separate from the sampled calculation.

**Limit.** This concerns a specific exterior and two full traces. Two scalar readings do not establish this obstruction.

[Reproduction](survival/README.md) · [Study 691](recent.md#p691)

<a id="s9.34"></a>
## 9.34 · Can an exterior turn without a net outward flux?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [9.33](09-encounters.md#s9.33). Common results B, C.

An exterior with nontrivial latitude motion can have cancelling inward and outward currents on every observed sphere. Resolve the signed flux before taking its surface integral. Matching both traces at the inner radius adds an integrated stress constraint that excludes the common rigid continuation in this class.

For the quantitative test use study 692 and inspect `channel`, `clock`, `sphere`. Keep the limiting argument separate from the sampled calculation.

**Limit.** An exterior construction alone does not provide a smooth interior.

[Reproduction](survival/README.md) · [Study 692](recent.md#p692)

<a id="s9.35"></a>
## 9.35 · Can a separated output receive another impulse?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [9.34](09-encounters.md#s9.34). Common results B, C.

In a prepared encounter a marked part acquires impulse and its measured centre changes velocity in the same direction. Compare the marked output with its unprobed continuation. Reverse the handedness and use the transmitted probe as a separate sign reading.

For the quantitative test use study 693 and inspect `control`, `rect`, `sphere`, `turn`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The sign test is tied to this family of preparations and probes.

[Reproduction](survival/README.md) · [Study 693](recent.md#p693)

<a id="s9.36"></a>
## 9.36 · Does a displaced centre establish translation of the profile?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [9.35](09-encounters.md#s9.35). Common results B, C.

Impulse can retain its sign while changing by its own order over a time comparable with the initial radius. Remove the displacement of the work centre before comparing transverse sections. Read the impulse again after separation instead of assigning the value at contact to the entire later track.

For the quantitative test use study 694 and inspect `instrument`, `paths`, `theory`. Keep the limiting argument separate from the sampled calculation.

**Limit.** A displaced centroid alone cannot determine a rigid inertia.

[Reproduction](survival/README.md) · [Study 694](recent.md#p694)

<a id="s9.37"></a>
## 9.37 · What is left after cancelling a change of drift?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [9.36](09-encounters.md#s9.36). Common results B, C.

In a tilted encounter the leading net work transfer cancels with the total translational change. Follow the transition at speed bv and account for both outgoing fronts. Compare opposite tilts before adding the signed changes.

For the quantitative test use study 696 and inspect `perturb`, `rays`, `read`, `stress`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The cancellation is at the calculated order. Higher orders are open.

[Reproduction](survival/README.md) · [Study 696](recent.md#p696)

<a id="s9.38"></a>
## 9.38 · What can two successive arrivals leave behind?

**Conditional** · relative work with a uniform rotating exterior and a specified observation window.

Previous step [9.37](09-encounters.md#s9.37). Common results B, C.

The exact line solution restores the speed while retaining a shift and a phase. Follow the median of the separately transported positive density. Change the lifted longitude winding at fixed totals. The resulting displacement distinguishes inputs but cannot generally recover arrival order.

For the quantitative test use study 698 and inspect `experiments`, `plateau`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The exact balance is per transverse area. A finite transverse realization has an edge horizon.

[Reproduction](survival/README.md) · [Study 698](recent.md#p698)

<a id="s9.39"></a>
## 9.39 · What limits renewed motion after the last arrival?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [9.38](09-encounters.md#s9.38). Common results B, C.

A local second tangent direction can reappear, subject to a budget for both directed stores of work. Order the two longitudinal fluxes by position. On the open line twice the integrated overlap equals the decrease of this ordered integral. In a finite volume retain transverse and boundary terms.

For the quantitative test use study 701 and inspect `initial_errors`, `jets`, `line`, `rows`. Keep the limiting argument separate from the sampled calculation.

**Limit.** A single regeneration across a zero does not establish a repeated cycle.

[Reproduction](survival/README.md) · [Study 701](recent.md#p701)

<a id="s9.40"></a>
## 9.40 · Can a bounded region support indefinitely fast transport?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [9.39](09-encounters.md#s9.39). Common results B, C.

Under the no-input flux condition, sustained positive mean work and a work-weighted mean transport speed at least `√3/2` imply a finite duration in a fixed ball. Integrate the norm of the current in space and time before dividing by integrated work. Opposite directions still cost budget. Check the boundary condition on work and impulse flux together.

For the quantitative test use study 702 and inspect `gaps`, `jets`, `rows`, `wall`. Keep the limiting argument separate from the sampled calculation.

**Limit.** This bounds current transport on the quiet branch. Slower motion and centroid speeds require separate tests.

[Reproduction](survival/README.md) · [Study 702](recent.md#p702)

<a id="s9.41"></a>
## 9.41 · Can an outgoing probe transmit the order of many encounters?

**Conditional** · a smooth free release with the stated far-field and observation hypotheses.

Previous step [9.40](09-encounters.md#s9.40). Common results B, C.

A probe that crosses a sequence can convey its order to another input. Compare the compressed path action with that of a single finite wave. Bound the work times the width while reducing the support of each constituent.

For the quantitative test use study 704 and inspect `coef`, `direct`, `growth`, `rows`. Keep the limiting argument separate from the sampled calculation.

**Limit.** A limiting action need not be realized by one finite wave.

[Reproduction](survival/README.md) · [Study 704](recent.md#p704)

<a id="s9.42"></a>
## 9.42 · Can initially impulse-free inputs leave opposite impulses?

**Conditional** · small smooth releases in open space with a constant far field.

Previous step [9.41](09-encounters.md#s9.41). Common results B, C.

Two separated spherical inputs with zero individual initial impulse can leave outputs with opposite impulses at fixed total centre. Displace the shell centres and choose orthogonal tangent directions. Move the measurement surface within the separation gap to check the assignment.

For the quantitative test use study 707 and inspect `roots`, `tests`. Keep the limiting argument separate from the sampled calculation.

**Limit.** A persistent partition of impulse alone gives no surviving compact pair.

[Reproduction](survival/README.md) · [Study 707](recent.md#p707)

<a id="s9.43"></a>
## 9.43 · Can the edge distinguish encounters with equal central readings?

**Conditional** · a finite observation before signals from the transverse edge arrive.

Previous step [9.42](09-encounters.md#s9.42). Common results B, C.

The early ratio of transverse impulse contrasts is (1 − cos δ)/2 for two incoming orientations separated by δ. Consider two smooth bumps f and g, with increasing leading edges and with both doubled derivatives less than one in magnitude. Subtract the momentum at angle δ from that at zero. Integrate its transverse component over the positive half-plane per unit length in a protected strip. Its time derivative is the integral of 2 f′(u) g′(2t − u) (1 − cos γ), where the local angle γ tends uniformly to δ at first overlap. Divide the accumulated impulse by the opposite-orientation reading. Positive weights give the stated limit. The opposite half carries the balancing contrast. Total momentum can agree throughout.

For the quantitative test use study 714 and inspect `a`, `algebra`, `height`, `rows`. Keep the limiting argument separate from the sampled calculation.

**Limit.** This gives a finite edge measurement for the specified preparations. The initial local mechanical records do not distinguish them. No recurring carrier or force law follows.

[Reproduction](survival/README.md) · [Study 714](recent.md#p714)

<a id="s9.44"></a>
## 9.44 · What is left between two outgoing fronts?

**Conditional** · a protected planar region with a constant initial map and separated rotations of the initial velocity.

Previous step [9.43](09-encounters.md#s9.43). Common results B, C.

A pair of narrow, initially separate rotations can leave a mixed contribution of second order in width inside the cleared region. In the protected planar sector take a constant initial map and rotate its momentum direction by h(X/δ), keeping the length fixed. Write S = ∫ sin h, C = ∫ (1 − cos h), J(z) = ∫ from −∞ to z of sin h and D* = ∫ z sin h + ∫ (1 − cos h)(J − S/2), using a common spatial origin. Concatenation from left to right adds (S₁C₂ − C₁S₂)/2 to the sum of the two D* values. This mixed term reverses under exchange. With total S zero the first order vanishes and D* controls the leading angular remainder away from the fronts. Compare both grids, retaining the rejected off-axis check.

For the quantitative test use study 718 and inspect `a`, `basis`, `coeffs`, `points`, `q`, `rows`, `theory`. Keep the limiting argument separate from the sampled calculation.

**Limit.** This is a fixed-time expansion strictly inside the outgoing cone. D* denotes a coefficient, separate from the determinant. No persistent line or survival after the transverse edge is implied.

[Reproduction](survival/README.md) · [Study 718](recent.md#p718)

<a id="s9.45"></a>
## 9.45 · Does the interior remainder affect another input?

**Conditional** · a protected planar region with a constant initial map and separated rotations of the initial velocity.

Previous step [9.44](09-encounters.md#s9.44). Common results B, C.

An early angular measurement predicts the leading local response to a third input in the balanced family. It generally misses part of the full signal. Prepare the narrow pair and the remote third pulse together. In scaled characteristic coordinates r = T − X and l = T + X, set Jⱼ(w) = Σₙ (−w/4)ⁿ j! divided termwise by n!(n+j)!. Put G = J₀(rl)/2 + (r²+l²)J₂(rl)/32. At a fixed interior time before contact, divide the sine of the relative angle at X = 0 by the nonzero G. For zero S this recovers δ²D* up to third order. Compare the angular increment across the interior strip with the third pulse alone. At widths 0.005 and 0.00000125 the predicted and observed scaled increments are −0.02342516 and −0.02347098.

For the quantitative test use study 719 and inspect `a`, `q`, `rows`, `theory`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The scale here is the third width times the square of the first width. The incoming pulse also crosses an outgoing front. That direct contribution can dominate an absolute reading. Propagation of information does not establish a self-sustaining form.

[Reproduction](survival/README.md) · [Study 719](recent.md#p719)

<a id="s9.46"></a>
## 9.46 · Can a mixed remainder influence a later outgoing signal in open space?

**Conditional** · small radial great-circle data with separated shells in open space.

Previous step [9.45](09-encounters.md#s9.45). Common results B, C.

For small radial data on one great circle the directed outgoing reading retains a fifth-order three-input contribution. Prepare three separated shells with amplitude ε. The first pair leaves a joint angular term of order ε³ with coefficient K. Use inclusion and exclusion over the three inputs. At fixed negative retarded coordinate u beyond the first strip, the joint derivative ∂ᵤ(rφ) is −ε⁵ K P_C(u)/2 up to order ε⁷. Here P_C integrates C′²/r⁴ − 2C²/r⁶ along the advanced coordinate, with r half the difference of the two coordinates. K equals minus one half of the sum of the integral of B P_A and the integral of A P_B, using the corresponding opposite characteristics. The derivative retains this term out to large radius.

For the quantitative test use study 723 and inspect `quad`, `waves`, `wide`. Keep the limiting argument separate from the sampled calculation.

**Limit.** The map itself weakens with distance. This is a joint coefficient in a directional derivative. The angle may retain earlier direct contacts. Neither a bound object nor a law for general large data follows.

[Reproduction](survival/README.md) · [Study 723](recent.md#p723)

<a id="s9.47"></a>
## 9.47 · Can two independently generated outputs affect the same later reading?

**Conditional** · small radial great-circle data with separated shells in open space.

Previous step [9.46](09-encounters.md#s9.46). Common results B, C.

Two early scalars predict the leading joint change of an outgoing derivative behind the direct fronts in a small radial family. Prepare six smooth strips on the initial slice, four inside and two outside. Before the groups can interact, read M_L from mixed work density and M_R from the mixed angle. These are of orders ε⁶ and ε³. Write u = t − r, v = t + r and D* = ∂ᵤ(rφ). At fixed u compare two late values of v, with radii r₀ and r₁. Inclusion and exclusion over all 64 initial subsets gives a joint increment D*₁ − D*₀ of −(6/5) M_L M_R (r₀⁻⁵ − r₁⁻⁵) up to order ε¹¹. The selected example has positive leading sign.

For the quantitative test use study 724 and inspect 2 rows. Keep the limiting argument separate from the sampled calculation.

**Limit.** This is a ninth-order contribution to a difference. The two early readings need not predict the entire signal from one run. The two groups are prepared, and no energetically isolated objects have been established.

[Reproduction](survival/README.md) · [Study 724](recent.md#p724)
