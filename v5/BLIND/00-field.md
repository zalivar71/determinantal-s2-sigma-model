# S2D-00 · The map and its equation

### Reading through 1105 · What does a single image determine?

For planar data the same initial rotation rate can develop a higher mean rate between three separated centres. The later excess moment can have the other sign even when the work nearly repeats.

Conservation fixes the difference of the one-sided flows. If either exceeds total work, any compatible positive path representation has repeated crossings.

At a fixed time, identical work densities can admit different internal arrangements (1028, 1030). A scalar density is insufficient initial data.

Study 975 separates recovery from sphere values with known exterior data from recovery with both values and normal derivative when those data are unknown. This is a small smooth regime.

A local reflection must act on the map and tangent momentum. For a smooth blend M, use M/‖M‖ wherever M is nonzero and remove the normal component of the blended momentum.

Let G have the three spatial derivative columns and S = Id + GGᵀ. Write C = det S. In tangent coordinates the Hamiltonian before constant subtraction is H = √(C + ΠᵀSΠ), so V = SΠ/H. Substitution gives 1 − VᵀS⁻¹V = C/H². Thus the image and a regular time derivative determine Π uniquely. The image alone leaves an entire tangent plane at each point. Even a prescribed H leaves an ellipse for H² > C. A second linear constraint can cut that ellipse twice. At tangency or H² = C the ambiguity can disappear.

To test a claim of uniqueness specify the time derivative, or prove that every remaining momentum produces the same requested output. A later observation may distinguish the two starts. At rank two the spatial derivative spans the target tangent plane. The transpose is injective there, so spatial momentum determines the tangent momentum. A fixed map alone does not.

Reflection and target symmetry give two separate null tests for one internal current. Cauchy uniqueness is required on a common smooth interval. [Joint-origin test](origin.md)

**[Transfer test](transfer/README.md)** · Eliminate the spatial gradient and recover the two signed momenta of equal relative work.

**Environment supplement.** At a spatially uniform rate a the axial density is q = a/√(1−a²). Insert an imposed time law into the homogeneous field equation. The residual is a′/(1−a²)^(3/2). Give its source or change the initial and boundary problem. [Derivation and scope](variation/README.md).

[Common input and balances](base/CORE.md) · [Calculations](base/NUMERICS.md) · [All studies](studies.md) · [Nine records](records.md)

Start with the admissible data, then ask what the map fixes at one event, over a slice and over a full return. Confusing these three scales would already spoil the first example. We will derive the positive inverse, show what a common cone entails and put a cost on one turn without choosing a unit for it.

[Conditions and dependencies](DEPENDENCIES.md) · [Reading order](README.md)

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

Previous steps [0.1](00-field.md#s0.1). Common results B.

Set $`\Lambda=\sqrt D M^{-1}`$. The determinant differential gives $`\Pi=\Lambda V`$ and spatial derivative of the Lagrangian $`-\Lambda G_i`$. Integration by parts with tangent variations yields $`\nabla_t\Pi=\sum_i\nabla_i(\Lambda G_i)`$ with the projected connection. Rank-one inversion gives $`\Pi=hA^{-1}V`$ with $`h=\det A/\sqrt D`$. Substituting for $`V`$ in the preceding formula for $`D`$ gives
```math
h^2=\det A+\Pi^TA\Pi,\qquad V=A\Pi/h,\qquad e=h-1.
```
The positive square root returns a unique tangent velocity for every finite tangent momentum. Its inverse is pointwise. It does not extend an evolving solution across a singularity.

For a derivative variation $`\xi_\mu Y`$ put $`b=\xi^\mu N_\mu`$. Variation of $`\Lambda b`$ includes $`\delta b=(\xi^\mu\xi_\mu)Y`$ and $`\delta M=bY^T+Yb^T`$. The terms along $`M^{-1}b`$ cancel. The result is $`\Lambda Y(\xi^\mu\xi_\mu-b^TM^{-1}b)`$. Inverting the graph metric identifies the scalar as $`g^{\mu\nu}\xi_\mu\xi_\nu`$. Its zero set is common to both tangent directions.

**Boundary.** Pointwise recovery does not guarantee a global trajectory.

<a id="s0.3"></a>
## 0.3 · Which features can be read from a map?

**Identity** · specified regular locus and rank.

Previous steps [0.1](00-field.md#s0.1). Common results A.

The differential into the tangent plane has at most two independent columns after transposition. At rank two the implicit function theorem leaves one spatial parameter in dimension three. At constant rank one a regular value *within the image curve* can instead have a two-dimensional level. At a critical point neither count follows. For example $`N=(\cos at,\sin at,0)`$ has spatial rank zero although its values over a cycle span a plane. A non-equatorial small circle $`U(t-z)`$ has spatial rank one where $`U'\ne0`$ and its values can span all three ambient directions. Thus the span of many values and the differential rank at one point are different measurements. See [nine records](records.md).

**Boundary.** The dimension of a critical level is undecided by rank alone.

Further arguments with their own hypotheses · [261](studies/LXX.md#p261)

<a id="s0.4"></a>
## 0.4 · When does a pattern persist?

**Identity** · moving boundaries, finite integrals and valid traces.

Previous steps [0.2](00-field.md#s0.2). Common results C.

Let $`B(t)`$ move with normal speed $`v_n`$. The equation gives $`e_t+\partial_i S_i=0`$ with $`S_i=-\Pi\cdot G_i`$. Indeed differentiating $`\Pi\cdot V-\mathcal L`$ cancels $`\Pi\cdot\nabla_t V`$ and leaves $`\partial_i(V\cdot\Lambda G_i)`$. Integration on a moving domain then gives
```math
\frac d{dt}\int_{B(t)}e=-\int_{\partial B(t)}(S\cdot\nu-v_n e).
```
A translated window can report a constant value while work passes through both faces. Keep the two signed face readings and the motion of the window. A snapshot tests existence of data, a finite interval tests persistence and an estimate for nearby initial data tests stability. Each requires a different quantifier.

**Boundary.** A conserved total does not track the same material.

<a id="s0.5"></a>
## 0.5 · Does a cycle set its own unit?

**Counterexample** · specified uniform great-circle reference with absolute rate below one · prescribed periods or a chosen cover.

Previous steps [0.2](00-field.md#s0.2). Common results G.

Take a fixed periodic volume $`\mathcal V`$ and the uniform great circle of nonzero speed $`a`$, $`|a|<1`$. Set $`s=\sqrt{1-a^2}`$. Its period is $`T=2\pi/|a|`$, and the signed cycle count is $`\mathop{\mathrm{sgn}}\nolimits a`$. From the inverse above, $`\Pi=V/s`$ and $`E=\mathcal V(1/s-1)`$. Therefore
```math
\oint\!\!\int \Pi\cdot dN=2\pi\mathcal V |a|/s,\qquad
\oint\!\!\int \Pi\cdot dN-ET=T\mathcal V(1-s).
```
The latter also follows by integrating the Lagrangian directly. The first integral divided by $`2\pi`$ is $`\mathcal V |a|/s`$. It varies continuously at fixed positive winding. At $`a=0`$ the limiting action is zero but there is no completed turn of finite duration. Neither a change from radians to turns nor integer winding picks a least positive action.

**Boundary.** One signed turn does not set the action integral.

Further arguments with their own hypotheses · [356](studies/XCIV.md#p356)

<a id="s0.6"></a>
## 0.6 · Which work pays for a return?

Prior steps · [0.2](00-field.md#s0.2)

Write $`c=\sqrt{1-a^2}`$ with $`0<a<1`$, $`G=d_x N`$, $`K=e_3\times N`$ and $`H^2=\det(I+GG^t)+|\Pi|^2+|G^t\Pi|^2`$ using two tangent coordinates. Then $`w=H-aK\cdot\Pi-c`$. Drop the nonnegative spatial terms and minimize over tangent momentum. The minimizer of the remaining expression is $`\Pi=aK/\sqrt{1-a^2|K|^2}`$. Consequently
```math
w\ge\sqrt{c^2+a^2 N_3^2}-c\ge(1-c)N_3^2 .
```
The second inequality is the chord bound for a concave function of $`N_3^2`$. A region B with root mean square height A needs $`W_B\ge(1-c)|B|A^2`$. At rate 0.6 and A=0.8 this requires 0.128 per unit volume. For a moving boundary add the transported density times its normal speed to the negative outward work flux. Use the flux of H minus a times the axial flux. As $`a\to0`$ this particular estimate loses its content.

**Limit.** A central peak cannot substitute for an integral over the original region.

Further arguments with their own hypotheses · [553](recent.md#p553) · [556](recent.md#p556) · [577](recent.md#p577)
