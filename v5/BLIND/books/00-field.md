# S2D-00 · The map and its equation · extended reading

### Reading through 1105 · What does a single image determine?

For planar data the same initial rotation rate can develop a higher mean rate between three separated centres. The later excess moment can have the other sign even when the work nearly repeats.

Conservation fixes the difference of the one-sided flows. If either exceeds total work, any compatible positive path representation has repeated crossings.

At a fixed time, identical work densities can admit different internal arrangements (1028, 1030). A scalar density is insufficient initial data.

Study 975 separates recovery from sphere values with known exterior data from recovery with both values and normal derivative when those data are unknown. This is a small smooth regime.

A local reflection must act on the map and tangent momentum. For a smooth blend M, use M/‖M‖ wherever M is nonzero and remove the normal component of the blended momentum.

Let G have the three spatial derivative columns and S = Id + GGᵀ. Write C = det S. In tangent coordinates the Hamiltonian before constant subtraction is H = √(C + ΠᵀSΠ), so V = SΠ/H. Substitution gives 1 − VᵀS⁻¹V = C/H². Thus the image and a regular time derivative determine Π uniquely. The image alone leaves an entire tangent plane at each point. Even a prescribed H leaves an ellipse for H² > C. A second linear constraint can cut that ellipse twice. At tangency or H² = C the ambiguity can disappear.

To test a claim of uniqueness specify the time derivative, or prove that every remaining momentum produces the same requested output. A later observation may distinguish the two starts. At rank two the spatial derivative spans the target tangent plane. The transpose is injective there, so spatial momentum determines the tangent momentum. A fixed map alone does not.

Reflection and target symmetry give two separate null tests for one internal current. Cauchy uniqueness is required on a common smooth interval. [Joint-origin test](../origin.md)

**[Transfer test](../transfer/README.md)** · Eliminate the spatial gradient and recover the two signed momenta of equal relative work.

**Environment supplement.** At a spatially uniform rate a the axial density is q = a/√(1−a²). Insert an imposed time law into the homogeneous field equation. The residual is a′/(1−a²)^(3/2). Give its source or change the initial and boundary problem. [Derivation and scope](../variation/README.md).

Start with the admissible data, then ask what the map fixes at one event, over a slice and over a full return. Confusing these three scales would already spoil the first example. We will derive the positive inverse, show what a common cone entails and put a cost on one turn without choosing a unit for it.

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. [Short edition](../00-field.md) · [All volumes](README.md) · [Notation](../base/CORE.md)

Start at [the common calculation](#input). Read the prerequisites in order or go to [the main argument](#main). The [selected studies](#details) keep their own notation, hypotheses and level of evidence. A study may compare actions. Its stronger premises apply only inside that comparison.

- [0.1 · What is given?](#s0.1)
- [0.2 · How can one restart a solution?](#s0.2)
- [0.3 · Which features can be read from a map?](#s0.3)
- [0.4 · When does a pattern persist?](#s0.4)
- [0.5 · Does a cycle set its own unit?](#s0.5)
- [0.6 · Which work pays for a return?](#s0.6)

[261](#p261) · [356](#p356) · [553](#p553) · [556](#p556) · [577](#p577)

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

<a id="s0.3"></a>
## 0.3 · Which features can be read from a map?

**Identity** · specified regular locus and rank.

Previous steps [0.1](#s0.1). Common results A.

The differential into the tangent plane has at most two independent columns after transposition. At rank two the implicit function theorem leaves one spatial parameter in dimension three. At constant rank one a regular value *within the image curve* can instead have a two-dimensional level. At a critical point neither count follows. For example $`N=(\cos at,\sin at,0)`$ has spatial rank zero although its values over a cycle span a plane. A non-equatorial small circle $`U(t-z)`$ has spatial rank one where $`U'\ne0`$ and its values can span all three ambient directions. Thus the span of many values and the differential rank at one point are different measurements. See [nine records](../records.md).

**Boundary.** The dimension of a critical level is undecided by rank alone.

Further arguments with their own hypotheses · [261](#p261)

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

Further arguments with their own hypotheses · [356](#p356)

<a id="s0.6"></a>
## 0.6 · Which work pays for a return?

Prior steps · [0.2](#s0.2)

Write $`c=\sqrt{1-a^2}`$ with $`0<a<1`$, $`G=d_x N`$, $`K=e_3\times N`$ and $`H^2=\det(I+GG^t)+|\Pi|^2+|G^t\Pi|^2`$ using two tangent coordinates. Then $`w=H-aK\cdot\Pi-c`$. Drop the nonnegative spatial terms and minimize over tangent momentum. The minimizer of the remaining expression is $`\Pi=aK/\sqrt{1-a^2|K|^2}`$. Consequently
```math
w\ge\sqrt{c^2+a^2 N_3^2}-c\ge(1-c)N_3^2 .
```
The second inequality is the chord bound for a concave function of $`N_3^2`$. A region B with root mean square height A needs $`W_B\ge(1-c)|B|A^2`$. At rate 0.6 and A=0.8 this requires 0.128 per unit volume. For a moving boundary add the transported density times its normal speed to the negative outward work flux. Use the flux of H minus a times the axial flux. As $`a\to0`$ this particular estimate loses its content.

**Limit.** A central peak cannot substitute for an integral over the original region.

Further arguments with their own hypotheses · [553](#p553) · [556](#p556) · [577](#p577)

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

<a id="p356"></a>
[Source 356](../studies/XCIV.md#p356) · [Contents](#main)

## 4. Package 356: Hidden-Orientation Momentum Ambiguity, Delayed $`t^{-5}`$ vs. $`t^{-7}`$ Spherical Tails, and Linear Refocusing

### 4.1 Tier I — Exact Continuum Theorems (Packages 356 `DATA.md`, `TAIL.md`, `TIME.md`, `RETURN.md`, and formal-series/stress-trace derivation)

**Theorem 4.1 (Rank-Classified Momentum Reconstruction, Stress-Trace Acceleration, All-Order Formal Coincidence, and Equal-Tensor/Equal-Current Two-Shell Data).**

1. *(Algebraic reconstruction by spatial rank.)* At any regular point ($`D > 0`$), rank-one inversion of $`C - U U^\top`$ yields
   ```math
   h^2 = \det C + \Pi^\top C\Pi, \qquad U = \frac{C\Pi}{h}, \qquad d = \frac{\det C}{h}, \qquad S = -B^\top\Pi, \qquad h\Lambda = \mathrm{adj}\,C + \Pi\Pi^\top, \qquad T = B^\top\Lambda B + (s - d)I_3.
   ```
   Hence $`(N, h, S)`$ algebraically determines $`T`$, fixes the orthogonal projection $`\Pi_{\mathrm{im}}`$ of $`\Pi`$ onto $`\mathrm{im}(B)`$ uniquely via $`S = -B^\top\Pi`$, and fixes only the squared norm of the kernel component $`\Pi_{\mathrm{ker}} \in \mathrm{im}(B)^\perp`$:
   ```math
   \lvert\Pi_{\mathrm{ker}}\rvert^2 = h^2 - \det C - \lvert S\rvert^2 - \lvert\Pi_{\mathrm{im}}\rvert^2.
   ```
   Thus $`(N, h, S)`$ fixes $`\Pi`$ uniquely where $`\mathrm{rank}\,B = 2`$, up to a binary sign where $`\mathrm{rank}\,B = 1`$ and $`\Pi_{\mathrm{ker}} \neq 0`$, and up to a circle where $`\mathrm{rank}\,B = 0`$ and $`\Pi\ne0`$ (a zero residual always gives uniqueness) (adding $`q = K\cdot\Pi`$ upgrades $`\mathrm{im}(B)`$ to $`\mathrm{span}(B, K)`$). Density of the full-rank (or zero-residual) locus suffices for uniqueness of smooth Cauchy data and classical evolution.
2. *(Exact stress-trace acceleration and all-order formal coincidence.)* On any initial slice with spatially constant equatorial $`N = e_1`$ ($`B = 0, S = 0, \dot B = A = \nabla U, \dot h = 0, \Lambda = (I_2 + \Pi\Pi^\top)/h`$), writing $`\Pi = p(\cos\beta, \sin\beta)`$ with $`p = \lvert\Pi\rvert > 0`$ yields
   ```math
   (\mathrm{tr}\,T)_{tt} = 2\,\mathrm{tr}(A^\top\Lambda A) - \frac{6\lvert A\rvert^2}{h} + \frac{3 h_{tt}}{h^2} = \left(2 - \frac{4}{p^2}\right)\frac{\lvert\nabla h\rvert^2}{h^5} - \frac{4 p^2}{h^3}\lvert\nabla\beta\rvert^2 + \frac{3 h_{tt}}{h^2}.
   ```
   Moreover, if two smooth slices with $`N = e_1`$ share identical $`h`$ and $`q`$ everywhere (so the height components $`b, \tilde b`$ of $`\Pi`$ satisfy $`b^2 = \tilde b^2`$), then at every point $`x \in \mathbb{R}^3`$ the zero-divisor-free formal spatial power series ring forces the full spatial Taylor jets to obey $`\tilde b = \pm b`$; by $`N_3 \mapsto -N_3`$ invariance of the PDE, **all formal initial time derivatives of $`(h, S, T, q, j, w, F)`$ coincide identically**.
3. *(Equal-tensor/equal-current radial two-shell pair.)* Let $`f_1, f_2 \in C_c^\infty(\mathbb{R}^3)`$ be smooth radial zero-mean profiles supported in two disjoint compact shells separated by gap $`g > 0`$, and define initial Cauchy data at $`t = 0`$ by
   ```math
   N(0) = e_1, \qquad \Pi_\pm(0) = \frac{a}{s}\,e_2 + \varepsilon f_\pm e_3, \qquad f_\pm = f_1 \pm f_2.
   ```
   Pointwise at $`t = 0`$, both preparations have identical $`h = \sqrt{s^{-2} + \varepsilon^2(f_1^2 + f_2^2)}`$, $`D = 1/h^2`$, $`S = 0`$, $`T = (s - 1/h)I_3`$, $`q = a/s`$, $`j = 0`$, $`w = h - 1/s \ge 0`$ (strict precisely where $`\varepsilon f_\pm\ne0`$), $`F = 0`$, zero Hopf index, and identical excess Noether charges for all spacetime and $`SO(3)`$ target isometries (the transverse internal charge excess $`-\varepsilon e_2\int f_\pm = 0`$ vanishes identically). Because the principal symbol $`g^{\mu\nu}`$ has characteristic speed $`\le 1`$ ($`\eta(X, X) = -\lvert dN(X)\rvert^2 \le 0`$ for every null vector $`X`$ of $`g`$) and the PDE is invariant under $`N_3 \mapsto -N_3`$, all of $`(h, S, T, q, j, w, F)`$ and all their smooth derivatives remain pointwise identical throughout $`\mathbb{R}^3`$ for $`0 \le t \le g/2`$ within the common smooth lifespan.

*Proof outline.* Part (1) is direct block algebra from $`h^2 = \det C + \Pi^\top C\Pi`$. In Part (2), differentiating $`T = B^\top\Lambda B + (s - d)I_3`$ twice at $`B = 0`$ gives $`(\mathrm{tr}\,T)_{tt} = 2\,\mathrm{tr}(A^\top\Lambda A) - 3 d_{tt}`$ with $`d_{tt} = 2\lvert A\rvert^2/h - h_{tt}/h^2`$, and decomposing $`A = \nabla(\Pi/h)`$ along and orthogonal to $`\Pi`$ gives $`\lvert\nabla h\rvert^2/(p^2 h^4)`$ and $`p^2\lvert\nabla\beta\rvert^2/h^2`$. Part (3) uses domain of dependence inside the Minkowski light cone before any backward cone intersects both shells. Full proofs appear in `packet_356/DATA.md` (and the sealed stress-trace/formal-series derivation of Package 356). $`\square`$

**Theorem 4.2 (Delayed $`t^{-5}`$ vs. $`t^{-7}`$ Spherical-Tail Splitting, Nonlinear Validity Window $`\varepsilon^2 t^9 \to 0`$, and Finite-Window Linear Refocusing vs. Norm Blow-Up).**

1. *(Linear $`t^{-5}`$ vs. $`t^{-7}`$ spherical-tail splitting.)* In Theorem 4.1(3), take $`f_i = \Delta b_i`$ where $`b_i \ge 0`$ are smooth radial bump functions in the two disjoint shells ($`\mathrm{supp}\,f_\pm \subset B_B`$) with $`\int b_i = 1`$, so $`M_0(f_i) = 0`$, $`M_2(f_i) = 6`$, $`M_4(f_i) = 20\int\lvert y\rvert^2 b_i`$, whence $`M_2(f_+) = 12`$ while $`M_2(f_-) = 0`$ and $`M_4(f_-) \neq 0`$. Expanding $`Z = \varepsilon z + O(\varepsilon^3)`$ around the rotor, $`z_{tt} - s^2\Delta z + a^2 z = 0`$ with $`z(0) = 0, z_t(0) = s f_\pm`$ has post-front representation ($`t > (B + R)/s`$, $`\lvert x\rvert \le R`$)
   ```math
   z(t, x) = -\frac{a}{4\pi s^2}\int f(y)\frac{J_1(a\tau)}{\tau}\,dy, \qquad \tau = \sqrt{t^2 - \lvert x - y\rvert^2/s^2}.
   ```
   Expanding $`J_1(a\tau)/\tau`$ in powers of $`\lvert x - y\rvert^2/(s^2 t)`$ cancels all oscillatory zeros in $`w_2(z)`$ and gives, uniformly on any fixed ball $`B_R`$,
   ```math
   \frac{W_{2,R}^\pm(t)}{W_2} = \frac{\lvert B_R\rvert\,a^2 C_k^2 M_k(f_\pm)^2}{s^2 \|f_\pm\|_2^2}\,t^{-(3 + k)}\bigl(1 + O(t^{-1})\bigr), \qquad k = 2\ (+),\quad k = 4\ (-),
   ```
   with $`\lvert B_R\rvert = 4\pi R^3/3`$, $`C_2 = \frac{a^2}{8\pi s^4}\sqrt{\frac{2}{\pi a}}`$, and $`C_4 = \frac{a}{4 s^2} C_2`$. Both linear work fractions decay to zero ($`W_R(t) - W_R(0) = -\int_0^t\oint_{\lvert x\rvert = R} F\cdot\nu\,dA\,du`$, with the flux evaluated at time $`u`$).
2. *(Full nonlinear validity window and small-amplitude period exclusion.)* For fixed $`0 < a < 1`$, $`R > 0`$, and the smooth compact profiles $`f_1, f_2`$ above with positive quadratic work, symmetric-hyperbolic $`H^j`$ ($`j \ge 8`$) energy estimates yield constants $`c_0, C > 0`$ such that for sufficiently small nonzero $`\lvert\varepsilon\rvert`$ and all $`0 \le t \le c_0/\lvert\varepsilon\rvert`$,
   ```math
   D \ge \frac{s^2}{2}, \qquad \left\lvert\frac{W_R(t)}{W} - \frac{W_{2,R}(t)}{W_2}\right\rvert \le C\varepsilon^2(1 + t)^2
   ```
   uniformly over any measurable (fixed or moving) region. Consequently: (i) in the joint limit $`t \to \infty, \lvert\varepsilon\rvert \to 0, \varepsilon^2 t^9 \to 0`$ (e.g. $`t = \lvert\varepsilon\rvert^{-p}, 0 < p < 2/9`$; $`p < 2/7`$ suffices for $`o(t^{-5})`$ separation), both $`t^{-5}`$ and $`t^{-7}`$ laws hold for the true nonlinear fraction $`W_R/W`$ with $`o(1)`$ relative error; and (ii) choosing $`R`$ enclosing the initial support excludes any full relative period on $`(0, c_0/\lvert\varepsilon\rvert]`$ (upgraded unconditionally to all amplitudes and periods by Theorem 5.2(1)).
3. *(Linear post-front density, finite-window refocusing schedules, and norm blow-up.)* On any finite post-front interval $`[T_1, T_2]`$ ($`T_1 > B/s`$), center signals $`z(t, 0)`$ from smooth radial zero-mean $`f`$ supported in a single fixed radial shell inside $`(0, B)`$ are dense in $`C^k[T_1, T_2]`$ for every finite $`k`$ (by Hahn–Banach and the entire power series of $`H_0(q) = J_1(a\sqrt{q})/\sqrt{q}`$), while exact vanishing or exact nonzero-period repetition on any open post-front interval forces $`f \equiv 0`$. Evolving the 1D radial equation $`v_{rr} - s^{-2} v_{tt} = a^2 v/s^2`$ ($`v = r z`$) outward from $`r = 0`$ controls $`z, z_t, z_r`$ on $`B_R`$ whenever $`R < r_{\mathrm{in}}`$ (where $`r_{\mathrm{in}} > 0`$ is the inner radius of both shells) and $`T_1 > (B + R)/s`$ (so the extended interval $`[T_1 - R/s, T_2 + R/s]`$ stays strictly post-front $`> B/s`$) by the $`C^2`$ center error on $`[T_1 - R/s, T_2 + R/s]`$, so two disjoint shells independently approximate arbitrary smooth refill/pause schedules $`g_+(t), g_-(t)`$ (and by the implicit function theorem, match $`(Z/\varepsilon, Z_t/\varepsilon)`$ at $`x = 0`$ at finitely many times exactly for small $`\varepsilon`$). However, compactness of the kernel operator from bounded $`L^2(r^2 dr)`$ balls into $`C^k`$ forces at least one input $`L^2`$ norm to diverge whenever a nonzero refill separated by an **exact empty pause** is approximated with vanishing error, driving the linear ball-work fraction to zero.

*Proof outline.* Part (1) uses Hankel asymptotics of $`J_1(a\tau)`$ and integration by parts on $`\Delta b_i`$. Part (2) derives $`\frac{d}{dt} E_j^2 \le C E_j^3`$ for a symmetrized energy norm $`E_j \asymp \|(\partial\phi, Z, \partial Z)\|_{H^j_x}`$ with $`\phi`$ the relative longitude ($`j \ge 8`$), giving $`\|\partial\phi\|_{H^{j-1}} \le C\varepsilon^2(1 + t)`$ and $`\|(Z - \varepsilon z, \partial(Z - \varepsilon z))\|_{H^{j-2}} \le C\lvert\varepsilon\rvert^3(1 + t)^2`$. Part (3) reduces $`L_x H_0(x - y) \equiv \mathrm{const}`$ to $`\sum_{j \ge 0} \frac{(-a^2/4)^j L(x^j)}{j!(n+2)\cdots(n+j+1)} = 0`$ for all $`n \ge 1`$, forcing $`L(x^j) = 0`$ inductively. Full proofs appear in `packet_356/TAIL.md`, `TIME.md`, and `RETURN.md`. $`\square`$

### 4.2 Tier II — Verified Numerical Certificates (Package 356, Tables 10–12)

Tables 10–11, all `9` stress-trace rows (residual $`\le 5.343 \times 10^{-16}`$), and all `10` coarse `n = 160` angularly-integrated $`J_0`$ boundary-value checks (scaled residual $`\le 6.876 \times 10^{-8}`$, corresponding to raw $`O(10^{-17})`$ roundoff) are independently recomputed from scratch in pure Python stdlib by `verify_paper_xciv.py`, while the 2D $`(r, \mu)`$ Bessel-kernel sphere integrals of Table 12 (`n = 160, 256`) are audited directly against `packet_356/raw/data.json`.

**Table 10.** Pointwise rank $`B`$ momentum reconstruction test at $`\Pi = (a/s, \pm 0.43)`$, $`a = 0.6, s = 0.8`$ (`packet_356/raw/data.json`, recomputed from scratch). Velocity residual $`\le 1.111 \times 10^{-16}`$, signed impulse $`\le 2.221 \times 10^{-16}`$, energy $`\le 4.441 \times 10^{-16}`$, pressure $`\le 8.327 \times 10^{-17}`$, projection $`\le 1.111 \times 10^{-15}`$, and equal-tensor check $`0`$ at ranks $`0`$ and $`1`$; at rank $`2`$, the exact orthogonal residual vanishes identically ($`\lvert\Pi_{\mathrm{ker}}\rvert^2 = 0`$), giving `1.110e-16` / `4.441e-16` in pure-stdlib IEEE-754 arithmetic (`4.441e-16` / `1.110e-15` under NumPy `pinv` in the sealed audit, dominated by $`1.111 \times 10^{-15}`$) while $`S_3`$ separates the two signs cleanly.

| $`\mathrm{rank}\,B`$ | Height $`\Pi_3`$ | Energy $`h`$ | Momentum $`S_3`$ | Residual $`\lvert h^2 - \det C - \lvert S\rvert^2 - \lvert\Pi_{\mathrm{im}}\rvert^2\rvert`$ |
|---|---|---|---|---|
| `0` | `-0.43` | `1.321892583` | `0` | `0.7474` |
| `0` | `0.43` | `1.321892583` | `0` | `0.7474` |
| `1` | `-0.43` | `1.467531942` | `-0.075` | `0.1849` |
| `1` | `0.43` | `1.467531942` | `-0.075` | `0.1849` |
| `2` | `-0.43` | `1.506221859` | `-0.1094` | `1.110e-16` |
| `2` | `0.43` | `1.48812778` | `-0.0406` | `4.441e-16` |

**Table 11.** Equal-tensor radial two-shell initial slice budgets at $`\varepsilon = 0.01`$ (shell centers $`1.5, 3.0`$, half-width $`0.5`$, `n ∈ {160, 256}`, `packet_356/raw/data.json`, recomputed from scratch to $`\le 4.369 \times 10^{-13}`$). Moment identities ($`b_0 = 1, M_0 = 0, M_2 = 6, M_4 = 20 b_2`$) hold to $`\le 2.678 \times 10^{-11}`$, and `160 -> 256` source convergence holds to $`\le 1.691 \times 10^{-10}`$.

| Order | Linear $`W_2`$ | Nonlinear $`W`$ | Node $`\min D`$ | $`M_2(f_-)`$ | $`M_4(f_-)`$ |
|---|---|---|---|---|---|
| `160` | `32.37427045` | `0.003236845224` | `0.6389641189` | `6.404e-13` | `-135.0293604` |
| `256` | `32.37427045` | `0.003236845224` | `0.6389653554` | `1.683e-12` | `-135.0293604` |

**Table 12.** Fine-grid (`n = 256, m = 14`) delayed linear spherical-tail work fractions inside $`B_{0.5}`$ ($`a = 0.6, s = 0.8, R = 0.5`$) for signs $`\pm 1`$ across $`t \in \{12, 24, 48, 96, 192\}`$ (`packet_356/raw/data.json`). At $`t = 192`$, the contrast ratio is $`W_{2,R}^+/W_{2,R}^- = 5426.493107`$ while both fractions decay toward zero. Across both grids (`160` and `256`), boundary-flux identity is $`0`$, time-derivative balance is $`\le 2.101 \times 10^{-6}`$, angular $`J_0`$ identity is $`\le 6.729 \times 10^{-9}`$, work-grid discrepancy is $`\le 7.282 \times 10^{-11}`$, and field-grid discrepancy is $`\le 6.228 \times 10^{-9}`$.

| $`t`$ | Sign | Fraction $`W_{2,R}/W_2`$ | Normalized flux $`F/W_{2,R}`$ | Scaled $`W_{2,R} t^{3 + k}`$ | Leading coeff. | Ratio to leading |
|---|---|---|---|---|---|---|
| `12` | `1` | `4.291431291e-09` | `0.07132677826` | `0.03457071678` | `0.02201293197` | `1.570473067` |
| `12` | `-1` | `1.200692697e-10` | `0.9952733545` | `0.139283792` | `0.1531067685` | `0.9097167509` |
| `24` | `1` | `1.085786719e-10` | `0.3026040426` | `0.02798985988` | `0.02201293197` | `1.271518938` |
| `24` | `-1` | `1.00459213e-12` | `0.01806762449` | `0.1491655226` | `0.1531067685` | `0.9742581861` |
| `48` | `1` | `2.604850229e-12` | `0.01090529465` | `0.02148765067` | `0.02201293197` | `0.9761376044` |
| `48` | `-1` | `8.611482636e-15` | `0.2819660801` | `0.1636690578` | `0.1531067685` | `1.068986429` |
| `96` | `1` | `8.565850352e-14` | `0.007973575068` | `0.0226113576` | `0.02201293197` | `1.027185185` |
| `96` | `-1` | `6.112016097e-17` | `0.1334156655` | `0.1486904621` | `0.1531067685` | `0.9711553806` |
| `192` | `1` | `2.637625028e-15` | `0.04853045593` | `0.02228020534` | `0.02201293197` | `1.012141653` |
| `192` | `-1` | `4.860643837e-19` | `0.003196559424` | `0.151356958` | `0.1531067685` | `0.9885713055` |

---

<a id="p553"></a>
[Source 553](../recent.md#p553) · [Contents](#main)

## 553. How fast must some of a retained region move?

For a homogeneous rotating exterior with rate a between zero and one, persistent positive work in the trapped class requires a portion moving on the target faster than a. The statement concerns a work-weighted fraction over time. One exceptional point cannot establish this.

<a id="p556"></a>
[Source 556](../recent.md#p556) · [Contents](#main)

## 556. What enters a relative cycle?

A pattern returning up to translation or rotation carries endpoint terms from the corresponding generators. Compare the canonical integral on the actual path and on the returning frame. A discrete nonzero value has not been selected.

<a id="p577"></a>
[Source 577](../recent.md#p577) · [Contents](#main)

## 577. What work can fund another excursion?

The minimum work for the observed root mean square height depends on the volume. In two resolved radial releases a subsequent high central peak does not restore the original excursion throughout the same volume. The most compressed preparation loses numerical resolution.
