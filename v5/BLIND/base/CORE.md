# From one map to observable bounds

This self-contained extract assumes standard calculus of variations, linear algebra, Fourier series, integration on smooth manifolds and the degree formula. Calculations use the original action units. Numerical tests are separate from proofs. The input is a conditional model. Neither its uniqueness among actions nor selection of an actual background is assumed.

## A. Input and domain

Let $`N:\mathbb R^{1,3}\to S^2`$ be smooth, $`\eta=\mathrm{diag}(-1,1,1,1)`$, $`g_{\mu\nu}=\eta_{\mu\nu}+N_\mu\cdot N_\nu`$, $`N_\mu=\partial_\mu N`$, $`D=-\det g>0`$ and $`\mathcal L=1-\sqrt D`$. Use compactly supported variations. For integral identities use a periodic direction or convergent integrals with the stated boundary fluxes. The constant in the action assigns zero energy to a constant map. A time-dependent reference requires a separate subtraction.

## B. The equation and the inverse map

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

## C. Balances and subtraction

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

## D. A size obstruction for static data

In three dimensions let $`a_1\ge a_2\ge0`$ be the two singular values of the spatial derivative. Write $`C=a_1^2+a_2^2`$, $`B=a_1a_2`$. For static data $`N(x/\lambda)`$ the energy in the original coordinates has integrand
```math
 \lambda\sqrt{\lambda^4+\lambda^2 C+B^2}-\lambda^3 .
```
The derivative is $`(3\lambda^4+2\lambda^2 C+B^2)/\sqrt{\lambda^4+\lambda^2C+B^2}-3\lambda^2`$. It is positive wherever $`C>0`$. To see this, square the two positive sides and subtract. The result is $`3\lambda^6 C+\lambda^4(4C^2-3B^2)+4\lambda^2 CB^2+B^4>0`$ since $`C\ge2B`$. Smooth compact disturbances over a constant exterior therefore have no nonconstant static critical point under freely allowed dilations in this branch. The scaling preserves linking. The proof extends when the dilation is an admissible variation and differentiation under the integral is justified. It does not cover fixed nonzero momenta, a prescribed transverse period, or a time-dependent remnant.

To see why another action matters, adding $`\alpha(D-1)/(1+2\alpha)`$ to the rescaled root energy adds a static term $`\alpha(\lambda C+B^2/\lambda)/(1+2\alpha)`$. For $`\alpha>0`$ and nonzero integrated $`B^2`$ this diverges as $`\lambda\downarrow0`$. This computation on one scaling family proves neither existence nor global minimality.

## E. A lower bound and a second equality test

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

## F. Continuation without tracking individual labels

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

## G. Three distinctions that cost no fitting parameter

**Orientation.** For a smooth spatial map with a constant limit use the compactified domain $`S^3`$. Normalize the target area form $`\Omega`$ to integral one. Its pullback is closed and equals $`dA`$ since $`H^2(S^3)=0`$. The Hopf integral $`\int A\wedge dA`$ is independent of the potential by Stokes' theorem and $`H^1(S^3)=0`$. By the standard Hopf classification $`\pi_3(S^2)\simeq\mathbb Z`$ this invariant classifies homotopy classes. Equivalently it counts oriented linking of regular fibres. Composing with an orientation-reversing spatial diffeomorphism changes the integral by its degree $`-1`$. Under a spatial reflection and the same pullback of $`\Pi`$, the integral of $`N\times\Pi`$ uses unsigned Euclidean volume and is unchanged. For two disjoint tubes with individually zero self-linking, the two ordered cross terms in a regular-fibre linking calculation give twice the oriented mutual linking for unit transverse degree. This count assumes that the two tubes with these framings have been constructed. It supplies neither the dynamical construction nor a force.

**Cycle.** A positive or negative uniform rotor on a periodic volume $`\mathcal V`$ completes a turn in $`T=2\pi/|a|`$. From B and C,
```math
 \mathcal A=\int_0^T\!\int\Pi\cdot N_t\,d^3x\,dt
 =\frac{2\pi\mathcal V|a|}{\sqrt{1-a^2}},\quad
 ET=\frac{2\pi\mathcal V}{|a|}\left(\frac1{\sqrt{1-a^2}}-1\right).
```
The integer winding is $`\mathrm{sgn}(a)`$, the frequency in cycles is $`|a|/(2\pi)`$ and the integrated Lagrangian is $`\mathcal A-ET`$. For fixed volume the first expression varies continuously from zero to infinity as a limit. A common action per turn does not follow from winding alone. A selection law on a smaller family would need additional proof.

**Compatibility.** If the corrected measurements are $`C_{ij}=u_i v_j`$, every two-by-two minor vanishes. Conversely, for a nonzero pivot $`C_{ab}`$ take $`u_i=C_{ib}`$ and $`v_j=C_{aj}/C_{ab}`$. The minor with rows $`i,a`$ and columns $`j,b`$ gives $`C_{ij}=u_i v_j`$. A zero table admits zero factors. This proves factorization on a complete grid. Clock recovery, phases accumulated before contact and admissible lengths are separate hypotheses when this test is applied to a field.

## H. A conditional correlation bound

Additional measurement assumptions must be explicit. Take two settings on each side, binary outcomes or bounded conditional responses $`A_x,B_y\in[-1,1]`$ for $`x,y\in\{0,1\}`$. Assume the same normalized measure $`\rho`$ of preparation variables for all four pairs, and conditional factorization $`E_{xy}=\int A_x(\lambda)B_y(\lambda)\,d\rho(\lambda)`$. Then
```math
 |E_{00}+E_{01}+E_{10}-E_{11}|
 \le\int(|B_0+B_1|+|B_0-B_1|)\,d\rho
 =2\int\max(|B_0|,|B_1|)\,d\rho\le2 .
```
Finite-speed evolution can contribute to locality given a well-posed initial-value problem and suitable separation. It does not impose independence of settings, a preparation measure or a rule for accepted events. A common reweighting by a nonnegative function of $`\lambda`$ preserves the proof after normalization. Four different accepted samples need their own justification.

## I. Why a propagation law alone cannot supply an integrated distance

Assume separately a scale factor normalized to one at the reference time, a parameter rule $`1+z=1/a_{\rm scale}`$, a time variable with $`H=\dot a_{\rm scale}/a_{\rm scale}>0`$, and propagation speed $`c_s`$ in that same clock. Then $`dt/a_{\rm scale}=-dz/H`$. A comoving distance travelled up to an endpoint $`z_d`$ is $`\int_{z_d}^\infty c_s(z)\,dz/H(z)`$ if the integral converges. Even at fixed speed and endpoint, doubling a prescribed $`H`$ halves that distance. This is a dependency test, not a derivation of either expansion history. Neither the acoustic speed of a mixture nor the endpoint is fixed by the principal symbol of a single map.

## J. Construct a linked map and test its size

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
