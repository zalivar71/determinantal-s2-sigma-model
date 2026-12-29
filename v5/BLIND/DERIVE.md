# From the determinant to the directional test

Read [the conditional starting point](base/CORE.md) first. This argument derives a coefficient in a particular family of small solutions. It does not derive the choice of exterior, packet preparation, centre convention or probe. The family and order of limits below are necessary parts of the statement.

## 1. Input and change of variables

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

## 2. Cauchy data, scale and extracted order

Start with $`u=u_\tau=0`$. Then $`t=\phi=0,\ \phi_t=a,\ f_t=b f_\tau`$ initially. Convert to Π by the inverse relation in the common input. For each of two disjoint groups choose a real smooth compact envelope $`A_i`$, phase βᵢ and $`0<|v_i|<1`$. Put $`X=x/L,\ T=\tau/L,\ \omega_i=m/\sqrt{1-|v_i|^2},\ k_i=\omega_i v_i`$. The initial values and speeds are the sums with independent amplitudes $`\delta_i`$ of
```math
 \mathop{\mathrm{Re}}\nolimits\,e^{i(k_i\cdot x+\beta_i)} A_i(X),\qquad
 \mathop{\mathrm{Re}}\nolimits\,e^{i(k_i\cdot x+\beta_i)}
 [-i\omega(k_i-i\nabla_X/L)]_{\le40} A_i(X),
 \quad\omega(p)=\sqrt{m^2+|p|^2}.
```
The bracket is the Taylor polynomial in the indicated differential increment. This is a choice of initial data. Keeping just the transport derivative leaves an opposite branch of order $`L^{-2}`$, outside the estimates used below. On the fixed interval up to T₂ require a positive gap between the transported supports. From T₁ to T₂ require $`|X-Y|<T`$ with a positive margin for X near the moving first group and every Y of the second initial support. Impose the reverse condition to compare both forces.

For a functional, average its values over independent input signs at magnitude δ, subtract both sign-averaged single inputs, add the background and divide by $`\delta^4`$. Take δ to zero at fixed L, then L to infinity. This extracts the coefficient [22] of $`\delta_A^2\delta_B^2`$. At each fixed L the regular smooth small-data evolution over the finite time interval is used only near the reference solution. Finally shrink the relative source sizes at fixed separation. Do not exchange these limits with long-time evolution.

## 3. Source and feedback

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

## 4. Retardation and differentiation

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
For extended groups integrate against both profiles. Taylor expansion about the two centroids cancels the first moments. Only in the point limit is the ratio in [9.9](09-encounters.md#s9.9) exact for these weights. The test [from the retarded root](from_root.py) constructs derivatives by series arithmetic without consulting a stored answer. It checks the coefficient algebra and does not prove the asymptotic estimates.

[Measurement protocol](FIELDS.md) · [rebuild numerical examples](rebuild/README.md)
