# From the field rule to two tests

[Input](../BLIND_START/README.md) · [Earlier derivations](../BLIND/base/CORE.md) · [Numerical histories](README.md) · [An isolated question](question.md)

## 1. Transport, a moving boundary and a contour

Use signature (−,+,+,+), a unit map N, $`g=\eta+\partial N\cdot\partial N`$, $`d=\sqrt{-\det g}>0`$ and $`L=1-d`$. The regulator is zero. Write $`N_\mu=\partial_\mu N`$. Differentiating the determinant and projecting the variation onto the tangent plane gives

```math
\frac{\partial L}{\partial N_\mu}=-d g^{\mu\nu}N_\nu,\qquad
(I-NN^t)\partial_\mu(dg^{\mu\nu}N_\nu)=0 .
```

Let $`\Pi=-d g^{0\nu}N_\nu`$, $`K_i=-d g^{i\nu}N_\nu`$. Contract the field equation with $`N_t`$ and with $`e_3\times N`$. The constraint term drops in both contractions. Antisymmetry of the rotation generator cancels the differentiated generator. Thus energy and the third rotation component each satisfy a continuity equation, with densities $`\Pi\cdot N_t-L`$ and $`q=\Pi\cdot(e_3\times N)`$, and fluxes $`K_i\cdot N_t`$ and $`j_i=K_i\cdot(e_3\times N)`$. Multiplying the inverse metric by the metric gives $`K_i\cdot N_t=-\Pi\cdot N_i=S_i`$. Spatial integration of S gives momentum.

For an equatorial rotation of rate a, set $`b=\sqrt{1-a^2}`$. At infinity $`q=a/b`$ and the energy density is $`1/b-1`$. Subtract that reference from each quantity before taking the combination

```math
w=\Pi\cdot N_t+d-aq-b,\qquad J=S-a j,\qquad
\partial_t w+\nabla\cdot J=0 .
```

The symbol W denotes the integral of w. For an inhomogeneous initial exterior, compare two evolving solutions with the same exterior and subtract their currents as well. A local substitution of a varying a into the constant-coefficient balance would add source terms.

For a window V moving with boundary velocity u and outward normal n, integration by parts gives

```math
\frac{dW_V}{dt}=-\int_{\partial V}(J-wu)\cdot n\,dA,\qquad
\frac{d}{dt}\int_V(z-z_0)w\,dx=\int_V J_z\,dx
-\int_{\partial V}(z-z_0)(J-wu)\cdot n\,dA .
```

Here the origin is fixed. Add $`-\dot z_0 W_V`$ if it moves. A periodic coordinate also has a cut. Use an unwrapped localized difference, or retain the seam contribution. The pulse-response test uses the first variation of the unnormalized moment difference divided by elapsed time, from 37.76 to 42.24. At fixed initial impulse the current term may differ through the internal flux. On a lattice the energy flux may also differ from the estimated momentum.

A regular polar line is a simultaneous zero of $`F=(N_1,N_2)`$ with spatial Jacobian A of rank two. Differentiating the zero along the line gives $`Av=-F_t`$. Its normal velocity is the minimum-norm solution

```math
v_\perp=-A^t(AA^t)^{-1}F_t .
```

This formula says nothing about a unique tangential velocity or the motion at a rank loss. It has no volume integral. The transport law has a surface term and an internal current. Equating the two would require additional evidence. An observed ordering can differ from a converged coefficient.

**Numerical veto.** For a contrast g on each grid require the same sign and magnitude above 0.02, the boundary and balance errors, and twice the absolute grid difference. With 19 matched constraints the two fourth-order contrasts are 0.363956 and 0.117174. Twice the spread is 0.493564. The veto holds even before the other requirements. The [audit](check.py) repeats this necessary test for all four pairs.

## 2. A composition test independent of the rings

Study 756 uses a different, stationary far field. Work locally near a constant map, with two real tangent coordinates $`Y`$ and $`N=(\sqrt{1-Y\cdot Y},Y)`$. Write $`B_{\mu\nu}=\partial_\mu Y\cdot\partial_\nu Y`$ and take traces with the flat metric. The part quartic in first derivatives from the determinant is

```math
L_{4,\partial}=\tfrac14\mathrm{tr}[(\eta^{-1}B)^2]
-\tfrac18(\mathrm{tr}[\eta^{-1}B])^2 .
```

Terms containing undifferentiated Y from the sphere chart carry fewer rapid derivatives. Keep only the leading short-wave interaction. Give four gradient factors four independent tags, with signed null covectors adding to zero. Write $`s=k_1\cdot k_2,\ t=k_1\cdot k_3,\ u=k_2\cdot k_3`$. The null relations imply $`s+t+u=0`$. Taking the coefficient of the product of the four tags and contracting the fourth tangent vector against the result gives the first term below from $`t^2+u^2-s^2=-2tu`$, and the others by permutation.

```math
M(r_1,r_2,r_3)=-2\{tu(r_1\cdot r_2)r_3+su(r_1\cdot r_3)r_2+st(r_2\cdot r_3)r_1\}.
```

For the first two tangent vectors equal to a unit vector R this reduces to $`H_j(R)=-2t_ju_j I+2s^2RR^t`$. For the geometry in [the computation](studies/s756.py), directions are the rows below divided by three, $`r=\sqrt7`$. In each vertex take the signs +, −, +, − on covectors (1, minus direction).

```math
\begin{array}{c|rrr}
a&-1&2&-2\\ b&1&2&-2\\ c&1&1&r\\ d&2&1&-2\\ e&2&-1&-2\\
p&-1&1&r\\ q&1&-1&r\\ f&-1&-1&r
\end{array}
```

Compare abcp followed by edpf with edcq followed by abqf. Dot products give $`s=2/9,\ t_j=-(j+2\sqrt7)/9,\ u_j=-s-t_j`$ with j = 8 then 12. Let U = C = (1,0) and $`V=(1,1)/\sqrt2`$. The two normalized work coefficients are

```math
\begin{aligned}
\|H_{12}(V)H_8(U)C\|^2&=626.3452380391,\\
\|H_{12}(U)H_8(V)C\|^2&=619.4556181411 .
\end{aligned}
```

Changing C to V interchanges them. The [standard-library check](check.py) uses these reduced matrices. The optional replay polarizes the determinant by distinct tags and compares envelope quadratures. The ratio 1.0111220557 concerns leading coefficients after removing a common factor proportional to $`\delta^{116}`$. This is an extremely weak selected output of two prepared histories. It gives neither a finite efficiency in the limit nor a theorem about changing parentheses in the four-ring calculation. Control of the full asymptotic remainder is outside the numerical check.
