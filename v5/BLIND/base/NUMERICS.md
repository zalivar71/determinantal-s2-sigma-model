# Three calculations from input data

Use Python 3.10+ without third-party modules. Run **python3 -IBS derive.py** to obtain fresh values, or **python3 -IBS -O test.py** for comparisons. The generator never reads reference results. All stopping rules are explicit. The comparisons use absolute tolerances selected after inspecting the original precision. They test reproduction and refinement, without claiming rigorous roundoff enclosures.

## 1. Periodic square, frozen and relaxed responses

Use C of CORE.md at zero velocity, period $`L=4\pi`$ on both axes. With $`z=\pi(x+iy)/L`$, set
```math
 a=2\sum_{j\ge0}(-1)^j e^{-\pi(j+1/2)^2}\sin((2j+1)z),\quad
 b=1+2\sum_{j\ge1}(-1)^j e^{-\pi j^2}\cos(2jz).
```
Take the stereographic coordinate $`w=A/B`$, $`A=\sqrt{2}b^2-a^2`$, $`B=a^2`$. The sphere coordinate is $`(2\Re w,2\Im w,1-|w|^2)/(1+|w|^2)`$. The squared tangent stretch of this holomorphic map is
```math
 j=\left[\frac{2\pi}{L}\frac{|A'B-B'A|}{|A|^2+|B|^2}\right]^2 .
```
Primes differentiate in $`z`$. The quotient is periodic by the theta translation identities. Its sole double pole on the cell gives degree two. For $`X=N_x,Y=N_y`$ and $`f=N\cdot(X\times Y)`$, rationalizing $`\sqrt{1+|X|^2+|Y|^2+f^2}-1-f`$ gives $`|X+JY|^2/(\sqrt D+1+f)`$ with $`Jv=N\times v`$. Since the integral of $`f`$ is fixed, the transverse Hessian at $`Y=JX`$ has density $`|(\nabla_x+J\nabla_y)V|^2/(1+j)`$. Modulating the translation $`V=X`$ by a slow phase along $`x`$ gives frozen coefficient $`\langle j/(1+j)\rangle`$.

For the relaxed cell set $`Z=(\pi/L)a'/a+2\pi i y/L^2`$. The theta translation law cancels the affine jump and $`\partial_{\bar{x+iy}}Z=-\pi/L^2`$ off the pole. Multiplying by the holomorphic tangent section $`X`$, which vanishes at the branch point, removes the pole. Thus $`\chi=L^2(\Re Z\,X+\Im Z\,Y)/(2\pi)`$ solves $`(\nabla_x+J\nabla_y)\chi=-X`$. In the complexified variation $`e^{i\epsilon x}(X+i\epsilon\chi)`$ the linear term in the differentiated section vanishes. The quadratic response coefficient after relaxation is zero by nonnegativity. This conclusion is for this variation on this cell.

Use the centred periodic square and midpoint sums with $`(n,\text{terms})=(16,4),(32,5),(64,6)`$. Differentiate the series directly. Output the integrated degree and the frozen response. The relaxed value follows from the corrector identity.

## 2. Spectral input to a window formula

For $`N=(\sin f\cos\kappa x,\sin f\sin\kappa x,\cos f)`$ on prescribed transverse periods, the determinant factors into $`(1+\kappa^2\sin^2 f)(1+f_z^2-f_t^2)`$. Put $`U=\sqrt{1+\kappa^2\sin^2 f}`$ and $`S=\sqrt{1+f_z^2-f_t^2}`$. The reduced equation is $`\partial_t(U f_t/S)-\partial_z(U f_z/S)+U'S=0`$.

**Additional premise for this calculation.** Use the focusing envelope $`iq_T+q_{XX}+2|q|^2q=0`$ and its one-level window rule. This extract does not prove the long-time approximation from the preceding equation, the number of discrete levels or the nonlinear scattering theorem. Those are distinct dependencies.

Let $`m=17/20`$, $`b=3/2`$, $`\ell=p=1/50`$. With $`y=(1-|x|)/\ell`$, take $`h(x)=s(y)/(2-\ell)`$ where $`s=0`$ below zero, $`s=1`$ above one and $`s(y)=(1+\exp(1/y-1/(1-y)))^{-1}`$ inside. The input is $`q(X)=q_l(X)+q_l(-X)`$, $`q_l(X)=m h(X+b)e^{ip(X+b)}`$. At a spectral parameter $`i\eta`$, remove a common growing exponential from the two amplitudes. The equations become
```math
 u'=qv,\qquad v'=-\bar q u-2\eta v .
```
Start with $`(1,0)`$ at the left endpoint. Propagate across both pulses by RK4 with $`n`$ steps per smooth edge and $`2n`$ per flat section. Propagate freely in the gap. Bisect the sign change of $`\Re u`$ on $`[0,1/2]`$ for 46 steps. Check the full complex residual. Integrate $`M=\int|q|^2`$ by Simpson panels. The assumed limiting profile $`4\eta^2\mathop{\mathrm{sech}}\nolimits^2(2\eta X)`$ integrates to $`4\eta\tanh(2\eta R)`$ on $`[-R,R]`$. Divide by $`M`$, first at $`R=0.4`$, then in the expanding-window limit. These are fractions, multiplied by 100 for display in percent.

## 3. Two crossings of one radial label

Restrict to a great circle of phase $`\phi`$ on open three-space. Start with $`\phi_r=-\phi_t=8\chi(r)`$, $`0\le\chi\le1`$, equal to one on $`[.20,.62]`$ and zero outside $`(.19,.64)`$. Here $`D=1`$ and $`e=S_r=64\chi^2`$. On the plateau use $`\phi=\mathrm{const}+rF(t/r)`$. The scalar equation $`\partial_t(\phi_t/\sqrt D)-r^{-2}\partial_r(r^2\phi_r/\sqrt D)=0`$ yields, for $`x=t/r`$, $`G=\phi_r`$, $`V=\phi_t`$,
```math
 D=1+G^2-V^2,\quad K=1+(G+xV)^2-x^2,\quad V'=2GD/K,\quad G'=-x V'.
```
Set $`H=(1+G^2)/\sqrt D`$, $`S=-GV/\sqrt D`$, $`U=H-1-xS`$. The radial work balance implies $`U'=-3S`$, so $`r^3U`$ is constant along work flux lines. For initial radius $`l`$, use $`r=l(64/U)^{1/3}`$ and $`t=xr`$. The characteristic speeds are $`(S\pm1)/H`$ from the induced metric. Integrate $`L_\pm'=(S\pm1)/(H-x(S\pm1))`$ to recover the initial feet $`r\exp(-L_\pm)`$. Start at $`(G,V,L_+,L_-)=(8,-8,0,0)`$.

Use RK4 on $`[0,1.8]`$, refining from 900 to 3600 steps. Interpolate the crossings of $`r=1`$ for $`l=.385`$ and the zero of $`V`$ for the turning point. Monitor both feet for labels $`.36`$ to $`.41`$. The initial band fraction is bounded below by
```math
 \frac{.41^3-.36^3}{.64^3-.19^3}=\frac{73}{837}
```
because the common factors $`4\pi\,64/3`$ cancel. The sampled trajectory check is numerical. Extending the crossing statement to every label rigorously requires interval bounds throughout the similarity patch. No late-time recurrence is assumed.
