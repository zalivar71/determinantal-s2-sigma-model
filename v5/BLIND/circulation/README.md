# What completes a turn?

Use the [base equation](../base/CORE.md) with its regular determinant branch and zero correction. Set the metric signature to −+++. The following tests concern different preparations. Within each one keep the counting axis, integration region, exterior rate and current fixed. No wall acts in the Cauchy evolution.

## Reconstruct before looking at the numbers

Run from this directory. The first three commands need only Python 3.11 or later. They do not evolve a large cube.

```sh
python3 -IBS -O turn.py
python3 -IBS -O cell.py
python3 -IBS -O observer.py
```

With NumPy and SciPy, `python3 -IB -O repeat.py` copies each of the seven numerical programs to an empty directory, runs it without reading the answer files, applies rejection controls and compares the nested results with the stored records. It compares floats with absolute tolerance 2e−9 or relative tolerance 2e−6. Internal tests include tighter residuals. With C++17 use `python3 -IBS -O strips.py` to compile the small periodic control temporarily and recompute its eight histories. Full three-dimensional histories for the momentum contrasts are outside this archive.

## What is conserved?

Let G contain the three spatial derivative columns, $`V=N_t`$, $`K=e_3\times N`$, $`d=\sqrt D`$ and $`b=\sqrt{1-a^2}`$. Differentiate the determinant, restricted to the tangent plane, to recover
```math
\Lambda=d(I+GG^t-VV^t)^{-1},\quad
\Pi=\Lambda V,\quad h=d+V\cdot\Pi,\quad
w=h-aK\cdot\Pi-b ,
```
```math
J=-G^t\Lambda(V-aK),\qquad S=-G^t\Pi,\qquad
T=G^t\Lambda G-(d-b)I .
```
The three continuity pairs are $`(w,J)`$, $`(h-1/b,S)`$ and $`(S,T)`$. Use $`J/w`$ where w is positive. Counting a turn of this path, tracking the target longitude and integrating the action answer three different questions.

|Study|Check|What could invalidate a stronger inference|
|---|---|---|
|[644](../recent.md#p644)|[Polar counts](s644.py) and [records](s644.json)|Replacement of all original lines can preserve both degrees.|
|[645](../recent.md#p645)|[Common rotation](s645.py) and [records](s645.json)|A separately fitted rotation on every trajectory has no predictive value.|
|[646](../recent.md#p646)|[Height](s646.py), [initial readings](s646.json), [refinement](more.json)|The original three samples missed both reversals. The later search kept the same profile.|
|[647](../recent.md#p647)|[Cartesian path integration](s647.py) and [records](s647.json)|The radius of the preparation grows with the requested duration.|
|[648](../recent.md#p648)|[Boost and boundary tests](s648.py) and [records](s648.json)|A vanishing side force leaves an axial contribution.|
|[649](../recent.md#p649)|[Nonlinear profile](s649.py), [initial readings](s649.json), [sign refinement](more649.json)|The next cell can change the motion before one revolution.|
|[650](../recent.md#p650)|[Normal traces and radial costs](s650.py) and [records](s650.json)|Stationary integrals are weaker than a stationary local stress history.|

## The radial calculation

[Start at the axis](turn.py) with the regular series from [647](../09-encounters.md#s9.22). Integrate the radial equation with fourth-order Runge–Kutta on steps 1/200, 1/400 and 1/800. Use Simpson weights with $`4\pi r\,dr`$ for axial half-length 1. The annulus excludes the central disk up to radius 0.4. The stress and impulse tests use the **entire** cylinder to 1.2. The independent tensor calculation in [648](../09-encounters.md#s9.23) instead uses the inverse induced metric, two boost signs and trapezoidal integration.

|Exterior rate|Work in annulus|Sampled period range|Side traction|Integrated axial stress|
|---:|---:|---:|---:|---:|
|0|0.456816|10.6237–11.9085|0.006733|−0.392647|
|0.6|2.185653|24.1114–29.8594|−0.193267|−2.202205|
|0.11585114|0.534205|10.0460–12.0558|0 to rounding|−0.453570|

Changing the exterior changes the subtraction. The local profile, ordinary energy and split of impulse responses agree in these comparisons. No single period applies to the whole annulus. Changing the phase count by a turn does not set a quantum.

For a finite guarantee fix a duration H first. Take radial and axial extents R and L larger than the corresponding observation extents plus H and a margin. With a smooth even cutoff equal to one up to 1 and zero from 2, replace the radial angle initially by $`\chi(r/R) f_{c\chi(z/L)}(r)`$ where the subscript selects the initial slope. Set velocity $`\Omega K`$. Outside this region the map is north. In a separate outer band use meridian angle $`(1-\chi(r/(3R))\chi(z/(3L)))\pi/2`$ with velocity $`aK`$. Finite propagation protects the interior. Existence also requires regular exterior evolution. The construction uses uniform small local variations on the transition bands about the respective smooth reference solutions for fixed H, with $`0<c<\lvert\Omega\rvert/2`$. The scripts check the inner solution. They do not simulate the transition bands. Keeping the full initial dependence cone of this radial preparation costs at least cubic growth in turn count on a rotating exterior and quadratic growth on a quiet one. Those bounds concern this method.

## The connected calculation

[Derivation](../09-encounters.md#s9.24) · [independent quadrature](cell.py). At rate $`\lambda=0.6`$ the limiting branch has k = 0.34641016 and $`a/\varepsilon=0.13951995`$. The code finds the first positive Bessel zero by a power series and bisection. The profile solver uses odd axial harmonics and radial Chebyshev coefficients. For the six recorded coefficient sets independently evaluate
```math
f=r\sum_{ij}c_{ij}T_i(2(r/D_0)^2-1)\cos((2j+1)\zeta),\qquad
D_0=5/(\lambda\sqrt{2/3}) .
```
Recover the first outer face by a zero search at each axial coordinate. Integrate the three terms of the balance with the actual changing radius. At amplitude 0.08 and orders 24 and 9 they each give 16.97957869 after division by the squared amplitude. The field named D **in the cell record** denotes the rescaled integral of d minus b. It is separate from the determinant. W in that record is also divided by the squared amplitude. Multiplying 68.8826381 by 0.0064 gives an original work of 0.440849. At the reference radius $`1/(\lambda\sqrt{2/3})`$ on the middle plane the period is 18.09850. The signed face traction changes sign in space.

The small-amplitude existence argument guarantees two turns on an inner band of positive work for a sufficiently large plateau and sufficiently small amplitude, in that order. The computed auxiliary cylinder is smaller. Its profile and moment residuals test the balance equations. They do not certify a two-turn global evolution at amplitude 0.08. The next nodal face is causally accessible before the first turn. Across it the map is north and the work flux vanishes, but the normal derivative fixes the adjacent branch and carries stress and transverse current.

**Failed prediction.** A positive response at all three times failed at the largest delay. For the leading coefficient, removing a fraction x of the continuation gives $`xL+x^2Q`$. At that delay L = 0.02717943 and Q = −0.03875973. Half removal gives a positive result, full removal gives −0.01158029. The zero near 0.701 belongs to this probe only. The follow-up varies x at the same geometry and checks a time crossing, without claiming uniqueness. No action parameter was changed.

## What an impulse contrast can measure

[Read the reduced histories](observer.py). Three controls are separate.

1. [Sixteen histories](contrast.json) on 80³, length 36, step 0.05, exterior rate 0.4. Each trace records time, minimum determinant, maximum edge angle in degrees, minimum work density, relative work drift, constraint defect, four longitudinal momenta (two halves then two tubes) and the two stored half-differences. Check admissibility through the sample, then reconstruct each half-difference. Weight the raw difference B minus A by the product of both velocity signs, both winding integers and both reflection signs. Sum over the eight inputs at one speed and divide by eight. The ratios at speeds 0.35 over 0.20 for the halves are 3.09830, 4.63071 and 4.32066 at times 4, 4.8 and 6.4. The squared speed ratio is 3.0625. Even the tube signs disagree between speeds at time 4. Two speeds on one grid give no universal exponent.
2. [Periodic seam control](seam.json). At time 6.4 and separation label 10, the signed global contrast 0.086075 splits into −0.029651 from the middle and 0.115726 from the seam. Extending the domain reduces the seam below 2e−11 and leaves the middle unchanged to 1e−9. At label 8 the middle remains positive. Only integrated readings are supplied here.
3. [Smooth strips](strips.json). No winding or polar value is needed to reproduce a signed speed contrast. Put $`f=\varepsilon\sigma_i F(z-z_i)\cos(kx)`$ on each strip at ±2 with $`F(u)=\exp(1-1/(1-u^2))`$ inside unit support and zero outside. Set $`f_t=-v_i f_x`$ and use initial longitude zero with rate 0.4. Take k = 0.8, periods $`2\pi/k`$ and 12, amplitude 0.02, 40 by 576 points and 400 steps through time 2. A third coordinate is invariant. For the four sign combinations in each block sum the readings with the product of all four signs and multiply the mean by $`2/(\varepsilon v)^2`$. At time 2 the direct values −0.00453831 and −0.00453829 agree with the integrated stress within 2e−8. The weak limit is −0.00454154. To derive it, the first-order latitude mode has squared frequency at zero axial wave number $`a^2+b^2k^2`$. Propagate the velocity data by the one-dimensional retarded Bessel kernel. For each centre c integrate $`F(u-c)J_0(\sqrt{a^2+b^2k^2}\sqrt{t^2-(u-z)^2/b^2})/(2b)`$ over the causal interval at $`z=b(2-t)`$. Integrate the product of the two answers times $`-2bk^4`$ from $`(2+1/b)/2`$ to 2. This prediction concerns a transient wave signal. The controls do not establish a stationary interaction between localized bodies.

## Independent periodic comparison

This calculation changes the symmetry and the spatial domain. It does not test the spectrum of the connected cylindrical cell in 649. Use [the periodic program](periodic.py) with `python3 -IB -O periodic.py` and NumPy and SciPy. Compare the [recorded spectra](periodic.json).

On a three-torus use horizontal complex coordinate $`e^{i\Omega t}\psi`$ and positive vertical coordinate. The leading wave is $`\psi=\varepsilon(\cos X+\zeta\cos Y+\zeta^2\cos Z)`$, with $`(X,Y,Z)=k(x,y,z)`$ and $`\zeta=e^{2\pi i/3}`$. The phase order is a preparation. The solver fixes the first harmonic, corrects the higher harmonics and adjusts the frequency by projecting the field residual onto the first harmonic. Reflections and the cyclic permutation cancel off-diagonal means and equalize the three diagonal means over the full period. Choose the reference by $`b=\langle d\rangle-\langle U_{xx}\rangle`$ with $`U=G^t\Lambda G`$. The mean stress vanishes. Restricting to one octant loses cancellation of mixed terms. A periodic extension to all space has no finite total work.

**Within one period.** For $`\psi=\sum c_i\cos X_i`$ put $`R=\sum |c_i|^2`$ and $`S=\sum c_i^2`$. Expand the root through fourth order including the vertical derivative and use $`\Omega=k`$ at fourth order. Averaging gives
```math
\overline L_2=(\Omega^2-k^2)R/4,\qquad
16\overline L_4/k^2=(2k^2-1)|S|^2+(k^2-1)R^2+(1-k^2)\sum |c_i|^4 .
```
For variations along the conjugate phase triple and the all-ones vector the leading slow matrix in the amplitude and conjugate amplitude is
```math
i\partial_t y=\frac{k\varepsilon^2}{4}
\begin{pmatrix} B+C&C\\-C&-C\end{pmatrix}y,\qquad B=6(2k^2-1),\quad C=1-k^2.
```
Its discriminant $`B(B+4C)=12(2k^2-1)(4k^2-1)`$ is negative for $`1/4<k^2<1/2`$. Thus the linear growth coefficient divided by squared amplitude tends to $`k\sqrt{-B(B+4C)}/8`$. At k = 0.6 this is 0.0911921. The projected Hessian of the full action at amplitude 0.01 gives 0.0911975. This is a linear instability diagnostic. It does not determine the nonlinear outcome.

**With modulation.** The original diagonal-shift estimate omitted the variation of the total squared amplitude. It failed at all four tested wave numbers. The failed values are retained in the first array named `first`. The revised test uses a different, axial shift of magnitude $`\varepsilon k\sqrt{\delta}`$. Keep the two transverse amplitudes and their conjugates. With $`B_1=2k^2-1`$, $`D_1=B_1-\delta`$, the leading real quadratic form has diagonal blocks $`D_1 I-X/2`$ and $`D_1 I-B_1 X/2`$ where X exchanges coordinates. The mixed block is antisymmetric with off-diagonal magnitude $`\sqrt3|B_1|/2`$. At small positive shift its determinant tends to $`-3B_1^2(B_1-1)^2/16`$. For $`B_1=0`$ one can take $`\delta=1/4`$. A negative determinant gives real growth in the corresponding Hamiltonian matrix. For k = 1 this argument is inconclusive. The numerical projection checks five wave numbers at two small amplitudes. Keep this large-domain test distinct from the original within-period test and from an open release.

## How an exterior could fail

[Stationary continuation](../09-encounters.md#s9.25) is an analytical obstruction with smoothness and far-field hypotheses. A separate exterior that *can* follow the far rate has no circulating work at rest. In a radial exterior take polar angle f from zero at radius R to the equator at infinity, longitude at rate a, $`C^2=b^2+a^2\cos^2 f`$ and $`\ell=C/\sqrt{1+f'^2}`$. The radial equation gives $`f''=(1+f'^2)(C_f/C-2f'/r)`$ and $`\ell'=2\ell f'^2/r`$. With $`w=C\sqrt{1+f'^2}-b`$, differentiation gives
```math
R^2(b-\ell_R)=2\int_R^\infty r w\,dr>2aR .
```
The inequality follows from $`w\ge a(\sin f)'`$ for the monotone solution. Thus $`R>2a/b`$ is necessary. A sufficient range by shooting is $`R>\pi/b`$. The intervening range is not classified here. The numerical check uses a = 0.6, six radii from 6 to 192, three outer lengths and three quadrature resolutions. A finite exterior calculation supplies a cost and a normal derivative. It gives no matching interior automatically.

**Independent obstruction at rest.** Take a bounded fixed interior and its connected unbounded exterior O with a smooth boundary or piecewise smooth faces with regular collars. Include bounded holes in the interior. Use finite work, the same smooth map across the interface and the full stationarity assumptions above. Once the exterior follows the common rotation, $`w=d-b`$ there. The spatial gradient tensor obeys $`\mathrm{tr}\,U\le 2w`$ and $`\mathrm{div}\,T=0`$. With n pointing from the interior into O, integrate against the position vector with a radial cutoff and remove the cutoff using absolute integrability. This gives
```math
\oint x\cdot Tn\,dS=\int_O(3w-\mathrm{tr}\,U)\,dV\ge W_{\rm out}.
```
Interior impulse conservation gives
```math
\frac{d}{dt}\int_{\rm in}x\cdot S\,dV
=\int_{\rm in}\mathrm{tr}\,T\,dV-\oint x\cdot Tn\,dS .
```
A zero long-time average of the interior trace and sublinear drift of the interior impulse moment force the mean surface term to vanish. A stationary continuation with positive exterior work therefore fails even if the frequencies match. This test permits internal rearrangement. It says nothing about indefinite survival supported by a time-dependent exterior whose momentum and boundary terms have different averages.
