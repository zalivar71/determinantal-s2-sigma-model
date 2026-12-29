# Ten additional results · scope and reductions

The following are working summaries with selected deductions. Full English proofs and independent numerical audits of the lifts remain outstanding. For reductions 550 and 551 run python3 -IBS exchange.py. Its quadrature and initial-value integration test the reduced exchange in 550. For 551 the script tests the denominator identity and sign bounds at sampled cuts.

<a id="p542"></a>
## 542. Mean stress does not determine the history

Weight the first-jet law by work density $`e`$. Physical cancellation averages $`T/e`$ against this measure wherever $`e>0`$. Averaging $`T`$ instead retains an extra factor of $`e`$. Jets with one fixed map value and nonzero derivatives expose the missing compatibility condition. A smooth constant map has zero derivative. Even smooth kinematics and both global budgets do not enforce the field equation. In the equal-stretch torus class the direction of winding need not be recovered from the distribution. Transfer to an open domain requires a separate estimate.

<a id="p543"></a>
## 543. Two limits on growing sections

Use one fixed time translation to bound the work on future hyperboloids. The sixth-power estimate relative to a common point gives a mean distance bounded by $`C(\mathcal E^3+\mathcal E^{3/2})^{1/6}\tau^{-1/2}`$ by Hölder and the volume lower bound for fixed label radius. This tends to zero without forcing the derivative measure to vanish. On compact strips in $`u=t-r`$ the work has a weak limit. Control of its total mass needs tightness toward $`u=\infty`$.

<a id="p544"></a>
## 544. Two extended states

On the great-circle branch use the material coordinate $`d\sigma=h\,dz`$. Transport the two incoming angle components from opposite ends. Compare the joint initial law with the product obtained under space-time averaging in the limiting sectors. Marginal data need compatible lifts. An average on a single initial line cannot be exchanged freely with the space-time limit.

<a id="p545"></a>
## 545. Turning the initial velocity

For the open line with coincident distant directions and fast tails, $`D\ge1-a^2`$. In the one monotone turn test, $`A_0(i)>0`$ retains positive content in a fixed window. For $`A_0(i)<0`$ the two windows move at $`\pm\sqrt{1-a^2}\sqrt{k^2-1}/k`$ in the stated coordinate, with the selected zero $`A_0(ik)=0`$. This gives lower bounds. A multiple zero and complete late fractions require other arguments.

<a id="p546"></a>
## 546. Cost of a local repeat

With finite relative work $`W`$ above uniform rotation, a disk of radius $`R`$ and returns of degree $`d_j`$ in elapsed time $`T`$ obey $`8\pi^2R|\sum d_j|\le2W`$ and $`4\pi^2R^2\sum|d_j|\le TW`$. Thus a train of uncompensated unit turns is bounded by $`W/(4\pi^2R)`$. Alternation can remove the signed obstruction while leaving a bound on the event rate. The initial bound improves for zero initial spatial area.

<a id="p547"></a>
## 547. Neighbour exchange changes timing

For the selected longitudinal family and perturbation, the central reading has $`\Delta W=-\delta\gamma D_1/2+O(\delta^2)`$ and $`t_2-2t_1=2\Delta W/W_*'(P)+O(\delta^2)`$. With $`D_1>0`$ and $`W_*'<0`$ the first-order effects have opposite signs. This is a local exchange test after causal contact. A sign extrapolation to all times or large perturbations is unwarranted.

<a id="p548"></a>
## 548. Regional closure

Keep the map together with interval integrals of work, longitudinal momentum and vector internal momentum on the plane-reduced open line. Matching cut values and cell integrals at mesh $`r`$ controls the indicated later errors by $`C_c r e^{4T}`$ while this expression stays small. At $`T=\beta\log(1/r)`$ the factor is $`r^{1-4\beta}`$, proving decay for $`\beta<1/4`$. The estimate alone says nothing about necessity at the endpoint.

<a id="p549"></a>
## 549. What repeats with the work?

In the planar branch two travelling derivative lengths do not specify the angle between the components. Transport of this angle depends on swept oriented area. Even repeated longitudinal work readings can coexist with a growing angle error. The instability argument allows sufficiently large period multiples selected before the error amplitude. It does not impose growth on every single cell.

<a id="p550"></a>
## 550. Repeated exchange along three axes

For the specified small six-component periodic preparation the slow variable is $`\epsilon^2 k^3 t`$. The cross coefficient is $`2/k^2-1`$ for orthogonal directions and 3 for common directions. These coincide at $`k=1/\sqrt2`$. For the symmetric reduction of unit total, write $`y=(1-x)/2`$, $`\delta=2(\arg B-\arg A)`$. Then $`H=x^2+5y^2+6xy\cos\delta`$, $`x'=-6x(1-x)\sin\delta`$, $`\delta'=5-9x+6(2x-1)\cos\delta`$. Eliminating the angle gives $`(x')^2=4(H_+-H)(H-H_-)`$ with $`H_+=5/4+x/2-3x^2/4`$, $`H_-=5/4-11x/2+21x^2/4`$. Starting at $`x=1/2,\delta=0`$, solve $`H_+=H`$ and integrate one round trip. The cosine substitution removes the endpoint singularities. The script recomputes the roots and period. The lift requires small smooth data at fixed scale and $`\epsilon^2 k^3 t\le c_*\log(1/\epsilon)`$. This allows a growing number of exchanges as amplitude decreases. Perpetual recurrence at fixed amplitude remains open.

<a id="p551"></a>
## 551. Two separated regions and the cost of distance

On the open line with matching uniform rotation at both ends, a special commensurate two-frequency solution returns with its velocity. Its mechanical flux vanishes. The relative work $`W=\Delta E-a\Delta Q_3=4a(1/k_1+1/k_2)`$ is redistributed through the internal current. For two prescribed cuts in time define the positive through-transfer as the positive part of the infimum of rightward net fractions over all spatial cuts in $`[-Y_0,Y_0]`$, with $`Y_0=(k_1+k_2)aR/\sqrt{1-a^2}`$ for physical half-width $`R`$. Write $`Q=\delta^2`$, $`0<\delta<1`$, $`h=h_0+\delta Y`$. The reduced fraction is $`(1-Q)(\delta\sinh h-Q\sinh Y)/[(\cosh h+Q\cosh Y)^2-(1-Q)^2]`$. At the far cut $`Y=Y_0`$ expand the denominator into $`\sinh^2 h+2Q(1+\cosh h\cosh Y)+Q^2\sinh^2Y`$. For positive transfer set $`u=\sinh h/\delta>\sinh Y`$. Dropping positive terms bounds the fraction by $`(1-Q)(u-\sinh Y)/(u^2+2(1+\cosh Y))`$. Differentiation gives the maximum at $`u=1+e^Y`$. Thus the fraction through every cut is at most $`(1-Q)/[2(1+e^{Y_0})]`$, strictly below a quarter even at $`Y_0=0`$. Reversing $`Y,h_0`$ covers the opposite sign. This bound uses a particular family and time pair. An unrestricted choice of times and finite total work in three open directions remain open.
