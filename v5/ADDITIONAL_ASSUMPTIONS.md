# Two tests with extra inputs

The original sections H and I of the fifth edition are preserved here for comparison. Neither is required by the 190 mathematical routes. The first assumes sampling and factorization rules. The second assumes a scale history and a clock. Neither extra input follows from [the action](BLIND/base/CORE.md).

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
