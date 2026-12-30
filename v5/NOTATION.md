# Notation at section boundaries

Read the local definition before substituting a value from another volume. The table covers the shared calculations, the transmission example and the release experiment. The historical studies retain their local symbols.

| Object | Common notation | Translation |
|---|---|---|
| Map and derivatives | N, V, Gᵢ | V is the time derivative in [B](BLIND/base/CORE.md). V in [§2.5](BLIND/02-waves.md#s2.5) is a coordinate. |
| Exterior rate | a | Radians per unit time. In turns use a/(2π) and the conjugate density 2πq. |
| Positive speed | c = √(1 − a²) | s in [§1.1](BLIND/01-medium.md#s1.1) and C. c in [§0.6](BLIND/00-field.md#s0.6), §1.5 and §2.5. b in [the release](BLIND/survival/ring.md) and [the transfer derivation](BLIND/DERIVE.md). Some earlier studies use b = 1 − a² instead. |
| Angle | φ = at + θ | φ is the full lifted longitude. θ is the deviation in §1.1. In the previous §2.5 the symbol θ denoted the full angle. |
| Coordinates | τ = (t − aφ)/c and u = (φ − at)/c | τ replaces the coordinate s of the previous §2.5. U = τ − z and u = F(U). F here is a profile, distinct from the latitude f in §1.1. |
| Reference subtraction | H₀ = 1 + e | H in §0.6 denotes H₀. On the uniform reference H₀ − aq₃ = c. Relative work density w = H₀ − aq₃ − c. A linking number also written H is a separate quantity. |
| Planar integrals | E = ∫(F′)² dU | W = cE and ΔH = E/c per transverse area in §2.5. E here is a profile integral. |
| Measured work | W₈ | Integral in a specified moving ball of radius 8. Its change combines local flux and boundary motion. |
| Charges and turns | q, Q, j | q is the component density, Q its integral, j its spatial current in C. A count of turns has no assigned action unit. |

## Check the conversion

At a = 0.60, c = 0.80. On the uniform reference $`H_0=1/c`$ and $`q_3=a/c`$, so $`1.25-0.60(0.75)-0.80=0`$. At a = 0, the factor $`2F/a`$ in §2.5 is undefined. That section uses $`0<a<1`$. For the quiet planar example start again at [§2.1](BLIND/02-waves.md#s2.1).

Run `python3 -IBS -O BLIND/base/profile_check.py` for rational substitutions in the determinant, Jacobian and densities. This test does not check the full transmitted solution.
