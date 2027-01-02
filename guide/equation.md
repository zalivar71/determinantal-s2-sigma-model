# 3 · Why the wave travels

**5.5.0 · [What comes back?](../v5/return/README.md)** · [Three histories](../v5/return/index.html) · [Order and response](../v5/selection/README.md) · [Status through study 1105](../v5/STATUS.md). The 3D records are saved measurements.

[Home](../README.md) · [Previous · Experiments](experiments.md) · [Next · Mathematical collection](../v5/BLIND/README.md)

## Turn the arrows into a rule

At each spacetime point the arrow is a unit vector N. Its time derivative gives its turning velocity. Its three spatial derivatives describe how directions differ from place to place. Take dot products of those derivatives and add the flat spacetime metric. The result is a four-by-four matrix g.

```math
N\cdot N=1,\qquad \eta=\mathrm{diag}(-1,1,1,1),\qquad
g_{\mu\nu}=\eta_{\mu\nu}+\partial_\mu N\cdot\partial_\nu N.
```

The fifth edition takes the following action on its regular branch, with zero regulator.

```math
D=-\det g>0,\qquad S[N]=\int (1-\sqrt D)\,dt\,d^3x.
```

An allowed history makes the first variation of S vanish under small local changes tangent to the sphere. The action, dimension and target sphere are assumptions. [Derive the field equation](../v5/BLIND/base/CORE.md) or inspect [the declared inputs](../v5/ASSUMPTIONS.md).

## Try a prediction before solving the full problem

Let the arrow move along a great circle of the sphere. Write its angle as a function of time t and one spatial direction z. Reflection across the circle's plane leaves the action unchanged, so the equation normal to that plane is satisfied there. The remaining equation follows by varying the angle.

```math
N=(\cos\phi,\sin\phi,0),\qquad D=1+\phi_z^2-\phi_t^2,
\qquad \partial_t\left(\frac{\phi_t}{\sqrt D}\right)
-\partial_z\left(\frac{\phi_z}{\sqrt D}\right)=0.
```

Set the angle to a smooth pulse evaluated at t − z. Then the time and space derivatives have equal magnitudes and opposite signs. D stays exactly one. Both second derivatives are the same, so the equation holds for the entire pulse. Its shape moves at speed one in model units.

![Three snapshots of the angle pulse on a line of fixed sites](wave.svg)

For this drawing let u = (t − z)/3. For absolute u below one we use the angle below, in radians. Elsewhere the angle is zero. We plot the two internal components with the first pointing up and the second pointing left.

```math
\phi=2.4\exp\left(1-\frac{1}{1-u^2}\right).
```

**Exact result.** The energy density equals the square of the time derivative of the angle even though the action density vanishes on this solution. Varying the action **before** substituting the pulse is essential. The energy per transverse area is finite. Integrating a nonzero pulse over an infinite plane gives infinite energy. A finite transverse cutoff adds spatial derivatives and changes the equation to be solved.

## What changes in a rotating field?

About a uniform rotation of rate a, small changes of phase and small tilts away from the equator obey different dispersion relations. Here k is the wave vector and ω the frequency.

```math
\omega_{\rm phase}^2=(1-a^2)|k|^2,\qquad
\omega_{\rm tilt}^2=(1-a^2)|k|^2+a^2.
```

At a = 0 both frequencies approach zero for long waves. At a = 0.60 the tilt frequency approaches 0.60 while the phase frequency still approaches zero. This linear calculation explains why the background matters. It cannot predict the lifetime of a nonlinear ring.

[Check the two modes](../v5/BLIND/01-medium.md#s1.1) · [Generalize the pulse to any smooth spherical path](../v5/BLIND/02-waves.md#s2.1)

**[4 · Derive from the declared inputs in eleven mathematical volumes →](../v5/BLIND/README.md)**

For a fresh attempt give another reader just [one unanswered problem](../v5/ASK.md). After reading this example you can still reconstruct it independently and report which results you knew.
