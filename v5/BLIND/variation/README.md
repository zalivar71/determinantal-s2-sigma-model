# A change of exterior and the identity of a localized structure

[Next calculation](../transfer/README.md)

Worked supplement to the [field rule](../00-field.md), [medium](../01-medium.md) and [line measurements](../06-rings.md). The base survey still ends at 871. This supplement tests selected implications separately.

## Which changes are solutions?

For an equatorial map N = (cos φ, sin φ, 0), the rank-one determinant gives D = 1 + |∇φ|² − φₜ². Varying φ gives ∂ₜ(φₜ/√D) = div(∇φ/√D). Reflection in the equator makes this a consistent restriction of the full equation. For a spatially uniform map write a = φₜ, b = √(1 − a²), q = a/b. Since dq/da = b⁻³, a cannot drift freely. In a bounded region integrate the divergence and account for its surface term. In a prescribed uniform ramp the additional source is a′/b³. It must appear in the ledger.

For φ = φ(τ), τ² = t² − |x|², t > |x|, use a = dφ/dτ. The current is q times (t,x)/τ. Its divergence is q′ + 3q/τ. Thus τ³q is constant. These are different slices of the same flat metric. The cone boundary is excluded. More generally, if a spatial volume factor A³ is supplied as extra input, the homogeneous reduced action is A³(1 − b). It gives A³q constant but no equation selecting A. Do not equate any two of these preparations merely because their instantaneous q agrees.

## What can a probe determine?

Write N = (cos f cos φ, cos f sin φ, sin f), φ = at + u. To quadratic order the part after the constant and total derivative is

```math
L_2=\frac{u_t^2-b^2|\nabla u|^2}{2b^3}
+\frac{f_t^2-b^2|\nabla f|^2-a^2 f^2}{2b}.
```

Here the coefficient of the longitudinal kinetic term is dq/da. In the height sector the determinant correction gives the factor b² on spatial derivatives. Insert a plane wave in each linear equation. At the same positive k, the angular frequencies satisfy $`\omega_u^2=b^2 k^2`$ and $`\omega_f^2=a^2+b^2 k^2`$. Hence $`k\sqrt{(\omega_f/\omega_u)^2-1}=\lvert q\rvert`$. This does not fix a sign. At a = 0 the branches agree. For large k the fractional split falls as q²/(2k²). Use the same frame and wave number. At nonzero q the reciprocal length is |q|. Assigning a target length ratio r fixes |a| = 1/√(1+r²) by inversion, without selecting a profile or its work.

## Which part left the aperture?

[Samples](samples.json) record 25 fixed-exterior trials on a periodic cube of side 36 at 48³, step 0.2, through t = 20. The full evolution is archived outside this supplement. Acceptance requires a positive determinant margin of 0.05, peak edge angle at most 45 degrees and relative work drift at most 0.005. For a failed trial the extrema summarize the full attempted run. Reject observations at and after its first failed monitor. In the five rates 0.60, 0.30, 0.15, 0.05 and 0, all fifteen trials of types 1–3 pass. All ten trials with initial linking estimates near −1 or +3 fail. The first failures at rates 0.60 and 0.05 occur at 0.2 and 5.0 for type 4, and 1.8 and 1.6 for type 5. No late comparison of those links follows.

The detector is W(B_R,t)/W(B_R,0), each radius using its own initial work. Types 1 and 2 have initial height angles 0.45g and 0.35g. The respective axial excesses are zero and a multiple of g integrating to 30. Here g is a Gaussian of width 3.5 tapered from 9.5 to 14. Type 3 is a displaced difference. Compare the first two with an independent linear radial propagation in open space. For either channel let v = r times the field. Extend v oddly, evolve each spatial frequency with ω² = b²k² + m² for m = 0 or |a| and integrate

```math
\frac{2\pi}{d}\int_0^R \left[v_t^2+b^2(v_r-v/r)^2+m^2v^2\right]dr,
\qquad d=b^3\ \text{or}\ b.
```

Use the longitudinal initial velocity b³ times the axial excess density. The radial half-length 128 exceeds the support plus the last time 96. [Run both quadratures](radial.py) with Python, NumPy and SciPy. The open calculation is a first variation with the indicated amplitudes. The periodic nonlinear rows may include copies, and the two geometries must not be subtracted as a controlled nonlinear signal.

| Type and rate | Cube R = 9 | Linear R = 9 | Linear R = 24 |
|---|---:|---:|---:|
| 1 at 0.60 | 0.671290 | 0.685168 | 0.999979 |
| 1 at 0.05 | 0.002267 | 0.000680 | 0.859643 |
| 2 at 0.60 | 0.689937 | 0.675014 | 0.999859 |
| 2 at 0.05 | 0.002161 | 0.000604 | 0.847312 |

All four rows refer to t = 20. The linear calculation already produces strong loss from a small ball. Persistence and disintegration both require more evidence.

### A second control at finite amplitude

The [reduced records](apertures.json) use separate stationary exteriors for the same type 1 pulse. The axial calculation is nonlinear, single precision, on a cylinder of radius 66 and length 132 with step in time h/6. Before t = 48, initial support 14 plus elapsed time is smaller than the radial extent and half the axial extent at unit speed. The series columns are time, work inside 9 and 24, and rms radius of work. The monitor columns give maximum relative work drift and high-frequency fraction, then the minimum determinant and neighbour dot product from the recorded minima. These are reductions of completed runs. The checker recomputes fractions, not the field evolution.

| Rate | h | R = 9 at 20 | R = 24 at 20 | R = 9 at 48 |
|---|---:|---:|---:|---:|
| 0.60 | 0.25 | 0.665497 | 0.99998 | 0.119079 |
| 0.60 | 0.20 | 0.664970 | 0.99998 | 0.118957 |
| 0.05 | 0.25 | 0.000771 | 0.86053 | below 0.000001 |
| 0.05 | 0.20 | 0.000752 | 0.86023 | below 0.000001 |

The aperture effect persists on both grids. Even at 0.60 the initially large reading continues to fall. The initial work changes with the rate. These trials cannot establish survival along a changing exterior.

## What could distinguish paths?

For a changing background compare a freely evolving reference and a perturbation with identical far data. Use one fixed far rate c for the subtraction. In a common volume the work difference is ΔE − cΔQ. Replacing c by a changes the result by (c−a)ΔQ. If ΔE vanishes pointwise, a nonzero internal deficit can still carry positive relative work. A growing region of the new rate can collect this difference even without a compact survivor. Check a fixed and a moving ball with the boundary term for each. Compare a matched preparation directly in the final exterior.

As a sign control, a three-node symmetric sampling of the leading oscillatory term has weights (−1/2,1,−1/2) at (−h,0,h). Its Fourier sum is 1−cos(Mh). A double sum of sin(2MD+M(u+v)) thus retains the factor sin(2MD)(1−cos(Mh))². Averaging an independent overall phase cannot remove an arrival-time dependence of a squared modulus. This finite identity does not prescribe the sign for every input or a bound state.

Repeat measurements at matched time, then at matched internal phase when defined. Record the earliest cutoff, the outgoing flux, the radius enclosing a fixed share of work and the linked preimages with their boundary certification. Keep formation in the initial exterior, survival through a change and independent formation in the final exterior as three distinct questions. [Run the small checks](check.py).

## A necessary test in three dimensions

Compare two smooth histories equal initially outside a compact region, through a common time with no missing boundary flux. Let h be the canonical density including its unit baseline, S the momentum density, E₀ the integrated difference in h, P the integrated difference in S, and K the first spatial moment of the initial h difference. Symmetry of the stress tensor and integration by parts give K(t) = K + tP. Suppose the entire difference fits in a ball of radius R about O, where the reference is spatially uniform at rate c. Then

```math
|K+tP-OE_0|\le R\left[E_0+\frac{4\pi R^3}{3}\left((1-c^2)^{-1/2}-1\right)\right].
```

Indeed the first moment about O of the uniform reference minus unity vanishes in this ball. The other density minus unity is nonnegative by the canonical formula. Its integral in the ball equals the square bracket, so the triangle inequality gives the bound even for a signed difference. At E₀ = P = 0 and K nonzero no motion of the centre helps. For c = 0 complete transfer is then impossible. This is a necessary test of full containment, with no conclusion about how much of a localized structure remains when an exterior tail is allowed.

## Stationary branches across exteriors

On the continued travelling profiles N = R₃(at)n(ρ,z−vt), fix the axial momentum P = 600 and seek critical points of W−vP. Count the polar lines by zeros of the equatorial projection in the meridional map. At the endpoints these zeros reach the axis. The first branch crosses at one centre, the second at two reflected points. The profiles are stationary in their moving frames. Work is not matched across branches.

| Meridional elements and degree | One line, lower and upper a | Two lines, lower and upper a |
|---|---|---|
| 18 × 12, degree 2 | 0.05698 to 0.84012 | 0.12341 to 0.59573 |
| 24 × 16, degree 3 | 0.05731 to 0.84010 | 0.12326 to 0.59567 |

Both [endpoint records](edges.json) put the second interval strictly inside the first. The check uses saved roots. It does not redo continuation, exclude other branches, determine the lifetime of either state, or date a transition. A profile can continue even after the visible polar line is lost.
