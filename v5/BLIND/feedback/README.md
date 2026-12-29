# Can an outgoing field act back on its source region?

In open space an outward launch can give a later inward flux of both work and angular momentum. The clearest example uses a ball with no surviving object inside. This separation is useful. A positive return proves that the equation allows feedback. To maintain a body, a return must also reach it with the right phase and replenish losses repeatedly.

[Boundary observation](../10-tests.md#s10.13) · [Path memory](../09-encounters.md#s9.11) · [Two shells](../09-encounters.md#s9.12) · [Three shells](../09-encounters.md#s9.13) · [A prepared layer](../08-assemblies.md#s8.10) · [What survives](../10-tests.md#s10.14)

## Reproduction in two directions

From this directory use Python 3.10 or later. The first command only needs the standard library. The second requires NumPy and starts a fresh process in a temporary directory with just one computation file at a time. It compares with the local tables only after computing the outputs. The new processes are a separation of inputs, not an operating-system sandbox.

```sh
python3 -IBS -O read.py
python3 -IB -O repeat.py
```

|Study|Compute first|Compare later|What is actually checked|
|---|---|---|---|
|623|[Boundary integrals](s623.py)|[Rows](s623.json)|Moving and fixed balances, hidden data and strict margins. The sharp observability estimate needs a proof.|
|624|[Transport](s624.py)|[Rows](s624.json)|Cartesian transport, independent phase transform, inversion and opposite signs.|
|625|[Nonlinear source](s625.py)|[Rows](s625.json)|Two ways to integrate C and J, scale reversal and the work maximum test.|
|626|[Dipole release](s626.py)|[Rows](s626.json)|Initial signs, source projections, radial expansion, independent sphere flux, failed leading tolerance and correction.|

The full law and common calculations are in [the starting volume](../base/CORE.md). For 626 use the disjoint centres 42, 45 and 48, R = 52. Variation gives $`P^\mu=-\sqrt D\,g^{\mu\nu}N_\nu`$. Insert the exponential chart about the constant map. At first order each outgoing dipole solves the free equation. At third order project the cubic metric and target terms onto the first angular harmonic. Its retarded kernel gives the coefficient K in [626](../recent.md#p626). A second integration by parts and projection of the source test that coefficient. In the late interior the radial coefficient C of the first harmonic obeys $`(r^4 C_r)_r=r^4 C_{tt}`$. Regularity gives $`C_r=rC_{tt}(t,0)/5`$ to leading slow order. This allows a surface test independent of the volume sign calculation. On the six late rows the leading absolute tolerance 0.0003 fails three times. Keep all six. The finite-time term uses the next source moment and the third shift moment. It was derived after that failure. It is not a new independent prediction. The calculation does not integrate a three-dimensional grid to ten million. It does not bound the required smallness of the full initial amplitude.

[627](s627.py) extends the calculation to two angular channels. Compare the [18 final surface rows](s627.json) at T = one hundred million, including all four nonzero sign combinations and two single-zero targets. The corrected cancellation test is separate from the original leading prediction. The sign of an integrated transfer does not fix a pointwise rate.

## Reduced histories

These checks begin with stored observations. The underlying full fields, all intermediate time steps and an independently rerun three-dimensional integrator are outside this subset. The [reader](read.py) recomputes the following conclusions. Keep the four preparations separate.

### An emerging contour

[Trace](trace.json) contains two discretizations of one axisymmetric preparation, with a = 0.25, initial latitude amplitude 0.95 and phase amplitude 0.62, including a weak incident test. The square of the initial equatorial projection has lower bound above 0.30. The winding comes from the two equatorial components on a contour in the meridional plane. Check the disk and rectangle bounds, the cap chosen after inspection and the endpoints. These summaries presuppose the surface interpolation audit. They give no integer on a surrounding three-sphere.

For times 18 to 54 the window travels at v = 0.75. Subtract the uniform reference, with E = W + aQ. Use the recorded momentum with its exterior derivative term removed. For internal action rate I, reduced Lagrangian cost ℓ and momentum P check W = I + vP + ℓ. Use 61 equally spaced records. Integrate with Simpson weights and retain both the derivative of each first moment and the stress on the taper. The transverse residual is the mean rate of change of Mr plus wallR + 2ℓ − Kr. The axial residual uses Mz and wallZ + ℓ + vP − Kz.

|Spacing|W endpoints|Local excess Q endpoints|Mean I|Absolute residuals, radial and axial|
|---|---|---|---|---|
|0.30|581.51 to 548.98|−187.43 to 136.13|52.324|0.1594 and 0.1505|
|0.25|581.52 to 548.84|−187.44 to 135.83|52.219|0.0750 and 0.0718|

The sign of a local excess can change while the winding survives. The signed rate I has the units of the original action per unit time. It gives neither a cycle count nor a universal action increment.

### Linked starts and rotated surroundings

[Shape](shape.json) gives two distinct periodic preparations A and B at a = 0.4. Side lengths 44 and 38, steps in time 0.030 and 0.025. From the peak angle θ in degrees add a millionth of a degree and convert to radians. For edge bound q and spacing h use $`V(q)=\sqrt{1+3(q/h)^2}`$, from the largest eigenvalue of the sum of edge outer products plus the identity. Starting with q = θ update $`q\gets\theta+2\arcsin(c\,\Delta t\,V(q))`$ at stages with c = 1/2, 1/2 and 1. Bound the full temporal angle by the arcsine of the time step times the 1,2,2,1 weighted mean of the four speeds. This assumes the recorded projected stages, finite arithmetic and matched starts. The reported initial absolute linking of one is conditional on the reconstructed initial maps. The bound preserves that class on the normalized interpolant.

The separation in one section grows from 5.22 to 13.27 and from 4.92 to 13.16. Both marked angles change by about −70 degrees. The measured speeds 0.49347 and 0.49254 agree closely. The work fractions inside radius 14 decrease from 0.800 to 0.720 and from 0.848 to 0.751. The estimates for encounter with a backward periodic image are 31.2 and 27.0, both before the end at 48. A rotation in one section may include deformation. A seam in the imposed initial rotation also breaks exact symmetry.

[Rotation and erasure](../08-assemblies.md#s8.12) uses [initial bounds](loop.json) only. The reader checks the remaining projection margin. The rotation theorem and suspension argument are mathematical inputs to that implication. The angle calculation does not test a dynamical sign.

[Layer](layer.json) stores the auxiliary tests at fixed side 44 and one side 66 extension at the same spacing. A quintic weight is $`1-10u^3+15u^4-6u^5`$ across each transition. Correction to beta 9. Periodic copies contaminated the old extension. Its [three outside digests](excluded.json) disagree. Extend the unchanged field first, then insert the interior. Check the same outside digest for all three new histories and the equal inner digests before taking differences. Use the recorded half-difference of time-integrated torque and the change of weighted moment at 6.4. The interior result changes by less than 0.000001 on extension. The whole-box change differs from −9.43 to +1.22. The whole-box quantity is unsuitable for interpreting this as an isolated transfer.

### Inference from a kick

[Three-part histories](three.json) contain paired impulses and a half-strength control. Subtract the initial offset before taking a secant. The ratios over 0–20 are 996.09 and 996.28. The paired value is 1826 over 0–8 and 490 over 16–20. Odd momentum itself falls by about 7.4 percent. Agreement in amplitude does not imply a common value over time.

[Resolution records](cutoff.json) retain the first failed interval. Require both angles below 45 degrees, D above 0.05 and relative work error below 0.005 in magnitude. Fit a straight line with an intercept to the half-difference in position at all eight observations from 4.80 to 10.56, including 8.00. Divide the mean half-difference of total momentum by each fitted velocity. The earliest failed mechanical interval on the finer grid ends at 11.52. On the coarser one it ends at 2.88.

|64 cubed, admissible interval|Marked core|Work within 14|All work|
|---|---:|---:|---:|
|Transverse|865|1319|4285|
|Axial|−18323|30707|36916|

The two angular ratios are 63515 and 82530. An inferred ratio can diverge whenever a marker slope approaches zero. [Long fits](kicks.json) extend beyond the cutoff and are retained for diagnosis only. Their axial work slope changes sign with the mesh.

### Rejected late pulse and independent medium test

[Pulse](pulse.json) keeps nine records. Subtract the free pulse from both the first moment and the work before dividing, subtract the unperturbed centre, then average the two signs. At radius 14 and time 24 the shifts are +0.00943 for work and −0.01005 for the concentrated marker. The mean even impulse on the six late samples is +0.68815. Halving the pulse gives +0.18039. The ratio is suggestive but **inadmissible**. All five runs with the linked map first fail the angle test at 6.72. Even the free pulse still places about 38 percent of its starting work inside this window at the end. No permanent deflection is inferred.

[Modes](modes.json) is a separate disordered reference in a periodic cube. At side counts 32 and 48 the mean vector stays below 0.05 to times 40 and 24. For the first spectral shell the integrated transverse to longitudinal ratio of the temporal components of the induced two-form is 0.826 and 0.705. The best-fit residual of the complementary curl equation is 0.309 and 0.339. The peak width is comparable to the peak frequency. This is a check on the supplied spectral summaries only. There is no evidence here of a sharp pair of transverse modes. The different observation durations prevent a controlled limiting fit.

