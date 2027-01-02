# Which links survive?

[Explore the saved samples](index.html) · [Measurements](records.json) · [Reductions](summary.json) · [Verification](check.py)

Run `python3 -IBS -O check.py` here. This recalculates the diagnostics from scalar records, extracted line counts, pair links, centroids and momentum measurements. SHA-256 digests identify the parent exports. These reductions cannot certify the field between frames, regenerate the large histories or independently extract the lines. See the [full edition](../STATUS.md) for the distinction between example runs and saved histories.

## W4 · Prepared linked tubes

Four alternating circulations, radius scale 10, shape parameters τ = 1/2, k = 3/4, tube parameter 0.225. Compare polarities in cyclic order. Work density is the Hamiltonian density minus a times the third current density minus √(1 − a²). The exterior is a prepared rotor. Everything evolves freely after preparation.

| Rate | Initial order | Final lines / unsigned link sum | Control |
|---|---|---|---|
| +0.4 | ++-- versus +--+ | 4 / 6 versus 2 / 0 | A and F, 120³ and 144³ at L = 48 |
| 0 | ++-- versus +--+ | 2 / 0 for both | Z, 120³ |
| −0.4 | ++-- versus +--+ | 2 / 0 versus 4 / 6 | N, 120³ |

At +0.4, initial W, excess E and the recorded P, J and Q agree within 0.000002 in each comparison. On A the work is 2660.5293. Both arrangements have H = 0. Inverting the rate swaps the two sampled work radii to within 0.000002 over 19 samples. These are separate starts. No mid-flight reversal was tested.

All 16 sign words divide into five orbits under the declared symmetry operations. The [calculation](../BLIND/order.md) determines the initial index. Counts at t = 7.2 for ++++, +++-, ++--, +-+- and +--+ are 2, 3, 4, 4, 2 with unsigned link sums 0, 1, 6, 6, 0. In the linked endpoints all 19 samples agree for both triangulations. Elsewhere transient counts can differ, including at 4.8. A counted line is a reconstructed preimage. These counts do not prove continuous identities, dynamical formation or a stable species.

S and V move the first centre by 0.10 along x before launch. The three balanced words recover the same endpoint counts as A and F. In the larger L = 56 box (W), ++-- and +-+- retain their counts through 7.6. At 8.0 both exceed 45 degrees and are excluded. This cutoff is not a decay. Other geometries can change the outcomes.

## O1 · One launch, two readings

At rate 1/4 an initial smooth pulse of sign s and two probes of signs p, q are all supplied at the start. In the ten selected histories four triangulations count zero lines at samples 0–8 and one each at samples 9–45, spaced by 0.8. Average length-weighted line centres over those triangulations and time. The sign factors allowed by reflection are sp for x and sq for y. Symmetry alone allows either coefficient to vanish.

| Grid | Time step | Mean x at 18.4–20 | Mean y at 32–36 |
|---|---|---|---|
| 96² × 160 | 0.10 | +0.057915 | −0.006258 |
| 120² × 200 | 0.08 | +0.061957 | −0.006578 |
| 120² × 180 | 0.10 | +0.057915 | −0.006307 |
| 120² × 200 | 0.04 | +0.061958 | −0.006578 |

The table shows +++. On the first three grids −++ flips both signs and +-+ flips only x. Late transverse momentum changes sign across measurement windows. This displacement test cannot localize the entire response inside an autonomous ring.

## Regional transfer · second grid

At rate 1/4 compare order DU against UD and probe signs p and m. Form (DUp − DUm − UDp + UDm)/4 for each observable. Add the three separate transfers of core, collar and exterior. Divide the Euclidean norm of the difference from the full response by the norm of that response. Each grid uses its own last seven samples, from 44 or 44.096 to 56.

| Observable | 136² × 400 | 144² × 432 |
|---|---|---|
| U = Q₃ − 4W/15 in window 10 | 4.89% | 5.17% |
| Loop radius | 187.22% | 140.65% |

The contrast in U is approximately additive here. The radius is not. A joint transfer is a different experiment. These two meshes do not establish the continuum error.

## Work and initial response

At zero background rate compare a smooth Gaussian preparation (1) with a linked preparation (3). The external target 1836.152673426 selects a common size separately on each quadrature. This is a calibration stress test. It is not a prediction. For fixed profiles write g = d log W / d log λ. Under spatial dilation the derivative of λ³ times the density evaluated at gradients divided by λ contributes 3W minus the contraction of the gradient with the gradient derivative of the density. At zero initial velocity, Lorentz covariance identifies that contraction with the trace of the momentum response to infinitesimal translation. Thus tr M = W(3 − g). For a direct check at common rounded λ = 0.00238910, difference the diagonal momenta at speeds ±0.005 along each axis and sum.

| Quadrature | W₃ / W₁ | Ratio from slopes | Direct trace ratio |
|---|---|---|---|
| 128³ | 1836.150 | 3451.164 | 3451.930 |
| 192³ | 1836.159 | 3451.172 | 3451.417 |
| 256³ | 1836.154 | 3451.164 | 3451.267 |
| 384³ | 1836.142 | 3451.136 | 3451.145 |

The two response estimates approach each other. The target work ratio fails as a proxy for this response. The profiles are prepared and can deform. No rest masses of two free persistent bodies have been measured.
