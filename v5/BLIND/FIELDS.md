# Fields and ratios · reproduction protocol

Start with [the domain and inverse](base/CORE.md). Use one regular map. Every row specifies a measurement. The rows use different preparations and cannot be assembled into one observed trajectory.

|Object|Input → reading|Control and limit|
|---|---|---|
|Local coefficient|N, Π and first spatial derivatives → induced metric and area|[1.6](01-medium.md#s1.6). No separate initial function for either reading.|
|Extended region|Map and momentum → integrated energy, work, area and internal orientation|Repeat with the same window and exterior. Distinguish the three first moments in [606](recent.md#p606).|
|Directional aggregate|Transported densities → retarded longitude → impulse on another group|[9.8](09-encounters.md#s9.8). Preserve the common clock, subtract isolated histories and remove the initial front.|
|Internal variation|Joint carrier → contrast and current|[607](recent.md#p607). Compare the second moment of all the work at the same time.|
|Large window|Smooth spatial and temporal tests → averaged area|[2.6](02-waves.md#s2.6). Record both duration and work budget. A single time slice has a different limit.|
|Exterior reading|Incoming path → signal outside the disturbed region|[10.10](10-tests.md#s10.10). Reverse a sign or the order, then omit the input. Check what the receiver itself can transmit.|

## A dimensionless test before naming any source

Use [9.9](09-encounters.md#s9.9) on the same pair of source weights and the same common speed. Set the separation to one by homogeneity. The direction is measured relative to their common velocity in the specified coordinates. Record signed radial components and divide by the axial one. Let K denote minus the axial reading divided by the equatorial reading. Find the first radial zero θ₀ between them and record the angular component there, still normalized by the axial reading.

|Speed|K|θ₀ in degrees|Angular ratio at θ₀|K tan³θ₀|
|---:|---:|---:|---:|---:|
|0.10|1.970075|54.8712|0.476978|5.656854|
|0.50|1.299038|58.5178|0.674217|5.656854|
|0.80|0.432000|67.0102|1.996483|5.656854|

For a blinded challenge, use K alone to infer $`\lambda_K=(K/2)^{2/3}`$. Check it against $`2/\tan^2\theta_0`$ and separately against $`1-s^2`$ using an independent measurement of speed. Reserve the angular component and the entire 45-degree measurement for validation. A ratio inferred from the same fitted curve is not an independent observation. At s=0 the raw kernel vanishes. No ratio is reported there.

**Negative control.** The angular multiplier in [9.9](09-encounters.md#s9.9) with η=1 doubles the normalized 45-degree reading at s=0.5 from 0.436345 to 0.872690. It preserves the product. This is a comparator, never an added term of the action.

**Size control.** Split each point weight equally between two axial offsets ±d about its centre. Project the four pair responses on the direction between centres and average, keeping d fixed when doubling the distance. For d/r=0.10, 0.05, 0.025 and 0.0125 at s=0.5 the absolute fractional product biases are 2.2414%, 0.6450%, 0.1703% and 0.0432%. The last ratio approaches the quadratic expectation. These are discrete examples of convolution. They do not measure error in a particular smooth evolution.

## Records and scope

Run `python3 -IBS -O field_check.py` in the mathematical folder. The Cartesian calculation in [return_check.py](return_check.py) supplies the components. Bisection and projections are compared with the angular formula at 90 speeds and 91 angles. Both calculations concern the same leading coefficient. They do not constitute two experiments.

[Input and comparisons](field_samples.json) includes raw readings and source digests for 610 and 611. For 610 take the difference of the two values at time 7 and divide by h³. With 128 samples per unit the result at h=0.003 divided by the quadrature prediction is 1.000353. Halving h gives a raw difference ratio of 0.125103. The failed initial rows are retained and rejected. For 611 form $`(K_+-K_-)/(-8\pi^3\delta^3)`$ from the signed curvature readings in the direct sequence at resolution 256. At δ=0.02, 0.01 and 0.005 the results are 1.15043, 1.07405 and 1.03674. This is convergence toward a predicted limit. The record at finite amplitude differs from one. The verifier tests corrupted inputs in memory. It does not regenerate the original numerical solutions.
## The exterior is a separate measurement

In [1.1](01-medium.md#s1.1) denote the common front speed by b to avoid confusion with the source speed s above. Differentiating the two linear dispersion relations at the same nonzero wave number gives $`v_{g,f}/v_{g,\theta}=b|k|/\sqrt{b^2|k|^2+a^2}`$. For a nonzero rotation and $`b|k|/|a|=1`$ the ratio is $`1/\sqrt 2`$. The front-speed ratio is one. On a uniform quiet exterior the group ratio is one at every nonzero k. None of these statements selects the exterior.

Keep cycle counts, angular frequency and action separate. If time T is one period, $`\omega T=2\pi`$ fixes a convention. Neither this identity nor the ratio above fixes $`\oint\Pi\,dN`$ in the original action units.
