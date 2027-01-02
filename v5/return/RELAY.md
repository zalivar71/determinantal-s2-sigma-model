# Can the next wave read an earlier encounter?

[Return and response](README.md) · [First encounter](EVIDENCE.md) · [Study 1055](../encounters/studies/s1055.py)

In the longitudinal geometry, meet two identical paths. Let one outgoing path meet a third prepared path. A fresh two-path encounter already produces most of the final response. The extra signal is primarily transverse. With three equal inputs at radii 0.30 and 0.35 the observed turns relative to the fresh comparison were −1.751° and −4.628°. The respective changes of length were only −0.0171% and −0.0127%. Those two measurements give context for the separate prediction test below.

## Two predictions made before the comparison runs

In each tangent frame take the first reading d and endpoint displacement g. Set h = d − g. Replace the intermediate input with a prepared path matching d and g to numerical precision. Predict the change in h of the third outgoing part between the original and substituted paths. Matching two numbers or two vectors cannot be assumed to reproduce the whole history.

| Radius, ratio, turn in radians, reversal | Predicted vector | Measured vector at 2048 | Worst relative error at 2048 |
|---|---|---|---:|
| 0.32, 0.93, −0.60, no | (−5.00098, −1.65022) × 10⁻⁷ | (−5.00083, −1.65017) × 10⁻⁷ | 0.00473% |
| 0.34, 1.09, 0.87, yes | (5.92024, 1.99239) × 10⁻⁶ | (5.92008, 1.99234) × 10⁻⁶ | 0.00264% |

The input mismatches relative to the outgoing contrast are 0.6813% and 0.1191%. Require both error ratios below 1% and signal above ten times the mesh and method spread. These are internal forecasts for two constructed inputs. They do not measure error against experiment.

[forecast.py](forecast.py) constructs ordered rotation matrices from the incoming paths. For the two inputs P and Q, form J(z) = Q(1/z)⁻¹ P(z). Compatibility requires the negative powers of J(z) U(1/z) to vanish, where the output U starts at the identity. The finite solve sets the sum of J at index j−i times U at j for j from 1 through m equal to minus J at −i for i from 1 through m. The fitted auxiliary loop matches the first input readings by construction. No outgoing measurement enters the prediction.

Run `python3 -IB -O relay.py` here with NumPy installed to recompute at orders 32, 40 and 48. [The forecasts](predictions.json) are bound by digest to [the characteristic measurements](matched.json). Each measured row gives case, grid, method, four vectors (d and g concatenated for the two inputs and two outputs) and a mesh residual. The standard library check compares these records without recomputing the spectral prediction. Characteristic evolution is archived as readings only. The checksum binds content, while the order of the original runs relies on the research record.

## What this permits

Study 1055 separately constructs a relay through any prescribed finite order on an open axis with transverse unit torus. It also constructs alternatives where the new response vanishes or reverses while the selected earlier coefficients and totals agree. Its [portable example](../encounters/studies/s1055.json) checks finite algebra. The construction uses prepared inputs and a further probe. Neither test establishes self-reproduction in an open three-dimensional history.
