# What stays behind?

[Change the time and radius](index.html) · [Check the data](check.py) · [Status](../STATUS.md) · [Two passports](../lineage/README.md)

A high central reading can come from an incoming disturbance, a change in the target, or both. These two **separate** planar experiments use the same local action at α = 0, background rate a = 0.25 and time step 0.025. They do not form stages of one history.

## A · A pulse in transit

Three prepared centres at radius 4.6 have a surrounding layer and an initial rate raised to 0.45 in the interior. The pulse is centred at x = −17.5, width 2.2. Its tail already overlaps the layer. For each sign compare the run with the pulse to its own unperturbed preparation. Repeat on a uniform background.

```math
 f_R(t)=\frac{W_{\mathrm{with}}(B_R,t)-W_{\mathrm{base}}(B_R,t)}
 {W_{\mathrm{with}}(\mathcal D,0)-W_{\mathrm{base}}(\mathcal D,0)} .
```

The square D used for the denominator excludes six edge rows. The denominator depends on both target and sign. This is a signed contrast. At t = 30 on the finer grid the pulse changes the work inside 6 by about −0.051 and inside 9.2 by +0.080. Neither measurement labels the incoming work.

| Negative input, R = 9.2 | t = 18 | t = 30 | t = 40 |
|---|---:|---:|---:|
| 200², side 115 | 67.9% | 17.0% | 1.35% |
| 240², side 115 | 67.8% | 16.9% | 2.03% |
| 280², side 161 | 67.9% | 17.0% | 1.35% |

The wider square has the same spacing as the 200² run. In the free control the corresponding reading ends near 1.6%. At radius 17.5 the prepared target still shows 24–25%. A fourth retained constituent is unestablished. A small whole-domain balance error cannot separate outgoing radiation from simultaneous influx.

## B · An initially uniform rate

Start three planar profiles with signed windings (+,+,−) at radius 12. The phase has a spatial gradient. Every initial velocity is a rotation at 0.25. No extra wall or incoming pulse is supplied. Measure the disk of radius 6. The nearest detected winding cell is more than 7 from the origin at all integer samples through 36. This is a sampled winding check.

Let J be the third component of N × Π, b = √(1−a²), and H the Hamiltonian density in the convention with the constant retained. Integrate over the disk.
```math
 W=\int(H-aJ-b),\quad Q=\int(J-a/b),\quad
 I=\int(N_1^2+N_2^2),\quad B=\int(N_1\dot N_2-N_2\dot N_1)-aI,\quad \Omega=a+B/I.
```
No phase unwrapping at a pole is needed. The rate is in radians per model time. Q is an excess moment in the original normalization.

| t | Mean rate, 200² | Mean rate, 240² | W, 240² | Q, 240² |
|---:|---:|---:|---:|---:|
| 0 | 0.2500 | 0.2500 | 1.843 | −0.520 |
| 12 | 0.3616 | 0.3607 | 3.195 | +5.454 |
| 24 | 0.2474 | 0.2476 | 2.149 | −1.407 |
| 36 | 0.2861 | 0.2860 | 3.131 | −1.962 |

Subtract each run's own starting work. At 12 on 240² the sum over three single profiles gives 0.571. The sum over pairs less twice that single sum adds 0.996. The residual with all three present is −0.214. These controls have different initial totals. The local rate rises without a prescribed faster region, but work alone misses a sign change. Neither a period nor self-sustained binding follows.

## Reproduce the distinction

In this folder run `python3 -IBS -O check.py`. The [data](data.json) store integer samples as time, minimum determinant, maximum edge angle in degrees, measurements and first-run winding cells where recorded. Each run has three preparations. For A they are negative input, no input, positive input. For B they are the three singletons, three complementary pairs or three equal full preparations. Each preparation lists disks 6, 9.2, 17.5 and the inner square, each giving W, Q, B, I. The display is checked against those measurements. The gates D > 0.25 and angle below 45° apply at recorded samples. Spatial and time discretization errors remain.

For a fresh single-thread double-precision field calculation of **B only** at 200², use a POSIX C++17 environment. The four outer rows follow the background rotation. Compare with the archived single-precision field measurements at 0, 12, 24 and 36.

```sh
c++ -O3 -std=c++17 -pthread field.cpp -o /tmp/s2-planar-replay
/tmp/s2-planar-replay > /tmp/s2-planar.csv
python3 -IBS -O check.py /tmp/s2-planar.csv
```

Absolute comparison tolerances are 0.0002 for W, 0.001 for Q and 0.00001 for the mean rate. The default check uses [the supplied CPU output](cpu.csv). The other preparations are saved histories. Finite planar results cannot establish a three-dimensional bound state.
