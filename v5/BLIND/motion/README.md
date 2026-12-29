# Work in a moving window

Read [6.10](../06-rings.md#s6.10) and [8.9](../08-assemblies.md#s8.9). Calculations use the zero correction and are distinct from [the six releases at a=0.25](../axis/README.md).

## Three tests with different inputs

1. Recount circles and evaluate the moving integrals in [two releases](jr-recross.json). A grid control uses a different taper. Compare only the region inside both continuum domains of dependence.
2. Compare the growth rate with the time evolution of an independent perturbation of a translating profile using [the mode records](jr-osc.json). The amplitude, time interval and mesh differ from test 1. This is a shift-invert search near selected frequencies. No spectral completeness claim follows.
3. For the endpoint calculation in [10.12](../10-tests.md#s10.12) use `python3 -IB -O ../rebuild/rebuild.py 622`. That example uses an annulus and a=0.4. No branch of unrestricted free returns is inferred from this example.

To check all three sets of records with the standard library, run `python3 -IBS -O ../transport.py` here. It recomputes diagnostics and rejects six modified inputs. This stage uses stored data.

## Generate the two release families without the records

Use a writable working directory, Python 3.10+ with NumPy and SciPy installed, and a C++17 compiler named `c++`. In this directory run

    python3 -IB -O regenerate.py recross
    python3 -IB -O regenerate.py oscillation

The commands solve nonlinear systems, evolve large grids and create temporary field arrays. Use a compute host with ample memory and temporary storage. The child process has only source files in its working tree. Once it exits, the parent checks the resulting quantities against the reference ranges. This is an optional full solve. The default edition check does not run it.

The calculation starts from the analytic wave seed in jr_seed.py. In jr_curve.py the second family starts at v=.78 with R=6 and amplitude .75. Continue by jr_cross.py to v=.72425 using the compactified meridian in open_jr.py. The stationary solve uses a degree-three mesh with 24 radial and 16 angular intervals for the release. A finite taper enters the Cauchy problem separately. No saved profile is required for these entries. The old profile import helpers are unused. A grid, initial guesses, selected frequency neighbourhoods and a specific pulse are supplied numerical choices. The two opposite small perturbations in jr_osc.py are propagated independently. The stored peak counts alone do not prove global regularity, identity or stability.
