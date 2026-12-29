# Rebuild the single-input test

Read [6.9](../06-rings.md#s6.9) first. Use the zero correction, smooth branch, meridional symmetry and one exterior rotation rate. The only parameter changed in the sign control is the smoothing of the initial velocity. The profile is prescribed. No post-launch constraint fixes a contour. A meridional computation in cylindrical coordinates represents a restricted class of three-dimensional histories.

## Without saved results

Use Python 3.10+ with NumPy and SciPy, plus clang++ with C++17. From this directory run

    python3 -IB -O isolated.py

Only the Python and C++ source files are copied to a temporary directory. The child generates all six histories before access to the saved answers. It removes large temporary arrays between cases. The parent compares all numerical readouts with tolerance 10⁻⁷ times one plus the absolute reference value. The final binary hashes are compared separately and can depend on the platform. For raw fields use an empty writable directory in place of DIR and run `python3 -B -O combine_read.py DIR DIR/fresh.json --solve`.

## Tests on the included records

    python3 -IBS -O ../axis_check.py
    python3 -B -O check_combine.py --tamper
    python3 -B -O combine_proof.py --fine

The first command needs only the standard library. The second reconstructs the Cartesian integrand and checks two quadrature orders, 384 and 512, the interval source fingerprints and perturbations of the records. The last, separate command rebuilds the directed enclosures and tests overlap with the saved enclosures. Do not pass `--save` in a sealed copy.

The interval argument assumes binary64 with gradual underflow, correctly rounded basic operations and square root, outward bounds and no unsafe reassociation. The generated program in [combine_proof.py](combine_proof.py) reuses the primitives of pulse_bound.cpp. With $`s=(\rho/13.5)^2/2+(z/3.6)^2/2\ge50`$, put $`p=(1+s)e^{-s}`$. Both envelopes are at most $`e^{-s}`$. Then $`|X_i|\le10p,\ C-1\le210p^2,\ |x-a|\le20p`$. For $`x>.2`$ use $`g-x\le\delta^2(a-x)^2/(4x)`$. Substitution bounds the change in each density by $`1000p`$. The allowance $`8300000\int_{50}^\infty\sqrt{2s}(1+s)e^{-s}ds<10^{-10}`$ covers the tail. This is a numerical certificate conditional on arithmetic. The time evolution has no interval enclosure.

## Read the records

Compare [input bounds](combine_bounds.json) and [time histories](combined.json). The baseline uses h=.30, dt=h/5, radius 54 and axial half-length 72. The fine case uses h=.225, the smaller step case halves dt, the free case disables projection and the wide case extends each bound by 9. The sixth changes δ from .08 to .16. Read 41 equally spaced frames through 36 per case. Determine oriented winding of N₁+iN₂ on grid loops, refine each candidate by a spline root, check the sign of the Jacobian and verify against an enclosing loop and the total boundary winding. Oppositely signed roots unresolved inside one cell can escape this test.

Use time and z on the axis to estimate birth independently of frame spacing. In the late interval [18,36] difference the radius and axial position using centred differences with second order one-sided endpoints. Compare the resulting velocity against the implicit contour velocity and the local work flux divided by density. The latter is a different observable. A detected circle is no certificate of a global linking index, persistence at arbitrary times or survival in the absence of the exterior field.
