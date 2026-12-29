# Rebuild the numerical examples

The analytical [derivation](../DERIVE.md) and [root computation](../from_root.py) need no saved outputs. From the mathematical folder run `python3 -IBS -O from_root.py`. Each row gives the exterior rate, common speed, K, zero angle in degrees, product, transverse ratio and distance ratio. The program obtains the mixed coefficient from the cubic term, expands the positive delay root and its Jacobian through third order and projects Cartesian derivatives. It starts at the retarded representation derived in the text. It does not integrate a three-dimensional map.

To rebuild the selected numerical examples use Python 3.10+ with NumPy and SciPy in an environment where NumPy is installed. Tested with Python 3.13.0 and NumPy 2.3.5. From the mathematical folder run

    python3 -IB -O rebuild/rebuild.py

For an independent input directory run

    python3 -IB -O rebuild/rebuild.py --isolated

This mode copies twenty calculation programs to a temporary directory with no answer files. A separate process computes the nineteen data sets and nine root checks, then exits. Only after that does the parent compare the outputs with saved records. This is a reproducibility check using the same numerical methods. The ordinary mode also runs deliberate corruptions.

To select just the two feedback calculations append `604 605`. Omit the numbers for all nineteen. The scripts need no network, accelerator, stored initial field or absolute path. The default edition verification uses only the standard library and does not launch these nineteen additional computations.

|Program|What compute() constructs from prescribed input|What the numerical example cannot establish|
|---|---|---|
|604|Initial derivatives, retarded fields, currents and finite trajectories|Universal validity of a weak limit|
|605|Kernel derivatives, separation and transit quadratures|Binding of independent finite-amplitude structures|
|606|Impulse, current and centre-response tests|A universal centre or moving equilibrium|
|607|Envelope coefficients, shifts and spreading|Global persistence of the original map|
|608|Window averages and spatial counterexamples|Compactness for arbitrary sequences|
|609|Layer evolutions and cost integrals|All-time stability|
|610|Radial quadratures, two signs, failed and accepted runs|A finite signal on every background|
|611|Characteristic evolution and independent frame comparisons|Automatic reproduction by any receiver|
|612|Passing on a change|Full analytical result| 
|613|From one scalar to rank three|Full analytical result| 
|614|Exchange inside a moving window|Full analytical result| 
|615|Deformation cost and growth|Full analytical result| 
|616|What a delay can measure|Full analytical result| 
|617|The exterior contribution|Full analytical result| 
|618|A family of closed lines on each slice|Full analytical result| 
|619|Three orders at small momentum|Full analytical result| 
|620|A local return with escaping variations|Full analytical result| 
|621|A global return obstruction|Full analytical result| 
|622|Signed moment and endpoint variation with and without a wall term|Existence of a free recurrent state|

The portable programs retain the computation, checks and deliberately altered examples of each source, omitting the presentation routine. [Provenance](inputs.json) records original and portable program digests and raw record digests. Computation precedes opening the corresponding saved output. The comparison uses a relative tolerance of 2×10⁻⁷ or an absolute tolerance of 10⁻¹¹, followed by the study-specific tests, which matter especially for tiny signals. For a test with no answer files at all, run from this directory, changing the study number as needed

    python3 -IB -O -c "import runpy,json; print(json.dumps(runpy.run_path('s605.py')['compute'](),allow_nan=False))"

Numerical checks are examples, not automated proofs of the estimates. Prior chapters and inherited campaigns have their own coverage limits.
