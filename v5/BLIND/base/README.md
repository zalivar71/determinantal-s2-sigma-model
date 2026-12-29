# Single-map calculations · local draft

This is a small standalone mathematical extract. Its scope is the identities and estimates in CORE.md and the three examples in NUMERICS.md. It contains no claim of a complete theory. The mathematical answers are intentionally visible.

Read CORE.md from A through C for the common input. D, E, F and G have their own hypotheses. J is a worked exercise in construction, linking and scaling. H and I are conditional arguments with additional measurement or scale assumptions. In NUMERICS.md the second calculation explicitly takes an envelope law and a window formula as inputs.

Python 3.10+ and its standard library suffice. From this directory run

    python3 -IBS derive.py
    python3 -IBS -O test_algebra.py
    python3 -IBS -O test.py

To try an independent implementation, start with the texts alone. The values in values.json are for comparison after the run. The generator runs even if all files except derive.py are removed. Numerical tolerances in test.py check reproduction of the displayed precision. Limits on analytic claims are stated in the texts. A finite set of algebraic substitutions cannot establish a theorem.
