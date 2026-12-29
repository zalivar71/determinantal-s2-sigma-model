# A line and a local integral can give opposite rankings

[Recorded measurements](windows.json) · [Recalculate](windows.py) · [Compare the separate preparation](ring.md)

A map initially has maximum third component 0.32 and no polar contours. Two choices of rotation change the initial velocity and conserved integrals. After canonical perturbations, track local work with the same smooth weight from radius 7.2 to 8.8. The window either stays at the origin or moves along the prescribed path z = 0.56 t. This path does not estimate a contour velocity.

|Mesh|Rotation|Contours at 2.7|Contours at 8.1|Moving work at 8.1|Fixed work at 8.1|
|---|---:|---|---|---:|---:|
|48³|0|0|1|52.22%|31.52%|
|64³|0|0|1|52.07%|31.08%|
|48³|0.58|2|0|88.39%|85.32%|
|64³|0.58|2|0|88.35%|84.61%|

Each fraction uses its own initial work in the same window. For a positive count require agreement between the dual count and two tetrahedral decompositions, zero periodic winding, consistent orientation and length of at least eight mesh steps. At 2.7 the two lines reach the same pole with opposite orientation. At 2.25 on 64³ the methods disagree. The latter sample cannot be assigned a reliable count. Two lines alone establish neither opposite local Hopf indices nor two independent carriers.

At 8.1 the runs with higher fractions have no detected line. Stopping the window preserves that ordering. This is a counterexample to ranking contour persistence by local work alone. These starts also differ in total work, momentum and target moment. The comparison cannot isolate rotation as the sole cause. It gives no origin for the particular travelling ring in the separate free-flight experiment.

Run `python3 -IBS -O windows.py` from this directory. The supplied records permit reclassification of the measured contours. Re-extraction from the original three-dimensional maps is outside this replay.
