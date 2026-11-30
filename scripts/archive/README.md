# Archive

Earlier models that the particle form of QWT superseded. They are kept so the benchmark table's superseded and ruled-out rows can be reproduced; the paper does not rely on them.

| Script | What it tested | Why it was superseded |
| --- | --- | --- |
| `gap3_load.py`, `gap3_walk.py` | Load as an average over neighboring space cells; 1/r and the shell theorem emerge | Nodes are particles, not cells of space; in the particle form 1/r is set by P3 and P4 |
| `falloff.py` | How fast relation strength must fall with distance for the load to be 1/r | Same space-cell picture |
| `gap5_flat.py`, `gap5_grow.py`, `gap5_thin.py`, `gap5_bigbang.py` | Growing a 3D web from relations alone (relaxation, growth, thinning, an early-universe start) | Replaced by the qubit result: three dimensions follow from the coin (section 8 of the paper) |

`gap3_walk.py` reads `Lb_axis.npy`, so run it from this folder.
