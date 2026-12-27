"""Heat flux of nitrogen between plates (0.8 and 1.2 T0, vibration included) from the vector figures 1DFourierFlow_Qt.pdf and 1DFourierFlow_Qrv.pdf of arXiv 2208.13335 (DSMC: blue circles, drawn as filled rings).
First: published2/pdf_paths.py on both files. Then: read_rotation_plates.py Qt.json Qrv.json out.json. Values in n0 k T0 v_m, mean over the gap, and near the walls."""
import json, sys
import numpy as np
from pathlib import Path
res = {"0.1": {}, "1.0": {}}
for f, nm, (top, bottom) in ((sys.argv[1], "Q_t", (0., -.2)), (sys.argv[2], "Q_r,v", (-.01, -.09))):
    d = json.load(open(f))["paths"]; x0, x1, y0, y1 = 90.1, 577.2, 69.6, 513.2          # frame of the plot, drawn as a rectangle in both files; bottom of the second axis: from its ticks at -0.01, -0.04, -0.07
    ring = np.array([[(np.array(s).max(0) + np.array(s).min(0)) / 2] for p in d if p[0] == 'f' and p[2][2] == 1 and p[2][0] < .5 for s in p[3] if np.ptp(np.array(s)[:, 0]) < 12]).reshape(-1, 2)
    x, v = (ring[:, 0] - x0) / (x1 - x0), bottom + (ring[:, 1] - y0) / (y1 - y0) * (top - bottom)
    for Kn, k in (("0.1", v > (top + bottom) / 2), ("1.0", v < (top + bottom) / 2)):
        res[Kn][nm] = dict(mean=round(-v[k].mean(), 5), walls=round(-v[k & ((x < .04) | (x > .96))].mean(), 5), highest_at_walls=round(-v[k & ((x < .04) | (x > .96))].min(), 5), lowest_at_walls=round(-v[k & ((x < .04) | (x > .96))].max(), 5), points=int(k.sum()))
print(res); json.dump(res, open(sys.argv[3], "w"), indent=1)
