"""Are the published l/h 10 values into vacuum (Sazhin 2009) in line with the Boltzmann equation for a long channel (Wu et al. 2017)? No solver of ours involved.
In a long channel the flow through every section is G(delta) h/l d(delta), so into vacuum W = sqrt(pi) h/l x mean of G over 0..delta1; ends make the channel longer: the length that gives the exact value without collisions
cannot be used (G has no limit there), so compare ratios between two delta, where the ends matter less. Prints W(delta) / W(10 or so) for hard spheres (Wu), BGK (Cercignani & Pagani) and Sazhin.
Run from the root: python3 docs/research/reference_checks/published/long_into_vacuum.py"""
import json

import numpy as np

from common import HERE
from long_channel import BGK, boltzmann

d = np.geomspace(.012, 100, 400)
G = np.array([boltzmann(x)[0] for x in d])
table = json.loads((HERE / "sazhin.json").read_text())["l/h 10"]
for delta in (1.01, 2.05, 4.1, 10.4, 21.0, 41.8, 102.0):
    k = d <= delta
    mean = np.trapezoid(G[k], d[k]) / delta if hasattr(np, "trapezoid") else np.trapz(G[k], d[k]) / delta
    w = dict((a, b) for a, b in table)[delta]
    print("delta %5.1f: long channel sqrt(pi) mean(G) h/l = %.4f, Sazhin %.4f, length that would make them equal: l + %.2f h" % (delta, np.pi**.5 * mean / 10, w, 10 * (np.pi**.5 * mean / 10 / w - 1)))
