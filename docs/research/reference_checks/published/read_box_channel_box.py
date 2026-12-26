"""Centre-line profiles of the box - channel - box case at 600 / 300 K of Jaiswal, Pikus, Strongrich, Sebastiao, Hu & Alexeenko, arXiv 1905.01385, Fig. "short microchannel", read from the
drawing commands of the two PDF figures in the arXiv source. Writes box_channel_box.json. Lines (200 points): full Boltzmann equation, DGFS; circles and triangles (25 each): DSMC (SPARTA). Pxy is left out: zero on the centre line by symmetry.
Arguments: folder with nden_T_hor_centerline_v32.pdf and Speed_Pxy_hor_centerline_v32.pdf. Needs pypdf."""
import json, sys
from pathlib import Path
from pypdf import PdfReader
from pypdf.generic import ContentStream

X = lambda y: (y - 156.25) / 54.0                                  # ticks 0, 2, 4, 6, 8 micrometre at 156.25 + 54 x
VALUE = lambda x, lo, hi: lo + (530.65 - x) / 443.525 * (hi - lo)       # frame from 530.65 to 87.125
out = {}
for name, axes in (("nden_T", {"n": (3e24, 7e24), "T": (300, 600)}), ("Speed_Pxy", {"speed": (0, 11), "Pxy": (-30, 30)})):
    r = PdfReader(Path(sys.argv[1]) / (name + "_hor_centerline_v32.pdf")); m, stack, sub, lines, marks = (1, 0, 0, 1, 0, 0), [], [], [], []
    pt = lambda a: (m[0] * float(a[0]) + m[2] * float(a[1]) + m[4], m[1] * float(a[0]) + m[3] * float(a[1]) + m[5])
    for a, o in ContentStream(r.pages[0]["/Resources"]["/XObject"]["/Im1"].get_object(), r).operations:
        o = o.decode()
        if o == "q": stack.append(m)
        elif o == "Q": m = stack.pop()
        elif o == "cm":
            b = tuple(map(float, a)); m = (b[0]*m[0]+b[1]*m[2], b[0]*m[1]+b[1]*m[3], b[2]*m[0]+b[3]*m[2], b[2]*m[1]+b[3]*m[3], b[4]*m[0]+b[5]*m[2]+m[4], b[4]*m[1]+b[5]*m[3]+m[5])
        elif o == "m": sub.append([pt(a)])
        elif o == "l": sub[-1].append(pt(a))
        elif o in ("S", "f", "n"):
            for q in sub:
                if o == "S" and len(q) == 200: lines.append(q)
                if o == "f" and len(q) in (14, 5) and max(v[0] for v in q) - min(v[0] for v in q) < 12:          # circle or triangle; text and frames are larger
                    c = [(min(v) + max(v)) / 2 for v in zip(*q)]
                    if not (abs(c[0] - 126.1) < 1 and abs(c[1] - 408) < 8): marks.append((len(q), *c))          # not the one in the legend
            sub = []
    assert len(lines) == 2, len(lines)
    for (key, (lo, hi)), q, corners in zip(axes.items(), lines, (14, 5)):
        if key == "Pxy": continue
        out[key + ", Boltzmann"] = [[round(X(y), 4), float("%.5g" % VALUE(x, lo, hi))] for x, y in q[::2] + q[-1:]]
        near = sorted((c[1:] for c in marks if c[0] == corners and 156 < c[2] < 643 and 87 < c[1] < 531), key=lambda c: c[1])
        out[key + ", DSMC"] = [[round(X(y), 3), float("%.4g" % VALUE(x, lo, hi))] for x, y in near]
        print(key, len(near), out[key + ", Boltzmann"][::20], out[key + ", DSMC"][::6])
(Path(__file__).parent / "box_channel_box.json").write_text("{\n" + ",\n".join(' %s: %s' % (json.dumps(k), json.dumps(v)) for k, v in out.items()) + "\n}\n")
