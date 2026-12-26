"""Reads the flow rates of Sazhin's DSMC from the drawing commands of the figures and writes sazhin.json. Needs pypdf and the two open PDFs of the journal:
https://www.jetp.ras.ru/cgi-bin/dn/r_134_0196.pdf (slit, Fig. 4) and https://www.jetp.ras.ru/cgi-bin/dn/r_136_811.pdf (channels, Fig. 2a).
Arguments: slit pdf, channel pdf. Ticks give the axes by a straight-line fit; its rms is printed. Marker positions are the middle of the drawn shape."""
import json, sys
from pathlib import Path
import numpy as np
from pypdf import PdfReader
from pypdf.generic import ContentStream


def shapes(pdf, page):
    """Subpaths of a page: operator, points in absolute coordinates."""
    r = PdfReader(pdf); mul = lambda a, b: (a[0]*b[0]+a[1]*b[2], a[0]*b[1]+a[1]*b[3], a[2]*b[0]+a[3]*b[2], a[2]*b[1]+a[3]*b[3], a[4]*b[0]+a[5]*b[2]+b[4], a[4]*b[1]+a[5]*b[3]+b[5])
    out, stack, m, sub = [], [], (1, 0, 0, 1, 0, 0), []
    pt = lambda x, y: (m[0] * float(x) + m[2] * float(y) + m[4], m[1] * float(x) + m[3] * float(y) + m[5])
    for a, o in ContentStream(r.pages[page].get_contents(), r).operations:
        o = o.decode()
        if o == "q": stack.append(m)
        elif o == "Q": m = stack.pop()
        elif o == "cm": m = mul(tuple(map(float, a)), m)
        elif o == "m": sub.append([pt(*a)])
        elif o == "l": sub[-1].append(pt(*a))
        elif o == "c": sub[-1].append(pt(*a[4:]))
        elif o in ("S", "f", "f*", "B", "n"):
            out += [(o, np.array(s)) for s in sub if o != "n"]; sub = []
    return out


box = lambda p: (*p.min(0), *p.max(0))
mid = lambda p: (p.min(0) + p.max(0)) / 2


def axis(pos, val):
    c = np.polyfit(pos, val, 1); print("   axis fit rms %.4f over %d ticks" % (np.std(np.polyval(c, pos) - val), len(pos))); return lambda x: np.polyval(c, x)


def slit(pdf):
    s = [(o, p) for o, p in shapes(pdf, 6) if box(p)[0] > 325 and box(p)[2] < 530 and box(p)[1] > 380 and box(p)[3] < 520]
    ys = sorted({round(p[0, 1], 2) for o, p in s if o == "S" and len(p) == 2 and p[0, 1] == p[1, 1] and np.ptp(p[:, 0]) > 100})
    ys = [y for y in ys]                                   # lines at 1.00, 1.05 ... 1.55
    fy = axis(ys, 1 + .05 * np.arange(len(ys)))
    fx = axis([385.28, 423.50, 461.84, 500.18], [-1, 0, 1, 2])     # lines at 0.1, 1, 10, 100 (labels below them)
    return [(10**fx(mid(p)[0]), fy(mid(p)[1])) for o, p in s if o == "f*" and len(p) > 20], [(10**fx(mid(p)[0]), fy(mid(p)[1])) for o, p in s if o == "S" and len(p) > 20]


def channels(pdf):
    s = [(o, p) for o, p in shapes(pdf, 2) if box(p)[0] > 100 and box(p)[2] < 290 and box(p)[1] > 490 and box(p)[3] < 765]
    ys = sorted({round(p[0, 1], 2) for o, p in s if o == "S" and len(p) == 2 and p[0, 1] == p[1, 1] and 106 < p[0, 0] < 106.5 and np.ptp(p[:, 0]) < 3})
    fy = axis(ys, .2 + .1 * np.arange(len(ys)))
    fx = axis([106.30, 139.90, 173.44, 206.98, 240.58, 274.12], [-2, -1, 0, 1, 2, 3])
    pts = [(len(p), p) for o, p in s if o == "f*" and np.ptp(p[:, 0]) < 7 and not (155 < mid(p)[0] < 170 and mid(p)[1] > 685)]       # without the legend
    return fx, fy, pts


def domain(pdf):
    """Fig. 3b of the slit paper: W at delta 1 against the size of the computed domain L / h."""
    s = [(o, p) for o, p in shapes(pdf, 6) if box(p)[0] > 340 and box(p)[2] < 535 and box(p)[1] > 620 and box(p)[3] < 765]
    fy = axis([636.10, 664.66, 693.16, 721.66], [1.11, 1.12, 1.13, 1.14]); fx = axis([380.38, 415.06, 449.68, 484.48, 519.16], [10, 20, 30, 40, 50])
    return [(round(float(fx(mid(p)[0])), 1), round(float(fy(mid(p)[1])), 4)) for o, p in s if o == "f*" and len(p) > 20]


if __name__ == "__main__":
    pairs = lambda a: [[float("%.3g" % x), round(float(y), 4)] for x, y in sorted(a)]
    full, wadsworth = slit(sys.argv[1]); fx, fy, pts = channels(sys.argv[2])
    # which marker belongs to which length: triangles down 0.5, squares 1, triangles up 5, diamonds 10 and, with a black edge, the slit
    out = {"slit": pairs(full), "slit, Wadsworth & Erwin, pressure ratio 50": pairs(wadsworth), "slit, delta 1, against domain size L/h": domain(sys.argv[1]),
           "slit, again in the channel paper": pairs([(10**fx(mid(p)[0]), fy(mid(p)[1])) for n, p in pts if n > 20])}
    x = lambda p: 10**fx(mid(p)[0])
    up = lambda p: np.sum(p[:, 1] < mid(p)[1]) == 2               # two corners below
    middle = lambda p: fy((mid(p)[1] + p.mean(0)[1]) / 2)          # triangles: halfway between the middle of the box and the centre of mass, 0.0025 apart
    out["l/h 0.5"] = pairs([(x(p), middle(p)) for n, p in pts if n == 3 and not up(p)]); out["l/h 5"] = pairs([(x(p), middle(p)) for n, p in pts if n == 3 and up(p)])
    out["l/h 1"] = pairs([(x(p), fy(mid(p)[1])) for n, p in pts if n == 4])
    small = [(x(p), fy(mid(p)[1])) for n, p in pts if n == 5 and x(p) > .015]; out["l/h 10"] = pairs([q for q in small if q[1] < 1.03 and not (q[0] < .3 and q[1] > .9)])
    for k, v in out.items(): print(k, len(v), v)
    text = "{\n" + ",\n".join(' %s: %s' % (json.dumps(k), json.dumps(v)) for k, v in out.items()) + "\n}\n"
    (Path(__file__).parent / "sazhin.json").write_text(text)
