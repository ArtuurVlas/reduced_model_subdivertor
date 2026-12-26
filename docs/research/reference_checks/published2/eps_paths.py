"""Drawn paths and text of an EPS figure written by MATLAB (procset of Apache XML Graphics), as json in the form of pdf_paths.py. Only the drawing commands those files use are understood; nothing of the file is executed.
Arguments: file.eps out.json"""
import json
import re
import sys

text = open(sys.argv[1], errors="replace").read()
text = text[text.index("%%EndPageSetup") + 14:]


def mul(a, b):
    return (a[0] * b[0] + a[1] * b[2], a[0] * b[1] + a[1] * b[3], a[2] * b[0] + a[3] * b[2], a[2] * b[1] + a[3] * b[3], a[4] * b[0] + a[5] * b[2] + b[4], a[4] * b[1] + a[5] * b[3] + b[5])


out, words = [], []
ctm, col, lw, dash, save, stack, sub = (1, 0, 0, 1, 0, 0), (0,), 1.0, 0, [], [], []
at = lambda x, y: (round(ctm[0] * x + ctm[2] * y + ctm[4], 4), round(ctm[1] * x + ctm[3] * y + ctm[5], 4))
nums = lambda n: [float(v) for v in stack[-n:]]
for tok in re.findall(r"\((?:\\.|[^()\\])*\)|\[[^\]]*\]|[^\s\[\]()]+", text):
    try:
        stack.append(float(tok))
        continue
    except ValueError:
        pass
    try:
        if tok[0] in "([/":
            stack.append(tok)
            continue
        if tok in ("GS", "gsave"): save.append((ctm, col, lw, dash))
        elif tok in ("GR", "grestore") and save: ctm, col, lw, dash = save.pop()
        elif tok in ("CT", "concat"): ctm = mul(tuple(float(v) for v in stack[-1][1:-1].split()), ctm)
        elif tok == "scale": ctm = mul((*nums(2)[:1], 0, 0, nums(1)[0], 0, 0), ctm)
        elif tok == "translate": ctm = mul((1, 0, 0, 1, *nums(2)), ctm)
        elif tok == "N": sub = []
        elif tok in ("M", "moveto"): sub.append([at(*nums(2))])
        elif tok in ("L", "lineto"): sub[-1].append(at(*nums(2)))
        elif tok == "C": sub[-1].append(at(*nums(2)))
        elif tok == "cp" and sub: sub[-1].append(sub[-1][0])
        elif tok == "re":
            x, y, w, h = nums(4)
            sub.append([at(x, y), at(x + w, y), at(x + w, y + h), at(x, y + h), at(x, y)])
        elif tok in ("S", "f"):
            out.append([tok, round(lw * abs(ctm[0]), 3), col, sub, dash])
            sub = []
        elif tok == "LW": lw = nums(1)[0]
        elif tok == "GC": col = tuple(nums(1))
        elif tok == "RC": col = tuple(nums(3))
        elif tok == "setdash": dash = [float(v) for v in stack[-2][1:-1].split()] or 0
        elif tok == "t": words.append([stack[-1][1:-1], round(at(0, 0)[0], 2), round(at(0, 0)[1], 2)])
    except (IndexError, ValueError, TypeError):
        pass
    if tok not in ("dup",):
        stack = []
json.dump({"paths": out, "text": words}, open(sys.argv[2], "w"))
print(sys.argv[2], len(out), len(words))
