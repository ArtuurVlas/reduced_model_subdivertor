"""eirene.input.json with strata 1-7 switched off (no particles); only the values change, not the layout."""
import json, re, sys
src, dst = sys.argv[1:]
text = open(src).read(); old = json.loads(text)
text, n1 = re.subn(r'("NPTC"\s*:\s*)\d+', r'\g<1>0', text)                       # targets, strata 1-5
start = text.index('"STRATA"'); out = []; pos = start; n2 = 0
for m in re.finditer(r'("ISTRA"\s*:\s*)(\d+)(.*?"NPTS"\s*:\s*)(\d+)', text[start:], re.S):
    if int(m.group(2)) in (6, 7):
        out.append(text[pos:start + m.start(4)] + "0"); pos = start + m.end(4); n2 += 1
text = text[:start] + "".join(out) + text[pos:]
new = json.loads(text)
assert (n1, n2) == (5, 2), (n1, n2)
assert [t["NPTC"] for t in new["INTERFACING"]["TARGETS"]] == [0] * 5
assert {s["ISTRA"]: s["NPTS"] for s in new["SOURCES"]["STRATA"]} == {6: 0, 7: 0, 8: 1000000, 9: 1000000}
open(dst, "w").write(text)
