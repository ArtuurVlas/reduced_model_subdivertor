"""Physics file without the D + D2 and D2 + D elastic (BGK) collisions; only those blocks and the two counters change."""
import json, re, sys
src, dst = sys.argv[1:]
text = open(src).read(); old = json.loads(text)
def drop(text, key, bulk, counter):
    blocks = [m for m in re.finditer(r'\{[^{}]*\}', text) if re.search(r'"%s"\s*:\s*%d\b' % (key, bulk), m.group())]
    assert len(blocks) == 1, (key, bulk, len(blocks))
    a, b = blocks[0].span()
    tail = re.match(r'\s*,', text[b:])
    if tail: b += tail.end()
    else: a = text[:a].rstrip().rstrip(',').__len__()
    count = [m for m in re.finditer(r'("%s"\s*:\s*)(\d+)' % counter, text[:a])][-1]
    lead = len(text[:a]) - len(text[:a].rstrip(' \t'))
    out = text[:count.start(2)] + str(int(count.group(2)) - 1) + text[count.end(2):a - lead].rstrip('\n') + text[b:]
    return out
text = drop(text, "IBULKM", 414, "NRCM")
text = drop(text, "IBULKA", 314, "NRCA")
new = json.loads(text)
def lists(o, out):
    if isinstance(o, dict):
        for c, k in (("NRCA", "IBULKA"), ("NRCM", "IBULKM")):
            if c in o and isinstance(o.get("REACTIONS"), list) and o["REACTIONS"] and k in o["REACTIONS"][0]:
                out.append((c, o[c], len(o["REACTIONS"]), [r[k] for r in o["REACTIONS"]]))
        for v in o.values(): lists(v, out)
    elif isinstance(o, list):
        for v in o: lists(v, out)
    return out
print("before", lists(old, [])); print("after ", lists(new, []))
assert all(n == m for _, n, m, _ in lists(new, []))
open(dst, "w").write(text)
