import struct, sys
for p in sys.argv[1:]:
    b = open(p, "rb").read(); i = 0; recs = []
    while i < len(b):
        n, = struct.unpack_from("<i", b, i); d = b[i+4:i+4+abs(n)]; recs.append((n, d)); i += abs(n) + 8
    print(p, "bytes", len(b), "records", [n for n, _ in recs])
    bg = struct.unpack("<%dd" % (len(recs[0][1])//8), recs[0][1]); print("  background min/max", min(bg), max(bg))
    for n, d in recs[1:3]:
        if n < 200: print("  ints", struct.unpack("<%di" % (n//4), d))
