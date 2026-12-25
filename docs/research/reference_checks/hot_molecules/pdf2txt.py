import sys
from pypdf import PdfReader
for f in sys.argv[1:]:
    try:
        r = PdfReader(f); t = "\n".join("=== p%d\n%s" % (i + 1, p.extract_text() or "") for i, p in enumerate(r.pages))
        open(f[:-4] + ".txt", "w").write(t); print(f, len(r.pages), len(t))
    except Exception as e: print(f, repr(e))
