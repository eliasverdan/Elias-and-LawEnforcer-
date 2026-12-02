import re, sys
PAT = re.compile(r"^\\newlabel\{([^}]*)\}\{\{([^}]*)\}\{([^}]*)\}")
def load(p):
    d = {}
    for l in open(p, encoding="utf-8", errors="replace"):
        m = PAT.match(l)
        if m:
            d[m.group(1)] = (m.group(2), m.group(3))
    return d
a = load(sys.argv[1]); b = load(sys.argv[2])
print("labels", len(a), len(b))
for k in sorted(set(a) | set(b)):
    if k not in a: print("NEW", k, b[k]); continue
    if k not in b: print("GONE", k, a[k]); continue
    if a[k][0] != b[k][0]: print("RENUM", k, a[k][0], "->", b[k][0])
