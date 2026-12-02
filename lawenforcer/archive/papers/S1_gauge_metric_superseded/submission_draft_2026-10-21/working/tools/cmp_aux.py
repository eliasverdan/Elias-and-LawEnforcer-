"""Compare the printed numbers of all labels in two .aux files."""
import re
import sys


def labels(p):
    out = {}
    for line in open(p, encoding="utf-8"):
        m = re.match(r"\\newlabel\{([^}]*)\}\{\{([^}]*)\}", line)
        if m:
            out[m.group(1)] = m.group(2)
    return out


a, b = labels(sys.argv[1]), labels(sys.argv[2])
print("labels before/after:", len(a), len(b))
changed = [(k, a[k], b.get(k)) for k in a if a[k] != b.get(k)]
print("labels whose printed number changed:", changed or "none")
keys = ["prop:complex", "rem:euclid", "thm:schur", "cor:window", "rem:window", "sec:scope", "prop:variables", "rem:so4"]
print("pin-cited:", ", ".join(f"{k} {b[k]}" for k in keys))
