"""Append checked \\bibitem lines to the master file, skipping keys it already has.

Usage: python add_bibitems.py refs_verified.tex new_items.tex [overrides.tex]
Lines of overrides.tex replace the entry with the same key (in the master file or the new items).
"""
import re
import sys

master_path, new_path = sys.argv[1], sys.argv[2]
over_path = sys.argv[3] if len(sys.argv) > 3 else None


def read(path):
    out = {}
    order = []
    for line in open(path, encoding="utf-8"):
        m = re.match(r"\\bibitem\{([^}]*)\}", line)
        if m:
            if m.group(1) not in out:
                order.append(m.group(1))
            out[m.group(1)] = line.rstrip("\n")
    return out, order


master, morder = read(master_path)
new, norder = read(new_path)
over = read(over_path)[0] if over_path else {}
added = [k for k in norder if k not in master]
for k in added:
    master[k] = new[k]
    morder.append(k)
replaced = [k for k in over if k in master]
for k in over:
    if k not in master:
        morder.append(k)
    master[k] = over[k]
with open(master_path, "w", encoding="utf-8") as f:
    f.write("\n".join(master[k] for k in morder) + "\n")
print("added:", ", ".join(added) if added else "none")
print("overridden:", ", ".join(replaced) if replaced else "none")
print("master entries:", len(morder))
