"""Rebuild the thebibliography of crux.tex from the keys the text cites.

- Entries come from crux.tex's current thebibliography and from the verified file(s) given
  (\\bibitem lines, one per line). A key in a later file replaces the same key in an earlier one.
- The new list holds exactly the cited keys, in order of first citation.
- Stops with an error if a cited key has no entry. Reports entries that are no longer cited.

Usage: python assemble_bib.py crux.tex verified1.tex [verified2.tex ...]
"""
import re
import sys

path = sys.argv[1]
src = open(path, encoding="utf-8", newline="").read()
begin = re.search(r"\\begin\{thebibliography\}\{\d+\}[^\n]*\n", src)
end = src.index(r"\end{thebibliography}")
body = src[begin.end():end]

entries = {}
for m in re.finditer(r"^\\bibitem\{([^}]*)\}.*$", body, re.M):
    entries[m.group(1)] = m.group(0)
for f in sys.argv[2:]:
    for line in open(f, encoding="utf-8"):
        m = re.match(r"\\bibitem\{([^}]*)\}", line)
        if m:
            entries[m.group(1)] = line.rstrip("\n")

text = src[:begin.start()]
order = []
for m in re.finditer(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", text):
    for k in (x.strip() for x in m.group(1).split(",")):
        if k not in order:
            order.append(k)

missing = [k for k in order if k not in entries]
if missing:
    sys.exit("cited keys without an entry: " + ", ".join(missing))

new_body = "\n".join(entries[k] for k in order) + "\n"
src = src[:begin.end()] + new_body + src[end:]
open(path, "w", encoding="utf-8", newline="").write(src)
unused = sorted(set(entries) - set(order))
print("entries written:", len(order))
print("not cited (dropped):", ", ".join(unused) if unused else "none")
