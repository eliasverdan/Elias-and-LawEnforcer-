"""Merge a drafted section file into crux.tex in place of its Plan block(s).

The draft holds one or more consecutive \\section blocks, then a line "%% END OF TEXT" and notes.
The region replaced in crux.tex runs from the \\section line of the draft's first section to the
start of whatever follows the draft's last section (the next \\section, \\section*, \\part or
\\appendix line). Both section lines must exist in crux.tex exactly as in the draft.
The "% \\bibitem{...}" lines in the draft's notes are written to <draft>.bibitems.tex for checking.

Usage: python merge_section.py crux.tex draft.tex
"""
import re
import sys

crux_path, draft_path = sys.argv[1], sys.argv[2]
crux = open(crux_path, encoding="utf-8", newline="").read()
draft = open(draft_path, encoding="utf-8").read()
text, _, notes = draft.partition("%% END OF TEXT")
text = text.rstrip() + "\n\n"

secs = re.findall(r"^\\section\{.*\}\\label\{[^}]*\}\s*$", text, re.M)
assert secs, "no \\section line in the draft"
first, last = secs[0].strip(), secs[-1].strip()
i = crux.find(first)
assert i >= 0 and crux.count(first) == 1, "first section line not found once: " + first
j0 = crux.find(last)
assert j0 >= i, "last section line not found: " + last
m = re.compile(r"^(\\section\*?\{|\\part\{|\\appendix|\\begin\{thebibliography\})", re.M).search(crux, j0 + len(last))
assert m, "no following section"
old = crux[i:m.start()]
assert "\\begin{plan}" in old, "the region holds no Plan block; already merged?"
crux = crux[:i] + text + crux[m.start():]
open(crux_path, "w", encoding="utf-8", newline="").write(crux)

bibs = [l[2:].rstrip() for l in notes.splitlines() if l.startswith("% \\bibitem{")]
with open(draft_path + ".bibitems.tex", "w", encoding="utf-8") as f:
    f.write("\n".join(bibs) + ("\n" if bibs else ""))
print("merged %d section(s): %s ... %s" % (len(secs), first[:60], last[:60]))
print("replaced %d characters with %d" % (len(old), len(text)))
print("bibitems in notes:", len(bibs))
