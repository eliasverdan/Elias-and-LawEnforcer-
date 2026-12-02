"""Move \\providecommand lines from the body of crux.tex into the preamble as \\newcommand.

A comment line directly above a moved block that mentions "macro" is dropped too. Macros already defined in the
preamble are dropped from the body without being added twice.
Usage: python hoist_macros.py crux.tex
"""
import re
import sys

p = sys.argv[1]
s = open(p, encoding="utf-8", newline="").read()
head, sep, body = s.partition("\\begin{document}")
lines = body.split("\n")
keep, moved = [], []
for i, l in enumerate(lines):
    if l.startswith("\\providecommand"):
        moved.append(l)
        if keep and keep[-1].startswith("%") and "macro" in keep[-1].lower():
            keep.pop()
        continue
    keep.append(l)
added = []
for m in moved:
    name = re.match(r"\\providecommand\{(\\[A-Za-z]+)\}", m).group(1)
    if re.search(r"\\(new|provide|renew)command\{\\%s\}" % re.escape(name[1:]), head):
        continue
    added.append(m.replace("\\providecommand", "\\newcommand", 1))
anchor = "\\newcommand{\\PS}{\\mathrm{PS}}\n"
assert head.count(anchor) == 1
head = head.replace(anchor, anchor + "".join(a + "\n" for a in added))
open(p, "w", encoding="utf-8", newline="").write(head + sep + "\n".join(keep))
print("moved:", [re.match(r"\\providecommand\{(\\[A-Za-z]+)\}", m).group(1) for m in moved], "added:", len(added))
