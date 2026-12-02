"""Reorder the thebibliography entries of a .tex file into order of first citation in the text.

Usage: python reorder_bib.py FILE.tex [--check]
With --check, only report whether the order already matches (exit 1 if not)."""
import re
import sys
from pathlib import Path

path = Path(sys.argv[1])
check_only = "--check" in sys.argv[2:]
src = path.read_bytes().decode("utf-8")

begin = src.index("\\begin{thebibliography}")
end = src.index("\\end{thebibliography}")
head_end = src.index("\n", begin) + 1          # keep the \begin{thebibliography}{99}\small line as is
body = src[:begin]
block = src[head_end:end]

# citations in the text, ignoring LaTeX comments
text = "\n".join(line.split("%")[0] if not line.lstrip().startswith("%") else "" for line in body.split("\n"))
order = []
for m in re.finditer(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", text):
    for key in m.group(1).split(","):
        key = key.strip()
        if key and key not in order:
            order.append(key)

parts = re.split(r"(?=\\bibitem\{)", block)
pre = parts[0]
entries = {}
for p in parts[1:]:
    key = re.match(r"\\bibitem\{([^}]*)\}", p).group(1)
    assert key not in entries, f"duplicate bibitem {key}"
    entries[key] = p if p.endswith("\n") else p + "\n"

missing = [k for k in order if k not in entries]
uncited = [k for k in entries if k not in order]
print(f"{len(order)} cited keys, {len(entries)} bibitems")
if missing or uncited:
    print("cited but missing:", missing)
    print("in bibliography but not cited:", uncited)
    sys.exit(2)

current = list(entries)
if current == order:
    print("bibliography already in first-citation order")
    sys.exit(0)
if check_only:
    print("NOT in first-citation order")
    sys.exit(1)

new_block = pre + "".join(entries[k] for k in order)
out = src[:head_end] + new_block + src[end:]
path.write_bytes(out.encode("utf-8"))
for i, k in enumerate(order, 1):
    print(f"[{i}] {k}")
