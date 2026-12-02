"""Put the referee's 1,902-character abstract (REFEREE_2026-10-21.txt, finding S2) into ARXIV_ABSTRACT.txt and into
the abstract environment of the draft .tex.

Usage: python apply_referee_abstract.py REFEREE.txt ARXIV_ABSTRACT.txt DRAFT.tex"""
import re
import sys
import textwrap
from pathlib import Path

ref, meta, tex = (Path(a) for a in sys.argv[1:4])

# 1. the referee's text: the indented block after "One version that fits", up to "Make the same edits"
lines = ref.read_text(encoding="utf-8").split("\n")
start = next(i for i, l in enumerate(lines) if l.strip().startswith("The natural metrics on metric perturbations"))
block = []
for l in lines[start:]:
    if l.strip().startswith("Make the same edits"):
        break
    block.append(l.strip())
abstract = " ".join(block).strip()
assert len(abstract) == 1902, len(abstract)

# 2. the arXiv metadata file
m = meta.read_bytes().decode("utf-8")
head, old = m.split("limit is 1,920):\n", 1)
assert head.count("(1,894 characters;") == 1
head = head.replace("(1,894 characters;", f"({len(abstract):,} characters;")
meta.write_bytes((head + "limit is 1,920):\n" + abstract + "\n").encode("utf-8"))

# 3. the LaTeX version
principle = "the pure-gauge perturbations of every light-like wave have zero length."
assert abstract.count(principle) == 1
latex = abstract.replace(principle, "\\emph{" + principle + "}")
latex = re.sub(r"\$([^$]*)\$", r"\\(\1\\)", latex)
for a, b in [("Einstein-Hilbert", "Einstein--Hilbert"), ("Fierz-Pauli", "Fierz--Pauli"),
             ("Liu-Marolf-Santos", "Liu--Marolf--Santos")]:
    assert latex.count(a) == 1, a
    latex = latex.replace(a, b)
assert "$" not in latex
wrapped = textwrap.fill(latex, width=118, break_long_words=False, break_on_hyphens=False)
new_env = "\\begin{abstract}\n\\noindent\n" + wrapped + "\n\\end{abstract}"

src = tex.read_bytes().decode("utf-8")
a = src.index("\\begin{abstract}")
b = src.index("\\end{abstract}") + len("\\end{abstract}")
src = src[:a] + new_env + src[b:]
tex.write_bytes(src.encode("utf-8"))
print("abstract:", len(abstract), "characters;", len(wrapped.split("\n")), "lines in the .tex")
