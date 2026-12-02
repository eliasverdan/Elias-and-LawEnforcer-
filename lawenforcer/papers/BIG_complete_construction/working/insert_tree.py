"""Insert the tree section into a copy of big.tex (or big.tex itself with --apply).

Usage: python working/insert_tree.py            -> writes working/test_tree/{big.tex,draft_tree.tex}
       python working/insert_tree.py --apply    -> edits big.tex in place (inlines the section)
Run from big_paper/.
"""
import os, shutil, sys

draft = "working/draft_tree.tex"
s = open(draft, encoding="utf-8").read()
fixes = [(r"Prop.~\ref{prop:parity}, \S\ref{type:time}", r"Props~\ref{prop:parity}, \ref{type:time}"),
         (r"Rems~\ref{num:rem:testY}, Prop.", r"Rem.~\ref{num:rem:testY}, Prop.")]
for a, b in fixes:
    if a in s:
        s = s.replace(a, b)
open(draft, "w", encoding="utf-8").write(s)

big = open("big.tex", encoding="utf-8", newline="").read()
a1 = "\\usepackage{xcolor}\n"
a2 = "%======================================================================\n\\part{What the space of metrics selects}"
assert big.count(a1) == 1 and big.count(a2) == 1
pre = "\\usepackage{tikz}\n\\usetikzlibrary{positioning,arrows.meta,matrix}\n"
body = s.split("\n", 5)[5] if "--apply" in sys.argv else None  # drop the 5 header comment lines when inlining

if "--apply" in sys.argv:
    big = big.replace(a1, a1 + pre).replace(a2, body.rstrip() + "\n\n" + a2)
    open("big.tex", "w", encoding="utf-8", newline="").write(big)
    print("applied to big.tex")
else:
    big = big.replace(a1, a1 + pre).replace(a2, "\\input{draft_tree}\n\n" + a2)
    os.makedirs("working/test_tree", exist_ok=True)
    open("working/test_tree/big.tex", "w", encoding="utf-8", newline="").write(big)
    shutil.copy(draft, "working/test_tree/draft_tree.tex")
    print("wrote working/test_tree/")
