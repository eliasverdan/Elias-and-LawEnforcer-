"""Rebuild the bibliography of short.tex in first-citation order.

Bibitems are copied verbatim from big_paper/big.tex, except the placeholder
for BIG itself (key 'Big'), which is kept from short.tex. Reports keys that
are cited but missing, and the abstract length in characters.

Usage: python tools/assemble_bib.py short.tex ../big_paper/big.tex
"""
import re
import sys

short_path, big_path = sys.argv[1], sys.argv[2]
short = open(short_path, encoding="utf-8").read()
big = open(big_path, encoding="utf-8").read()


def bibitems(tex):
    body = tex.split(r"\begin{thebibliography}")[1].split(r"\end{thebibliography}")[0]
    items = {}
    for m in re.finditer(r"\\bibitem\{([^}]*)\}(.*?)(?=\\bibitem\{|%BIBEND|\Z)", body, re.S):
        items[m.group(1)] = (r"\bibitem{" + m.group(1) + "}" + m.group(2)).strip()
    return items


big_items = bibitems(big)
short_items = bibitems(short)

text = short.split(r"\begin{thebibliography}")[0]
order = []
for m in re.finditer(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", text):
    for key in m.group(1).split(","):
        key = key.strip()
        if key and key not in order:
            order.append(key)

out, missing = [], []
for key in order:
    if key == "Big":
        out.append(short_items["Big"])
    elif key in big_items:
        out.append(big_items[key])
    else:
        missing.append(key)

new_bib = "%BIBSTART\n" + "\n".join(out) + "\n%BIBEND"
short = re.sub(r"%BIBSTART.*?%BIBEND", lambda _: new_bib, short, flags=re.S)
open(short_path, "w", encoding="utf-8", newline="\n").write(short)

abstract = short.split(r"\begin{abstract}")[1].split(r"\end{abstract}")[0]
plain = " ".join(abstract.split())
print("cited keys:", len(order))
print("missing from big.tex:", missing)
print("abstract characters (LaTeX source, whitespace collapsed):", len(plain))
