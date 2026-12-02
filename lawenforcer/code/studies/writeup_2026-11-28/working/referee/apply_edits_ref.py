"""Referee's own applier for BIG_EDITS_PROPOSED_2026-11-28.md.
Parses each ### E.. section: first code block = anchor, second = replacement.
E6 is 'block, then the anchor unchanged'. Writes big_ref.tex in this folder; never touches big.tex.
Usage: py -I apply_edits_ref.py
"""
import re, sys, pathlib
HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[4]  # .../v94
BIG = ROOT / "papers/BIG_complete_construction/big.tex"
MD = HERE.parents[1] / "BIG_EDITS_PROPOSED_2026-11-28.md"

md = MD.read_text(encoding="utf-8")
src = BIG.read_bytes().decode("utf-8")
crlf = "\r\n" in src
text = src.replace("\r\n", "\n")

# split into edit sections at '### E' or 'E5a.'/'E5b.' sub-headings
parts = re.split(r"\n(?=### E\d|E5[ab]\. Anchor)", md)
edits = []
for p in parts:
    m = re.match(r"(?:### )?(E\d+[ab]?)", p)
    if not m:
        continue
    name = m.group(1)
    blocks = re.findall(r"```(?:latex)?\n(.*?)```", p, re.S)
    if name == "E5":  # header only; E5a/E5b are separate parts
        continue
    if len(blocks) < 2:
        print("SKIP", name, len(blocks)); continue
    anchor, repl = blocks[0].rstrip("\n"), blocks[1].rstrip("\n")
    mode = "after_block" if name == "E6" else "replace"
    edits.append((name, anchor, repl, mode))

ok = True
for name, anchor, repl, mode in edits:
    n = text.count(anchor)
    line = text[: text.find(anchor)].count("\n") + 1 if n else -1
    print(f"{name}: occurrences={n} line={line} mode={mode}")
    if n != 1:
        ok = False
if not ok:
    sys.exit("anchor problem")

# apply bottom-up by position
pos = sorted(((text.find(a), nm, a, r, md_) for nm, a, r, md_ in edits), reverse=True)
for p0, nm, a, r, md_ in pos:
    new = (r + "\n\n" + a) if md_ == "after_block" else r
    text = text[:p0] + new + text[p0 + len(a):]

out = HERE / "big_ref.tex"
out.write_bytes((text.replace("\n", "\r\n") if crlf else text).encode("utf-8"))
orig_lines = src.replace("\r\n", "\n").split("\n")
new_lines = text.split("\n")
first_diff = next(i for i, (x, y) in enumerate(zip(orig_lines, new_lines)) if x != y)
print("crlf:", crlf, "orig lines", len(orig_lines), "new lines", len(new_lines), "first differing line", first_diff + 1)
