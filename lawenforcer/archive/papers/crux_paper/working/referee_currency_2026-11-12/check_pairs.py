"""Count each OLD of the referee report in the AFTER file, check overlaps, and apply all pairs to a scratch copy."""
import re, sys, io, os

here = os.path.dirname(os.path.abspath(__file__))
report = os.path.join(here, "..", "referee_currency_edits_2026-11-12.txt")
after = os.path.join(here, "..", "test_currency_2026-11-12", "crux.tex")

rep = io.open(report, encoding="utf-8").read().replace("\r\n", "\n")
tex = io.open(after, encoding="utf-8").read().replace("\r\n", "\n")

pat = re.compile(r'^OLD: """(.*?)""" -> NEW: """(.*?)"""', re.S | re.M)
pairs = pat.findall(rep)
print("pairs found:", len(pairs))
spans = []
bad = 0
for i, (old, new) in enumerate(pairs, 1):
    n = tex.count(old)
    pos = tex.find(old)
    line = tex.count("\n", 0, pos) + 1 if pos >= 0 else -1
    spans.append((pos, pos + len(old), i))
    flag = "" if n == 1 else "   <-- NOT UNIQUE"
    if n != 1:
        bad += 1
    print("%2d  count=%d  line=%d  old=%r%s" % (i, n, line, old[:60], flag))
spans.sort()
ov = 0
for a, b in zip(spans, spans[1:]):
    if a[1] > b[0]:
        ov += 1
        print("OVERLAP between pairs", a[2], "and", b[2])
print("not unique:", bad, " overlaps:", ov)

out = tex
for old, new in pairs:
    assert out.count(old) == 1, old[:50]
    out = out.replace(old, new)
io.open(os.path.join(here, "crux_with_referee_pairs.tex"), "w", encoding="utf-8", newline="\n").write(out)
print("applied all pairs in order to crux_with_referee_pairs.tex; lines:", out.count("\n") + 1)
