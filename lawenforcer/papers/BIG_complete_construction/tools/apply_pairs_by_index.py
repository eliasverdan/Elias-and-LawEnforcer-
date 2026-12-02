"""Apply OLD -> NEW pairs from a report to a .tex file, selected by their position in the report.

Pairs are parsed with referee_fixes.py's pattern, in file order, and numbered from 0.
Usage:
  python apply_pairs_by_index.py list  report.txt
  python apply_pairs_by_index.py apply target.tex report.txt SKIP [EXTRA_OLD_FILE EXTRA_NEW_FILE]
      SKIP is a comma-separated list of indices and ranges to leave out, e.g. 0,6-25
      every applied OLD must occur exactly once at the time it is applied; stops otherwise
"""
import sys

from referee_fixes import PAIR


def parse(report):
    txt = open(report, encoding="utf-8").read()
    out = []
    for m in PAIR.finditer(txt):
        old = m.group(1) if m.group(1) is not None else m.group(3)
        new = m.group(2) if m.group(2) is not None else m.group(4)
        out.append((old, new))
    return out


def main():
    mode = sys.argv[1]
    if mode == "list":
        for i, (o, n) in enumerate(parse(sys.argv[2])):
            print(i, repr(o[:70]), "->", len(n), "chars")
        return
    target, report, skip = sys.argv[2], sys.argv[3], sys.argv[4]
    skipped = set()
    for part in skip.split(","):
        if not part:
            continue
        if "-" in part:
            a, b = part.split("-")
            skipped.update(range(int(a), int(b) + 1))
        else:
            skipped.add(int(part))
    src = open(target, encoding="utf-8", newline="").read()
    crlf = "\r\n" in src
    if crlf:
        src = src.replace("\r\n", "\n")
    done = 0
    for i, (o, n) in enumerate(parse(report)):
        if i in skipped:
            continue
        c = src.count(o)
        if c != 1:
            sys.exit("pair %d: OLD occurs %d times: %r" % (i, c, o[:80]))
        src = src.replace(o, n)
        done += 1
    if crlf:
        src = src.replace("\n", "\r\n")
    open(target, "w", encoding="utf-8", newline="").write(src)
    print("applied", done, "pairs; skipped", sorted(skipped))


if __name__ == "__main__":
    main()
