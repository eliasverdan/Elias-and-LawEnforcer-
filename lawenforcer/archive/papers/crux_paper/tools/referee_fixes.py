"""Extract OLD -> NEW fix pairs from referee reports and check or apply them against crux.tex.

Report format (per item):  OLD: "<exact text>" -> NEW: "<replacement>"
The text inside the quotes may span lines. Items are numbered by the nearest preceding line that starts with a
number or with MUST-FIX / SHOULD-FIX / MINOR.

Usage:
  python referee_fixes.py check crux.tex report1.txt [report2.txt ...]
      lists every pair with its item, grade and whether OLD occurs exactly once (OK), never (MISSING) or more (MULTI)
  python referee_fixes.py apply crux.tex selection.txt report1.txt [...]
      applies the pairs whose ids (e.g. part1:B3#1) are listed in selection.txt, one per line, in file order;
      stops at the first OLD that is not unique
"""
import re
import sys

PAIR = re.compile(r'OLD:\s*"""(.*?)"""\s*(?:->|→)?\s*NEW:\s*"""(.*?)"""'
                  r'|OLD:\s*"(?!"")(.*?)"\s*(?:->|→)?\s*NEW:\s*"(?!"")(.*?)"(?=\s*(?:\n|$))', re.S)
HEAD = re.compile(r"^\s*(?:\(?B?\d+[\).:]|[A-Z]?\d+\.|(?:MUST|SHOULD)-FIX|MINOR)", re.M)
GRADE = re.compile(r"(MUST-FIX|SHOULD-FIX|MINOR)")


def pairs(report):
    txt = open(report, encoding="utf-8").read()
    tag = re.search(r"part(\d)", report)
    tag = "part" + tag.group(1) if tag else report
    out = []
    heads = [(m.start(), m.group(0).strip()) for m in HEAD.finditer(txt)]
    counter = {}
    for m in PAIR.finditer(txt):
        hpos, hstr = max(((p, s) for p, s in heads if p < m.start()), default=(0, "?"))
        block = txt[hpos:m.start()]
        g = GRADE.search(block)
        grade = g.group(1) if g else "?"
        num = re.sub(r"[^\w]", "", hstr)[:12] or "?"
        counter[num] = counter.get(num, 0) + 1
        old = m.group(1) if m.group(1) is not None else m.group(3)
        new = m.group(2) if m.group(2) is not None else m.group(4)
        out.append(("%s:%s#%d" % (tag, num, counter[num]), grade, old, new))
    return out


def main():
    mode, crux = sys.argv[1], sys.argv[2]
    src = open(crux, encoding="utf-8", newline="").read()
    if mode == "check":
        for rep in sys.argv[3:]:
            for pid, grade, old, new in pairs(rep):
                n = src.count(old)
                st = "OK" if n == 1 else ("MISSING" if n == 0 else "MULTI(%d)" % n)
                print("%-22s %-10s %-8s %s" % (pid, grade, st, old[:70].replace("\n", " ")))
    elif mode == "apply":
        sel = [l.strip() for l in open(sys.argv[3], encoding="utf-8") if l.strip() and not l.startswith("#")]
        allp = {}
        for rep in sys.argv[4:]:
            for pid, grade, old, new in pairs(rep):
                allp[pid] = (old, new)
        for pid in sel:
            old, new = allp[pid]
            n = src.count(old)
            if n != 1:
                sys.exit("%s: OLD occurs %d times; stopped before applying it" % (pid, n))
            src = src.replace(old, new)
            print("applied", pid)
        open(crux, "w", encoding="utf-8", newline="").write(src)


if __name__ == "__main__":
    main()
