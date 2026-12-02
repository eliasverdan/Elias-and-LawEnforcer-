# r8_big_numbers.py  (referee 8 of S8, 20 Nov 2026)
#
# PURPOSE. S8's bibliography says the result numbers of [Big] "refer to the draft of 17 November 2026"; the big.aux on
# disk was built 18 Nov 23:47.  This script computes, from a big.tex source, the numbers that LaTeX would give the
# labels S8 cites in its new text, so that the committed 16 Nov source (git e0dc423) and the current source can be
# compared without building either.  Theorem-like environments share one counter reset at each \section (as in the
# preamble of big.tex); sections and subsections are numbered in order; starred sections and the appendix are ignored.
#
# EXPECTED (written before the first run): for the current big.tex the computed numbers equal those in big.aux
# (7.7, 16.2, 16.6, 17.1, 17.2, 17.3, 18.6, 18.7, 18.7 (subsection), 20.3, 23.2, 15.2).  For the 16 Nov source the
# numbers may differ; if they agree, the date in the bibliography entry is immaterial for these citations.
#
# Run: py -3.11 r8_big_numbers.py <big.tex> [<other big.tex>]

import re
import sys

LABELS = ["glob:screen", "mt:datum", "cor:onebit", "blind:prop:fact1", "blind:lem:weights", "blind:lem:orbit",
          "thm:lock", "rem:lockscope", "sign:sub:summary", "num:sub:flavour", "sup:sub:conditions", "cor:separate",
          "sec:datum", "sec:blind", "sec:sign", "sec:rigid", "sec:supply", "sign:neutral"]
ENVS = ["theorem", "proposition", "corollary", "lemma", "definition", "assumption", "remark"]


def numbers(path):
    text = open(path, encoding="utf-8", errors="replace").read()
    text = re.sub(r"(?<!\\)%.*", "", text)          # strip comments
    stop = text.find("\\appendix")
    tok = re.compile(r"\\(section|subsection)\{|\\begin\{(" + "|".join(ENVS) + r")\}|\\label\{([^}]*)\}")
    sec = sub = thm = 0
    last = None
    out = {}
    for m in tok.finditer(text):
        if stop != -1 and m.start() > stop:
            break
        if m.group(1) == "section":
            sec += 1
            sub = 0
            thm = 0
            last = f"{sec}"
        elif m.group(1) == "subsection":
            sub += 1
            last = f"{sec}.{sub}"
        elif m.group(2):
            thm += 1
            last = f"{sec}.{thm}"
        elif m.group(3):
            if m.group(3) in LABELS:
                out[m.group(3)] = last
    return out


paths = sys.argv[1:]
res = [numbers(p) for p in paths]
print("label".ljust(22) + "".join(p[-40:].rjust(42) for p in paths))
for lab in LABELS:
    print(lab.ljust(22) + "".join(str(r.get(lab)).rjust(42) for r in res))
