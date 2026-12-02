# 30 Nov 2026 (copy of the 18 Nov tool). big.tex was edited (big_paper/tools/apply_review_fixes_2026-11-30.py), so the %%BIG a-b%% line ranges of
# S8_src.tex moved. This finds each block's first and last line (as they were in the copy of big.tex before the edit)
# in the new big.tex and rewrites the ranges. It stops if a boundary line is not unique or has changed.
import io, os, re, sys
here = os.path.dirname(os.path.abspath(__file__))
big_dir = os.path.join(here, "../../BIG_complete_construction")
old = io.open(os.path.join(big_dir, 'working', 'big_before_review_fixes_2026-11-30.tex'), encoding='utf-8').read().replace('\r\n', '\n').split('\n')
new = io.open(os.path.join(big_dir, 'big.tex'), encoding='utf-8').read().replace('\r\n', '\n').split('\n')
p = os.path.join(here, 'S8_src.tex')
s = io.open(p, encoding='utf-8', newline='').read()

def locate(line_no, lo):
    """new line number (1-based) of the old line line_no, searching from lo; uses a 3-line context if needed."""
    target = old[line_no - 1]
    hits = [i for i in range(lo, len(new)) if new[i] == target]
    if len(hits) == 1:
        return hits[0] + 1
    for ctx in (1, 2, 3):
        hits2 = [i for i in hits if new[i - ctx:i] == old[line_no - 1 - ctx:line_no - 1] or new[i + 1:i + 1 + ctx] == old[line_no:line_no + ctx]]
        if len(hits2) == 1:
            return hits2[0] + 1
    print('cannot locate old line', line_no, repr(target[:80]), 'hits', len(hits)); sys.exit(1)

report = []
def sub(m):
    a, b = int(m.group(1)), int(m.group(2))
    na = locate(a, 0)
    nb = locate(b, na - 1)
    report.append((a, b, na, nb, (b - a), (nb - na)))
    return '%%BIG ' + str(na) + '-' + str(nb) + '%%'
s2 = re.sub(r'%%BIG (\d+)-(\d+)%%', sub, s)
for r in report:
    print('old %d-%d -> new %d-%d   lines %d -> %d' % (r[0], r[1], r[2], r[3], r[4] + 1, r[5] + 1))
io.open(p, 'w', encoding='utf-8', newline='').write(s2)
