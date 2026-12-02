# 18 Nov 2026. Applies the replacement blocks of REFEREE6_S8_2026-11-18.txt (10 MUST, 15 SHOULD) to S8_src.tex, with
# the short abstract of S6 (which contains the corrections of M9, so the first four blocks of M9 are skipped, as in the
# referee's own scratch build). The blocks are read from referee6/build_report.py, the file the report was built from.
# Also M7(c) in assemble.py and the date.
import io, os, shutil, sys
here = os.path.dirname(os.path.abspath(__file__))
r6 = os.path.abspath(os.path.join(here, '..', 'referee6'))
code = io.open(os.path.join(r6, 'build_report.py'), encoding='utf-8').read()
code = code.split('# ------------------------------------------------------------------ check anchors')[0]
code = code.replace("os.path.dirname(os.path.abspath(__file__))", repr(r6))
ns = {}
exec(compile(code, 'build_report_items', 'exec'), ns)
items, ABSTRACT = ns['items'], ns['ABSTRACT']
src = os.path.join(here, 'S8_src.tex')
pre = os.path.join(here, '../../../archive/papers/S8_why_metrics_superseded/tools/S8_src_pre_referee6_2026-11-18.tex')
if not os.path.exists(pre):
    shutil.copyfile(src, pre)
s = io.open(src, encoding='utf-8', newline='').read()
nl = '\r\n' if '\r\n' in s else '\n'
s = s.replace('\r\n', '\n')
n = 0
for id_, where, problem, pairs, note in items:
    for i, (a, b, zone) in enumerate(pairs):
        if a == '@@ABSTRACT@@':
            a = ABSTRACT
        elif id_ == 'M9' and i < 4:
            continue
        if s.count(a) != 1:
            print('anchor count', s.count(a), id_, i + 1, repr(a[:60])); sys.exit(1)
        s = s.replace(a, b, 1); n += 1
a = r"\date{Draft, 17 November 2026}"
if s.count(a) == 1:
    s = s.replace(a, r"\date{Draft, 18 November 2026}", 1)
io.open(src, 'w', encoding='utf-8', newline='').write(s.replace('\n', nl))
asm = os.path.join(here, 'assemble.py')
t = io.open(asm, encoding='utf-8', newline='').read()
old = "the selection rests on Theorem~\\\\ref{wn:thm:diffeo}."
new = "the selection rests on Theorems~\\\\ref{wn:thm:feynman} and~\\\\ref{wn:thm:diffeo}."
c = t.count(old)
if c:
    assert c == 3, c
    io.open(asm, 'w', encoding='utf-8', newline='').write(t.replace(old, new))
print('applied', n, 'blocks; assemble.py strings changed:', c)
