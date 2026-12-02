# Referee 6: apply the replacement blocks of the report to a COPY of S8.tex in a scratch directory (outside the
# repository) and report anchor counts there.  py -3.11 scratch_build.py <scratch_dir> [S6]
# With the argument S6 the short abstract replaces the abstract and the four abstract blocks of M9 are skipped.
import io, os, sys
here = os.path.dirname(os.path.abspath(__file__))
code = io.open(os.path.join(here, 'build_report.py'), encoding='utf-8').read()
code = code.split('# ------------------------------------------------------------------ check anchors')[0]
code = code.replace("os.path.dirname(os.path.abspath(__file__))", repr(here))
ns = {}
exec(compile(code, 'build_report_items', 'exec'), ns)
items, ABSTRACT = ns['items'], ns['ABSTRACT']
out_dir = sys.argv[1]; useS6 = len(sys.argv) > 2 and sys.argv[2] == 'S6'
tex = io.open(os.path.join(here, '..', 'S8.tex'), encoding='utf-8', newline='').read().replace('\r\n', '\n')
n = 0
for id_, where, problem, pairs, note in items:
    for i, (a, b, zone) in enumerate(pairs):
        if a == '@@ABSTRACT@@':
            if not useS6: continue
            a = ABSTRACT
        if useS6 and id_ == 'M9' and i < 4: continue
        c = tex.count(a)
        if c != 1:
            print('in S8.tex anchor count', c, id_, i + 1); sys.exit(1)
        tex = tex.replace(a, b, 1); n += 1
name = 'S8_r6_S6.tex' if useS6 else 'S8_r6.tex'
io.open(os.path.join(out_dir, name), 'w', encoding='utf-8', newline='\n').write(tex)
print('applied', n, 'blocks ->', os.path.join(out_dir, name))
