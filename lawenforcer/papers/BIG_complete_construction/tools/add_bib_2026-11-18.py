# 18 Nov 2026. Appends the five bibliography entries of working/AUDIT_2026-11-18.txt to tools/refs_verified.tex.
import io, os
here = os.path.dirname(os.path.abspath(__file__))
a = io.open(os.path.join(here, '..', 'working', 'AUDIT_2026-11-18.txt'), encoding='utf-8').read().replace('\r\n', '\n')
p = os.path.join(here, 'refs_verified.tex')
r = io.open(p, encoding='utf-8').read()
out = []
for k in ['Maraner2004', 'Terng1978', 'WilczekZee1982', 'TorresGomezKrasnov2010', 'Witten1982']:
    tag = '\\bibitem{' + k + '}'
    lines = [l for l in a.split('\n') if l.startswith(tag)]
    assert lines, k
    if tag not in r:
        out.append(lines[0])
io.open(p, 'a', encoding='utf-8', newline='\n').write(('' if r.endswith('\n') else '\n') + '\n'.join(out) + ('\n' if out else ''))
print('added', len(out))
