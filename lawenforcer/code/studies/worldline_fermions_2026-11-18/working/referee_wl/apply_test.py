# Referee WL: test-apply block WL1 to a COPY of S8.tex in this folder (never to the paper). Run from this folder: py -3.11 apply_test.py
import re, sys, pathlib
here = pathlib.Path(__file__).parent
root = here.parents[4]                       # .../v94
S8 = root / "papers/S8_why_metrics"
src = (S8 / 'tools' / 'S8_src.tex').read_text(encoding='utf-8')
tex = (S8 / 'S8.tex').read_text(encoding='utf-8')
blk = (here / 'S8_block_WL1.txt').read_text(encoding='utf-8')
m = re.search(r'<<<ANCHOR>>>\n(.*?)\n<<<NEW TEXT>>>\n(.*?)\n<<<END BLOCK WL1>>>', blk, re.S)
anchor, new = m.group(1), m.group(2)
print('anchor occurrences in S8_src.tex:', src.count(anchor), '; in S8.tex:', tex.count(anchor))
assert src.count(anchor) == 1 and tex.count(anchor) == 1
bib = dict(re.findall(r"^ '([A-Za-z0-9]+)': r\"(.*)\",$", blk, re.M))
print('new bibliography keys:', list(bib))
for k in bib:
    assert ('\\bibitem{' + k + '}') not in tex, k
for lab in re.findall(r'\\label\{([^}]*)\}', new):
    print('new label', lab, 'already present:', ('\\label{' + lab + '}') in tex); assert lab.startswith('scope:')
for ref in re.findall(r'\\ref\{([^}]*)\}', new):
    print('ref', ref, 'defined in S8.tex:', ('\\label{' + ref + '}') in tex)
for c in re.findall(r'\\cite\{([^}]*)\}', new):
    for k in c.split(','):
        print('cite', k, ':', 'new' if k in bib else ('present' if ('\\bibitem{' + k + '}') in tex else 'MISSING'))
macros = set(re.findall(r'\\[A-Za-z]+', new))
defined = set(re.findall(r'\\(?:re)?newcommand\{(\\[A-Za-z]+)\}', tex)) | set(re.findall(r'\\DeclareMathOperator\{(\\[A-Za-z]+)\}', tex))
print('macros used:', sorted(macros))
out = tex.replace(anchor, anchor + '\n' + new)
items = '\n'.join(f'\\bibitem{{{k}}} {v}' for k, v in bib.items())
assert out.count('\\end{thebibliography}') == 1
out = out.replace('\\end{thebibliography}', items + '\n\\end{thebibliography}')
assert '\u2014' not in new and '---' not in new
(here / 'S8_test.tex').write_text(out, encoding='utf-8', newline='\n')
print('written S8_test.tex')
