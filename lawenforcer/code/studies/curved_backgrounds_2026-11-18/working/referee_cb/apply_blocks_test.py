"""Referee CB: check the anchors of blocks_cb.txt and test-build a COPY of S8.tex with the blocks applied.

Nothing outside this folder is written. Each anchor must occur exactly once in tools/S8_src.tex (the file the
blocks are meant for) and exactly once in S8.tex (the assembled file used for the test build).
Run: py -3.11 apply_blocks_test.py
"""
import pathlib, re, subprocess, sys

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[4]                      # .../v94
S8DIR = ROOT / "papers/S8_why_metrics"
SRC = (S8DIR / 'tools' / 'S8_src.tex').read_text(encoding='utf-8')
TEX = (S8DIR / 'S8.tex').read_text(encoding='utf-8')
BLK = (HERE / 'blocks_cb.txt').read_text(encoding='utf-8')

NEW_BIB = {
 'AragoneDeser1980': r"C.~Aragone, S.~Deser, \emph{Consistency problems of spin-2--gravity coupling}, Nuovo Cimento B 57 (1980) 33--49, \doi{10.1007/BF02722400}.",
 'DeserHenneaux2007': r"S.~Deser, M.~Henneaux, \emph{A note on spin two fields in curved backgrounds}, Class.\ Quantum Grav.\ 24 (2007) 1683--1686, \arxiv{gr-qc/0611157}, \doi{10.1088/0264-9381/24/6/N01}.",
 'DeserNepomechie1984': r"S.~Deser, R.~I.~Nepomechie, \emph{Gauge invariance versus masslessness in de~Sitter spaces}, Ann.\ Phys.\ 154 (1984) 396--420, \doi{10.1016/0003-4916(84)90156-8}.",
 'Lichnerowicz1961': r"A.~Lichnerowicz, \emph{Propagateurs et commutateurs en relativit\'e g\'en\'erale}, Publ.\ Math.\ IH\'ES 10 (1961) 5--56, \doi{10.1007/BF02684612}.",
 'ChristensenDuff': r"S.~M.~Christensen, M.~J.~Duff, \emph{Quantizing gravity with a cosmological constant}, Nucl.\ Phys.\ B 170 (1980) 480.",
}

pat = re.compile(r'<<<BLOCK (\w+) \| (INSERT AFTER|REPLACE)>>>\n<<<ANCHOR>>>\n(.*?)\n<<<NEW TEXT>>>\n(.*?)\n<<<END BLOCK \1>>>',
                 re.S)
blocks = pat.findall(BLK)
print(f'{len(blocks)} blocks parsed')
ok = True
out = TEX
for bid, mode, anchor, new in blocks:
    cs, ct = SRC.count(anchor), TEX.count(anchor)
    print(f'  {bid} [{mode}]: anchor occurs {cs} time(s) in tools/S8_src.tex, {ct} time(s) in S8.tex')
    if cs != 1 or ct != 1:
        ok = False
        continue
    out = out.replace(anchor, anchor + '\n' + new if mode == 'INSERT AFTER' else new)
if not ok:
    print('ANCHOR FAILURE'); sys.exit(1)

for key in NEW_BIB:
    if f'\\bibitem{{{key}}}' in TEX:
        print(f'  bib key {key} already present in S8.tex'); ok = False
items = '\n'.join(f'\\bibitem{{{k}}} {v}' for k, v in NEW_BIB.items())
assert out.count('\\end{thebibliography}') == 1
out = out.replace('\\end{thebibliography}', items + '\n\\end{thebibliography}')
build = HERE / 'build'
build.mkdir(exist_ok=True)
(build / 'S8_cb_test.tex').write_text(out, encoding='utf-8', newline='\n')
for i in range(3):
    r = subprocess.run(['pdflatex', '-interaction=nonstopmode', '-halt-on-error', 'S8_cb_test.tex'],
                       cwd=build, capture_output=True, text=True, errors='replace')
    print(f'  pdflatex pass {i + 1}: exit {r.returncode}')
log = (build / 'S8_cb_test.log').read_text(encoding='utf-8', errors='replace')
errs = [l for l in log.split('\n') if l.startswith('!')]
undef = [l for l in log.split('\n') if 'undefined' in l.lower()]
over = [l for l in log.split('\n') if l.startswith('Overfull')]
under = [l for l in log.split('\n') if l.startswith('Underfull')]
multi = [l for l in log.split('\n') if 'multiply' in l.lower()]
pages = re.findall(r'Output written on .*?\((\d+) pages', log)
print(f'  errors: {len(errs)}; undefined: {len(undef)}; multiply defined: {len(multi)}; overfull: {len(over)}; '
      f'underfull: {len(under)}; pages: {pages}')
for l in errs + undef + multi + over:
    print('   ', l)
old = (S8DIR / 'S8.log').read_text(encoding='utf-8', errors='replace')
print('  baseline S8.log: pages', re.findall(r'Output written on .*?\((\d+) pages', old),
      '; overfull', sum(1 for l in old.split('\n') if l.startswith('Overfull')),
      '; underfull', sum(1 for l in old.split('\n') if l.startswith('Underfull')))
print('BUILD CLEAN' if ok and not errs and not undef and not multi and not over else 'BUILD NOT CLEAN')
