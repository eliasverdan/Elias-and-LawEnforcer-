"""Assemble S8b.tex from tools/S8b_src.tex.

%%PREAMBLE%%        -> the preamble of big_paper/big.tex, as for S8 (lines before \\title, pdf metadata block replaced)
%%S8:label%%        -> the number of that label in ../S8_why_metrics/S8.aux (build S8 first)
%%BIBLIOGRAPHY%%    -> bibitems for every cited key, in order of first citation: NEW_BIB below, then S8's NEW_BIB
                       (parsed from ../S8_why_metrics/tools/assemble.py), then big.tex
Run: py -3.11 tools/assemble.py   (from the S8b folder), then pdflatex S8b.tex three times.
"""
import ast, pathlib, re, sys

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
PAPERS = ROOT.parent
S8DIR = PAPERS / 'S8_why_metrics'
BIG = (PAPERS.parent / "papers/BIG_complete_construction/big.tex").read_text(encoding='utf-8').split('\n')
src = (HERE / 'S8b_src.tex').read_text(encoding='utf-8')

title_line = next(i for i, l in enumerate(BIG) if l.startswith('\\title{'))
pre = '\n'.join(BIG[:title_line])
pre = re.sub(r'\\hypersetup\{colorlinks.*?pdfauthor=\{L\. McCurrach\}\}',
             r'\\hypersetup{colorlinks=true,linkcolor=linkblue,citecolor=linkblue,\n  urlcolor=linkblue,bookmarksnumbered=true}',
             pre, flags=re.S)
src = src.replace('%%PREAMBLE%%', pre)

aux = (S8DIR / 'S8.aux').read_text(encoding='utf-8')
labels = dict(re.findall(r'\\newlabel\{([^}]+)\}\{\{([^}]*)\}', aux))
missing_labels = []


def s8num(m):
    lab = m.group(1)
    if lab not in labels:
        missing_labels.append(lab)
        return '??'
    return labels[lab]


src = re.sub(r'%%S8:([^%]+)%%', s8num, src)

NEW_BIB = {
 'SEight': r"L.~McCurrach, \emph{Why the space of metrics? A characterisation of the internal space of one Standard Model generation}, in preparation; numbers of results refer to the draft of 20 November 2026.",
}
s8asm = (S8DIR / 'tools' / 'assemble.py').read_text(encoding='utf-8')
i = s8asm.index('NEW_BIB = {')
j = s8asm.index('\n}\n', i)
S8_BIB = ast.literal_eval(s8asm[i + len('NEW_BIB = '):j + 2])

body = src[src.index('\\begin{document}'):]
keys = []
for grp in re.findall(r'\\cite(?:\[[^\]]*\])?\{([^}]*)\}', body):
    for k in grp.split(','):
        k = k.strip()
        if k and k not in keys:
            keys.append(k)
bigbib = {}
for l in BIG:
    m = re.match(r'\\bibitem\{([^}]*)\}\s*(.*)', l)
    if m:
        bigbib[m.group(1)] = m.group(2)
items, missing = [], []
for k in keys:
    for table in (NEW_BIB, S8_BIB, bigbib):
        if k in table:
            items.append(f'\\bibitem{{{k}}} {table[k]}')
            break
    else:
        missing.append(k)
bib = '\\begin{thebibliography}{99}\\small\\raggedright\n' + '\n'.join(items) + '\n\\end{thebibliography}'
src = src.replace('%%BIBLIOGRAPHY%%', bib)
(ROOT / 'S8b.tex').write_text(src, encoding='utf-8', newline='\n')
print(f'S8b.tex written: {len(src.splitlines())} lines, {len(items)} references')
if missing_labels:
    print('MISSING S8 labels:', sorted(set(missing_labels))); sys.exit(1)
if missing:
    print('MISSING bibitems:', missing); sys.exit(1)
