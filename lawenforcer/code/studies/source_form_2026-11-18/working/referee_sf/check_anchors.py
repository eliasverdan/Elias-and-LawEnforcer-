# Checks that every anchor block of REFEREE_SF.txt (kept in anchors.txt, blocks separated by a line '=====')
# occurs exactly once in standalone_papers/S8_why_metrics/tools/S8_src.tex, and that the big.tex lines used for
# the split of the BIG range are what the report says. Also scans the paste-ready LaTeX for undefined macros,
# em-dashes and unbalanced environments. Run: py -3.11 check_anchors.py
import pathlib, re, sys
here = pathlib.Path(__file__).resolve().parent
root = here.parents[4]
src = (root / "papers/S8_why_metrics/tools/S8_src.tex").read_text(encoding='utf-8').replace('\r\n', '\n')
big = (root / "papers/BIG_complete_construction/big.tex").read_text(encoding='utf-8').replace('\r\n', '\n').split('\n')
blocks = [b.strip('\n') for b in (here / 'anchors.txt').read_text(encoding='utf-8').replace('\r\n', '\n').split('\n=====\n')]
ok = True
for b in blocks:
    c = src.count(b); ok &= (c == 1)
    print(c, '|', b.split('\n')[0][:100], '...' if '\n' in b else '')
print('big.tex 825 blank:', big[824] == '', '| 826:', big[825][:60], '| 832:', big[831], '| 833 blank:', big[832] == '', '| 802 blank:', big[801] == '', '| 859:', big[858])
s8 = (root / "papers/S8_why_metrics/S8.tex").read_text(encoding='utf-8')
rep = here.parent / 'REFEREE_SF.txt'
if rep.exists():
    t = rep.read_text(encoding='utf-8')
    tex = '\n'.join(re.findall(r'----- BEGIN LATEX[^\n]*\n(.*?)\n----- END LATEX', t, flags=re.S))
    macros = sorted(set(re.findall(r'\\[A-Za-z]+', tex)))
    defined = set(re.findall(r'\\[A-Za-z]+', s8))
    print('macros in the paste-ready LaTeX not used anywhere in S8.tex:', [m for m in macros if m not in defined])
    print('em-dash or en-dash characters in LaTeX blocks:', ('\u2014' in tex) or ('\u2013' in tex), '; "---" present:', '---' in tex)
    for env in ('remark', 'proposition', 'theorem', 'proof', 'enumerate'):
        print(env, tex.count('\\begin{' + env + '}'), tex.count('\\end{' + env + '}'))
    print('\\( count', tex.count('\\('), '\\) count', tex.count('\\)'), '; \\[ ', tex.count('\\['), ' \\] ', tex.count('\\]'))
    cites = sorted(set(sum([c.split(',') for c in re.findall(r'\\cite(?:\[[^\]]*\])?\{([^}]*)\}', tex)], [])))
    have = set(re.findall(r'\\bibitem\{([^}]*)\}', s8))
    print('cite keys not in S8.tex bibliography (need NEW_BIB entries):', [c for c in cites if c.strip() not in have])
    refs = sorted(set(re.findall(r'\\ref\{([^}]*)\}', tex)))
    labels = set(re.findall(r'\\label\{([^}]*)\}', s8)) | set(re.findall(r'\\label\{([^}]*)\}', tex))
    print('refs without a label in S8.tex or in the new blocks:', [r for r in refs if r not in labels])
print('ALL ANCHORS UNIQUE:', ok)
