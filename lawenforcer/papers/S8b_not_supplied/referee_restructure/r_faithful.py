"""Referee helper (20 Nov 2026): is the move of Section 8 into S8b faithful?
Run: py -3.11 r_faithful.py > r_faithful_out.txt   (from this folder)

1. Re-extract the five blocks from the PRE-restructure source with the anchors of restructure_2026-11-20.py and
   compare them byte for byte with raw/Bn_*.tex.
2. Re-apply the reference conversion and compare with raw/Bn_*_conv.tex.
3. Sentence-level comparison of each moved block (references resolved from S8.aux, whitespace collapsed) with the
   body of S8b.tex: every sentence that is not found verbatim is printed with its closest S8b sentence.
4. Duplicates: moved sentences found more than once in S8b, and moved sentences still verbatim in the new S8.
5. New text: S8b sentences (Sections 1-6 and the appendix) not found in the pre-restructure S8 source.
"""
import difflib
import pathlib
import re

HERE = pathlib.Path(__file__).resolve().parent
S8B = HERE.parent
S8D = S8B.parent / 'S8_why_metrics'
pre = (S8D / 'tools' / 'S8_src_pre_restructure_2026-11-20.tex').read_text(encoding='utf-8')
post_src = (S8D / 'tools' / 'S8_src.tex').read_text(encoding='utf-8')
s8b = (S8B / 'S8b.tex').read_text(encoding='utf-8')
aux = (S8D / 'S8.aux').read_text(encoding='utf-8')
labels = dict(re.findall(r'\\newlabel\{([^}]+)\}\{\{([^}]*)\}', aux))

BLOCKS = [
    ('B5_anomalies', 'For the graviton case the remaining global anomalies have been examined',
     '\\end{remark}\n\n\\begin{remark}[Other spacetime dimensions]'),
    ('B1_connection', 'The fourth step can be made precise for the bundle of metrics itself.',
     '\\begin{remark}[The gauge fields are not further directions of the internal space]'),
    ('B2_readings', 'What the geometry supplies depends on three things that are easy to run together',
     '\\emph{The combined Clifford structure.}'),
    ('B3_fermion_remarks', '\\begin{remark}[What fixes the fermionic operator]',
     '\\subsection{The vacuum and the number of families}'),
    ('B4_vacuum_families', '\\begin{remark}[Why the vacuum should be pure]',
     '\\section{Comparison with other frameworks}'),
]

print('=== 1. verbatim check of raw blocks against the pre-restructure source')
moved = {}
for name, a, b in BLOCKS:
    assert pre.count(a) == 1 and pre.count(b) == 1, name
    i = pre.index(a)
    j = pre.index(b, i)
    moved[name] = pre[i:j]
    raw = (S8B / 'raw' / f'{name}.tex').read_text(encoding='utf-8')
    print(f'{name}: {len(moved[name])} chars; raw identical: {raw == moved[name]}')

moved_labels = set()
for t in moved.values():
    moved_labels |= set(re.findall(r'\\label\{([^}]+)\}', t))
print('labels inside moved blocks:', sorted(moved_labels))

print('\n=== 2. conversion check')
ref_pat = re.compile(r'(\w+)~\\ref\{([^}]+)\}((?:\([ivx]+\))?)')


def conv(t):
    return ref_pat.sub(lambda m: m.group(0) if m.group(2) in moved_labels else
                       f'{m.group(1)}~%%S8:{m.group(2)}%%{m.group(3)} of~\\cite{{SEight}}', t)


REF_LEFT = re.compile(r'ref\{([^}]+)\}')
for name in moved:
    c = conv(moved[name])
    rc = (S8B / 'raw' / f'{name}_conv.tex').read_text(encoding='utf-8')
    left = sorted(set(REF_LEFT.findall(c)))
    print(f'{name}: conv identical: {c == rc}; S8 refs converted: {c.count("%%S8:")}; refs left: {left}')
    # any \ref not preceded by Word~ (would escape the conversion)
    odd = [m.group(0) for m in re.finditer(r'.{12}\\ref\{[^}]+\}', moved[name])
           if not re.search(r'\w~\\ref', m.group(0))]
    if odd:
        print('   refs NOT of the form Word~\\ref:', odd)


def resolve(t):
    return re.sub(r'%%S8:([^%]+)%%', lambda m: labels.get(m.group(1), '??'), t)


def norm(t):
    t = re.sub(r'(?<!\\)%[^\n]*', '', t)  # TeX comments
    t = re.sub(r'\s+', ' ', t)
    return t.strip()


def sentences(t):
    t = norm(t)
    # split after a full stop followed by a space and a capital letter, a backslash or a parenthesis
    parts = re.split(r'(?<=[.!?])\s+(?=[A-Z\\(])', t)
    return [p.strip() for p in parts if len(p.strip()) > 3]


body_b = s8b[s8b.index('\\begin{document}'):s8b.index('\\begin{thebibliography}')]
nb = norm(body_b)
npost = norm(post_src)

print('\n=== 3. moved sentences not found verbatim in S8b (with the closest S8b sentence)')
sb_sent = sentences(body_b)
total = missing = 0
for name in moved:
    c = resolve(conv(moved[name]))
    for s in sentences(c):
        total += 1
        if s not in nb:
            missing += 1
            best = difflib.get_close_matches(s, sb_sent, n=1, cutoff=0.3)
            print(f'--- [{name}] MOVED : {s}')
            print(f'    [{name}] S8b   : {best[0] if best else "(no close match)"}')
print(f'\n{missing} of {total} moved sentences not found verbatim in S8b')

print('\n=== 4a. moved sentences occurring more than once in S8b')
for name in moved:
    c = resolve(conv(moved[name]))
    for s in sentences(c):
        if len(s) > 40 and nb.count(s) > 1:
            print(f'[{name}] x{nb.count(s)}: {s[:120]}')

print('\n=== 4b. moved sentences (len > 60) still verbatim in the new S8 source')
for name in moved:
    for s in sentences(moved[name]):
        if len(s) > 60 and s in npost:
            print(f'[{name}]: {s[:140]}')

print('\n=== 5. S8b sentences not in the pre-restructure S8 source (new or changed text)')
npre = norm(pre)
pre_resolved = norm(resolve(conv(pre)))
for s in sb_sent:
    if s in npre or s in pre_resolved:
        continue
    print('NEW:', s)
