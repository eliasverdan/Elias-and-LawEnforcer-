"""Shared definitions for splitting the committed Reading A (read-only) into three documents.

fg     = finite-geometry paper      (FG- prefix, bib key FiniteGeometry)
lock   = spectral-lock paper        (LK- prefix, bib key SpectralLock)
record = arXiv-only research record (RC- prefix, bib key DynamicsRecord)

The committed sources in ../paper_reading_A/ are only ever read.
"""
import pathlib
import re

SPLIT = pathlib.Path(__file__).resolve().parents[1]
RA = SPLIT.parent / 'reading_A'

PAPERS = ('fg', 'lock', 'record')
PREFIX = {'fg': 'FG-', 'lock': 'LK-', 'record': 'RC-'}
BIBKEY = {'fg': 'FiniteGeometry', 'lock': 'SpectralLock', 'record': 'DynamicsRecord'}

# (file, first line, last line) with 1-based inclusive line numbers; None = to the end.
PARTS = {
    'fg': [
        ('sec1_intro.tex', 1, 146),          # 1.1, 1.2, results (i)-(v); the rest is new text
        ('sec2_fibre.tex', 1, None),
        ('sec3_triple.tex', 1, None),
        ('sec4_lorentzian.tex', 1, None),
        ('sec5_sm.tex', 1, None),
        ('sec6_dirac.tex', 1, None),
        ('sec8_status.tex', 261, 317),       # 13.3 the reading decision
    ],
    'lock': [
        ('sec3b_correlated.tex', 1, None),   # 3.7-3.9
        ('sec7_spectral.tex', 193, 331),     # 7.6 vacuum selection
        ('sec7_spectral.tex', 370, 931),     # 7.8-7.12
    ],
    'record': [
        ('sec7_spectral.tex', 1, 192),       # section head, 7.1-7.5
        ('sec7_spectral.tex', 332, 369),     # 7.7 alignment
        ('sec7b_quanta.tex', 1, None),
        ('sec7c_join.tex', 1, None),
        ('sec9_dynamics.tex', 1, None),
        ('sec9b_portal.tex', 1, None),
        ('sec10_flavour.tex', 1, None),
        ('sec11_quantum.tex', 1, None),
        ('sec8_status.tex', 1, 260),         # 13.1-13.2
        ('sec8_status.tex', 318, 480),       # 13.4-13.5
        ('appB_dynamics.tex', 1, None),
    ],
}

# Certificates of each paper, in their original order.  '18a' = A.18 part 1 (local rigidity, metric
# compatibility, spin weights, Clifford words); the record keeps the whole of A.18 ('18').
CERT_ORDER = {
    'fg': [1, 2, 3, 4, 5, 6, 7, 8, 10, 11, 13, 15, '18a', 19, 27, 28],
    'lock': [22, 23, 24, 25, 26, 29, 30],
    'record': [9, 12, 14, 16, 17, '18', 20, 21, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40],
}
LOCAL = {p: {} for p in PAPERS}          # paper -> {old number: new number}
for _p, _olds in CERT_ORDER.items():
    for _i, _o in enumerate(_olds, 1):
        LOCAL[_p][int(str(_o).rstrip('a'))] = _i
HOME = {}                                 # old number -> (paper, new number), for cross-paper references
for _p in PAPERS:
    for _o, _n in LOCAL[_p].items():
        if _o == 18 and _p != 'fg':
            continue
        HOME[_o] = (_p, _n)
assert sorted(HOME) == list(range(1, 41))
CERT_MAP = {}                             # block key -> (paper, new number), for the survey
for _p, _olds in CERT_ORDER.items():
    for _i, _o in enumerate(_olds, 1):
        CERT_MAP[_o] = (_p, _i)
CERT_MAP['18b'] = ('record', LOCAL['record'][18])


def cert_home(old, prefer=None):
    return HOME[old]


def read_lines(name):
    """Lines of a committed Reading A file, without line endings."""
    text = (RA / name).read_bytes().decode('utf-8')
    return text.replace('\r\n', '\n').split('\n')


def part_lines(paper):
    """[(file, lineno, text)] for every line a paper takes from Reading A (main text, not App. A)."""
    out = []
    for name, a, b in PARTS[paper]:
        lines = read_lines(name)
        if lines and lines[-1] == '':
            lines = lines[:-1]
        b = len(lines) if b is None else b
        for n in range(a, b + 1):
            out.append((name, n, lines[n - 1]))
    return out


CERT_HDR = re.compile(r'^\\(?:item\[|paragraph\{)A\.(\d+)\b')


def parse_appendix():
    """Split appA_numerics.tex into its preamble and certificate blocks.

    Returns (preamble_lines, description_open_line, blocks) with blocks = {key: (kind, lines)},
    key an int, '18a', '18b' or '18' (the whole of A.18); kind 'item' (description list) or 'para'.
    """
    lines = read_lines('appA_numerics.tex')
    while lines and lines[-1] == '':
        lines.pop()
    i_open = next(i for i, s in enumerate(lines) if s.startswith('\\begin{description}'))
    i_close = next(i for i, s in enumerate(lines) if s.startswith('\\end{description}'))
    preamble = lines[:i_open]
    blocks = {}
    order = []

    def cut(seg, kind):
        cur = None
        for s in seg:
            m = CERT_HDR.match(s)
            if m:
                cur = int(m.group(1))
                assert cur not in blocks, cur
                blocks[cur] = (kind, [])
                order.append(cur)
            if cur is None:
                assert s.strip() == '', repr(s)
                continue
            blocks[cur][1].append(s)

    cut(lines[i_open + 1:i_close], 'item')
    cut(lines[i_close + 1:], 'para')
    assert order == list(range(1, 41)), order
    kind, l18 = blocks.pop(18)
    j = next(i for i, s in enumerate(l18) if s.startswith('\\path{core_matter_exact_counterexample.py}'))
    blocks['18a'] = ('para', l18[:j])
    blocks['18b'] = ('para', l18[j:])
    blocks['18'] = ('para', l18)
    return preamble, lines[i_open], blocks


LABEL_RE = re.compile(r'\\label\{([^}]+)\}')
REF_RE = re.compile(r'\\(ref|eqref|pageref|autoref)\{([^}]+)\}')
CERT_RE = re.compile(r'(?<![A-Za-z\\])A\.(\d+)(?:--A\.(\d+))?(?!\d)')
CITE_RE = re.compile(r'\\cite(?:\[[^\]]*\])?\{([^}]+)\}')
