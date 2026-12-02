"""Assemble fg/, lock/ and record/ from the committed Reading A (read-only) and new_text/.

    python split.py                       write ../fg, ../lock, ../record and split_log.txt
    python split.py --dry-run             run every check; the log goes to a temporary file
    python split.py --no-clean            the mechanical split alone, without the cleanup passes' edits
    python split.py --no-clean=fg,record  skip only the passes of the papers named

Every boundary line is asserted, cross-paper references and certificate numbers are rewritten
mechanically, and the hand edits in PRE and POST must each match exactly once. The cleanup passes
(CLEAN_MODULES, e.g. cleanup_fg.py) then apply their own exact-match edits and add their bibitems.
A skipped pass still adds its bibitems, since the new text may cite them; each bibliography is cut
to the keys its paper cites.
"""
import importlib
import re
import sys
import tempfile
from pathlib import Path
from split_common import *

CLEAN_MODULES = ('cleanup_fg', 'cleanup_lock', 'cleanup_record')

NEW = SPLIT / 'new_text'
LOG = []

TITLES = {
    'fg': 'The finite geometry of the Lorentzian metric bundle: reconstruction and Lorentzian composition',
    'lock': 'The spectral action and the Standard Model vacuum: the correlated image, a gauge-kinetic lock '
            'and boundaries',
    'record': 'Dynamical tests of the finite geometry of the Lorentzian metric bundle: a research record',
}

COMPANION_BIB = [
    r'\bibitem{FiniteGeometry} L.~McCurrach, \emph{The finite geometry of the Lorentzian metric bundle: '
    r'reconstruction and Lorentzian composition}, in preparation.',
    r'\bibitem{SpectralLock} L.~McCurrach, \emph{The spectral action and the Standard Model vacuum: the correlated '
    r'image, a gauge-kinetic lock and boundaries}, in preparation.',
    r'\bibitem{DynamicsRecord} L.~McCurrach, \emph{Dynamical tests of the finite geometry of the Lorentzian metric '
    r'bundle: a research record}, in preparation.',
    r'\bibitem{Restatement} L.~McCurrach, \emph{What the space of Lorentzian metrics selects in the Standard Model, '
    r'and what must be declared}, in preparation.',
]
# As in the restatement's submission draft (22 October).
BIB_FIX = {
    'AustermannNotice': r'\bibitem{AustermannNotice} S.~Austermann, \emph{The Lorentzian DeWitt metric and the '
                        r'Pati--Salam gauge group}, Zenodo, with the correction notice of 15 September 2026, '
                        r'\href{https://doi.org/10.5281/zenodo.20447801}{doi:10.5281/zenodo.20447801}.',
    # fg cites the Siegel-isotropy note in this deposit (Rem 2.2), so the phrase is kept (fg referee S12).
    'AustermannNoGo': r'\bibitem{AustermannNoGo} S.~Austermann, \emph{No covariant reduction of \(O(6,4)\) to '
                      r'Pati--Salam: the pre-registered kill test (scripts and results)}, Zenodo, 16 September 2026, '
                      r'including the note on Siegel isotropy, '
                      r'\href{https://doi.org/10.5281/zenodo.22779766}{doi:10.5281/zenodo.22779766}.',
    'Finite': r'\bibitem{Finite} L.~McCurrach, \emph{A conditional reconstruction of the Standard Model finite algebra '
              r'from Lorentzian DeWitt reality}, in preparation.',
    # Verified 22 Oct (tools/lock_bibitems.txt): journal data added; the second TwistSurvey item corrected.
    'CCvSPert': r'\bibitem{CCvSPert} A.~H.~Chamseddine, A.~Connes, W.~D.~van Suijlekom, \emph{Inner fluctuations in '
                r'noncommutative geometry without the first order condition}, J.\ Geom.\ Phys.\ 73 (2013) 222, '
                r'\href{https://arxiv.org/abs/1304.7583}{arXiv:1304.7583}.',
    'TwistSurvey': r'\bibitem{TwistSurvey} M.~Filaci, P.~Martinetti, \emph{A critical survey of twisted spectral '
                   r'triples beyond the Standard Model}, J.\ Phys.\ A 56 (2023) 153001, '
                   r'\href{https://arxiv.org/abs/2301.08346}{arXiv:2301.08346}; see also P.~Martinetti, '
                   r'J.~Zanchettin, \emph{Twisted spectral triples without the first-order condition}, preprint (2021), '
                   r'\href{https://arxiv.org/abs/2103.15643}{arXiv:2103.15643}.',
    # Verified 23 Oct (tools/record_bibitems.txt): the file is Chapter 2 of the course notes, not "chapter 22".
    'Mouhot': r'\bibitem{Mouhot} C.~Mouhot, \emph{The Cauchy--Kovalevskaya theorem}, Chapter~2 of the lecture notes '
              r'\emph{Analysis of partial differential equations}, University of Cambridge, 2014, Theorem~4.1 and '
              r'Sec.~4.2, \href{https://cmouhot.wordpress.com/wp-content/uploads/1900/10/chapter-22.pdf}{PDF}.',
}

FG_MACROS = r"""\newcommand{\InputInventory}{The geometric inputs are the almost-commutative
framework (direct-sum algebra, fluctuations and unimodularity), the framed
observer with helicity and orientation conventions, and the
Chamseddine--Connes form of \(D_F\). The dynamics adds its own inputs
(families, Yukawa values, cutoff moments, a Euclidean spacetime spectral
action and a vacuum prescription); it is treated in companion papers
\cite{SpectralLock,DynamicsRecord}.}

\newcommand{\InputConventions}{The fermionic prescription is the Grassmann
action on the Majorana--Weyl field of the composition \((\Jm,\gF)\);
the unrestricted Weyl Grassmann bilinear contains it.}"""

LOCK_SEC3 = r'\section{The fluctuation image and the tree-level action}\label{sec:correlated-section}'
LOCK_SEC4 = r'\section{The spectral action and vacuum selection}\label{sec:lock-vacuum}'

# Hand edits on the Reading A text before the mechanical rewriting (no references or certificate numbers).
PRE = [
    ('fg', 'sec3_triple.tex', 'The shared inventory distinguishes the later dynamical branches:\n', ''),
    ('fg', 'reading.tex', r'\subsection{The reading decision}\label{sec:reading}',
     r'\section{The reading decision}\label{sec:reading}'),
    ('lock', 'appA_numerics.tex', 'Historical certificates retain their recorded environments; the exact '
     'follow-up A.18 uses Python 3.12.14, NumPy 2.5.3 and SymPy 1.14.0.',
     'Historical certificates retain their recorded environments.'),
    # Labels only, for two fg sections that fg's new text and its cleanup cite (fg referee S3); here rather than
    # in cleanup_fg.py so that the split without the passes still resolves them (record referee S8).
    ('fg', 'sec1_intro.tex', r'\subsection{The object}', r'\subsection{The object}\label{sec:object}'),
    ('fg', 'sec5_sm.tex', r'\subsection{Obstructions for unframed spacetime data}',
     r'\subsection{Obstructions for unframed spacetime data}\label{sec:unframed}'),
]
# Hand edits after the mechanical rewriting, written against its output.
POST = [
    ('record', 'status.tex',
     r'(Theorem~\ref{FG-thm:shells}(ii) of~\cite{FiniteGeometry}; A.15 of~\cite{FiniteGeometry})',
     r'(Theorem~\ref{FG-thm:shells}(ii) and A.15 of~\cite{FiniteGeometry})'),
    ('record', 'sec9_dynamics.tex',
     'of Section~\\ref{FG-sec:lorentzian} of~\\cite{FiniteGeometry} (Theorem~\\ref{FG-thm:repair} '
     'of~\\cite{FiniteGeometry}):',
     r'of Section~\ref{FG-sec:lorentzian} (Theorem~\ref{FG-thm:repair}) of~\cite{FiniteGeometry}:'),
]


# ---------------------------------------------------------------- extraction

def ra_lines(name):
    ls = read_lines(name)
    while ls and ls[-1] == '':
        ls.pop()
    return ls


def take(name, a, b=None, first=None, after=None):
    """Lines a..b (1-based, inclusive) of a committed file, with the boundary lines asserted."""
    ls = ra_lines(name)
    end = len(ls) if b is None else b
    if first is not None:
        assert ls[a - 1].startswith(first), (name, a, ls[a - 1])
    if after is not None:
        assert ls[end].startswith(after), (name, end + 1, ls[end])
    elif b is not None:
        assert end == len(ls), (name, end, len(ls))
    return ls[a - 1:end]


def block(lines):
    lines = list(lines)
    while lines and not lines[0].strip():
        lines.pop(0)
    while lines and not lines[-1].strip():
        lines.pop()
    return '\n'.join(lines) + '\n'


def new_text(name):
    return (NEW / name).read_text(encoding='utf-8').replace('\r\n', '\n')


class Doc:
    """A paper's files as ordered pieces [text, from_reading_A]."""

    def __init__(self, paper):
        self.paper = paper
        self.files = {}

    def add(self, name, text, ra):
        self.files.setdefault(name, []).append([text, ra])

    def text(self, name):
        return '\n'.join(t.rstrip('\n') for t, _ in self.files[name]) + '\n'

    def all_text(self):
        return '\n'.join(self.text(n) for n in self.files)


def appendix(paper, pre, desc_open, blocks):
    items, paras = [], []
    for key in CERT_ORDER[paper]:
        kind, ls = blocks[key]
        if key == '18':
            kind = 'para'
        (items if kind == 'item' else paras).append(block(ls))
    out = [block(pre)]
    if items:
        out.append(desc_open + '\n' + '\n'.join(items) + '\\end{description}\n')
    out += paras
    return '\n\n'.join(s.rstrip('\n') for s in out) + '\n'


def assemble():
    pre, desc_open, blocks = parse_appendix()
    fg, lock, rec = Doc('fg'), Doc('lock'), Doc('record')

    fg.add('sec1_intro.tex', block(take('sec1_intro.tex', 1, 146, first=r'\section{Introduction}',
                                        after=r'\item (Section~\ref{sec:spectral})')), True)
    fg.add('sec1_intro.tex', new_text('fg_intro_tail.tex'), False)
    for name in ('sec2_fibre.tex', 'sec3_triple.tex', 'sec4_lorentzian.tex', 'sec5_sm.tex', 'sec6_dirac.tex'):
        fg.add(name, block(take(name, 1)), True)
    fg.add('reading.tex', block(take('sec8_status.tex', 261, 317, first=r'\subsection{The reading decision}',
                                     after=r'\subsection{Failures and superseded conclusions}')), True)
    fg.add('appA_numerics.tex', appendix('fg', pre, desc_open, blocks), True)

    lock.add('intro.tex', new_text('lock_intro.tex'), False)
    lock.add('sec3b_correlated.tex', LOCK_SEC3 + '\n', False)
    lock.add('sec3b_correlated.tex', block(take('sec3b_correlated.tex', 1, first=r'\subsection{The correlated')),
             True)
    lock.add('vacuum.tex', LOCK_SEC4 + '\n', False)
    lock.add('vacuum.tex', block(take('sec7_spectral.tex', 193, 331, first=r'\subsection{Vacuum selection}',
                                      after=r'\subsection{Vacuum alignment of the Majorana line}')), True)
    lock.add('vacuum.tex', block(take('sec7_spectral.tex', 370, None,
                                      first=r'\subsection{Spectral boundary data')), True)
    lock.add('conclusion.tex', new_text('lock_conclusion.tex'), False)
    lock.add('appA_numerics.tex', appendix('lock', pre, desc_open, blocks), True)

    rec.add('scope.tex', new_text('record_intro.tex'), False)
    rec.add('spectral.tex', block(take('sec7_spectral.tex', 1, 192, first=r'\section{Conditional spectral-action',
                                       after=r'\subsection{Vacuum selection}')), True)
    rec.add('spectral.tex', block(take('sec7_spectral.tex', 332, 369,
                                       first=r'\subsection{Vacuum alignment of the Majorana line}',
                                       after=r'\subsection{Spectral boundary data')), True)
    for name in ('sec7b_quanta.tex', 'sec7c_join.tex', 'sec9_dynamics.tex', 'sec9b_portal.tex',
                 'sec10_flavour.tex', 'sec11_quantum.tex'):
        rec.add(name, block(take(name, 1)), True)
    rec.add('status.tex', block(take('sec8_status.tex', 1, 260, first=r'\section{Status and remaining work}',
                                     after=r'\subsection{The reading decision}')), True)
    rec.add('status.tex', block(take('sec8_status.tex', 318, None,
                                     first=r'\subsection{Failures and superseded conclusions}')), True)
    rec.add('appA_numerics.tex', appendix('record', pre, desc_open, blocks), True)
    rec.add('appB_dynamics.tex', block(take('appB_dynamics.tex', 1)), True)

    for d in (fg, lock, rec):
        d.add('llm.tex', new_text('llm.tex'), False)
    return {'fg': fg, 'lock': lock, 'record': rec}


# ---------------------------------------------------------------- rewriting

REF_ONE = re.compile(r'\\(ref|eqref)\{([^}]+)\}((?:\((?:[ivx]+|[a-d])\))?)')
GROUP = re.compile(r'\\(?:ref|eqref)\{[^}]+\}(?:\((?:[ivx]+|[a-d])\))?'
                   r'(?:(?:--|\s*,\s*(?:and~)?|\s+and~|~and~|\s+and\s+)'
                   r'\\(?:ref|eqref)\{[^}]+\}(?:\((?:[ivx]+|[a-d])\))?)*')
PFX_RE = re.compile(r'^(FG|LK|RC)-')


def apply_edit(doc, name, old, new, tag):
    pieces = doc.files[name]
    hits = sum(t.count(old) for t, _ in pieces)
    assert hits == 1, (tag, doc.paper, name, hits, old[:80])
    for p in pieces:
        if old in p[0]:
            p[0] = p[0].replace(old, new)
    LOG.append(f'[{tag}] {doc.paper}/{name}\n    - {old!r}\n    + {new!r}')


def rewrite_refs(text, paper, home, where):
    def fix(m):
        g = m.group(0)
        labs = [r.group(2) for r in REF_ONE.finditer(g)]
        kinds = set()
        for lab in labs:
            if PFX_RE.match(lab):
                kinds.add('prefixed')
            elif lab not in home:
                raise SystemExit(f'undefined label {lab} in {where}')
            elif home[lab] in (paper, 'all'):
                kinds.add('local')
            else:
                kinds.add(home[lab])
        ext = kinds - {'local', 'prefixed'}
        if not ext:
            return g
        if len(kinds) != 1:
            raise SystemExit(f'mixed reference group in {where}: {g}')
        q = ext.pop()
        new = REF_ONE.sub(lambda r: f'\\{r.group(1)}{{{PREFIX[q]}{r.group(2)}}}{r.group(3)}', g)
        out = f'{new} of~\\cite{{{BIBKEY[q]}}}'
        LOG.append(f'[ref] {where}: {g!r} -> {out!r}')
        return out
    return GROUP.sub(fix, text)


def renumber_certs(text, paper, where, counts):
    local = LOCAL[paper]

    def fix(m):
        a = int(m.group(1))
        b = int(m.group(2)) if m.group(2) else None
        span = list(range(a, (b or a) + 1))
        if all(o in local for o in span):
            counts['local'] += 1
            if b is None:
                return f'A.{local[a]}'
            assert local[b] - local[a] == b - a, (where, m.group(0))
            out = f'A.{local[a]}--A.{local[b]}'
            LOG.append(f'[cert range] {where}: {m.group(0)} -> {out}')
            return out
        if b is not None:
            raise SystemExit(f'cross-paper certificate range in {where}: {m.group(0)}')
        q, k = HOME[a]
        assert q != paper, (where, a)
        out = f'A.{k} of~\\cite{{{BIBKEY[q]}}}'
        counts['cross'] += 1
        LOG.append(f'[cert] {where}: {m.group(0)} -> {out}')
        return out
    return CERT_RE.sub(fix, text)


def process(docs, clean=()):
    home = {}
    for p, d in docs.items():
        for lab in LABEL_RE.findall(d.all_text()):
            if lab == 'app:num':
                home[lab] = 'all'
                continue
            assert lab not in home, (lab, p, home.get(lab))
            home[lab] = p
    for tag, edits in (('pre', PRE),):
        for p, name, old, new in edits:
            apply_edit(docs[p], name, old, new, tag)
    for p, d in docs.items():
        counts = {'local': 0, 'cross': 0}
        for name, pieces in d.files.items():
            for piece in pieces:
                if piece[1]:
                    piece[0] = rewrite_refs(piece[0], p, home, f'{p}/{name}')
                    piece[0] = renumber_certs(piece[0], p, f'{p}/{name}', counts)
        LOG.append(f'[summary] {p}: {counts["local"]} local certificate references renumbered, '
                   f'{counts["cross"]} cross-paper')
    for p, name, old, new in POST:
        apply_edit(docs[p], name, old, new, 'post')
    for p, name, old, new in clean:
        apply_edit(docs[p], name, old, new, 'clean')
    return home


def skipped():
    """The papers whose cleanup pass is skipped: all for --no-clean, the named ones for --no-clean=fg,record."""
    for a in sys.argv[1:]:
        if a == '--no-clean':
            return set(PAPERS)
        if a.startswith('--no-clean='):
            names = set(a.split('=', 1)[1].split(','))
            assert names <= set(PAPERS), names
            return names
    return set()


def load_cleanup():
    """Edits of the cleanup passes that are not skipped, and the extra bibitems of all of them."""
    edits, bib = [], []
    skip = skipped()
    for mod in CLEAN_MODULES:
        m = importlib.import_module(mod)
        if m.PAPER not in skip:
            edits += [(m.PAPER, name, old, new) for name, old, new in m.EDITS]
        bib += list(m.BIB)
    return edits, bib


# ---------------------------------------------------------------- checks and main files

def check(docs):
    labels = {p: set(LABEL_RE.findall(d.all_text())) for p, d in docs.items()}
    for p in labels:
        labels[p].add('app:num')
    inv = {v: k for k, v in PREFIX.items()}
    ncert = {p: len(CERT_ORDER[p]) for p in PAPERS}
    for p, d in docs.items():
        text = d.all_text()
        for kind, lab in REF_RE.findall(text):
            m = PFX_RE.match(lab)
            if m:
                q = inv[m.group(0)]
                assert q != p and lab[len(m.group(0)):] in labels[q], (p, lab)
            else:
                assert lab in labels[p], (p, lab)
        for m in re.finditer(r'(?<![A-Za-z\\])A\.(\d+)(?:--A\.(\d+))?(?!\d)( of~\\cite\{(\w+)\})?', text):
            hi = int(m.group(2) or m.group(1))
            q = p if not m.group(4) else {v: k for k, v in BIBKEY.items()}[m.group(4)]
            assert 1 <= int(m.group(1)) <= hi <= ncert[q], (p, m.group(0))


def bibliography(extra=()):
    ls = ra_lines('main.tex')
    i0 = ls.index(r'\begin{thebibliography}{99}')
    i1 = ls.index(r'\end{thebibliography}')
    order, items = [], {}
    for s in ls[i0 + 1:i1]:
        if not s.strip():
            continue
        m = re.match(r'\\bibitem\{([^}]+)\}', s)
        assert m, s
        order.append(m.group(1))
        items[m.group(1)] = BIB_FIX.get(m.group(1), s)
        if m.group(1) in BIB_FIX:
            LOG.append(f'[bibfix] {m.group(1)}\n    - {s!r}\n    + {BIB_FIX[m.group(1)]!r}')
    k = order.index('Kinematic') + 1
    for s in COMPANION_BIB:
        key = re.match(r'\\bibitem\{([^}]+)\}', s).group(1)
        order.insert(k, key)
        items[key] = s
        k += 1
    for anchor, s in extra:
        key = re.match(r'\\bibitem\{([^}]+)\}', s).group(1)
        assert key not in items and anchor in items, (key, anchor)
        order.insert(order.index(anchor) + 1, key)
        items[key] = s
    return order, items


def main_tex(paper, doc, bib):
    L = ra_lines('main.tex')
    assert L[9] == r'\usepackage{hyperref}' and L[56].startswith(r'\newcommand{\InputInventory}')
    assert L[77] == '' and L[78].startswith(r'\newcommand{\gF}') and L[82].startswith(r'\newcommand{\chim}')
    mid = L[10:56]
    i = next(j for j, s in enumerate(mid) if s.strip().startswith('pdftitle='))
    mid[i] = f'  pdftitle={{{TITLES[paper]}}},'
    ext = [f'\\externaldocument[{PREFIX[q]}]{{../{q}/main}}' for q in PAPERS if q != paper]
    # fg has its own inventory macros; the lock uses none (lock referee S8); the record's cleanup writes its
    # inventory out (cleanup_record.py), so the record keeps Reading A's macros only when its pass is skipped.
    if paper == 'fg':
        macros = FG_MACROS.split('\n')
    elif paper == 'record' and 'record' in skipped():
        macros = L[56:77]
    else:
        macros = []
    out = L[0:9] + [r'\usepackage{xr-hyper}', r'\usepackage{hyperref}'] + mid + ext + [''] + macros + [''] + L[78:83]
    out += [''] + new_text(f'{paper}_front.tex').rstrip('\n').split('\n') + ['']
    body = [n for n in doc.files if n not in ('llm.tex', 'appA_numerics.tex', 'appB_dynamics.tex')]
    out += [f'\\input{{{n[:-4]}}}' for n in body]
    out += [r'\input{llm}', r'\appendix', r'\input{appA_numerics}']
    if 'appB_dynamics.tex' in doc.files:
        out.append(r'\input{appB_dynamics}')
    order, items = bib
    front = new_text(f'{paper}_front.tex')
    cited = set()
    for s in [doc.all_text(), front, '\n'.join(macros)]:
        for group in CITE_RE.findall(s):
            cited.update(k.strip() for k in group.split(','))
    missing = cited - set(items)
    assert not missing, (paper, missing)
    out += ['', r'\begin{thebibliography}{99}'] + [items[k] for k in order if k in cited]
    out += [r'\end{thebibliography}', '', r'\end{document}', '']
    LOG.append(f'[bib] {paper}: {len(cited)} cited of {len(order)}; dropped: '
               + ', '.join(k for k in order if k not in cited))
    return '\n'.join(out)


def main():
    dry = '--dry-run' in sys.argv
    clean, extra_bib = load_cleanup()
    docs = assemble()
    process(docs, clean)
    check(docs)
    bib = bibliography(extra_bib)
    for p, d in docs.items():
        main = main_tex(p, d, bib)
        if dry:
            continue
        out = SPLIT / p
        out.mkdir(exist_ok=True)
        for name in d.files:
            (out / name).write_bytes(d.text(name).encode('utf-8'))
        (out / 'main.tex').write_bytes(main.encode('utf-8'))
    # A dry run leaves the repository untouched: its log goes to the temporary directory (record referee S8).
    log = Path(tempfile.gettempdir()) / 'split_log_dry_run.txt' if dry else SPLIT / 'tools' / 'split_log.txt'
    log.write_bytes(('\n'.join(LOG) + '\n').encode('utf-8'))
    print('ok' + (' (dry run)' if dry else ''), len(LOG), 'log entries' + (f'; log in {log}' if dry else ''))


if __name__ == '__main__':
    main()
