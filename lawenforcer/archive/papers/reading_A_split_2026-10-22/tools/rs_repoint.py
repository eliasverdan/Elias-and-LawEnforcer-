"""Plan the re-pointing of the restatement's Reading A citations to the split documents.

    python rs_repoint.py                  write ../RS_REPOINT_PLAN.txt from the current .aux files
    python rs_repoint.py --apply IN OUT   also write a re-pointed copy of IN to OUT (OUT must be a new path)

Pinned citations are mapped through the labels of Reading A's main.aux and the split documents' main.aux, so
the plan follows any later renumbering; unpinned citations follow the DECISIONS table; two sentences that name
Reading A as a document get the WORDING edits.  The restatement itself is never modified in place.
"""
import re
import sys
from pathlib import Path

from split_common import RA, SPLIT, PAPERS, BIBKEY, HOME
from aux_labels import aux_labels
from rs_cites import citations, RS
from split import COMPANION_BIB

KEYS = {'fg': 'FiniteGeometry', 'lock': 'SpectralLock', 'record': 'DynamicsRecord'}
ENV = {'Prop': 'prop:', 'Thm': 'thm:', 'Thms': 'thm:', 'Rem': 'rem:', 'Sec': 'sec:', 'Secs': 'sec:'}

# Unpinned citations: RS line -> (old, new, reason).
DECISIONS = {
    121: (r'\cite{ReadingA,Finite,Notes,TwoRegion}', r'\cite{FiniteGeometry,SpectralLock,DynamicsRecord,Finite,Notes,TwoRegion}',
          'the detailed record of the programme: all three documents'),
    271: (r'\cite{Finite,ReadingA}', r'\cite{Finite,FiniteGeometry}', 'proofs of the kinematics follow the reconstruction'),
    293: (r'\cite{ReadingA}', r'\cite{FiniteGeometry}', 'Clifford module, finite Hilbert space, finite Dirac operators'),
    922: (r'\cite{Finite,ReadingA}', r'\cite{Finite,FiniteGeometry}', 'attribution of the finite-algebra theorem'),
    1009: (r'\cite{ReadingA}', r'\cite{FiniteGeometry}', 'attribution of the SM-stabiliser theorem (fg Thm 5.3)'),
    1097: (r'\cite{ReadingA}', r'\cite{FiniteGeometry}', 'attribution of the Lorentzian composition (fg Sec 4.3)'),
    1370: (r'\cite{ReadingA}', r'\cite{FiniteGeometry}', 'Cl(7,7) branching of the composition (fg Sec 4.3)'),
    1618: (r'\cite{CC2007,ReadingA}', r'\cite{CC2007,SpectralLock}', 'g^2 = pi^2/(2 f_0) at the cutoff: lock eq. (9)'),
    1754: (r'\cite{ReadingA}', r'\cite{SpectralLock}', 'the negative vacuum results: lock Sec 4'),
    2209: (r'\cite{ReadingA,Notes,RSFull}', r'\cite{SpectralLock,DynamicsRecord,Notes,RSFull}',
           'the failed routes: lock and record'),
    2370: (r'\cite{ReadingA}', r'\cite{FiniteGeometry,SpectralLock}',
           'the declared inputs: vacuum, doublet splitting, PQ breaking (lock Sec 4.1), the reading (fg Sec 7)'),
    2398: (r'\cite{ReadingA,Notes,TwoRegion}', r'\cite{SpectralLock,Notes,TwoRegion}', 'boundaries: lock Sec 4.6'),
    2477: (r'\cite{CC2012,ReadingA}', r'\cite{CC2012,DynamicsRecord}',
           'the boundary relations y_t = 2g/sqrt(3+n), y_nu = sqrt(n) y_t: record Sec 2.4'),
}
WNAME = {1147: 'W1', 1751: 'W2'}
# The author, 22 Oct 2026: "Approve W1 and W2 as drafted in RS_REPOINT_PLAN.txt, and the #01 and #43 choices.
# Don't apply the plan to the restatement yet."
APPROVED_LINES = {1147, 1751, 121, 2370}
STATUS = ('Status: NOT APPLIED. On 22 Oct the author approved W1 and W2 as drafted and the choices #01 and #43,\n'
          'and asked not to apply the plan to the restatement yet.')


def load():
    ra = aux_labels(RA / 'main.aux')
    new = {p: aux_labels(SPLIT / p / 'main.aux') for p in PAPERS}
    return ra, new


def toc_titles(path):
    out = {}
    pat = re.compile(r'\\contentsline \{(?:sub)?section\}\{\\numberline \{([^}]*)\}(.*?)\}\{\d+\}\{(?:sub)?section\.')
    for s in path.read_text(encoding='latin-1').splitlines():
        m = pat.search(s)
        if m:
            out[m.group(1)] = m.group(2)
    return out


def where(label, new):
    hits = [(p, new[p][label]) for p in PAPERS if label in new[p]]
    assert len(hits) == 1, (label, hits)
    return hits[0]


def map_number(kind, num, ra, new):
    """Reading A item of a given kind and number -> (paper, new number, label)."""
    pre = ENV[kind]
    labs = [l for l, n in ra.items() if n == num and l.startswith(pre)]
    if not labs and kind in ('Thms',):
        labs = [l for l, n in ra.items() if n == num and l.split(':')[0] in ('thm', 'prop', 'rem', 'cor')]
    if labs:
        assert len(labs) == 1, (kind, num, labs)
        p, n = where(labs[0], new)
        return p, n, labs[0]
    assert kind in ('Sec', 'Secs'), (kind, num)
    title = toc_titles(RA / 'main.aux')[num]
    for p in PAPERS:
        for n, t in toc_titles(SPLIT / p / 'main.aux').items():
            if t == title:
                return p, n, f'(unlabelled) {title}'
    raise SystemExit(f'section {num} not found')


PIN = re.compile(r'^(Prop|Thm|Thms|Rem|Sec|Secs)\.~(\d+(?:\.\d+)?)(\([ivx]+\))?(?:--(\d+(?:\.\d+)?))?$')
CERTPIN = re.compile(r'^App\.~A, A\.(\d+)(?:--A\.(\d+))?$')


def new_pinned(pin, ra, new):
    m = CERTPIN.match(pin)
    if m:
        a, b = int(m.group(1)), int(m.group(2) or m.group(1))
        groups = {}
        for o in range(a, b + 1):
            p, k = HOME[o]
            groups.setdefault(p, []).append((o, k))
        parts, desc = [], []
        for p, ks in groups.items():
            ns = [k for _, k in ks]
            assert ns == list(range(ns[0], ns[0] + len(ns))), (pin, ks)
            rng = f'A.{ns[0]}' if len(ns) == 1 else f'A.{ns[0]}--A.{ns[-1]}'
            parts.append(f'\\cite[App.~A, {rng}]{{{KEYS[p]}}}')
            desc.append(f'{p} ' + ', '.join(f'A.{o}->A.{k}' for o, k in ks))
        return ' and~'.join(parts), '; '.join(desc)
    m = PIN.match(pin)
    assert m, pin
    kind, a, suf, b = m.group(1), m.group(2), m.group(3) or '', m.group(4)
    p, na, la = map_number(kind, a, ra, new)
    if b:
        q, nb, lb = map_number(kind, b, ra, new)
        assert q == p, (pin, p, q)
        da = [int(x) for x in a.split('.')]
        dn = [int(x) for x in na.split('.')]
        db = [int(x) for x in b.split('.')]
        dnb = [int(x) for x in nb.split('.')]
        assert da[:-1] == db[:-1] and dn[:-1] == dnb[:-1] and db[-1] - da[-1] == dnb[-1] - dn[-1], (pin, na, nb)
        return f'\\cite[{kind}.~{na}--{nb}]{{{KEYS[p]}}}', f'{p} {la} {a}->{na}, {lb} {b}->{nb}'
    return f'\\cite[{kind}.~{na}{suf}]{{{KEYS[p]}}}', f'{p} {la} {a}->{na}'


def wording(ra, new):
    """Two sentences that name Reading A as a document."""
    _, shells = where('thm:shells', new)
    _, lock = where('thm:lock', new)
    return [
        (1147, re.compile(r'Composed\s+literally with \\\(\\beta_F=\\chi_-\\\), which was the reading of the earlier drafts'
                          r'\s+of \\cite\{ReadingA\}, the fermion theory has tachyonic neutrinos\.'),
         'Composed\nliterally with \\(\\beta_F=\\chi_-\\), the fibre\'s own Krein form, the fermion theory has tachyonic\n'
         f'neutrinos \\cite[Thm.~{shells}]{{FiniteGeometry}}.',
         'drops "the earlier drafts of [ReadingA]" (not public); cites the fg theorem on the shells'),
        (1751, re.compile(r'Reading A states the\s+theorem for general cutoffs \\cite\[Thm\.~7\.3\]\{ReadingA\};'),
         f'The theorem is stated for general cutoffs\nin \\cite[Thm.~{lock}]{{SpectralLock}};',
         'the sentence named "Reading A"; now cites the lock paper'),
    ]


def plan():
    ra, new = load()
    text, cs = citations()
    words = wording(ra, new)
    wlines = {w[0] for w in words}
    rows, subs = [], {}
    for i, c in enumerate(cs, 1):
        if c['line'] in wlines:
            rows.append((i, c['line'], c['cite'], f'(wording edit {WNAME[c["line"]]})', 'see the wording edits'))
            continue
        if c['pin']:
            assert c['keys'] == ['ReadingA'], c
            out, desc = new_pinned(c['pin'], ra, new)
            subs.setdefault(c['cite'], [out, 0])[1] += 1
            assert subs[c['cite']][0] == out
            rows.append((i, c['line'], c['cite'], out, desc))
        else:
            old, out, why = DECISIONS[c['line']]
            assert old == c['cite'], (c['line'], c['cite'])
            subs.setdefault(c['cite'] + f'@{c["line"]}', [out, 1])
            rows.append((i, c['line'], c['cite'], out, why))
    assert set(DECISIONS) <= {c['line'] for c in cs}
    return text, rows, subs, words


def bib_lines():
    keep = ('FiniteGeometry', 'SpectralLock', 'DynamicsRecord')
    return [s for s in COMPANION_BIB if re.match(r'\\bibitem\{(\w+)\}', s).group(1) in keep]


def apply(text, rows, subs, words):
    for line, pat, new, _ in words:
        assert len(pat.findall(text)) == 1, line
        text = pat.sub(lambda m: new, text)
    lines = text.split('\n')
    # unpinned decisions are applied at their own line; pinned strings everywhere they occur
    for key, (new, count) in subs.items():
        if '@' in key:
            old, line = key.rsplit('@', 1)
            idx = int(line) - 1
            hits = [j for j in range(max(0, idx - 3), min(len(lines), idx + 4)) if old in lines[j]]
            assert hits, (old, line)
            j = min(hits, key=lambda j: abs(j - idx))
            assert lines[j].count(old) == 1, (old, line)
            lines[j] = lines[j].replace(old, new)
    text = '\n'.join(lines)
    for key, (new, count) in subs.items():
        if '@' in key:
            continue
        assert text.count(key) == count, (key, text.count(key), count)
        text = text.replace(key, new)
    old_bib = re.findall(r'^\\bibitem\{ReadingA\}.*$', text, flags=re.M)
    assert len(old_bib) == 1
    text = text.replace(old_bib[0], '\n'.join(bib_lines()))
    assert 'ReadingA' not in text, 'unhandled ReadingA'
    return text


def main():
    text, rows, subs, words = plan()
    out = ['Re-pointing of the restatement draft\'s Reading A citations (computed from the split documents\' .aux)',
           f'source: {RS.relative_to(SPLIT.parents[1])}', STATUS, '']
    for i, line, old, new, desc in rows:
        mark = '  [approved 22 Oct]' if line in APPROVED_LINES and not new.startswith('(wording') else ''
        out.append(f'#{i:02d}  l.{line:<5} {old}\n      -> {new}\n         {desc}{mark}')
    out.append('')
    out.append('Wording edits:')
    for line, pat, new, why in words:
        mark = '  [approved 22 Oct, as drafted]' if line in APPROVED_LINES else ''
        out.append(f'  {WNAME[line]} l.{line}: {why}{mark}\n      -> {new!r}')
    out.append('')
    out.append('Bibliography: \\bibitem{ReadingA} is replaced, in place, by')
    out += ['  ' + s for s in bib_lines()]
    (SPLIT / 'RS_REPOINT_PLAN.txt').write_bytes(('\n'.join(out) + '\n').encode('utf-8'))
    print(f'{len(rows)} citations planned; plan written')
    if '--apply' in sys.argv:
        i = sys.argv.index('--apply')
        src, dst = Path(sys.argv[i + 1]).resolve(), Path(sys.argv[i + 2]).resolve()
        assert src != dst, 'OUT must differ from IN'
        assert dst != (SPLIT.parents[1] / "papers/restatement_paper/restatement.tex").resolve()
        t = src.read_bytes().decode('utf-8').replace('\r\n', '\n')
        assert t == text or src != RS.resolve(), 'IN differs from the planned source'
        dst.write_bytes(apply(t, rows, subs, words).encode('utf-8'))
        print('re-pointed copy written to', dst)


if __name__ == '__main__':
    main()
