"""Freeze the cross-paper references of the three split documents into literal numbers, for posting.

    python freeze.py      write ../frozen/{fg,lock,record}/ from the current builds, build each copy alone, and
                          write ../frozen/FREEZE_REPORT.txt; exit status 1 if a check fails

The documents cite one another through xr-hyper: \\ref{FG-...}, \\ref{LK-...} and \\ref{RC-...} resolve against the
sibling builds' main.aux (split.py). This step replaces each such \\ref by the number it prints, and \\eqref by its
number in parentheses, and drops \\usepackage{xr-hyper} and the \\externaldocument lines, so that each copy compiles
on its own, as arXiv builds it. The live sources in ../fg, ../lock and ../record are read, never written.

It runs only on a current, clean build: no live log may report undefined references or a rerun, and no source may
be newer than its main.aux. Run split.py and build.py first.

Checks on each frozen copy: no prefixed reference and no external document is left; three pdflatex rounds in its
own folder give no undefined references or citations and no warnings; the page count equals the live build's; and
the text of the PDF (pdftotext) equals the live PDF's. The report also lists the literal pins into the restatement
and the gauge-metric paper (\\cite[Sec.~7.4]{Restatement}, or "its Section~9" in a paragraph that cites it), with
what their .aux files hold under those numbers, for a reader to confirm. Pins into other works are listed only.
"""
import difflib
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from split_common import SPLIT, PAPERS, PREFIX
from rs_cites import RS

OUT = SPLIT / 'frozen'
GM = SPLIT.parents[1] / "papers/S1_gauge_metric_superseded/submission_draft_2026-10-21/gauge_metric.tex"
TARGETS = {'Restatement': RS.with_suffix('.aux'), 'GaugeMetric': GM.with_suffix('.aux')}
OWNER = {v[:-1]: k for k, v in PREFIX.items()}  # 'FG' -> 'fg'

REF = re.compile(r'\\(ref|eqref)\{((FG|LK|RC)-([^}]+))\}')
XR_LINE = re.compile(r'^(?:\\usepackage\{xr-hyper\}|\\externaldocument\[[A-Z]+-\]\{[^}]*\})\n', re.M)
NEWLABEL = re.compile(r'\\newlabel\{([^}]+)\}\{')

KINDS = {'Sec.': 'sec', 'Secs.': 'sec', 'Section': 'sec', 'Sections': 'sec', 'App.': 'app', 'Appendix': 'app',
         'Rem.': 'rem', 'Remark': 'rem', 'Prop.': 'prop', 'Proposition': 'prop', 'Lemma': 'lem', 'Thm.': 'thm',
         'Theorem': 'thm', 'Cor.': 'cor', 'Corollary': 'cor', 'Def.': 'def', 'Definition': 'def'}
NUM = r'([A-Z]|\d+(?:\.\d+)*)'
CITE_OPT = re.compile(r'\\cite\[([^\]]*)\]\{([^}]*)\}')
CITE_PLAIN = re.compile(r'\\cite\{([^}]*)\}')
OPT = re.compile(r'^(' + '|'.join(re.escape(k) for k in KINDS) + r')~?\s*' + NUM + r'$')
PROSE = re.compile(r'\bits\s+(' + '|'.join(k for k in KINDS if not k.endswith('.')) + r')~' + NUM + r'\b')


# ---------------------------------------------------------------- .aux files and logs

def groups(s, i):
    """The consecutive brace groups that start at s[i]."""
    out = []
    while i < len(s) and s[i] == '{':
        depth, j = 0, i
        while True:
            c = s[j]
            if c == '\\':
                j += 2
                continue
            depth += (c == '{') - (c == '}')
            if depth == 0:
                break
            j += 1
        out.append(s[i + 1:j])
        i = j + 1
    return out


def aux_labels(path):
    """label -> (number, page, title) from a main.aux written with hyperref."""
    text = path.read_text(encoding='latin-1')
    out = {}
    for m in NEWLABEL.finditer(text):
        f = groups(text, m.end())
        if len(f) >= 3:
            out[m.group(1)] = (f[0], f[1], f[2])
    return out


def summary(d):
    log = (d / 'main.log').read_text(encoding='latin-1')
    pages = re.search(r'Output written on main\.pdf \((\d+) pages', log)
    return {
        'pages': pages.group(1) if pages else '?',
        'undefined refs': sorted(set(re.findall(r"Reference `([^']+)' on page", log))),
        'undefined cites': sorted(set(re.findall(r"Citation `([^']+)' on page", log))),
        'overfull': len(re.findall(r'Overfull \\hbox', log)),
        'underfull': len(re.findall(r'Underfull \\hbox', log)),
        'warnings': len(re.findall(r'Warning', log)),
        'rerun': 'Rerun to get' in log or 'Label(s) may have changed' in log,
    }


def check_live():
    """The live builds must be current and clean, since their .aux files supply the numbers."""
    for p in PAPERS:
        d = SPLIT / p
        newest = max(f.stat().st_mtime for f in d.glob('*.tex'))
        if newest > (d / 'main.aux').stat().st_mtime:
            raise SystemExit(f'{p}: a source is newer than main.aux; run split.py and build.py first')
        s = summary(d)
        if s['undefined refs'] or s['undefined cites'] or s['rerun']:
            raise SystemExit(f'{p}: the live build is not clean ({s}); run build.py first')


# ---------------------------------------------------------------- freezing and building

def freeze(paper, labels):
    """Write the frozen copy of one paper; return {prefixed label: number} and the count per prefix."""
    src, dst = SPLIT / paper, OUT / paper
    if dst.exists():
        shutil.rmtree(dst)
    dst.mkdir(parents=True)
    used, counts = {}, {}
    for f in sorted(src.glob('*.tex')):
        s = f.read_text(encoding='utf-8')

        def fix(m):
            cmd, full, pfx, lab = m.groups()
            q = OWNER[pfx]
            assert q != paper, (paper, f.name, full)
            assert lab in labels[q], f'{paper}/{f.name}: {full} is not a label of {q}'
            num = labels[q][lab][0]
            used[full] = num
            counts[pfx] = counts.get(pfx, 0) + 1
            return num if cmd == 'ref' else r'\textup{(' + num + ')}'

        s = REF.sub(fix, s)
        if f.name == 'main.tex':
            s, n = XR_LINE.subn('', s)
            assert n == 3, (paper, 'expected xr-hyper and two \\externaldocument lines', n)
        assert not re.search(r'\\[a-z]*ref\{(?:FG|LK|RC)-', s), (paper, f.name)
        assert 'xr-hyper' not in s and '\\externaldocument' not in s and '../' not in s, (paper, f.name)
        (dst / f.name).write_bytes(s.encode('utf-8'))
    shutil.copy2(src / 'ABSTRACT_arxiv.txt', dst / 'ABSTRACT_arxiv.txt')
    return used, counts


def build(d, rounds=3):
    for k in range(rounds):
        r = subprocess.run(['pdflatex', '-interaction=nonstopmode', '-halt-on-error', 'main.tex'], cwd=d,
                           capture_output=True, text=True, encoding='latin-1')
        if r.returncode:
            raise SystemExit(f'{d.name}: pdflatex failed in round {k + 1}; see {d / "main.log"}')


def pdf_text(pdf, out):
    exe = shutil.which('pdftotext')
    if not exe:
        return None
    subprocess.run([exe, '-enc', 'UTF-8', str(pdf), str(out)], check=True)
    return out.read_text(encoding='utf-8')


# ---------------------------------------------------------------- literal pins

def pins(paper):
    """(file, line, kind, number, as written, cited keys) for each literal pin in a paper's sources."""
    rows = []
    for f in sorted((SPLIT / paper).glob('*.tex')):
        s = f.read_text(encoding='utf-8')
        for m in CITE_OPT.finditer(s):
            o = OPT.match(m.group(1))
            if o:
                keys = [k.strip() for k in m.group(2).split(',')]
                rows.append((f.name, s.count('\n', 0, m.start()) + 1, KINDS[o.group(1)], o.group(2), m.group(0),
                             keys))
        pos = 0
        for para in re.split(r'\n\s*\n', s):
            start = s.find(para, pos)
            pos = start + len(para)
            cited = {k.strip() for m in CITE_PLAIN.finditer(para) for k in m.group(1).split(',')}
            target = sorted(cited & set(TARGETS))
            if len(target) != 1:
                continue
            for m in PROSE.finditer(para):
                rows.append((f.name, s.count('\n', 0, start + m.start()) + 1, KINDS[m.group(1)], m.group(2),
                             m.group(0), target))
    return rows


def check_pin(kind, num, keys, targets):
    """What the target .aux files hold under (kind, number); None for a key that is not a target."""
    out = []
    for k in keys:
        if k not in targets:
            out.append((k, None))
            continue
        hits = [f'{lab} "{t}"' for lab, (n, _, t) in sorted(targets[k].items())
                if n == num and lab.startswith(kind + ':')]
        out.append((k, hits))
    return out


# ---------------------------------------------------------------- main

def main():
    t0 = time.time()
    assert OUT.parent == SPLIT and OUT.name == 'frozen'
    check_live()
    labels = {p: aux_labels(SPLIT / p / 'main.aux') for p in PAPERS}
    targets = {k: aux_labels(a) for k, a in TARGETS.items() if a.exists()}
    report, failed = [], []
    stamp = time.strftime('%Y-%m-%d %H:%M', time.localtime())
    report += [f'FREEZE REPORT ({stamp})', '',
               'Frozen copies of the three split documents, with every FG-, LK- and RC- reference replaced by its',
               'number from the sibling builds, and xr-hyper and the \\externaldocument lines dropped. Built from:']
    for p in PAPERS:
        aux = SPLIT / p / 'main.aux'
        report.append(f'  {p}/main.aux of {time.strftime("%Y-%m-%d %H:%M", time.localtime(aux.stat().st_mtime))}')
    for name, a in TARGETS.items():
        state = 'read' if a.exists() else 'MISSING'
        report.append(f'  pins into {name} checked against {a.relative_to(SPLIT.parents[1])} ({state})')
    report.append('')
    with tempfile.TemporaryDirectory() as tmp:
        for p in PAPERS:
            used, counts = freeze(p, labels)
            build(OUT / p)
            live, frozen = summary(SPLIT / p), summary(OUT / p)
            report.append(f'== {p}: {sum(counts.values())} references to {len(used)} labels frozen ('
                          + ', '.join(f'{k}- {v}' for k, v in sorted(counts.items())) + ')')
            report.append(f'   built alone: {frozen["pages"]} pp (live {live["pages"]}); undefined references '
                          f'{frozen["undefined refs"] or "none"}, citations {frozen["undefined cites"] or "none"}; '
                          f'{frozen["warnings"]} warnings; {frozen["overfull"]} overfull and {frozen["underfull"]} '
                          f'underfull boxes (live {live["overfull"]} and {live["underfull"]})')
            if (frozen['undefined refs'] or frozen['undefined cites'] or frozen['warnings'] or frozen['rerun']
                    or frozen['pages'] != live['pages']):
                failed.append(f'{p}: frozen build')
            a = pdf_text(SPLIT / p / 'main.pdf', Path(tmp) / f'{p}_live.txt')
            b = pdf_text(OUT / p / 'main.pdf', Path(tmp) / f'{p}_frozen.txt')
            if a is None:
                report.append('   text: not compared (pdftotext not found)')
            elif a == b:
                report.append('   text: identical to the live PDF (pdftotext)')
            else:
                failed.append(f'{p}: text differs')
                diff = list(difflib.unified_diff(a.splitlines(), b.splitlines(), 'live', 'frozen', n=0, lineterm=''))
                report.append('   text: DIFFERS from the live PDF; first lines of the diff:')
                report += ['     ' + s for s in diff[:20]]
            report.append('   labels: ' + '; '.join(f'{k} = {v}' for k, v in sorted(used.items())))
            rows = pins(p)
            if rows:
                report.append('   literal pins:')
            for name, line, kind, num, written, keys in rows:
                for key, hits in check_pin(kind, num, keys, targets):
                    if hits is None:
                        state = 'another work, not checked' if key not in TARGETS else 'no .aux, not checked'
                    elif hits:
                        state = '; '.join(hits)
                    else:
                        state = 'NOT FOUND'
                        failed.append(f'{p}: pin {written} at {name}:{line}')
                    report.append(f'     {name}:{line}  {written}  [{key}]  -> {state}')
            report.append('')
    report.append('RESULT: ' + ('all checks pass' if not failed else 'FAILED: ' + '; '.join(failed)))
    report.append(f'({time.time() - t0:.0f} s)')
    (OUT / 'FREEZE_REPORT.txt').write_bytes(('\n'.join(report) + '\n').encode('utf-8'))
    print('\n'.join(report))
    sys.exit(1 if failed else 0)


if __name__ == '__main__':
    main()
