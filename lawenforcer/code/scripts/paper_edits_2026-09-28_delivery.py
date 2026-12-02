"""paper_edits_2026-09-28_delivery.py -- delivery checks for the 28 Sep revision of the restatement and Reading A
(the KK line, Test FVS, Test LD/LD-P, Test HLS). Run from anywhere; prints one line per check and N/N PASS."""
import json, hashlib, pathlib, re, sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
SR = ROOT / 'code'
WD = SR / "studies/writeup_2026-09-28"
MAN = json.loads((SR / 'results' / 'paper_edits_2026-09-28_manifest.json').read_text(encoding='utf-8'))
CRLF, LF = chr(13) + chr(10), chr(10)
RES = []


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def check(name, ok, detail=''):
    RES.append(bool(ok))
    print('%-4s %s  %s' % ('PASS' if ok else 'FAIL', name, detail))


def norm(x, nl):
    return x.replace(CRLF, LF).replace(LF, nl)


def main():
    # 1. snapshots
    for key, d in (('archive/papers/restatement_paper', ROOT / "archive/papers/restatement_paper/before_2026-09-28"),
                   ('code', SR / 'results' / 'paper_edits_2026-09-28_before')):
        rec = json.loads((d / 'SNAPSHOT_SHA256.json').read_text(encoding='utf-8'))
        ok = all(sha(d / name) == v['sha256'] for name, v in rec.items())
        check('snapshot %s' % d.name, ok, '%d files' % len(rec))
    # 2. plans unchanged since application; every edit's new text present
    for name, h in MAN['plans'].items():
        check('plan %s unchanged' % name, sha(WD / name) == h)
    edits = []
    for name in MAN['plans']:
        edits += json.loads((WD / name).read_text(encoding='utf-8'))
    missing = []
    for i, e in enumerate(edits):
        t = open(ROOT / e['file'], encoding='utf-8', newline='').read()
        nl = CRLF if CRLF in t else LF
        if norm(e['new'], nl) not in t:
            missing.append(i)
    check('all %d edits present' % len(edits), not missing, 'missing %s' % missing)
    check('edited files = manifest', all(sha(ROOT / f) == h for f, h in MAN['after'].items()))
    # 3. labels, citations, key facts
    rs = (ROOT / "archive/papers/restatement_paper/restatement.tex").read_text(encoding='utf-8')
    ra = ''.join((SR / '../archive/papers/reading_A' / f).read_text(encoding='utf-8')
                 for f in ('main.tex', 'sec1_intro.tex', 'sec8_status.tex', 'appA_numerics.tex'))
    new_all = ''.join(e['new'] for e in edits)
    cites = sorted(set(re.findall(r'RESULTS_2026-09-2[5-8]_[A-Za-z0-9_]+\.md', new_all)))
    check('cited RESULTS files exist', all((SR / c).exists() for c in cites), '%d cited: %s' % (len(cites), cites))
    labels = sorted(set(re.findall(r'\\label\{([^}]+)\}', new_all)))
    dup = [l for l in labels if len(re.findall(r'\\label\{' + re.escape(l) + r'\}', rs + ra)) != 1]
    check('new labels unique', not dup, '%d labels; duplicates %s' % (len(labels), dup))
    for fact, txt in (('lumpy mode -2.632 (restatement)', '2.632' in rs), ('113.4 GeV (restatement)', '113.4' in rs),
                      ('HLS 13 vectorlike (restatement)', '13' in rs and 'vectorlike' in rs),
                      ('BROKEN with deviations (restatement)', 'BROKEN' in rs and 'deviation' in rs),
                      ('HLS hash tail 7f1c (Reading A)', '7f1c' in ra),
                      ('Test FVS cited (Reading A)', 'flux_vacuum_stability' in ra)):
        check(fact, txt)
    # 4. builds
    for tex, pages in ((ROOT / 'restatement_paper' / 'restatement.log', 38), (SR / "../archive/papers/reading_A/main.log", 82)):
        log = tex.read_text(encoding='latin-1')
        m = re.search(r'Output written on \S+ \((\d+) pages', log)
        errs = len(re.findall(r'^!', log, re.M))
        undef = len(re.findall(r'undefined', log))
        check('build %s' % tex.name, m and int(m.group(1)) == pages and errs == 0 and undef == 0,
              'pages %s, errors %d, undefined %d' % (m.group(1) if m else None, errs, undef))
    check('delivered Reading A pdf = build', sha(SR / 'finite_geometry_reading_A_draft.pdf') == sha(SR / "../archive/papers/reading_A/main.pdf"))
    n, k = len(RES), sum(RES)
    print('SUMMARY: %d/%d checks PASS' % (k, n))
    sys.exit(0 if k == n else 1)


if __name__ == '__main__':
    main()
