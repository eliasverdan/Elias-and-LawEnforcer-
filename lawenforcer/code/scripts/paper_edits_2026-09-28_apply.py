"""paper_edits_2026-09-28_apply.py -- apply the refereed edit plans of the 28 Sep write-up (the KK line, Test FVS,
Test LD/LD-P, Test HLS) to the restatement and Reading A, after writing pre-edit snapshots with their sha256.

Plans (drafted and refereed by the write-up workflow, notes/writeup_2026-09-28/):
  restatement_edits_refereed.txt   (21 edits, restatement_paper/restatement.tex)
  readingA_edits_refereed.txt      (9 edits, paper_reading_A/{main,sec1_intro,sec8_status,appA_numerics}.tex)
Every 'old' anchor must occur exactly once when its edit is applied (edits are applied in order). I/O preserves each
file's line endings, and every edit is normalised to them (CRLF or LF).
"""
import json, hashlib, pathlib, shutil, sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
SR = ROOT / 'code'
WD = SR / "studies/writeup_2026-09-28"
PLANS = [WD / 'restatement_edits_refereed.txt', WD / 'readingA_edits_refereed.txt']
SNAP = {'archive/papers/restatement_paper': ROOT / "archive/papers/restatement_paper/before_2026-09-28",
        'code': SR / 'results' / 'paper_edits_2026-09-28_before'}
CRLF, LF = chr(13) + chr(10), chr(10)


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def norm(x, nl):
    return x.replace(CRLF, LF).replace(LF, nl)


def main():
    edits = []
    for pl in PLANS:
        edits += [dict(e, plan=pl.name) for e in json.loads(pl.read_text(encoding='utf-8'))]
    files = sorted({e['file'] for e in edits})
    # dry run first: every anchor must match exactly once, in order
    texts = {f: open(ROOT / f, encoding='utf-8', newline='').read() for f in files}
    nls = {f: (CRLF if CRLF in t else LF) for f, t in texts.items()}
    for i, e in enumerate(edits):
        t = texts[e['file']]
        old, new = norm(e['old'], nls[e['file']]), norm(e['new'], nls[e['file']])
        k = t.count(old)
        if k != 1:
            print('ABORT: edit %d (%s, %s): anchor occurs %d times' % (i, e['plan'], e['file'], k)); sys.exit(3)
        texts[e['file']] = t.replace(old, new)
    # snapshots (the edited .tex files and the current PDFs)
    extra = {'archive/papers/restatement_paper': ['archive/papers/restatement_paper/restatement.pdf'],
             'code': ['archive/papers/reading_A/main.pdf']}
    manifest = {}
    for key, d in SNAP.items():
        if d.exists():
            print('ABORT: snapshot dir exists already:', d); sys.exit(2)
        d.mkdir(parents=True)
        rec = {}
        for f in [f for f in files if f.startswith(key)] + extra[key]:
            shutil.copy2(ROOT / f, d / pathlib.Path(f).name)
            rec[pathlib.Path(f).name] = dict(source=f, sha256=sha(ROOT / f))
        (d / 'SNAPSHOT_SHA256.json').write_text(json.dumps(rec, indent=1), encoding='utf-8')
        manifest[key] = rec
    for f, t in texts.items():
        with open(ROOT / f, 'w', encoding='utf-8', newline='') as fh:
            fh.write(t)
    out = dict(plans={pl.name: sha(pl) for pl in PLANS}, n_edits=len(edits), files=files,
               after={f: sha(ROOT / f) for f in files}, snapshots=manifest)
    (SR / 'results' / 'paper_edits_2026-09-28_manifest.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
    print('applied %d edits to %s' % (len(edits), files))


if __name__ == '__main__':
    main()
