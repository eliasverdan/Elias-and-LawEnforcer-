"""Test IRU: Part C tables and the frozen verdict word (protocol s.6). Usage: python iru_summary.py"""
import json, glob, collections, sys
from pathlib import Path
sys.stdout.reconfigure(encoding='utf-8')
HERE = Path(__file__).resolve().parent
rows = []
for f in sorted(glob.glob(str(HERE / 'partC_w*.jsonl'))):
    rows += [json.loads(l) for l in open(f, encoding='utf-8') if l.strip()]
groups = collections.defaultdict(list)
for r in rows:
    groups[(r['Lc'], r['fmax'], r['pattern'], r['R'], r['W'], r['isig'])].append(r)
SIG = [0.1, 0.3, 1.0, 3.0]
print('Part C: %d trajectories' % len(rows))
table = {}
for key in sorted(groups):
    g = groups[key]; n = len(g)
    lab = collections.Counter(r['label'] for r in g); sig = collections.Counter(r['sig'] for r in g)
    stop = collections.Counter(r['stop'] for r in g)
    mus = sorted(r['mustar_over_Lc'] for r in g if r.get('mustar_over_Lc') is not None)
    table[key] = (n, lab)
    print('Lc %.3g (%g,%s) R %g  %s sigma %g: n %d | D5 %d PHI %d OTHER %d NONE %d | stops %s | mu*/Lc median %s range %s | by signature %s | redo %d' % (
        key[0], key[1], key[2], key[3], key[4], SIG[key[5]], n, lab['D5'], lab['PHI'], lab['OTHER'], lab['NONE'], dict(stop),
        ('%.3g' % mus[len(mus) // 2]) if mus else None, ('%.3g-%.3g' % (mus[0], mus[-1])) if mus else None, dict(sig.most_common(6)),
        sum(r.get('redo', 0) for r in g)))
def word(R, case=(1.0e16, 0.5, 'D')):
    ens = {k: v for k, v in table.items() if k[:3] == case and k[3] == R}
    if not ens:
        return None, {}
    fr = {(k[4], SIG[k[5]]): {l: v[1][l] / v[0] for l in ('D5', 'PHI', 'OTHER')} | {'n': v[0]} for k, v in ens.items()}
    if all(f['D5'] >= 0.95 for f in fr.values()):
        w = 'UNIVERSAL-D5'
    elif any(all(f[l] >= 0.95 for f in fr.values()) for l in ('PHI', 'OTHER')):
        w = 'UNIVERSAL-OTHER'
    else:
        w = 'SPLIT'
    return w, fr
for R in (1.0e4, 30.0, 1.0):
    w, fr = word(R)
    if w:
        k1 = all(f['D5'] < 0.05 for f in fr.values())
        complete = all(f['n'] == 24 for f in fr.values())
        print('R = %g, central case: %s%s; D5 below 5 %% in every ensemble: %s; fractions %s' % (
            R, ('IRU-' if R == 1.0e4 else '') + w, '' if complete else ' (INCOMPLETE: not all ensembles have 24)', k1,
            {k: {a: round(b, 3) for a, b in v.items()} for k, v in fr.items()}))
